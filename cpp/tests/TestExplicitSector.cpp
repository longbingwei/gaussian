// P4b-3 explicit A=3,4 L=0 spin-isospin sector matrices and cross-sector
// spin-isospin blocks.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <unistd.h>

#include "gausscode/Blocks.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Fixture.h"
#include "gausscode/Geometry.h"
#include "gausscode/Interaction.h"
#include "gausscode/Internal.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Orbital.h"
#include "gausscode/Projector.h"
#include "gausscode/Sector.h"
#include "gausscode/Solver.h"
#include "gausscode/SpinLocal.h"
#include "gausscode/Symmetry.h"

using namespace gausscode;

namespace {

double maxAbsDifference(const std::vector<double> &a,
                        const std::vector<double> &b) {
  CHECK(a.size() == b.size());
  double d = 0.0;
  for (size_t i = 0; i < std::min(a.size(), b.size()); ++i)
    d = std::max(d, std::fabs(a[i] - b[i]));
  return d;
}

void checkSymmetric(const std::vector<double> &M, int n, const char *what) {
  double scale = 0.0, asym = 0.0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      scale = std::max(scale, std::fabs(M[(size_t)i * n + j]));
      asym = std::max(asym,
                      std::fabs(M[(size_t)i * n + j] - M[(size_t)j * n + i]));
    }
  CHECK(asym <= 1e-11 * std::max(scale, 1e-30));
  (void)what;
}

int overlapRank(const std::vector<double> &overlap) {
  try {
    return canonicalize(overlap, {}, 1e-8, 1e-10).map.rank;
  } catch (const std::runtime_error &) {
    return 0;
  }
}

// v^T N v / max|N| for the combination v = sum over shapes at a fixed
// internal component (max over components): the [3] or [4] symmetric
// spatial combination at one isotropic width.
double symmetricCombinationRatio(const ExplicitSectorMatrices &m) {
  const int dim = m.internalDim, n = m.shapes, N = dim * n;
  double scale = 0.0;
  for (double v : m.overlap)
    scale = std::max(scale, std::fabs(v));
  double worst = 0.0;
  for (int a = 0; a < dim; ++a) {
    double q = 0.0;
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        q += m.overlap[(size_t)(dim * i + a) * N + (dim * j + a)];
    worst = std::max(worst, std::fabs(q));
  }
  return worst / std::max(scale, 1e-30);
}

int permutationSign(const std::vector<int> &p) {
  int inversions = 0;
  for (int a = 0; a < (int)p.size(); ++a)
    for (int b = a + 1; b < (int)p.size(); ++b)
      if (p[a] > p[b])
        ++inversions;
  return (inversions % 2) ? -1 : 1;
}

// Independent L=1 many-body projector reference using Projector::directElement
// linear elements and the same signed permutation action.
std::vector<double> directL1ManyBodyReference(int A, const Basis &basis,
                                              const SpinIsospinSpace &sp,
                                              double kappa, double strength,
                                              int bodyRank) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  const int d = A - 1, n = basis.shapes, dim = sp.dim, N = dim * n;
  const Geometry geo(A);
  const auto &jac = geo.jacobiT();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const SubsetFrames frames = subsetFrames(A, bodyRank);
  const double factorial = A == 3 ? 6.0 : 24.0;
  std::vector<double> dets((size_t)n), scales((size_t)n);
  for (int i = 0; i < n; ++i) {
    double inv[9];
    dets[(size_t)i] =
        inverseDeterminant(&basis.widths[(size_t)i * d * d], d, inv);
    double x[4] = {};
    solveSymmetric(&basis.widths[(size_t)i * d * d], d,
                   &basis.directions[(size_t)i * d], x);
    double q = 0.0;
    for (int a = 0; a < d; ++a)
      q += 0.5 * basis.directions[(size_t)i * d + a] * x[a];
    scales[(size_t)i] = std::sqrt(4.0 * kPi / 3.0) / std::sqrt(q);
  }
  std::vector<std::vector<double>> rotated((size_t)nperm * n,
                                           std::vector<double>(d * d));
  std::vector<std::vector<double>> rotatedU((size_t)nperm * n,
                                            std::vector<double>(d));
  std::vector<std::vector<double>> permBlocks((size_t)nperm);
  for (int q = 0; q < nperm; ++q) {
    double O[9] = {};
    const auto &lab = sw.labels[(size_t)q];
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        double sum = 0.0;
        for (int j = 0; j < A; ++j)
          sum += jac[(size_t)lab[(size_t)j] * d + a] * jac[(size_t)j * d + b];
        O[a * d + b] = sum;
      }
    permBlocks[(size_t)q] = sp.permutationMatrix(lab, true);
    for (int j = 0; j < n; ++j) {
      const double *B = &basis.widths[(size_t)j * d * d];
      double OB[9] = {}, R[9] = {};
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b)
          for (int c = 0; c < d; ++c)
            OB[a * d + b] += O[a * d + c] * B[c * d + b];
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b)
          for (int c = 0; c < d; ++c)
            R[a * d + b] += OB[a * d + c] * O[b * d + c];
      std::copy_n(R, d * d, rotated[(size_t)q * n + j].data());
      const double *u = &basis.directions[(size_t)j * d];
      for (int a = 0; a < d; ++a) {
        double sum = 0.0;
        for (int b = 0; b < d; ++b)
          sum += O[a * d + b] * u[b];
        rotatedU[(size_t)q * n + j][a] = sum;
      }
    }
  }
  std::vector<double> out((size_t)N * N, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      const double pref =
          std::pow(std::pow(2.0, d) *
                       std::sqrt(dets[(size_t)i] * dets[(size_t)j]),
                   1.5) /
          factorial * scales[(size_t)i] * scales[(size_t)j];
      const double *Bi = &basis.widths[(size_t)i * d * d];
      const double *ui = &basis.directions[(size_t)i * d];
      std::vector<double> block((size_t)dim * dim, 0.0);
      for (int q = 0; q < nperm; ++q) {
        const double *Rq = rotated[(size_t)q * n + j].data();
        const double *uq = rotatedU[(size_t)q * n + j].data();
        double spatial = 0.0;
        for (size_t ss = 0; ss < frames.subsets.size(); ++ss) {
          const SubsetElement e =
              directElement(Bi, ui, Rq, uq, d, frames, (int)ss, kappa, true);
          spatial += (3.0 / (4.0 * kPi)) * e.linear;
        }
        const double coeff = strength * spatial;
        const auto &blk = permBlocks[(size_t)q];
        for (int z = 0; z < dim * dim; ++z)
          block[(size_t)z] += coeff * blk[(size_t)z];
      }
      for (int a = 0; a < dim; ++a)
        for (int c = 0; c < dim; ++c) {
          out[(size_t)(dim * i + a) * N + (dim * j + c)] =
              pref * block[(size_t)a * dim + c];
          out[(size_t)(dim * j + a) * N + (dim * i + c)] =
              pref * block[(size_t)c * dim + a];
        }
    }
  for (int r = 0; r < N; ++r)
    for (int c = r + 1; c < N; ++c) {
      const double v = 0.5 * (out[(size_t)r * N + c] + out[(size_t)c * N + r]);
      out[(size_t)r * N + c] = out[(size_t)c * N + r] = v;
    }
  return out;
}

// Independent L=1 separable pair reference: pair spatial elements from
// Projector::directElement linear elements (with the normalized-linear
// 3/(4 pi) harmonic factor) and the public spin-isospin pair projectors.
std::vector<double>
directL1SeparablePairReference(int A, const Basis &basis, int twoS, int twoT,
                               double rangeScaleFm,
                               const SeparablePairForce &sep) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  const SpinIsospinSpace sp = spinIsospinSpace(A, twoS, twoT);
  const int d = A - 1, n = basis.shapes, dim = sp.dim, N = dim * n;
  const Geometry geo(A);
  const auto &jac = geo.jacobiT();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const SubsetFrames frames = subsetFrames(A, 2);
  const int npair = (int)frames.subsets.size();
  const double factorial = A == 3 ? 6.0 : 24.0;
  const double r2 = rangeScaleFm * rangeScaleFm;
  const double kappaS =
      sep.singletMev != 0.0 && sep.singletRangeFm > 0.0
          ? 4.0 * r2 / (sep.singletRangeFm * sep.singletRangeFm)
          : 0.0;
  const double kappaT =
      sep.tripletMev != 0.0 && sep.tripletRangeFm > 0.0
          ? 4.0 * r2 / (sep.tripletRangeFm * sep.tripletRangeFm)
          : 0.0;
  std::vector<double> dets((size_t)n), scales((size_t)n);
  for (int i = 0; i < n; ++i) {
    double inv[9];
    dets[(size_t)i] =
        inverseDeterminant(&basis.widths[(size_t)i * d * d], d, inv);
    double x[4] = {};
    solveSymmetric(&basis.widths[(size_t)i * d * d], d,
                   &basis.directions[(size_t)i * d], x);
    double q = 0.0;
    for (int a = 0; a < d; ++a)
      q += 0.5 * basis.directions[(size_t)i * d + a] * x[a];
    scales[(size_t)i] = std::sqrt(4.0 * kPi / 3.0) / std::sqrt(q);
  }
  std::vector<std::vector<double>> rotated((size_t)nperm * n,
                                           std::vector<double>(d * d));
  std::vector<std::vector<double>> rotatedU((size_t)nperm * n,
                                            std::vector<double>(d));
  std::vector<std::vector<double>> permBlocks((size_t)nperm);
  std::vector<std::vector<double>> projSinglet((size_t)npair);
  std::vector<std::vector<double>> projTriplet((size_t)npair);
  for (int k = 0; k < npair; ++k) {
    projSinglet[(size_t)k] = sp.pairProjector(k, 0, 1);
    projTriplet[(size_t)k] = sp.pairProjector(k, 1, 0);
  }
  for (int q = 0; q < nperm; ++q) {
    double O[9] = {};
    const auto &lab = sw.labels[(size_t)q];
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        double sum = 0.0;
        for (int j = 0; j < A; ++j)
          sum += jac[(size_t)lab[(size_t)j] * d + a] * jac[(size_t)j * d + b];
        O[a * d + b] = sum;
      }
    permBlocks[(size_t)q] = sp.permutationMatrix(lab, true);
    for (int j = 0; j < n; ++j) {
      const double *B = &basis.widths[(size_t)j * d * d];
      double OB[9] = {}, R[9] = {};
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b)
          for (int c = 0; c < d; ++c)
            OB[a * d + b] += O[a * d + c] * B[c * d + b];
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b)
          for (int c = 0; c < d; ++c)
            R[a * d + b] += OB[a * d + c] * O[b * d + c];
      std::copy_n(R, d * d, rotated[(size_t)q * n + j].data());
      const double *u = &basis.directions[(size_t)j * d];
      for (int a = 0; a < d; ++a) {
        double sum = 0.0;
        for (int b = 0; b < d; ++b)
          sum += O[a * d + b] * u[b];
        rotatedU[(size_t)q * n + j][a] = sum;
      }
    }
  }
  std::vector<double> out((size_t)N * N, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      const double pref =
          std::pow(std::pow(2.0, d) *
                       std::sqrt(dets[(size_t)i] * dets[(size_t)j]),
                   1.5) /
          factorial * scales[(size_t)i] * scales[(size_t)j];
      const double *Bi = &basis.widths[(size_t)i * d * d];
      const double *ui = &basis.directions[(size_t)i * d];
      std::vector<double> block((size_t)dim * dim, 0.0);
      for (int q = 0; q < nperm; ++q) {
        const double *Rq = rotated[(size_t)q * n + j].data();
        const double *uq = rotatedU[(size_t)q * n + j].data();
        const auto &Q = permBlocks[(size_t)q];
        for (int k = 0; k < npair; ++k) {
          auto addPair = [&](double strength, double kappa,
                             const std::vector<double> &P) {
            if (strength == 0.0)
              return;
            const SubsetElement e =
                directElement(Bi, ui, Rq, uq, d, frames, k, kappa, true);
            const double coeff = strength * (3.0 / (4.0 * kPi)) * e.linear;
            for (int a = 0; a < dim; ++a)
              for (int c = 0; c < dim; ++c) {
                double sum = 0.0;
                for (int b = 0; b < dim; ++b)
                  sum += P[(size_t)a * dim + b] * Q[(size_t)b * dim + c];
                block[(size_t)a * dim + c] += coeff * sum;
              }
          };
          addPair(sep.singletMev, kappaS, projSinglet[(size_t)k]);
          addPair(sep.tripletMev, kappaT, projTriplet[(size_t)k]);
        }
      }
      for (int a = 0; a < dim; ++a)
        for (int c = 0; c < dim; ++c) {
          out[(size_t)(dim * i + a) * N + (dim * j + c)] =
              pref * block[(size_t)a * dim + c];
          out[(size_t)(dim * j + a) * N + (dim * i + c)] =
              pref * block[(size_t)c * dim + a];
        }
    }
  for (int r = 0; r < N; ++r)
    for (int c = r + 1; c < N; ++c) {
      const double v = 0.5 * (out[(size_t)r * N + c] + out[(size_t)c * N + r]);
      out[(size_t)r * N + c] = out[(size_t)c * N + r] = v;
    }
  return out;
}

} // namespace

int main() {
  // L=0 explicit sector energies agree with the legacy spin-local solver
  // for the known triton and alpha S,T sectors.
  {
    Basis triBasis;
    triBasis.particles = 3;
    triBasis.dim = 2;
    triBasis.shapes = 2;
    triBasis.widths = {1.0, 0.2, 0.2, 0.8, 0.7, -0.1, -0.1, 1.2};
    triBasis.directions.assign(4, 0.0);
    const Interaction spin = defaultInteraction("spin-local");
    const LevelRow legacyRow =
        solveNucleus(3, {0.0}, spin, triBasis, 1, 1e-8, "0", 0.0).levels.at(0);
    const double legacy = legacyRow.energyMev;
    const SolveResult explicitRes = solveExplicitSector(
        3, triBasis, spin, {0.0}, 1, 1e-8, Sector{3, 0, 1, 1, 1, 1});
    const LevelRow &explicitRow = explicitRes.levels.at(0);
    std::printf("  triton L=0 spin-local %.9f vs explicit %.9f, ppr %.9f vs "
                "%.9f\n",
                legacy, explicitRow.energyMev,
                legacyRow.pointProtonRadiusFm.value_or(0.0),
                explicitRow.pointProtonRadiusFm.value_or(0.0));
    CHECK_CLOSE(explicitRow.energyMev, legacy, 1e-8);
    CHECK_CLOSE(explicitRow.pointProtonRadiusFm.value_or(0.0),
                legacyRow.pointProtonRadiusFm.value_or(0.0), 1e-8);

    Basis alphaBasis;
    alphaBasis.particles = 4;
    alphaBasis.dim = 3;
    alphaBasis.shapes = 2;
    alphaBasis.widths = {1.0, 0.1,   0.0, 0.1,   0.8, 0.05, 0.0, 0.05, 1.1,
                         0.6, -0.05, 0.0, -0.05, 1.2, 0.1,  0.0, 0.1,  0.9};
    alphaBasis.directions.assign(6, 0.0);
    const LevelRow legacyAlphaRow =
        solveNucleus(4, {0.0}, spin, alphaBasis, 1, 1e-8, "0", 0.0)
            .levels.at(0);
    const SolveResult explicitAlphaRes = solveExplicitSector(
        4, alphaBasis, spin, {0.0}, 1, 1e-8, Sector{4, 0, 0, 0, 0, 1});
    const LevelRow &explicitAlphaRow = explicitAlphaRes.levels.at(0);
    std::printf("  alpha L=0 spin-local %.9f vs explicit %.9f, ppr %.9f vs "
                "%.9f\n",
                legacyAlphaRow.energyMev, explicitAlphaRow.energyMev,
                legacyAlphaRow.pointProtonRadiusFm.value_or(0.0),
                explicitAlphaRow.pointProtonRadiusFm.value_or(0.0));
    CHECK_CLOSE(explicitAlphaRow.energyMev, legacyAlphaRow.energyMev, 1e-8);
    CHECK_CLOSE(explicitAlphaRow.pointProtonRadiusFm.value_or(0.0),
                legacyAlphaRow.pointProtonRadiusFm.value_or(0.0), 1e-8);
  }
  // Other A=3,4 S,T sectors construct finite symmetric matrices.
  {
    Basis tri;
    tri.particles = 3;
    tri.dim = 2;
    tri.shapes = 1;
    tri.widths = {1.0, 0.0, 0.0, 1.0};
    tri.directions = {0.0, 0.0};
    const ExplicitSectorMatrices m =
        buildExplicitSectorMatrices(3, tri, 3, 1); // S=3/2,T=1/2
    CHECK(m.internalDim == 2);
    checkSymmetric(m.overlap, m.internalDim * m.shapes, "overlap");
    checkSymmetric(m.central, m.internalDim * m.shapes, "central");
    for (double v : m.central)
      CHECK(std::isfinite(v));
    Basis alpha;
    alpha.particles = 4;
    alpha.dim = 3;
    alpha.shapes = 1;
    alpha.widths = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    alpha.directions.assign(3, 0.0);
    const ExplicitSectorMatrices ma =
        buildExplicitSectorMatrices(4, alpha, 4, 0); // S=2,T=0
    CHECK(ma.internalDim == 2);
    checkSymmetric(ma.overlap, ma.internalDim * ma.shapes, "alpha overlap");
    for (double v : ma.overlap)
      CHECK(std::isfinite(v));
  }
  // Cross-sector spin-isospin blocks: same-space agreement with stored
  // projectors/permutations, orthogonality of different S spaces.
  {
    const SpinIsospinSpace tri = spinIsospinSpace(3, 1, 1);
    const SpinIsospinSpace triH = spinIsospinSpace(3, 3, 1);
    const auto overlap = spinIsospinOverlap(tri, tri);
    std::vector<double> identity((size_t)tri.dim * tri.dim, 0.0);
    for (int i = 0; i < tri.dim; ++i)
      identity[(size_t)i * tri.dim + i] = 1.0;
    CHECK(maxAbsDifference(overlap, identity) < 1e-12);
    const auto crossOverlap = spinIsospinOverlap(tri, triH);
    CHECK(maxAbsDifference(
              crossOverlap,
              std::vector<double>((size_t)tri.dim * triH.dim, 0.0)) < 1e-12);
    const auto pSame = spinIsospinPairProjector(tri, tri, 0, 0, 1);
    CHECK(maxAbsDifference(pSame, tri.pairProjector(0, 0, 1)) < 1e-12);
    const auto pCross = spinIsospinPairProjector(tri, triH, 0, 0, 1);
    CHECK(maxAbsDifference(
              pCross, std::vector<double>((size_t)tri.dim * triH.dim, 0.0)) <
          1e-12);
    const auto permSame = spinIsospinPermutation(tri, tri, {1, 0, 2}, true);
    CHECK(maxAbsDifference(permSame, tri.permutationMatrix({1, 0, 2}, true)) <
          1e-12);
  }
  // L=2 explicit sectors (P4b-3b): J-independence of the spin-local H0
  // matrices, finite energies, the S=3/2 central reduction and SU(4)
  // degeneracy with V_sigma = 0.
  {
    Basis tri;
    tri.particles = 3;
    tri.dim = 2;
    tri.shapes = 3;
    tri.widths = {1.0,  0.2, 0.2, 0.8,  0.7,  -0.1,
                  -0.1, 1.2, 1.4, 0.15, 0.15, 0.6};
    tri.directions = {1.0, 0.0, 0.2, 0.9, -0.6, 0.4};
    const Interaction spin = defaultInteraction("spin-local");
    double ref = 0.0;
    for (int twoJ : {1, 3, 5, 7}) {
      const SolveResult r = solveExplicitSector(3, tri, spin, {0.0}, 1, 1e-8,
                                                Sector{3, 2, 3, twoJ, 1, 1});
      const LevelRow &row = r.levels.at(0);
      const double e = row.energyMev;
      CHECK(std::isfinite(e));
      CHECK(row.channel.find("A=3 L=2") != std::string::npos);
      if (twoJ == 1) {
        ref = e;
        // Physical triton isospin: point-proton and charge radii present.
        CHECK(row.matterRadiusFm > 0.0 && std::isfinite(row.matterRadiusFm));
        CHECK(row.pointProtonRadiusFm.has_value());
        CHECK(row.chargeRadiusFm.has_value());
        if (row.pointProtonRadiusFm && row.chargeRadiusFm) {
          CHECK(*row.pointProtonRadiusFm > 0.0);
          CHECK(std::isfinite(*row.pointProtonRadiusFm));
          CHECK(*row.chargeRadiusFm > *row.pointProtonRadiusFm);
          // The L=2 S=3/2 spatial [21] state is not symmetric, so r_pp
          // differs from the matter radius.
          CHECK(std::fabs(*row.pointProtonRadiusFm - row.matterRadiusFm) >
                1e-3);
        }
      } else {
        CHECK_CLOSE(e, ref, 1e-9);
      }
    }
    std::printf("  triton L=2 S=3/2 T=1/2 J=1/2 spin-local %.9f MeV\n", ref);
    // S=3/2: all pairs are spin triplets (sigma_i.sigma_j = +1), so the
    // spin-local force equals the central force V_c + V_sigma.
    Interaction central = spin;
    central.strengthMev = spin.strengthMev + spin.spinMev;
    central.spinMev = 0.0;
    const double centralE = solveExplicitSector(3, tri, central, {0.0}, 1, 1e-8,
                                                Sector{3, 2, 3, 1, 1, 1})
                                .levels.at(0)
                                .energyMev;
    CHECK_CLOSE(ref, centralE, 1e-9);
    // SU(4)-symmetric force (V_sigma = 0): the spatial [21] partners
    // (S=3/2, T=1/2) and (S=1/2, T=3/2) are degenerate.
    Interaction su4 = spin;
    su4.spinMev = 0.0;
    const double e31 = solveExplicitSector(3, tri, su4, {0.0}, 1, 1e-8,
                                           Sector{3, 2, 3, 1, 1, 1})
                           .levels.at(0)
                           .energyMev;
    const SolveResult r13 = solveExplicitSector(3, tri, su4, {0.0}, 1, 1e-8,
                                                Sector{3, 2, 1, 3, 3, 1});
    const double e13 = r13.levels.at(0).energyMev;
    std::printf("  triton L=2 SU(4) degeneracy %.9f vs %.9f\n", e31, e13);
    CHECK_CLOSE(e31, e13, 1e-7);
    // Non-physical isospin test sectors carry no proton radius (the T=3/2
    // highest-weight state has no protons).
    CHECK(!r13.levels.at(0).pointProtonRadiusFm.has_value());
    CHECK(!r13.levels.at(0).chargeRadiusFm.has_value());
    const SolveResult rL0T32 = solveExplicitSector(3, tri, spin, {0.0}, 1, 1e-8,
                                                   Sector{3, 0, 1, 1, 3, 1});
    CHECK(!rL0T32.levels.at(0).pointProtonRadiusFm.has_value());
    CHECK(!rL0T32.levels.at(0).chargeRadiusFm.has_value());
    CHECK(rL0T32.levels.at(0).matterRadiusFm > 0.0);
  }
  {
    Basis alpha;
    alpha.particles = 4;
    alpha.dim = 3;
    alpha.shapes = 3;
    alpha.widths = {1.0, 0.1,   0.0,   0.1,   0.8, 0.05, 0.0,   0.05, 1.1,
                    0.6, -0.05, 0.02,  -0.05, 1.2, 0.1,  0.02,  0.1,  0.9,
                    1.3, 0.08,  -0.04, 0.08,  0.7, 0.06, -0.04, 0.06, 1.0};
    alpha.directions = {1.0, 0.0, 0.0, 0.3, 0.9, -0.2, -0.4, 0.2, 0.8};
    const Interaction spin = defaultInteraction("spin-local");
    double ref = 0.0;
    for (int twoJ : {0, 2, 4, 6, 8}) {
      const SolveResult r = solveExplicitSector(4, alpha, spin, {0.0}, 1, 1e-8,
                                                Sector{4, 2, 4, twoJ, 0, 1});
      const LevelRow &row = r.levels.at(0);
      const double e = row.energyMev;
      CHECK(std::isfinite(e));
      CHECK(row.channel.find("A=4 L=2") != std::string::npos);
      if (twoJ == 0) {
        ref = e;
        // T=0 alpha: r_pp = r_m by isospin symmetry.
        CHECK(row.matterRadiusFm > 0.0);
        CHECK(row.pointProtonRadiusFm.has_value());
        CHECK(row.chargeRadiusFm.has_value());
        if (row.pointProtonRadiusFm && row.chargeRadiusFm) {
          CHECK_CLOSE(*row.pointProtonRadiusFm, row.matterRadiusFm, 1e-12);
          CHECK(*row.chargeRadiusFm > *row.pointProtonRadiusFm);
        }
      } else {
        CHECK_CLOSE(e, ref, 1e-9);
      }
    }
    std::printf("  alpha L=2 S=2 T=0 J=0 spin-local %.9f MeV\n", ref);
    Interaction su4 = spin;
    su4.spinMev = 0.0;
    const double e20 = solveExplicitSector(4, alpha, su4, {0.0}, 1, 1e-8,
                                           Sector{4, 2, 4, 0, 0, 1})
                           .levels.at(0)
                           .energyMev;
    const SolveResult r02 = solveExplicitSector(4, alpha, su4, {0.0}, 1, 1e-8,
                                                Sector{4, 2, 0, 4, 4, 1});
    const double e02 = r02.levels.at(0).energyMev;
    std::printf("  alpha L=2 SU(4) degeneracy %.9f vs %.9f\n", e20, e02);
    CHECK_CLOSE(e20, e02, 1e-7);
    // T=2 test sector: no proton/charge radius.
    CHECK(!r02.levels.at(0).pointProtonRadiusFm.has_value());
    CHECK(!r02.levels.at(0).chargeRadiusFm.has_value());
    CHECK(r02.levels.at(0).matterRadiusFm > 0.0);
  }
  // Input validation: non-finite force values and non-positive-definite or
  // asymmetric L=2 widths are rejected.
  {
    Basis tri;
    tri.particles = 3;
    tri.dim = 2;
    tri.shapes = 1;
    tri.widths = {1.0, 0.2, 0.2, 0.8};
    tri.directions = {1.0, 0.0};
    Interaction bad = defaultInteraction("spin-local");
    bad.strengthMev = std::numeric_limits<double>::quiet_NaN();
    bool threw = false;
    try {
      (void)solveExplicitSpinSector(3, tri, bad, 1, 1, 0.0, 1, 1e-8);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    bad = defaultInteraction("spin-local");
    bad.spinMev = std::numeric_limits<double>::infinity();
    threw = false;
    try {
      (void)solveExplicitSpinSector(3, tri, bad, 1, 1, 0.0, 1, 1e-8);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    Basis nonspd;
    nonspd.particles = 3;
    nonspd.dim = 2;
    nonspd.shapes = 1;
    nonspd.widths = {1.0, 0.0, 0.0, -0.5};
    nonspd.directions = {1.0, 0.0};
    threw = false;
    try {
      (void)buildExplicitSectorMatrices(3, nonspd, 1, 1, 2);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    Basis asym;
    asym.particles = 3;
    asym.dim = 2;
    asym.shapes = 1;
    asym.widths = {1.0, 0.3, 0.1, 0.8};
    asym.directions = {1.0, 0.0};
    threw = false;
    try {
      (void)buildExplicitSectorMatrices(3, asym, 1, 1, 2);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
  }
  // Pauli-null and rank counting at one isotropic width with all six
  // independent global-vector directions u_a u_b (Sym^2(std_A)):
  //   A=3 spatial [3] + [21], A=4 spatial [4] + [31] + [22];
  // rank = sum_f spatialMult([f]) * internalMult([f]').
  {
    Basis triIso;
    triIso.particles = 3;
    triIso.dim = 2;
    triIso.shapes = 3;
    triIso.widths = {1, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0, 1};
    triIso.directions = {1, 0, 0, 1, 1, 1};
    const int triRanks[4][3] = {{1, 1, 2}, {3, 1, 1}, {1, 3, 1}, {3, 3, 0}};
    for (const auto &entry : triRanks) {
      const ExplicitSectorMatrices m =
          buildExplicitSectorMatrices(3, triIso, entry[0], entry[1], 2);
      const int rank = overlapRank(m.overlap);
      std::printf("  triton L=2 2S=%d 2T=%d antisymmetrized rank %d\n",
                  entry[0], entry[1], rank);
      CHECK(rank == entry[2]);
    }
    Basis alphaIso;
    alphaIso.particles = 4;
    alphaIso.dim = 3;
    alphaIso.shapes = 6;
    alphaIso.widths.assign(6 * 9, 0.0);
    for (int i = 0; i < 6; ++i)
      for (int a = 0; a < 3; ++a)
        alphaIso.widths[(size_t)i * 9 + a * 3 + a] = 1.0;
    alphaIso.directions = {1, 0, 0, 0, 1, 0, 0, 0, 1,
                           1, 1, 0, 1, 0, 1, 0, 1, 1};
    const int alphaRanks[9][3] = {{0, 0, 2}, {4, 0, 1}, {0, 4, 1},
                                  {2, 0, 1}, {0, 2, 1}, {2, 2, 2},
                                  {4, 2, 0}, {2, 4, 0}, {4, 4, 0}};
    for (const auto &entry : alphaRanks) {
      const ExplicitSectorMatrices m =
          buildExplicitSectorMatrices(4, alphaIso, entry[0], entry[1], 2);
      const int rank = overlapRank(m.overlap);
      std::printf("  alpha L=2 2S=%d 2T=%d antisymmetrized rank %d\n", entry[0],
                  entry[1], rank);
      CHECK(rank == entry[2]);
    }
    // Symmetric L=2 combination sum_k Y_20(x_k) is Pauli-null for the
    // [21]/[22] internal sectors and allowed for [111]/[1111].
    Basis triSym;
    triSym.particles = 3;
    triSym.dim = 2;
    triSym.shapes = 2;
    triSym.widths = {1, 0, 0, 1, 1, 0, 0, 1};
    triSym.directions = {1, 0, 0, 1};
    CHECK(symmetricCombinationRatio(
              buildExplicitSectorMatrices(3, triSym, 3, 1, 2)) < 1e-11);
    CHECK(symmetricCombinationRatio(
              buildExplicitSectorMatrices(3, triSym, 1, 1, 2)) > 1e-3);
    Basis alphaSym;
    alphaSym.particles = 4;
    alphaSym.dim = 3;
    alphaSym.shapes = 3;
    alphaSym.widths.assign(3 * 9, 0.0);
    for (int i = 0; i < 3; ++i)
      for (int a = 0; a < 3; ++a)
        alphaSym.widths[(size_t)i * 9 + a * 3 + a] = 1.0;
    alphaSym.directions = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    CHECK(symmetricCombinationRatio(
              buildExplicitSectorMatrices(4, alphaSym, 4, 0, 2)) < 1e-11);
    CHECK(symmetricCombinationRatio(
              buildExplicitSectorMatrices(4, alphaSym, 0, 0, 2)) > 1e-3);
  }
  // Rectangular L=0 <-> L=2 transition (P4b-3c): one-sided relative
  // permutation sum equals the explicit A! x A! double sum for the
  // invariant total mass quadrupole sum_k X_{kz}^2; Blocks API with
  // unequal basis sizes and reverse adjoint.
  {
    Basis bra;
    bra.particles = 3;
    bra.dim = 2;
    bra.shapes = 2;
    bra.widths = {1.0, 0.2, 0.2, 0.8, 0.7, -0.1, -0.1, 1.2};
    bra.directions.assign(4, 0.0);
    Basis ket;
    ket.particles = 3;
    ket.dim = 2;
    ket.shapes = 3;
    ket.widths = {1.0,  0.2, 0.2, 0.8,  0.7,  -0.1,
                  -0.1, 1.2, 1.4, 0.15, 0.15, 0.6};
    ket.directions = {1.0, 0.0, 0.2, 0.9, -0.6, 0.4};
    const SpinIsospinSpace braSpace = spinIsospinSpace(3, 1, 1);
    const SpinIsospinSpace ketSpace = spinIsospinSpace(3, 1, 1);
    const CartesianWeight w = solidHarmonicWeight(0);
    const int d = 2;
    const int rows = braSpace.dim * bra.shapes;
    const int cols = ketSpace.dim * ket.shapes;
    std::vector<double> oneSided((size_t)rows * cols, 0.0);
    for (int k = 0; k < d; ++k) {
      double e[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
      e[k] = 1.0;
      OrbitalQuadraticInsertion ins;
      ins.first = makeLinearForm(e, 2, d);
      ins.second = makeLinearForm(e, 2, d);
      ins.weight = w;
      const auto part =
          explicitOrbitalTransition(3, bra, braSpace, ket, ketSpace, ins);
      for (size_t m = 0; m < part.size(); ++m)
        oneSided[m] += part[m];
    }
    double scale = 0.0;
    for (double v : oneSided)
      scale = std::max(scale, std::fabs(v));
    CHECK(scale > 1e-8);
    // Explicit double sum.
    const Geometry geo(3);
    const auto &jac = geo.jacobiT();
    const InternalAlgebra alg = internalAlgebra(3);
    const int nperm = (int)alg.labels.size();
    const double A = 3.0;
    std::vector<int> perms;
    for (const auto &lab : alg.labels)
      for (int v : lab)
        perms.push_back(v);
    std::vector<double> detBra(bra.shapes), detKet(ket.shapes);
    for (int i = 0; i < bra.shapes; ++i) {
      double inv[9];
      detBra[i] = inverseDeterminant(&bra.widths[(size_t)i * 4], d, inv);
    }
    for (int i = 0; i < ket.shapes; ++i) {
      double inv[9];
      detKet[i] = inverseDeterminant(&ket.widths[(size_t)i * 4], d, inv);
    }
    // L=2 unit normalization factors of the ket shapes.
    const double kPi = 3.14159265358979323846264338327950288;
    std::vector<double> normK(ket.shapes);
    for (int i = 0; i < ket.shapes; ++i) {
      const double *B = &ket.widths[(size_t)i * 4];
      const double *u = &ket.directions[(size_t)i * 2];
      double invB[9];
      inverseDeterminant(B, d, invB);
      double q = 0.0;
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b)
          q += 0.5 * u[a] * invB[a * d + b] * u[b];
      normK[i] = std::sqrt(4.0 * kPi / 15.0) / q;
    }
    auto rotation = [&](const std::vector<int> &lab, double *O) {
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double s = 0.0;
          for (int j = 0; j < 3; ++j)
            s += jac[(size_t)lab[j] * d + a] * jac[(size_t)j * d + b];
          O[a * d + b] = s;
        }
    };
    auto rotateWidth = [&](const double *B, const double *O, double *R) {
      double OB[9] = {};
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b)
          for (int c = 0; c < d; ++c)
            OB[a * d + b] += O[a * d + c] * B[c * d + b];
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double s = 0.0;
          for (int c = 0; c < d; ++c)
            s += OB[a * d + c] * O[b * d + c];
          R[a * d + b] = s;
        }
    };
    std::vector<double> twoSided((size_t)rows * cols, 0.0);
    for (int qa = 0; qa < nperm; ++qa) {
      const std::vector<int> labA(perms.begin() + qa * 3,
                                  perms.begin() + (qa + 1) * 3);
      double OA[9];
      rotation(labA, OA);
      std::vector<int> invA(3);
      for (int i = 0; i < 3; ++i)
        invA[labA[i]] = i;
      const int signA = permutationSign(labA);
      for (int qb = 0; qb < nperm; ++qb) {
        const std::vector<int> labB(perms.begin() + qb * 3,
                                    perms.begin() + (qb + 1) * 3);
        double OB[9];
        rotation(labB, OB);
        const int signB = permutationSign(labB);
        std::vector<int> sigma(3);
        for (int i = 0; i < 3; ++i)
          sigma[i] = invA[labB[i]];
        const auto internal =
            spinIsospinPermutation(braSpace, ketSpace, sigma, false);
        for (int ka = 0; ka < bra.shapes; ++ka) {
          double BA[9];
          rotateWidth(&bra.widths[(size_t)ka * 4], OA, BA);
          for (int kb = 0; kb < ket.shapes; ++kb) {
            double BK[9], uK[5] = {};
            rotateWidth(&ket.widths[(size_t)kb * 4], OB, BK);
            const double *uk = &ket.directions[(size_t)kb * 2];
            for (int a = 0; a < d; ++a)
              for (int b = 0; b < d; ++b)
                uK[a] += OB[a * d + b] * uk[b];
            double total[9], C[9];
            for (int m = 0; m < d * d; ++m)
              total[m] = BA[m] + BK[m];
            const double det = inverseDeterminant(total, d, C);
            double spatial = 0.0;
            for (int k = 0; k < d; ++k) {
              double e[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
              e[k] = 1.0;
              spatial += scalarQuadraticTransition(makeLinearForm(e, 2, d),
                                                   makeLinearForm(e, 2, d), uK,
                                                   w.data(), C, d);
            }
            const double pref =
                std::pow(std::pow(2.0, d) * std::sqrt(detBra[ka] * detKet[kb]),
                         1.5) /
                (A * A * (A - 1) * (A - 1)) * normK[kb];
            spatial *= pref / std::pow(det, 1.5);
            const double coeff = (double)(signA * signB) * spatial;
            for (int a = 0; a < braSpace.dim; ++a)
              for (int b = 0; b < ketSpace.dim; ++b)
                twoSided[(size_t)(braSpace.dim * ka + a) * cols +
                         (ketSpace.dim * kb + b)] +=
                    coeff * internal[(size_t)a * ketSpace.dim + b];
          }
        }
      }
    }
    std::printf("  L=0<->L=2 quadrupole transition: one-sided vs double "
                "sum %.3e\n",
                maxAbsDifference(oneSided, twoSided) / scale);
    CHECK(maxAbsDifference(oneSided, twoSided) < 1e-10 * scale);

    // Pair-local kappa > 0 check: the invariant sum over all three pairs of
    // exp(-r_ij^2/R^2) s_z^2 (s = sqrt2 X^T n_ij) must match the explicit
    // double sum; a zero pair direction with kappa > 0 is rejected.
    const Geometry geoK(3);
    const int npairs = geoK.nPairs();
    const auto &pairDirs = geoK.directions();
    std::vector<double> oneSidedK((size_t)rows * cols, 0.0);
    for (int pair = 0; pair < npairs; ++pair) {
      const double *n = &pairDirs[(size_t)pair * d];
      double a[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
      for (int k = 0; k < d; ++k)
        a[k] = std::sqrt(2.0) * n[k];
      OrbitalQuadraticInsertion ins;
      ins.first = makeLinearForm(a, 2, d);
      ins.second = makeLinearForm(a, 2, d);
      ins.kappa = 4.0;
      for (int k = 0; k < d; ++k)
        ins.pairDirection[k] = n[k];
      ins.weight = w;
      const auto part =
          explicitOrbitalTransition(3, bra, braSpace, ket, ketSpace, ins);
      for (size_t m = 0; m < part.size(); ++m)
        oneSidedK[m] += part[m];
    }
    double scaleK = 0.0;
    for (double v : oneSidedK)
      scaleK = std::max(scaleK, std::fabs(v));
    CHECK(scaleK > 1e-8);
    std::vector<double> twoSidedK((size_t)rows * cols, 0.0);
    for (int qa = 0; qa < nperm; ++qa) {
      const std::vector<int> labA(perms.begin() + qa * 3,
                                  perms.begin() + (qa + 1) * 3);
      double OA[9];
      rotation(labA, OA);
      std::vector<int> invA(3);
      for (int i = 0; i < 3; ++i)
        invA[labA[i]] = i;
      const int signA = permutationSign(labA);
      for (int qb = 0; qb < nperm; ++qb) {
        const std::vector<int> labB(perms.begin() + qb * 3,
                                    perms.begin() + (qb + 1) * 3);
        double OB[9];
        rotation(labB, OB);
        const int signB = permutationSign(labB);
        std::vector<int> sigma(3);
        for (int i = 0; i < 3; ++i)
          sigma[i] = invA[labB[i]];
        const auto internal =
            spinIsospinPermutation(braSpace, ketSpace, sigma, false);
        for (int ka = 0; ka < bra.shapes; ++ka) {
          double BA[9];
          rotateWidth(&bra.widths[(size_t)ka * 4], OA, BA);
          for (int kb = 0; kb < ket.shapes; ++kb) {
            double BK[9], uK[5] = {};
            rotateWidth(&ket.widths[(size_t)kb * 4], OB, BK);
            const double *uk = &ket.directions[(size_t)kb * 2];
            for (int a = 0; a < d; ++a)
              for (int b = 0; b < d; ++b)
                uK[a] += OB[a * d + b] * uk[b];
            double total[9], C[9];
            for (int m = 0; m < d * d; ++m)
              total[m] = BA[m] + BK[m];
            const double det = inverseDeterminant(total, d, C);
            const double pref =
                std::pow(std::pow(2.0, d) * std::sqrt(detBra[ka] * detKet[kb]),
                         1.5) /
                (A * A * (A - 1) * (A - 1)) * normK[kb];
            for (int pair = 0; pair < npairs; ++pair) {
              const double *n = &pairDirs[(size_t)pair * d];
              double cPrime[9];
              const double ratio = shiftPairInverse(C, n, 4.0, d, cPrime);
              double a[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
              for (int k = 0; k < d; ++k)
                a[k] = std::sqrt(2.0) * n[k];
              const double spatial =
                  pref / std::pow(det, 1.5) * ratio *
                  scalarQuadraticTransition(makeLinearForm(a, 2, d),
                                            makeLinearForm(a, 2, d), uK,
                                            w.data(), cPrime, d);
              const double coeff = (double)(signA * signB) * spatial;
              for (int a2 = 0; a2 < braSpace.dim; ++a2)
                for (int b2 = 0; b2 < ketSpace.dim; ++b2)
                  twoSidedK[(size_t)(braSpace.dim * ka + a2) * cols +
                            (ketSpace.dim * kb + b2)] +=
                      coeff * internal[(size_t)a2 * ketSpace.dim + b2];
            }
          }
        }
      }
    }
    std::printf("  kappa>0 pair-local transition double sum %.3e\n",
                maxAbsDifference(oneSidedK, twoSidedK) / scaleK);
    CHECK(maxAbsDifference(oneSidedK, twoSidedK) < 1e-10 * scaleK);
    {
      OrbitalQuadraticInsertion badIns;
      double e[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
      e[0] = 1.0;
      badIns.first = makeLinearForm(e, 2, d);
      badIns.second = makeLinearForm(e, 2, d);
      badIns.kappa = 4.0;
      badIns.weight = w;
      bool badThrew = false;
      try {
        (void)explicitOrbitalTransition(3, bra, braSpace, ket, ketSpace,
                                        badIns);
      } catch (const std::invalid_argument &) {
        badThrew = true;
      }
      CHECK(badThrew);
    }

    // Blocks API: normalized rectangular block and reverse adjoint.
    const MetricMap map0 = explicitSectorMap(3, bra, 1, 1, 1e-8, 0);
    const MetricMap map2 = explicitSectorMap(3, ket, 1, 1, 1e-8, 2);
    PrimitiveApply apply = [&](const std::vector<double> &c) {
      std::vector<double> out(rows, 0.0);
      for (int r = 0; r < rows; ++r)
        for (int col = 0; col < cols; ++col)
          out[r] += oneSided[(size_t)r * cols + col] * c[col];
      return out;
    };
    const BlockMatrix block = blockMatrix(map0, map2, apply);
    CHECK(block.rows == map0.rank && block.cols == map2.rank);
    double blockNorm = 0.0;
    for (double v : block.data)
      blockNorm += v * v;
    CHECK(blockNorm > 1e-10);
    PrimitiveApply applyT = [&](const std::vector<double> &c) {
      std::vector<double> out(cols, 0.0);
      for (int r = 0; r < rows; ++r)
        for (int col = 0; col < cols; ++col)
          out[col] += oneSided[(size_t)r * cols + col] * c[r];
      return out;
    };
    const BlockMatrix blockT = blockMatrix(map2, map0, applyT);
    const BlockMatrix transposed = transposeBlock(block);
    CHECK(blockT.rows == transposed.rows && blockT.cols == transposed.cols);
    CHECK(maxAbsDifference(blockT.data, transposed.data) <
          1e-11 * std::max(blockNorm, 1e-30));
  }
  // Fixture v4 sector metadata and CLI dispatch.
  {
    const std::filesystem::path dir =
        std::filesystem::temp_directory_path() /
        ("gausscode_test_sector_" + std::to_string((long long)getpid()));
    std::filesystem::create_directories(dir);
    const std::filesystem::path fixture = dir / "triton_v4.txt";
    const std::filesystem::path csv = dir / "out.csv";
    {
      std::ofstream out(fixture);
      out << "# fewbody-cg basis fixture v4\n"
          << "system triton\n"
          << "A 3\n"
          << "channel 0\n"
          << "sector 0 1 1 1 1\n"
          << "force spin-local 2.06472 -38.814608 -5.013184\n"
          << "kernel_force spin-local 2.06472 -38.814608 -5.013184\n"
          << "physconst hbarC=197.3269804 mN=939.0 mpi=138.03 gA=1.29 "
             "fpi=92.4 massP=938.27208943 r_proton=0.84075 "
             "r2_neutron=-0.1155\n"
          << "overlap_tolerance 1e-8\n"
          << "diagonal_floor 0.0\n"
          << "traps 0.0\n"
          << "levels 1\n"
          << "shapes 2\n"
          << "widths\n"
          << "1.0 0.2 0.2 0.8\n"
          << "0.7 -0.1 -0.1 1.2\n"
          << "directions\n"
          << "0 0\n"
          << "0 0\n";
    }
    const Fixture fx = readFixture(fixture.string());
    CHECK(fx.hasSector);
    CHECK(fx.sector.particles == 3 && fx.sector.L == 0 && fx.sector.twoS == 1 &&
          fx.sector.twoJ == 1 && fx.sector.twoT == 1 && fx.sector.parity == 1);
#ifdef GAUSSCODE_BUILD_LEGACY_CLI
    const std::filesystem::path rec = dir / "run.record";
    const std::string command =
        std::string("\"") + GAUSSCODE_BINARY + "\" triton --basis \"" +
        fixture.string() + "\" --csv \"" + csv.string() + "\" --record \"" +
        rec.string() + "\"> /dev/null 2>&1";
    CHECK(std::system(command.c_str()) == 0);
    std::ifstream in(csv);
    std::string header, row;
    std::getline(in, header);
    std::getline(in, row);
    CHECK(header.find("energy_mev") != std::string::npos);
    CHECK(row.find("A=3 L=0") != std::string::npos);
    {
      std::ifstream recIn(rec);
      std::string line;
      std::getline(recIn, line);
      CHECK(line.rfind("record:", 0) == 0);
      CHECK(line.find(" sector=0,1,1,1,1 ") != std::string::npos);
    }
#else
    (void)csv;
#endif

    // L=2 sector fixture: nonzero directions required, CLI row label.
    auto writeFixture = [&](const std::string &name, const std::string &dirs,
                            const std::string &sectorLine,
                            const std::string &header =
                                "# fewbody-cg basis fixture v4",
                            bool duplicateSector = false) {
      std::ofstream out(dir / name);
      out << header << "\n"
          << "system triton\n"
          << "A 3\n"
          << "channel 0\n"
          << "sector " << sectorLine << "\n";
      if (duplicateSector)
        out << "sector " << sectorLine << "\n";
      out << "force spin-local 2.06472 -38.814608 -5.013184\n"
          << "kernel_force spin-local 2.06472 -38.814608 -5.013184\n"
          << "physconst hbarC=197.3269804 mN=939.0 mpi=138.03 gA=1.29 "
             "fpi=92.4 massP=938.27208943 r_proton=0.84075 "
             "r2_neutron=-0.1155\n"
          << "overlap_tolerance 1e-8\n"
          << "diagonal_floor 0.0\n"
          << "traps 0.0\n"
          << "levels 1\n"
          << "shapes 2\n"
          << "widths\n"
          << "1.0 0.2 0.2 0.8\n"
          << "0.7 -0.1 -0.1 1.2\n"
          << "directions\n"
          << dirs;
    };
    writeFixture("triton_l2.txt", "1 0\n0.3 0.8\n", "2 3 1 1 1");
    const Fixture fx2 = readFixture((dir / "triton_l2.txt").string());
    CHECK(fx2.hasSector && fx2.sector.L == 2 && fx2.sector.twoS == 3 &&
          fx2.sector.twoJ == 1 && fx2.sector.twoT == 1 &&
          fx2.sector.parity == 1);
#ifdef GAUSSCODE_BUILD_LEGACY_CLI
    const std::filesystem::path csv2 = dir / "out_l2.csv";
    const std::string command2 =
        std::string("\"") + GAUSSCODE_BINARY + "\" triton --basis \"" +
        (dir / "triton_l2.txt").string() + "\" --csv \"" + csv2.string() +
        "\" > /dev/null 2>&1";
    CHECK(std::system(command2.c_str()) == 0);
    std::ifstream in2(csv2);
    std::string header2, row2;
    std::getline(in2, header2);
    std::getline(in2, row2);
    CHECK(row2.find("A=3 L=2") != std::string::npos);
    CHECK(row2.find("nan") == std::string::npos);
#endif
    writeFixture("triton_l2_zero.txt", "0 0\n0 0\n", "2 3 1 1 1");
    bool threw = false;
    try {
      readFixture((dir / "triton_l2_zero.txt").string());
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    writeFixture("triton_l2_parity.txt", "1 0\n0.3 0.8\n", "2 3 1 1 -1");
    threw = false;
    try {
      readFixture((dir / "triton_l2_parity.txt").string());
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    // The sector line requires the v4 header and may appear only once.
    writeFixture("triton_v3_sector.txt", "0 0\n0 0\n", "0 1 1 1 1",
                 "# fewbody-cg basis fixture v3");
    threw = false;
    try {
      readFixture((dir / "triton_v3_sector.txt").string());
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    writeFixture("triton_dup_sector.txt", "0 0\n0 0\n", "0 1 1 1 1",
                 "# fewbody-cg basis fixture v4", true);
    threw = false;
    try {
      readFixture((dir / "triton_dup_sector.txt").string());
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    std::filesystem::remove_all(dir);
  }
  // L=1 linear global-vector explicit sector: direction scaling cancels in
  // the normalized matrices; matrices are symmetric and finite.
  {
    Basis b1;
    b1.particles = 3;
    b1.dim = 2;
    b1.shapes = 2;
    b1.widths = {1.1, 0.4, 0.4, 0.9, 0.7, -0.25, -0.25, 1.3};
    b1.directions = {1.0, 0.0, 0.6, 0.8};
    Basis b1s = b1;
    for (double &u : b1s.directions)
      u *= 1.7;
    const ExplicitSectorMatrices m =
        buildExplicitSectorMatrices(3, b1, 1, 1, 1);
    const ExplicitSectorMatrices ms =
        buildExplicitSectorMatrices(3, b1s, 1, 1, 1);
    const int N = m.internalDim * m.shapes;
    CHECK(m.orbitalL == 1 && ms.orbitalL == 1);
    checkSymmetric(m.overlap, N, "L=1 overlap");
    checkSymmetric(m.kinetic, N, "L=1 kinetic");
    checkSymmetric(m.rho, N, "L=1 rho");
    double scale = 0.0;
    for (double v : m.overlap)
      scale = std::max(scale, std::fabs(v));
    CHECK(scale > 0.0);
    CHECK(maxAbsDifference(m.overlap, ms.overlap) < 1e-11 * scale);
    CHECK(maxAbsDifference(m.kinetic, ms.kinetic) <
          1e-10 * std::max(1.0, scale));
    CHECK(maxAbsDifference(m.rho, ms.rho) < 1e-10 * std::max(1.0, scale));
    // L=1 separable pair and many-body projector paths.
    const PhysConst pc;
    Interaction fz =
        makeInteraction("spin-local", 1.8, 0.0, 0.0, true, true, true);
    Interaction fmb = fz;
    fmb.terms.push_back({2, 4.0, -1.0});
    const std::vector<double> hmb =
        explicitSectorHamiltonian(3, b1, fmb, nullptr, 1, 1, 0.0, pc, 1);
    const std::vector<double> hkin =
        explicitSectorHamiltonian(3, b1, fz, nullptr, 1, 1, 0.0, pc, 1);
    CHECK(hmb.size() == (size_t)N * N);
    double mbDiff = 0.0, kinScale = 0.0;
    for (size_t k = 0; k < hmb.size(); ++k) {
      mbDiff = std::max(mbDiff, std::fabs(hmb[k] - hkin[k]));
      kinScale = std::max(kinScale, std::fabs(hkin[k]));
    }
    CHECK(mbDiff > 1e-8 * std::max(1.0, kinScale));
    const SpinIsospinSpace sp3 = spinIsospinSpace(3, 1, 1);
    const std::vector<double> refMb =
        directL1ManyBodyReference(3, b1, sp3, 4.0 * 1.8 * 1.8, -1.0, 2);
    std::vector<double> hmbRef = hkin;
    for (size_t k = 0; k < hmbRef.size(); ++k)
      hmbRef[k] += refMb[k];
    const double mbRefErr = maxAbsDifference(hmb, hmbRef);
    const double mbRefScale = std::max(1.0, maxAbsDifference(refMb, hkin));
    CHECK(mbRefErr < 1e-11 * mbRefScale);
    for (int r = 0; r < N; ++r)
      for (int c = 0; c < N; ++c)
        CHECK_CLOSE(hmb[(size_t)r * N + c], hmb[(size_t)c * N + r],
                    1e-9 * std::max(1.0, std::fabs(hmb[(size_t)r * N + c])));
    SeparablePairForce sep;
    sep.singletMev = -3.0;
    sep.singletRangeFm = 1.5;
    sep.tripletMev = -2.0;
    sep.tripletRangeFm = 1.7;
    const ExplicitSectorStates st1 =
        explicitSectorStates(3, b1, fz, sep, 1, 1, 0.0, 1e-8, pc, 1);
    CHECK(st1.rank > 0 && std::isfinite(st1.values[0]));
    const std::vector<double> hsep =
        explicitSectorHamiltonian(3, b1, fz, &sep, 1, 1, 0.0, pc, 1);
    double sepDiff = 0.0;
    for (size_t k = 0; k < hsep.size(); ++k)
      sepDiff = std::max(sepDiff, std::fabs(hsep[k] - hkin[k]));
    CHECK(sepDiff > 1e-8 * std::max(1.0, kinScale));
    for (auto [twoS, twoT] : std::vector<std::pair<int, int>>{{1, 1}, {1, 3}}) {
      const std::vector<double> sepRef =
          directL1SeparablePairReference(3, b1, twoS, twoT, fz.rangeFm, sep);
      const std::vector<double> sepGot =
          explicitSeparablePairPotential(3, b1, fz.rangeFm, twoS, twoT, 1, sep);
      const double pairScale = std::max(
          1.0,
          maxAbsDifference(sepRef, std::vector<double>(sepRef.size(), 0.0)));
      const double pairErr = maxAbsDifference(sepGot, sepRef);
      CHECK(pairErr < 1e-11 * pairScale);
      std::printf("  L=1 separable pair (%d,%d) direct reference: err %.2e "
                  "scale %.2e\n",
                  twoS, twoT, pairErr, pairScale);
    }
    Basis badDir = b1;
    badDir.directions[0] = std::numeric_limits<double>::infinity();
    bool badDirThrew = false;
    try {
      (void)buildExplicitSectorMatrices(3, badDir, 1, 1, 1);
    } catch (const std::invalid_argument &) {
      badDirThrew = true;
    }
    CHECK(badDirThrew);
  }
  // A=4 L=1 many-body projectors against the independent directElement
  // linear reference (body rank 2 and 3).
  {
    const PhysConst pc;
    Basis b4;
    b4.particles = 4;
    b4.dim = 3;
    b4.shapes = 1;
    b4.widths = {0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8};
    b4.directions = {1.0, 0.2, -0.3};
    Interaction fz4 =
        makeInteraction("spin-local", 1.8, 0.0, 0.0, true, true, true);
    const std::vector<double> hkin4 =
        explicitSectorHamiltonian(4, b4, fz4, nullptr, 0, 0, 0.0, pc, 1);
    const SpinIsospinSpace sp4 = spinIsospinSpace(4, 0, 0);
    for (int bodyRank : {2, 3}) {
      Interaction f4 = fz4;
      f4.terms.push_back({bodyRank, 4.0, -1.0});
      const std::vector<double> h4 =
          explicitSectorHamiltonian(4, b4, f4, nullptr, 0, 0, 0.0, pc, 1);
      const std::vector<double> ref = directL1ManyBodyReference(
          4, b4, sp4, 4.0 * 1.8 * 1.8, -1.0, bodyRank);
      std::vector<double> want = hkin4;
      for (size_t k = 0; k < want.size(); ++k)
        want[k] += ref[k];
      const double err = maxAbsDifference(h4, want);
      const double delta = maxAbsDifference(h4, hkin4);
      const double scale = std::max(1.0, maxAbsDifference(ref, hkin4));
      CHECK(delta > 1e-12);
      CHECK(err < 1e-10 * scale);
      std::printf("  A=4 L=1 many-body b=%d direct reference: err %.2e "
                  "(delta %.2e scale %.2e)\n",
                  bodyRank, err, delta, scale);
    }
  }
  return gausscode_test::finish("TestExplicitSector");
}
