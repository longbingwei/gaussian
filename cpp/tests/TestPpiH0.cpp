// P6c-2b PPI-inspired H0 gates: the L=2 diagonal momentum-table pair kernel
// against the analytic separable projector matrices, explicit-sector
// separable singlet/triplet NN forces and scalar separable 3NF/4NF
// projectors, the SU(4) equal-strength limits against the SU(4) solver path,
// and the PPI-inspired inventory through the perturbation driver.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <lapacke.h>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/EftOperators.h"
#include "gausscode/ExplicitMomentum.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Geometry.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Momentum.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/Orbital.h"
#include "gausscode/Perturbation.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Projector.h"
#include "gausscode/Sector.h"
#include "gausscode/Solver.h"
#include "gausscode/SpinLocal.h"
#include "gausscode/Symmetry.h"
#include "gausscode/Taylor.h"

using namespace gausscode;

namespace {

Basis makeBasis(int A, const std::vector<std::vector<double>> &widths,
                const std::vector<double> &directions) {
  Basis b;
  b.particles = A;
  b.dim = A - 1;
  b.shapes = (int)widths.size();
  for (const auto &w : widths)
    b.widths.insert(b.widths.end(), w.begin(), w.end());
  b.directions = directions;
  return b;
}

Basis scaleWidths(const Basis &basis, double factor) {
  Basis out = basis;
  for (double &v : out.widths)
    v *= factor;
  return out;
}

// Subtract the kinetic-only H0 (no separable / many-body terms).

// Independent L=2 scalar many-body reference: evaluate each subset through
// Projector::directElement (the scalar and linear L=0 subset elements) and
// use S_L2 = 2 tr(w^2) linear^2 / scalar, summed over the same signed
// permutation blocks as explicitSectorManyBodyMatrix.
std::vector<double> directManyBodyL2Reference(int A, const Basis &basis,
                                              int twoS, int twoT, double kappa,
                                              double strength, int bodyRank) {
  const int d = A - 1, n = basis.shapes;
  const SpinIsospinSpace sp = spinIsospinSpace(A, twoS, twoT);
  const int dim = sp.dim, N = dim * n;
  const Geometry geo(A);
  const auto &jac = geo.jacobiT();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const SubsetFrames frames = subsetFrames(A, bodyRank);
  const CartesianWeight w = solidHarmonicWeight(0);
  double w2 = 0.0;
  for (double x : w)
    w2 += x * x;
  const double factorial = A == 3 ? 6.0 : 24.0;
  const double pi = 3.14159265358979323846264338327950288;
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
    scales[(size_t)i] = std::sqrt(4.0 * pi / 15.0) / q;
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
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += O[a * d + c] * B[c * d + b];
          OB[a * d + b] = sum;
        }
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += OB[a * d + c] * O[b * d + c];
          R[a * d + b] = sum;
        }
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
  for (int i = 0; i < n; ++i) {
    const double *Bi = &basis.widths[(size_t)i * d * d];
    const double *ui = &basis.directions[(size_t)i * d];
    for (int j = 0; j < n; ++j) {
      const double pref =
          std::pow(std::pow(2.0, d) *
                       std::sqrt(dets[(size_t)i] * dets[(size_t)j]),
                   1.5) /
          factorial * scales[(size_t)i] * scales[(size_t)j];
      std::vector<double> block((size_t)dim * dim, 0.0);
      for (int q = 0; q < nperm; ++q) {
        const double *Rq = rotated[(size_t)q * n + j].data();
        const double *uq = rotatedU[(size_t)q * n + j].data();
        double spatial = 0.0;
        for (size_t subset = 0; subset < frames.subsets.size(); ++subset) {
          const SubsetElement e = directElement(Bi, ui, Rq, uq, d, frames,
                                                (int)subset, kappa, true);
          if (!(std::fabs(e.scalar) > 0.0))
            throw std::runtime_error("direct reference: zero subset scalar");
          spatial += 2.0 * w2 * e.linear * e.linear / e.scalar;
        }
        const double coeff = strength * spatial;
        const std::vector<double> &blk = permBlocks[(size_t)q];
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
  }
  for (int r = 0; r < N; ++r)
    for (int c = r + 1; c < N; ++c) {
      const double v = 0.5 * (out[(size_t)r * N + c] + out[(size_t)c * N + r]);
      out[(size_t)r * N + c] = out[(size_t)c * N + r] = v;
    }
  return out;
}

// Independent L=0 scalar many-body reference: evaluate each subset through
// Projector::directElement and sum the same signed permutation blocks as
// explicitSectorManyBodyOperator.
std::vector<double> directManyBodyL0Reference(int A, const Basis &basis,
                                              int twoS, int twoT, double kappa,
                                              double strength, int bodyRank) {
  const int d = A - 1, n = basis.shapes;
  const SpinIsospinSpace sp = spinIsospinSpace(A, twoS, twoT);
  const int dim = sp.dim, N = dim * n;
  const Geometry geo(A);
  const auto &jac = geo.jacobiT();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const SubsetFrames frames = subsetFrames(A, bodyRank);
  const double factorial = A == 3 ? 6.0 : 24.0;
  std::vector<double> dets((size_t)n);
  for (int i = 0; i < n; ++i) {
    double inv[9];
    dets[(size_t)i] =
        inverseDeterminant(&basis.widths[(size_t)i * d * d], d, inv);
  }
  std::vector<std::vector<double>> rotated((size_t)nperm * n,
                                           std::vector<double>(d * d));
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
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += O[a * d + c] * B[c * d + b];
          OB[a * d + b] = sum;
        }
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += OB[a * d + c] * O[b * d + c];
          R[a * d + b] = sum;
        }
      std::copy_n(R, d * d, rotated[(size_t)q * n + j].data());
    }
  }
  std::vector<double> zero5(5, 0.0);
  std::vector<double> out((size_t)N * N, 0.0);
  for (int i = 0; i < n; ++i) {
    const double *Bi = &basis.widths[(size_t)i * d * d];
    for (int j = 0; j < n; ++j) {
      const double pref =
          std::pow(std::pow(2.0, d) *
                       std::sqrt(dets[(size_t)i] * dets[(size_t)j]),
                   1.5) /
          factorial;
      std::vector<double> block((size_t)dim * dim, 0.0);
      for (int q = 0; q < nperm; ++q) {
        const double *Rq = rotated[(size_t)q * n + j].data();
        double spatial = 0.0;
        for (size_t subset = 0; subset < frames.subsets.size(); ++subset) {
          const SubsetElement e =
              directElement(Bi, zero5.data(), Rq, zero5.data(), d, frames,
                            (int)subset, kappa, false);
          spatial += e.scalar;
        }
        const double coeff = strength * spatial;
        const std::vector<double> &blk = permBlocks[(size_t)q];
        for (int z = 0; z < dim * dim; ++z)
          block[(size_t)z] += coeff * blk[(size_t)z];
      }
      for (int a = 0; a < dim; ++a)
        for (int c = 0; c < dim; ++c)
          out[(size_t)(dim * i + a) * N + (dim * j + c)] =
              pref * block[(size_t)a * dim + c];
    }
  }
  return out;
}

std::vector<double> potentialPart(int A, const Basis &basis,
                                  const Interaction &force,
                                  const SeparablePairForce *sep, int twoS,
                                  int twoT, int orbitalL, const PhysConst &pc) {
  const std::vector<double> h = explicitSectorHamiltonian(
      A, basis, force, sep, twoS, twoT, 0.0, pc, orbitalL);
  Interaction fk = force;
  fk.terms.clear();
  const std::vector<double> hk = explicitSectorHamiltonian(
      A, basis, fk, nullptr, twoS, twoT, 0.0, pc, orbitalL);
  std::vector<double> out(h.size());
  for (size_t k = 0; k < h.size(); ++k)
    out[k] = h[k] - hk[k];
  return out;
}

std::vector<double> retainMatrix(const MetricMap &map,
                                 const std::vector<double> &prim) {
  const int n = map.inputShapes;
  const int rank = map.rank;
  if (n < 1 || rank < 1 || (int)prim.size() != n * n)
    throw std::invalid_argument("retainMatrix: malformed map/matrix");
  std::vector<double> out((size_t)rank * rank, 0.0);
  for (int a = 0; a < n; ++a)
    for (int b = 0; b < n; ++b) {
      const double v = prim[(size_t)a * n + b];
      if (v == 0.0)
        continue;
      for (int r = 0; r < rank; ++r) {
        const double ca = map.C[(size_t)a * rank + r];
        if (ca == 0.0)
          continue;
        for (int c = 0; c < rank; ++c)
          out[(size_t)r * rank + c] += ca * v * map.C[(size_t)b * rank + c];
      }
    }
  return out;
}

double relMaxDiff(const std::vector<double> &a, const std::vector<double> &b) {
  double d = 0.0, s = 0.0;
  for (size_t k = 0; k < a.size(); ++k) {
    d = std::max(d, std::fabs(a[k] - b[k]));
    s = std::max(s, std::fabs(a[k]));
  }
  return d / std::max(1.0, s);
}

InventoryTerm term(const std::string &label, InventoryKind kind,
                   const std::string &channel, int order, double strength) {
  InventoryTerm t;
  t.label = label;
  t.kind = kind;
  t.channel = channel;
  t.order = order;
  t.strength = strength;
  t.regulator = "none";
  t.source = "none";
  return t;
}

} // namespace

int main() {
  const double tol = 1e-8;
  const PhysConst pc;
  const EftRegulator reg{600.0, 2, 197.3269804};
  const double R = 1.77479439;
  const std::vector<std::vector<double>> W3 = {{1.1, 0.4, 0.4, 0.9},
                                               {0.7, -0.25, -0.25, 1.3}};
  const std::vector<std::vector<double>> W4 = {
      {0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8},
      {0.6, -0.15, 0.05, -0.15, 1.3, 0.1, 0.05, 0.1, 1.0}};
  const Basis tri0 = makeBasis(3, W3, {0, 0, 0, 0});
  const Basis tri2 = makeBasis(3, W3, {1.0, 0.0, 0.6, 0.8});
  const Basis alp0 = makeBasis(4, W4, {0, 0, 0, 0, 0, 0});
  const Basis alp2 = makeBasis(4, W4, {1, 0, 0, 0, 1, 0});
  const Basis tri0Phys = scaleWidths(tri0, 1.0 / (R * R));
  const Basis tri2Phys = scaleWidths(tri2, 1.0 / (R * R));
  const Basis alp0Phys = scaleWidths(alp0, 1.0 / (R * R));
  const Basis alp2Phys = scaleWidths(alp2, 1.0 / (R * R));
  const Interaction base =
      makeInteraction("spin-local", R, 0.0, 0.0, true, true, true);

  // 1. Momentum-table L=0 and L=2 diagonal pair kernels of independent
  // singlet/triplet separable tables vs the analytic separable-projector
  // explicit-sector matrices (different strengths and ranges).
  {
    SeparablePairForce sep;
    sep.singletMev = -17.0;
    sep.singletRangeFm = R;
    sep.tripletMev = -9.0;
    sep.tripletRangeFm = 1.25;
    const RadialGrid grid = glTailGrid(64, 32, 8.0);
    const NNTable unitS = separableTable(grid, 1.0, sep.singletRangeFm);
    const NNTable unitT = separableTable(grid, 1.0, sep.tripletRangeFm);
    NNTable table;
    table.p = grid.p;
    table.w = grid.w;
    table.s1s0.resize((size_t)grid.p.size() * grid.p.size());
    table.s3s1.resize(table.s1s0.size());
    for (size_t z = 0; z < table.s1s0.size(); ++z) {
      table.s1s0[z] = sep.singletMev * unitS.s1s0[z];
      table.s3s1[z] = sep.tripletMev * unitT.s3s1[z];
    }
    const std::vector<ExplicitPairTerm> terms = {
        {&table.s1s0, 0, 0, 1, 1.0, &table},
        {&table.s3s1, 0, 1, 0, 1.0, &table}};
    for (int twoS : {1, 3}) {
      const SpinIsospinSpace sp = spinIsospinSpace(3, twoS, 1);
      const auto v0m =
          momentumExplicitPairOperator(3, tri0Phys, sp, table, terms);
      const auto v0a = potentialPart(3, tri0, base, &sep, twoS, 1, 0, pc);
      CHECK(relMaxDiff(v0a, v0m) < 1e-10);
      const auto v2m =
          momentumExplicitQuadraticPairOperator(3, tri2Phys, sp, table, terms);
      const auto v2a = potentialPart(3, tri2, base, &sep, twoS, 1, 2, pc);
      std::printf("  separable tables S=%d/2: L0 rel diff %.2e, L2 rel diff "
                  "%.2e\n",
                  twoS, relMaxDiff(v0a, v0m), relMaxDiff(v2a, v2m));
      CHECK(relMaxDiff(v2a, v2m) < 1e-7);
    }
    // A=4 L=2 diagonal of the same table against the analytic operator.
    {
      const SpinIsospinSpace sp2 = spinIsospinSpace(4, 2, 0);
      const auto v2m =
          momentumExplicitQuadraticPairOperator(4, alp2Phys, sp2, table, terms);
      const auto v2a = potentialPart(4, alp2, base, &sep, 2, 0, 2, pc);
      CHECK(relMaxDiff(v2a, v2m) < 1e-7);
      std::printf("  separable tables A=4 L2 rel diff %.2e\n",
                  relMaxDiff(v2a, v2m));
    }
    // A=2: the S-wave pair kernel has zero L=2 diagonal element.
    {
      const Basis d2 = makeBasis(2, {{1.1}}, {1.0});
      const Basis d2p = scaleWidths(d2, 1.0 / (R * R));
      const SpinIsospinSpace sp = spinIsospinSpace(2, 0, 2);
      const auto v =
          momentumExplicitQuadraticPairOperator(2, d2p, sp, table, terms);
      double m = 0.0;
      for (double x : v)
        m = std::max(m, std::fabs(x));
      CHECK(m < 1e-12);
    }
    // l > 0 blocks are rejected by the L=2 diagonal kernel.
    {
      bool threw = false;
      try {
        const std::vector<ExplicitPairTerm> badTerms = {
            {&table.s3s1, 1, 1, 1, 1.0, &table}};
        (void)momentumExplicitQuadraticPairOperator(
            3, tri2Phys, spinIsospinSpace(3, 3, 1), table, badTerms);
      } catch (const std::invalid_argument &) {
        threw = true;
      }
      CHECK(threw);
    }
  }

  // 2. Equal-strength SU(4) limits: explicit-sector separable singlet/triplet
  // H0 with g_s = g_t = g and R_s = R_t = R matches the SU(4) separable
  // solver path, with and without a scalar 3NF term; the 3NF L=2 matrices
  // satisfy the projector spectrum bounds.
  {
    const double g = -17.0;
    SeparablePairForce eq;
    eq.singletMev = g;
    eq.singletRangeFm = R;
    eq.tripletMev = g;
    eq.tripletRangeFm = R;
    Interaction fsep = defaultInteraction("separable");
    fsep.rangeFm = R;
    fsep.strengthMev = g;
    fsep.spinMev = 0.0;
    Interaction fbase = base;
    ForceTerm t3{3, 2.0, -5.0, 1};
    fbase.terms.push_back(t3);
    Interaction f3 = fsep;
    f3.terms.push_back(t3);
    // Triton and alpha, free (trap 0).
    for (int A : {3, 4}) {
      const Basis &b = A == 3 ? tri0 : alp0;
      const Basis &bp = A == 3 ? tri0Phys : alp0Phys;
      const int twoS = A == 3 ? 1 : 0;
      const int twoT = A == 3 ? 1 : 0;
      const SolveResult su = solveNucleus(A, {0.0}, fsep, bp, 1, tol, "0", 0.0);
      const ExplicitSectorStates st =
          explicitSectorStates(A, b, base, eq, twoS, twoT, 0.0, tol, pc, 0);
      CHECK_CLOSE(st.values[0], su.levels[0].energyMev,
                  2e-7 * std::max(1.0, std::fabs(su.levels[0].energyMev)));
      const SolveResult su3 = solveNucleus(A, {0.0}, f3, bp, 1, tol, "0", 0.0);
      const ExplicitSectorStates st3 =
          explicitSectorStates(A, b, fbase, eq, twoS, twoT, 0.0, tol, pc, 0);
      CHECK_CLOSE(st3.values[0], su3.levels[0].energyMev,
                  2e-7 * std::max(1.0, std::fabs(su3.levels[0].energyMev)));
      std::printf("  SU4 equal strength A=%d: E0 %.9f (SU4 path %.9f), "
                  "+3NF %.9f (SU4 path %.9f)\n",
                  A, st.values[0], su.levels[0].energyMev, st3.values[0],
                  su3.levels[0].energyMev);
    }
    // 3NF L=2 diagonal matrix: zero for A=3 (b = A, traceless w), and for
    // A=4 a symmetric matrix whose generalized eigenvalues lie in
    // [0, number of subsets] (sum of projectors).
    for (int A : {3, 4}) {
      const Basis &b = A == 3 ? tri2 : alp2;
      const int twoS = A == 3 ? 3 : 2;
      const int twoT = A == 3 ? 1 : 0;
      Interaction fm = base;
      fm.terms.push_back(t3);
      const std::vector<double> M =
          potentialPart(A, b, fm, nullptr, twoS, twoT, 2, pc);
      const ExplicitSectorMatrices m =
          buildExplicitSectorMatrices(A, b, twoS, twoT, 2);
      if (A == 3) {
        double mx = 0.0;
        for (double v : M)
          mx = std::max(mx, std::fabs(v));
        CHECK(mx < 1e-12);
      } else {
        const CanonicalResult can = canonicalize(m.overlap, {M}, tol, 0.0);
        const int r = can.map.rank;
        std::vector<double> A2((size_t)r * r);
        for (int c = 0; c < r; ++c)
          for (int row = 0; row < r; ++row)
            A2[(size_t)c * r + row] = can.operators[0][(size_t)row * r + c];
        std::vector<double> vals((size_t)r);
        CHECK(LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'N', 'L', r, A2.data(), r,
                             vals.data()) == 0);
        double lo = 0.0, hi = 0.0;
        for (double v : vals) {
          lo = std::min(lo, v);
          hi = std::max(hi, v);
        }
        double maxM = 0.0;
        for (double v : M)
          maxM = std::max(maxM, std::fabs(v));
        // Independent direct subset-integral reference (Projector
        // directElement) and a non-vacuous eigenvalue check.
        const std::vector<double> refM =
            directManyBodyL2Reference(4, b, 2, 0, 2.0 * R * R, -5.0, 3);
        CHECK(relMaxDiff(refM, M) < 1e-12);
        CHECK(!M.empty());
        CHECK(maxM > 1e-2);
        CHECK_CLOSE(lo, -0.7995795938, 1e-5);
        CHECK(lo < -0.5);
        CHECK(hi < 1e-9 && hi >= 0.0);
        std::printf("  3NF L2 A=4: %d shapes, max|M| %.4e, generalized "
                    "eigenvalues in [%.4f, %.4f] (direct ref rel %.1e)\n",
                    b.shapes, maxM, lo, hi, relMaxDiff(refM, M));
        // A=4 body rank 4 covers all particles (s = 0): the traceless L=2
        // diagonal vanishes while the L=0 4NF is nonzero.
        Interaction f4 = base;
        f4.terms.push_back({4, 1.5, 2.0, 2});
        const std::vector<double> M4L2 =
            potentialPart(4, b, f4, nullptr, 2, 0, 2, pc);
        double max4L2 = 0.0;
        for (double v : M4L2)
          max4L2 = std::max(max4L2, std::fabs(v));
        CHECK(max4L2 < 1e-12);
        const std::vector<double> M4L0 =
            potentialPart(4, alp0, f4, nullptr, 0, 0, 0, pc);
        double max4L0 = 0.0;
        for (double v : M4L0)
          max4L0 = std::max(max4L0, std::fabs(v));
        CHECK(max4L0 > 1e-4);
      }
    }
  }

  // 3. PPI-inspired inventory through the explicit-sector driver.
  {
    const RadialGrid grid = glTailGrid(24, 8, reg.lambdaFm());
    const NNTable opeCentral =
        eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Central, 12);
    const NNTable opeTensor =
        eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Tensor, 12);
    const NNTable unitS = eftContactTable(grid, {1.0, 0.0, 0.0, 0.0}, reg);
    const NNTable unitT = eftContactTable(grid, {0.0, 1.0, 0.0, 0.0}, reg);
    const NNTable unitSD = eftContactTable(grid, {0.0, 0.0, 0.0, 1.0}, reg);
    const std::string gaussReg = "gaussian2:Lambda=600MeV";
    auto ppiInventory = [&]() {
      OperatorInventory inv;
      inv.prescription = OrderingPrescription::PPIInspired;
      InventoryTerm s =
          term("nn-lo-singlet", InventoryKind::NNSinglet, "", 0, -17.0);
      s.fitted = true;
      s.rangeFm = R;
      s.regulator = "separable";
      s.source = "separable-table";
      inv.terms.push_back(s);
      InventoryTerm t =
          term("nn-lo-triplet", InventoryKind::NNTriplet, "", 0, -9.0);
      t.fitted = true;
      t.rangeFm = R;
      t.regulator = "separable";
      t.source = "separable-table";
      inv.terms.push_back(t);
      InventoryTerm t3 = term("3nf", InventoryKind::Scalar3NF, "", 0, -5.0);
      t3.fitted = true;
      t3.kappaFm2 = 2.0;
      inv.terms.push_back(t3);
      InventoryTerm opeC =
          term("ope-central", InventoryKind::OPE, "central", 0, 1.0);
      opeC.regulator = gaussReg;
      opeC.source = "analytic-ope";
      opeC.table = std::make_shared<NNTable>(opeCentral);
      inv.terms.push_back(opeC);
      InventoryTerm opeT =
          term("ope-tensor", InventoryKind::OPE, "tensor", 0, 1.0);
      opeT.regulator = gaussReg;
      opeT.source = "analytic-ope";
      opeT.table = std::make_shared<NNTable>(opeTensor);
      inv.terms.push_back(opeT);
      struct ContactDef {
        const char *label;
        const char *channel;
        double strength;
        const NNTable *table;
      };
      const ContactDef contacts[3] = {{"c2s", "1S0", -0.4, &unitS},
                                      {"c2t", "3S1", -0.4, &unitT},
                                      {"c2sd", "SD", 0.25, &unitSD}};
      for (const ContactDef &c : contacts) {
        InventoryTerm ct = term(c.label, InventoryKind::DerivativeContact,
                                c.channel, 1, c.strength);
        ct.fitted = true;
        ct.regulator = gaussReg;
        ct.source = "analytic-contacts";
        ct.table = std::make_shared<NNTable>(*c.table);
        inv.terms.push_back(ct);
      }
      InventoryTerm shift =
          term("shift-singlet", InventoryKind::FittedShift, "", 1, -0.5);
      shift.fitted = true;
      shift.shifts = "nn-lo-singlet";
      shift.regulator = "separable";
      shift.source = "fit";
      shift.table = std::make_shared<NNTable>(separableTable(grid, 1.0, R));
      inv.terms.push_back(shift);
      InventoryTerm t4 = term("4nf", InventoryKind::Model4NF, "", 1, 2.0);
      t4.kappaFm2 = 1.5;
      inv.terms.push_back(t4);
      return inv;
    };
    OperatorInventory inv = ppiInventory();
    setFourBodyPlacement(inv, InventoryPlacement::H0);
    applyOrdering(inv);
    validateInventory(inv);
    const std::string record = orderingRecord(inv);
    CHECK(record.find("prescription=ppi-inspired;") == 0);
    CHECK(record.find("iterated=3nf(LO),4nf(NLO),nn-lo-singlet(LO),"
                      "nn-lo-triplet(LO)") != std::string::npos);
    CHECK(record.find("4nf=H0") != std::string::npos);
    CHECK(record.find("iteration=W1-only") != std::string::npos);

    PerturbativeSectorSpec spec;
    spec.particles = 3;
    spec.basis0 = tri0;
    spec.basis2 = tri2;
    spec.force = base;
    spec.force.terms.push_back({3, 2.0, -5.0, 1});
    spec.force.terms.push_back({4, 1.5, 2.0, 2});
    spec.twoS = 1;
    spec.twoT = 1;
    spec.overlapTolerance = tol;
    spec.physConst = pc;
    const PerturbativeSectorSpec filled = sectorSpecFromInventory(inv, spec);
    CHECK(filled.separableH0.has_value());
    CHECK_CLOSE(filled.separableH0->singletMev, -17.0, 1e-14);
    CHECK_CLOSE(filled.separableH0->tripletMev, -9.0, 1e-14);
    CHECK_CLOSE(filled.separableH0->singletRangeFm, R, 1e-14);
    CHECK_CLOSE(filled.separableH0->tripletRangeFm, R, 1e-14);
    CHECK(filled.w1.size() == 6 && filled.w2.empty());
    CHECK(filled.w1[5].name == "shift-singlet" &&
          filled.w1[5].pairTerms.size() == 1);
    const PerturbativeLevel lv = perturbSector(filled);
    CHECK(std::isfinite(lv.e0) && std::isfinite(lv.e1) && std::isfinite(lv.e2));
    CHECK(lv.matterRadius.r > 0.0 && std::isfinite(lv.matterRadius.delta));
    CHECK(lv.pointProtonRadius && lv.chargeRadius);
    CHECK(lv.sourceNames.size() == 6 && lv.sourceSplit.size() == 36);
    double splitSum = 0.0;
    for (double v : lv.sourceSplit)
      splitSum += v;
    CHECK_CLOSE(splitSum, lv.e2Iter,
                1e-9 * std::max(1.0, std::fabs(lv.e2Iter)));
    CHECK_CLOSE(lv.e0, -1.498567, 2e-5 * 1.498567);
    CHECK_CLOSE(lv.e1, 5.599964, 2e-5 * 5.599964);
    CHECK_CLOSE(lv.e2, -1.606509, 2e-5 * 1.606509);
    CHECK_CLOSE(lv.matterRadius.r, 1.86052, 2e-5 * 1.86052);
    CHECK_CLOSE(lv.matterRadius.delta, 0.019945, 2e-5);
    CHECK_CLOSE(lv.pointProtonRadius->r, 1.93765, 2e-5 * 1.93765);
    CHECK_CLOSE(lv.pointProtonRadius->delta, 0.025285, 2e-5);
    CHECK_CLOSE(lv.chargeRadius->r, 2.06483, 2e-5 * 2.06483);
    CHECK_CLOSE(lv.chargeRadius->delta, 0.023727, 2e-5);
    std::printf("  PPI-inspired triton: E0 %.6f E1 %.6f E2 %.6f MeV | r_m "
                "%.5f (%+.6f) r_pp %.5f (%+.6f) r_ch %.5f (%+.6f) fm\n",
                lv.e0, lv.e1, lv.e2, lv.matterRadius.r, lv.matterRadius.delta,
                lv.pointProtonRadius->r, lv.pointProtonRadius->delta,
                lv.chargeRadius->r, lv.chargeRadius->delta);
    std::printf("  PPI record: %s\n", record.c_str());

    // Alpha PPI-inspired row.
    PerturbativeSectorSpec specA;
    specA.particles = 4;
    specA.basis0 = alp0;
    specA.basis2 = alp2;
    specA.force = base;
    specA.force.terms.push_back({3, 2.0, -5.0, 1});
    specA.force.terms.push_back({4, 1.5, 2.0, 2});
    specA.twoS = 0;
    specA.twoT = 0;
    specA.overlapTolerance = tol;
    specA.physConst = pc;
    const PerturbativeLevel lvA =
        perturbSector(sectorSpecFromInventory(inv, specA));
    CHECK(std::isfinite(lvA.e0) && std::isfinite(lvA.e1) &&
          std::isfinite(lvA.e2));
    CHECK(lvA.matterRadius.r > 0.0 && lvA.chargeRadius);
    CHECK_CLOSE(lvA.e0, -12.178106, 2e-5 * 12.178106);
    CHECK_CLOSE(lvA.e1, 10.873217, 2e-5 * 10.873217);
    CHECK_CLOSE(lvA.e2, -3.353718, 2e-5 * 3.353718);
    CHECK_CLOSE(lvA.matterRadius.r, 1.96591, 2e-5 * 1.96591);
    CHECK_CLOSE(lvA.matterRadius.delta, 0.027699, 2e-5);
    CHECK_CLOSE(lvA.chargeRadius->r, 2.11881, 2e-5 * 2.11881);
    CHECK_CLOSE(lvA.chargeRadius->delta, 0.025701, 2e-5);
    std::printf("  PPI-inspired alpha : E0 %.6f E1 %.6f E2 %.6f MeV | r_m "
                "%.5f (%+.6f) r_ch %.5f (%+.6f) fm\n",
                lvA.e0, lvA.e1, lvA.e2, lvA.matterRadius.r,
                lvA.matterRadius.delta, lvA.chargeRadius->r,
                lvA.chargeRadius->delta);

    // Rejections: missing many-body force term, nonzero basis force for
    // PPI, and perturbative model 4NF.
    {
      PerturbativeSectorSpec bad = spec;
      bad.force = base; // missing the 3NF / 4NF terms
      bool threw = false;
      std::string msg;
      try {
        (void)sectorSpecFromInventory(inv, bad);
      } catch (const std::invalid_argument &e) {
        threw = true;
        msg = e.what();
      }
      CHECK(threw && msg.find("many-body") != std::string::npos);
    }
    {
      PerturbativeSectorSpec bad = spec;
      bad.force.strengthMev = -10.0;
      bool threw = false;
      std::string msg;
      try {
        (void)sectorSpecFromInventory(inv, bad);
      } catch (const std::invalid_argument &e) {
        threw = true;
        msg = e.what();
      }
      CHECK(threw && msg.find("basis-scale") != std::string::npos);
    }
    // 4NF in W1 is now accepted; on A=3 it contributes zero, on A=4 it
    // produces the independent direct expectation.
    {
      OperatorInventory w1 = ppiInventory();
      setFourBodyPlacement(w1, InventoryPlacement::W1);
      applyOrdering(w1);
      validateInventory(w1);
      PerturbativeSectorSpec s1 = spec;
      s1.force.terms.clear();
      s1.force.terms.push_back({3, 2.0, -5.0, 1});
      const PerturbativeSectorSpec f1 = sectorSpecFromInventory(w1, s1);
      CHECK(f1.w1.back().name == "4nf" &&
            f1.w1.back().manyBodyTerms.size() == 1);
      const PerturbativeLevel l1 = perturbSector(f1);
      CHECK(l1.sourceNames.size() == 7);
      CHECK_CLOSE(l1.e1, lv.e1, 1e-12 * std::max(1.0, std::fabs(lv.e1)));
      // Alpha row with the 4NF in W1.
      PerturbativeSectorSpec sA1 = specA;
      sA1.force.terms.clear();
      sA1.force.terms.push_back({3, 2.0, -5.0, 1});
      const PerturbativeLevel lA1 =
          perturbSector(sectorSpecFromInventory(w1, sA1));
      CHECK(lA1.sourceNames.size() == 7);
      CHECK(std::fabs(lA1.e1) > 1e-6);
      CHECK(lA1.e2 != 0.0);
      std::printf("  A=4 4NF W1: E1 %.6f E2 %.6f MeV\n", lA1.e1, lA1.e2);
    }
  }

  // 4. O33 many-body perturbative sources: independent primitive matrix
  // check (Projector::directElement reference), source-vector assembly,
  // W2 direct expectation, A=3 Scalar3NF FittedShift, and A=4 Model4NF.
  {
    const Interaction base =
        makeInteraction("spin-local", R, 0.0, 0.0, true, true, true);
    const double k3 = 2.0, g3 = -5.0;
    const double k4 = 1.2, g4 = 2.0;
    const ForceTerm t3{3, k3, g3, 1};
    const ForceTerm t4{4, k4, g4, 1};
    const std::vector<double> m3 =
        explicitSectorManyBodyOperator(3, tri0, {t3}, R, 1, 1, 0);
    const std::vector<double> ref3 =
        directManyBodyL0Reference(3, tri0, 1, 1, k3 * R * R, g3, 3);
    const std::vector<double> m4 =
        explicitSectorManyBodyOperator(4, alp0, {t4}, R, 0, 0, 0);
    const std::vector<double> ref4 =
        directManyBodyL0Reference(4, alp0, 0, 0, k4 * R * R, g4, 4);
    CHECK(relMaxDiff(m3, ref3) < 1e-11);
    CHECK(relMaxDiff(m4, ref4) < 1e-11);
    const std::vector<double> m4x2 = explicitSectorManyBodyOperator(
        4, alp0, {ForceTerm{4, k4, 2.0 * g4, 1}}, R, 0, 0, 0);
    double linDiff = 0.0, linScale = 0.0;
    for (size_t z = 0; z < m4.size(); ++z) {
      linDiff = std::max(linDiff, std::fabs(m4x2[z] - 2.0 * m4[z]));
      linScale = std::max(linScale, std::fabs(m4[z]));
    }
    CHECK(linDiff < 1e-12 * std::max(1.0, linScale));
    std::printf("  many-body L0 direct ref: A=3 %.1e A=4 %.1e\n",
                relMaxDiff(m3, ref3), relMaxDiff(m4, ref4));

    auto retainedExpectation = [](const PerturbativeSystem &sys,
                                  const std::vector<double> &M) {
      const int N = sys.referenceStates.map.inputShapes;
      const int rank = sys.referenceStates.rank;
      const auto &C = sys.referenceStates.map.C;
      const auto &z = sys.referenceStates.vectors[0];
      std::vector<double> c((size_t)N, 0.0);
      for (int a = 0; a < N; ++a)
        for (int r = 0; r < rank; ++r)
          c[(size_t)a] += C[(size_t)a * rank + r] * z[(size_t)r];
      std::vector<double> Mc((size_t)N, 0.0);
      for (int a = 0; a < N; ++a)
        for (int b = 0; b < N; ++b)
          Mc[(size_t)a] += M[(size_t)a * N + b] * c[(size_t)b];
      double e = 0.0;
      for (int a = 0; a < N; ++a)
        e += c[(size_t)a] * Mc[(size_t)a];
      std::vector<double> s((size_t)rank, 0.0);
      for (int r = 0; r < rank; ++r)
        for (int a = 0; a < N; ++a)
          s[(size_t)r] += C[(size_t)a * rank + r] * Mc[(size_t)a];
      return std::make_pair(e, s);
    };

    // A=4 Model4NF W1 source and W2 direct expectation.
    {
      PerturbativeSectorSpec sp;
      sp.particles = 4;
      sp.basis0 = alp0;
      sp.basis2 = alp2;
      sp.force = base;
      sp.twoS = 0;
      sp.twoT = 0;
      sp.overlapTolerance = tol;
      sp.physConst = pc;
      SectorOperatorGroup g4;
      g4.name = "4nf";
      g4.operatorId = "test|4nf";
      g4.manyBodyTerms = {t4};
      sp.w1 = {g4};
      const PerturbativeSystem sys = buildPerturbativeSystem(sp);
      const auto ex = retainedExpectation(sys, m4);
      const PerturbativeLevel lv = solvePerturbativeSystem(sys);
      CHECK_CLOSE(lv.e1, ex.first, 1e-8 * std::max(1.0, std::fabs(ex.first)));
      CHECK(std::fabs(lv.e2Iter) > 1e-8);
      CHECK((int)sys.w1.sources[0].values.size() == sys.space.dim);
      // Compare the embedded source in retained coordinates with C^T M C z.
      std::vector<double> expectedSource((size_t)sys.space.dim, 0.0);
      for (int r = 0; r < sys.referenceStates.rank; ++r)
        expectedSource[(size_t)r] = ex.second[(size_t)r];
      const std::vector<double> &got = sys.w1.sources[0].values;
      double maxPsi = 0.0, maxDiff = 0.0;
      for (int i = 0; i < sys.space.dim; ++i) {
        maxPsi = std::max(maxPsi, std::fabs(expectedSource[(size_t)i]));
        maxDiff = std::max(
            maxDiff, std::fabs(got[(size_t)i] - expectedSource[(size_t)i]));
      }
      CHECK(maxDiff < 1e-10 * std::max(1.0, maxPsi));

      sp.w1.clear();
      sp.w2 = {g4};
      const PerturbativeSystem sys2 = buildPerturbativeSystem(sp);
      const PerturbativeLevel lv2 = solvePerturbativeSystem(sys2);
      CHECK(lv2.hasW2 && lv2.e1 == 0.0 && lv2.e2Iter == 0.0);
      CHECK(sys2.w2Direct.has_value());
      CHECK_CLOSE(*sys2.w2Direct, ex.first,
                  1e-8 * std::max(1.0, std::fabs(ex.first)));
      CHECK_CLOSE(lv2.e2Direct, ex.first,
                  1e-8 * std::max(1.0, std::fabs(ex.first)));
      CHECK(lv2.w2SourceNames.size() == 1 && lv2.w2SourceNames[0] == "4nf");
      std::printf("  A=4 4NF source/W2: <P4> %.6f, E1 %.6f, E2Iter %.6f\n",
                  ex.first, lv.e1, lv.e2Iter);
    }

    // O33 Taylor/Cauchy-circle verification of the full H0 + x W1 + x^2 W2
    // solve for many-body sources (2-shape and 3-shape alpha bases), plus
    // +-lambda finite differences.
    auto denseTaylorCheck = [&](const Basis &b0, const Basis &b2,
                                const char *label) {
      const ForceTerm w1Term{4, k4, g4, 1};
      const ForceTerm w2Term{4, k4, -1.5, 1};
      SectorOperatorGroup g1;
      g1.name = "4nf-w1";
      g1.operatorId = "test|4nf-w1";
      g1.manyBodyTerms = {w1Term};
      SectorOperatorGroup g2;
      g2.name = "4nf-w2";
      g2.operatorId = "test|4nf-w2";
      g2.manyBodyTerms = {w2Term};
      PerturbativeSectorSpec sp;
      sp.particles = 4;
      sp.basis0 = b0;
      sp.basis2 = b2;
      sp.force = base;
      sp.twoS = 0;
      sp.twoT = 0;
      sp.overlapTolerance = tol;
      sp.physConst = pc;
      sp.w1 = {g1};
      sp.w2 = {g2};
      const PerturbativeSystem sys = buildPerturbativeSystem(sp);
      CHECK(sys.space.blockCount == 1);
      const int dim = sys.space.dim;
      const std::vector<double> M1 =
          explicitSectorManyBodyOperator(4, b0, {w1Term}, R, 0, 0, 0);
      const std::vector<double> M2 =
          explicitSectorManyBodyOperator(4, b0, {w2Term}, R, 0, 0, 0);
      const std::vector<double> W1ret =
          retainMatrix(sys.referenceStates.map, M1);
      const std::vector<double> W2ret =
          retainMatrix(sys.referenceStates.map, M2);
      const auto ex1 = retainedExpectation(sys, M1).first;
      const auto ex2 = retainedExpectation(sys, M2).first;
      const PerturbativeLevel lvCheck = solvePerturbativeSystem(sys);
      CHECK_CLOSE(lvCheck.e1, ex1, 1e-8 * std::max(1.0, std::fabs(ex1)));
      CHECK_CLOSE(lvCheck.e2Direct, ex2, 1e-8 * std::max(1.0, std::fabs(ex2)));
      CHECK(lvCheck.hasW2 && std::fabs(lvCheck.e2Iter) > 1e-8);
      auto sampler = [&](std::complex<double> x) {
        const RetainedSample rs = retainedHamiltonianSample(
            sys.space.h0, dim, W1ret, W2ret, sys.reference, x);
        return std::vector<std::complex<double>>{rs.energy};
      };
      TaylorScanOptions scan;
      scan.order = 2;
      scan.radii = {0.125, 0.0625};
      const TaylorProjection tp = taylorScan(sampler, scan);
      CHECK(tp.settled);
      CHECK_CLOSE(tp.coefficients[0][0].real(), lvCheck.e0,
                  1e-6 * std::max(1.0, std::fabs(lvCheck.e0)));
      CHECK_CLOSE(tp.coefficients[1][0].real(), lvCheck.e1,
                  1e-5 * std::max(1.0, std::fabs(lvCheck.e1)));
      CHECK_CLOSE(tp.coefficients[2][0].real(), lvCheck.e2,
                  1e-4 * std::max(1.0, std::fabs(lvCheck.e2)));
      CHECK(std::fabs(tp.coefficients[1][0].imag()) <
            1e-6 * std::max(1.0, std::fabs(lvCheck.e1)));
      CHECK(std::fabs(tp.coefficients[2][0].imag()) <
            1e-6 * std::max(1.0, std::fabs(lvCheck.e2)));
      const double h = 0.01;
      const double e0r = retainedHamiltonianSample(
                             sys.space.h0, dim, W1ret, W2ret, sys.reference,
                             std::complex<double>(0.0, 0.0))
                             .energy.real();
      const double ep =
          retainedHamiltonianSample(sys.space.h0, dim, W1ret, W2ret,
                                    sys.reference, std::complex<double>(h, 0.0))
              .energy.real();
      const double em = retainedHamiltonianSample(sys.space.h0, dim, W1ret,
                                                  W2ret, sys.reference,
                                                  std::complex<double>(-h, 0.0))
                            .energy.real();
      const double e1fd = (ep - em) / (2.0 * h);
      const double e2fd = (ep + em - 2.0 * e0r) / (2.0 * h * h);
      CHECK_CLOSE(e1fd, lvCheck.e1,
                  1e-4 * std::max(1.0, std::fabs(lvCheck.e1)));
      CHECK_CLOSE(e2fd, lvCheck.e2,
                  1e-2 * std::max(1.0, std::fabs(lvCheck.e2)));
      std::printf("  O33 direct Taylor %s: radius %.3g M %d err %.1e | E "
                  "%.6f/%.6f/%.6f | FD %.1e/%.1e\n",
                  label, tp.radius, tp.samples, tp.maxError(), lvCheck.e0,
                  lvCheck.e1, lvCheck.e2, e1fd - lvCheck.e1, e2fd - lvCheck.e2);
    };
    denseTaylorCheck(alp0, alp2, "alpha 2 shapes");
    const std::vector<std::vector<double>> W4three = {
        {0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8},
        {0.6, -0.15, 0.05, -0.15, 1.3, 0.1, 0.05, 0.1, 1.0},
        {0.8, 0.1, 0.05, 0.1, 1.2, -0.1, 0.05, -0.1, 0.75}};
    const Basis alp0Three = makeBasis(4, W4three, {0, 0, 0, 0, 0, 0, 0, 0, 0});
    const Basis alp2Three =
        makeBasis(4, W4three, {1, 0, 0, 0, 1, 0, 0.3, 0.4, 0.8660254037844386});
    denseTaylorCheck(alp0Three, alp2Three, "alpha 3 shapes");

    // A=3 Scalar3NF fitted shift through the inventory: same kappa as the
    // base term, delta strength in W1, base term still in H0.
    {
      OperatorInventory inv3;
      inv3.prescription = OrderingPrescription::SU4Study;
      InventoryTerm nnc =
          term("nn-common", InventoryKind::NNCommon, "", 0, -33.801424);
      nnc.fitted = true;
      nnc.rangeFm = R;
      nnc.regulator = "none";
      nnc.source = "default-local";
      inv3.terms.push_back(nnc);
      InventoryTerm base3 = term("3nf", InventoryKind::Scalar3NF, "", 0, g3);
      base3.fitted = true;
      base3.kappaFm2 = k3;
      inv3.terms.push_back(base3);
      InventoryTerm shift =
          term("shift-3nf", InventoryKind::FittedShift, "", 1, 0.4);
      shift.fitted = true;
      shift.shifts = "3nf";
      inv3.terms.push_back(shift); // kappaFm2 = 0 inherits base value
      applyOrdering(inv3);
      validateInventory(inv3);
      PerturbativeSectorSpec sp3;
      sp3.particles = 3;
      sp3.basis0 = tri0;
      sp3.basis2 = tri2;
      sp3.force =
          makeInteraction("spin-local", R, -33.801424, 0.0, true, true, true);
      sp3.force.terms.push_back(t3);
      sp3.twoS = 1;
      sp3.twoT = 1;
      sp3.overlapTolerance = tol;
      sp3.physConst = pc;
      const PerturbativeSectorSpec filled = sectorSpecFromInventory(inv3, sp3);
      CHECK(filled.w1.size() == 1 && filled.w1[0].name == "shift-3nf");
      CHECK(filled.w1[0].manyBodyTerms.size() == 1);
      CHECK(filled.w1[0].manyBodyTerms[0].bodyRank == 3);
      CHECK_CLOSE(filled.w1[0].manyBodyTerms[0].kappa, k3, 1e-15);
      CHECK_CLOSE(filled.w1[0].manyBodyTerms[0].strengthMev, 0.4, 1e-15);
      const PerturbativeLevel lvShift = perturbSector(filled);
      CHECK(lvShift.sourceNames.size() == 1 &&
            lvShift.sourceNames[0] == "shift-3nf");
      const PerturbativeSystem sys3 = buildPerturbativeSystem(filled);
      const std::vector<double> unit3 = explicitSectorManyBodyOperator(
          3, tri0, {ForceTerm{3, k3, 1.0, 1}}, R, 1, 1, 0);
      const double expectP = retainedExpectation(sys3, unit3).first;
      CHECK_CLOSE(lvShift.e1, 0.4 * expectP,
                  1e-8 * std::max(1.0, std::fabs(lvShift.e1)));
      CHECK(std::fabs(lvShift.e2Iter) > 1e-8);
      std::printf("  A=3 3NF shift: <P3> %.6f, E1 %.6f, E2Iter %.6f\n", expectP,
                  lvShift.e1, lvShift.e2Iter);
    }
  }
  return gausscode_test::finish("TestPpiH0");
}
