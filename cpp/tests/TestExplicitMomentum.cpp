// P5-2 many-body L=0 matrix elements of momentum-space pair operators in the
// explicit (S,T) sectors: pair spin-isospin projectors, signed permutation
// action and the normalized pair spectral kernel (CG_FewBody
// [eq:sector-momentum], [eq:singlet-pair-weights]).
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <lapacke.h>
#include <unistd.h>

#include "gausscode/Blocks.h"
#include "gausscode/DWave.h"
#include "gausscode/EftOperators.h"
#include "gausscode/ExplicitMomentum.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Geometry.h"
#include "gausscode/Interaction.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Momentum.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Sector.h"
#include "gausscode/Solver.h"
#include "gausscode/SpinLocal.h"
#include "gausscode/Symmetry.h"

using namespace gausscode;

namespace {

double maxAbs(const std::vector<double> &a) {
  double m = 0.0;
  for (double v : a)
    m = std::max(m, std::fabs(v));
  return m;
}

double relDiff(const std::vector<double> &a, const std::vector<double> &b) {
  CHECK(a.size() == b.size());
  double diff = 0.0;
  for (size_t i = 0; i < std::min(a.size(), b.size()); ++i)
    diff = std::max(diff, std::fabs(a[i] - b[i]));
  const double scale = std::max(maxAbs(a), maxAbs(b));
  return scale > 0.0 ? diff / scale : diff;
}

double determinant(const double *B, int d) {
  if (d == 1)
    return B[0];
  if (d == 2)
    return B[0] * B[3] - B[1] * B[2];
  return B[0] * (B[4] * B[8] - B[5] * B[7]) -
         B[1] * (B[3] * B[8] - B[5] * B[6]) +
         B[2] * (B[3] * B[7] - B[4] * B[6]);
}

// F_i F_j = det(2 B_i)^(3/4) det(2 B_j)^(3/4): the normalized-primitive
// factor between the explicit sector and the SU(4) unnormalized convention.
double primitiveScale(const Basis &basis, int i, int j) {
  const int d = basis.dim;
  auto F = [&](int k) {
    return std::pow(std::pow(2.0, d) *
                        determinant(&basis.widths[(size_t)k * d * d], d),
                    0.75);
  };
  return F(i) * F(j);
}

Basis makeBasis(int particles, const std::vector<std::vector<double>> &widths,
                int shapes) {
  const int d = particles - 1;
  Basis b;
  b.particles = particles;
  b.dim = d;
  b.shapes = shapes;
  for (int k = 0; k < shapes; ++k)
    b.widths.insert(b.widths.end(), widths[(size_t)k].begin(),
                    widths[(size_t)k].end());
  b.directions.assign((size_t)shapes * d, 0.0);
  return b;
}

// Anisotropic SPD widths with spectator correlations (fm^-2).
const std::vector<std::vector<double>> kTritonWidths = {
    {1.1, 0.4, 0.4, 0.9}, {0.7, -0.25, -0.25, 1.3}, {1.6, 0.2, 0.2, 0.6}};
const std::vector<std::vector<double>> kAlphaWidths = {
    {0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8},
    {0.6, -0.15, 0.05, -0.15, 1.3, 0.1, 0.05, 0.1, 1.0},
    {1.2, 0.1, 0.0, 0.1, 0.7, -0.12, 0.0, -0.12, 0.9}};

// Manufactured symmetric S-wave blocks with distinct radial shapes.
NNTable manufacturedTable(const RadialGrid &g, double gs, double gt) {
  const int np = (int)g.p.size();
  NNTable t;
  t.p = g.p;
  t.w = g.w;
  t.s1s0.assign((size_t)np * np, 0.0);
  t.s3s1.assign((size_t)np * np, 0.0);
  for (int a = 0; a < np; ++a)
    for (int b = 0; b < np; ++b) {
      const double pp = g.p[a], p = g.p[b];
      t.s1s0[(size_t)a * np + b] =
          gs * std::exp(-0.35 * (pp * pp + p * p)) * (1.0 + 0.4 * pp * p);
      t.s3s1[(size_t)a * np + b] =
          gt * std::exp(-0.22 * (pp * pp + p * p)) * (1.0 - 0.18 * pp * p);
    }
  return t;
}

// Unit SU(4)-singlet internal vector: the range of the rank-1 antisymmetrized
// overlap of one isotropic shape (spatial [3] x internal [111]).
std::vector<double> singletVector(int particles, int twoS, int twoT) {
  const int d = particles - 1;
  Basis iso;
  iso.particles = particles;
  iso.dim = d;
  iso.shapes = 1;
  iso.widths.assign((size_t)d * d, 0.0);
  for (int a = 0; a < d; ++a)
    iso.widths[(size_t)a * d + a] = 1.0;
  iso.directions.assign((size_t)d, 0.0);
  const ExplicitSectorMatrices m =
      buildExplicitSectorMatrices(particles, iso, twoS, twoT, 0);
  const int dim = m.internalDim;
  int col = 0;
  double best = -1.0;
  for (int c = 0; c < dim; ++c) {
    const double diag = std::fabs(m.overlap[(size_t)c * dim + c]);
    if (diag > best) {
      best = diag;
      col = c;
    }
  }
  std::vector<double> e((size_t)dim);
  double norm = 0.0;
  for (int r = 0; r < dim; ++r) {
    e[(size_t)r] = m.overlap[(size_t)r * dim + col];
    norm += e[(size_t)r] * e[(size_t)r];
  }
  norm = std::sqrt(norm);
  for (double &v : e)
    v /= norm;
  return e;
}

// Restriction e^T M e of an explicit-sector (dim*n)^2 matrix to the singlet
// internal vector e (returns the n x n shape matrix).
std::vector<double> restrictToSinglet(const std::vector<double> &M,
                                      const std::vector<double> &e, int dim,
                                      int n) {
  const int N = dim * n;
  std::vector<double> out((size_t)n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      double v = 0.0;
      for (int a = 0; a < dim; ++a)
        for (int b = 0; b < dim; ++b)
          v += e[(size_t)a] * M[(size_t)(dim * i + a) * N + (dim * j + b)] *
               e[(size_t)b];
      out[(size_t)i * n + j] = v;
    }
  return out;
}

int permutationSign(const std::vector<int> &p) {
  int inversions = 0;
  for (int a = 0; a < (int)p.size(); ++a)
    for (int b = a + 1; b < (int)p.size(); ++b)
      if (p[a] > p[b])
        ++inversions;
  return (inversions % 2) ? -1 : 1;
}

void rotatedWidth(const std::vector<double> &jac, const std::vector<int> &lab,
                  int A, int d, const double *B, double *R) {
  double O[9] = {};
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b) {
      double s = 0.0;
      for (int j = 0; j < A; ++j)
        s += jac[(size_t)lab[(size_t)j] * d + a] * jac[(size_t)j * d + b];
      O[a * d + b] = s;
    }
  double OB[9] = {};
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b) {
      double s = 0.0;
      for (int c = 0; c < d; ++c)
        s += O[a * d + c] * B[c * d + b];
      OB[a * d + b] = s;
    }
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b) {
      double s = 0.0;
      for (int c = 0; c < d; ++c)
        s += OB[a * d + c] * O[b * d + c];
      R[a * d + b] = s;
    }
}

// Explicit two-sided antisymmetrization sum over independent bra and ket
// permutations q, q':
//   (1/A!^2) sum_{q q'} sgn(q) sgn(q') sum_k
//     K(Bra_i rotated by q, Ket_j rotated by q'; pair k) x
//     <chi_a| U_q^T P_k U_{q'} |chi_b>.
// The one-sided operator is exact only for the pair-summed operator; this is
// the direct definition used as the reference of test 5.
std::vector<double>
twoSidedOperator(int particles, const Basis &basis,
                 const SpinIsospinSpace &space, const NNTable &table,
                 const std::vector<ExplicitPairTerm> &terms) {
  const int A = particles, d = A - 1, n = basis.shapes, np = table.size();
  const Geometry geo(A);
  const auto &frames = geo.frames();
  const auto &jac = geo.jacobiT();
  const int npair = geo.nPairs();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const int dim = space.dim, N = dim * n, d2 = dim * dim;
  const double factorial = (double)nperm;
  std::vector<double> rot((size_t)nperm * n * d * d);
  std::vector<int> sign(nperm);
  for (int q = 0; q < nperm; ++q) {
    sign[q] = permutationSign(sw.labels[q]);
    for (int j = 0; j < n; ++j)
      rotatedWidth(jac, sw.labels[q], A, d, &basis.widths[(size_t)j * d * d],
                   &rot[((size_t)q * n + j) * d * d]);
  }
  std::vector<std::vector<double>> permBare(nperm);
  for (int q = 0; q < nperm; ++q)
    permBare[q] = space.permutationMatrix(sw.labels[q], false);
  auto multiply = [&](const std::vector<double> &a,
                      const std::vector<double> &b) {
    std::vector<double> out((size_t)d2, 0.0);
    for (int r = 0; r < dim; ++r)
      for (int c = 0; c < dim; ++c) {
        double s = 0.0;
        for (int m = 0; m < dim; ++m)
          s += a[(size_t)r * dim + m] * b[(size_t)m * dim + c];
        out[(size_t)r * dim + c] = s;
      }
    return out;
  };
  auto transpose = [&](const std::vector<double> &a) {
    std::vector<double> out((size_t)d2, 0.0);
    for (int r = 0; r < dim; ++r)
      for (int c = 0; c < dim; ++c)
        out[(size_t)c * dim + r] = a[(size_t)r * dim + c];
    return out;
  };
  std::vector<double> wd((size_t)np);
  for (int a = 0; a < np; ++a)
    wd[a] = table.w[a] * table.p[a] * table.p[a];
  std::vector<double> out((size_t)N * N, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      std::vector<double> acc((size_t)d2, 0.0);
      for (int q = 0; q < nperm; ++q)
        for (int qp = 0; qp < nperm; ++qp) {
          const double pref =
              (double)sign[q] * (double)sign[qp] / (factorial * factorial);
          const double *Bbra = &rot[((size_t)q * n + i) * d * d];
          const double *Bket = &rot[((size_t)qp * n + j) * d * d];
          for (int k = 0; k < npair; ++k) {
            const SpectralKernel sk = pairSpectralKernel(
                Bbra, Bket, d, &frames[(size_t)k * d * d], true);
            for (const ExplicitPairTerm &term : terms) {
              if (term.strength == 0.0)
                continue;
              double sum = 0.0;
              for (int a = 0; a < np; ++a)
                for (int b = 0; b < np; ++b) {
                  const double val = (*term.block)[(size_t)a * np + b];
                  if (val == 0.0)
                    continue;
                  sum +=
                      wd[a] * wd[b] * term.strength * val *
                      spectralKernelValue(sk, term.l, table.p[a], table.p[b]);
                }
              if (sum == 0.0)
                continue;
              const std::vector<double> P =
                  space.pairProjector(k, term.s, term.t);
              const std::vector<double> blk =
                  multiply(transpose(permBare[q]), multiply(P, permBare[qp]));
              const double coeff = pref * (double)(2 * term.l + 1) * sum;
              for (int z = 0; z < d2; ++z)
                acc[(size_t)z] += coeff * blk[(size_t)z];
            }
          }
        }
      for (int a = 0; a < dim; ++a)
        for (int b = 0; b < dim; ++b)
          out[(size_t)(dim * i + a) * N + (dim * j + b)] =
              acc[(size_t)a * dim + b];
    }
  return out;
}

struct DenseSolution {
  int rank{0};
  std::vector<double> energies;
};

DenseSolution denseSolve(const std::vector<double> &overlap,
                         const std::vector<double> &h, int N, double tol) {
  if ((int)overlap.size() != N * N || (int)h.size() != N * N)
    throw std::invalid_argument("denseSolve: matrix size mismatch");
  std::vector<std::vector<double>> ops = {h};
  const CanonicalResult can = canonicalize(overlap, ops, tol, 0.0);
  const int r = can.map.rank;
  std::vector<double> A((size_t)r * r);
  for (int c = 0; c < r; ++c)
    for (int row = 0; row < r; ++row)
      A[(size_t)c * r + row] = can.operators[0][(size_t)row * r + c];
  std::vector<double> vals((size_t)r);
  if (r > 0 && LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'N', 'L', r, A.data(), r,
                              vals.data()) != 0)
    throw std::runtime_error("LAPACKE_dsyevd failed in TestExplicitMomentum");
  return {r, vals};
}

// Heavy-minus-light explicit Hamiltonian (physical fm^-2 widths, R = 1 fm
// convention of buildExplicitSectorMatrices: T = K * kinetic,
// trap = h0^2/(2K) * rho).
std::vector<double> explicitHamiltonian(const ExplicitSectorMatrices &m,
                                        const std::vector<double> &vMomentum,
                                        double h0Mev, const PhysConst &pc) {
  const int N = m.internalDim * m.shapes;
  const double cTrap = h0Mev * h0Mev / (2.0 * pc.K());
  std::vector<double> h((size_t)N * N);
  for (int i = 0; i < N * N; ++i)
    h[(size_t)i] = pc.K() * m.kinetic[(size_t)i] + vMomentum[(size_t)i] +
                   cTrap * m.rho[(size_t)i];
  return h;
}

} // namespace

int main() {
  const RadialGrid gSmall = glTailGrid(32, 16, 10.0);

  // 1. Validation: A, dimensions, channels, blocks, strength and table grid.
  {
    const Basis basis = makeBasis(3, kTritonWidths, 1);
    const SpinIsospinSpace space = spinIsospinSpace(3, 1, 1);
    const NNTable table = manufacturedTable(gSmall, -4.0, -2.5);
    auto throws = [&](auto fn) {
      bool threw = false;
      try {
        fn();
      } catch (const std::invalid_argument &) {
        threw = true;
      }
      return threw;
    };
    CHECK(throws([&] {
      (void)momentumExplicitPairOperator(5, basis, space, table,
                                         {{&table.s1s0, 0, 0, 1, 1.0, &table}});
    }));
    {
      Basis bad = basis;
      bad.dim = 3;
      CHECK(throws([&] {
        (void)momentumExplicitPairOperator(
            3, bad, space, table, {{&table.s1s0, 0, 0, 1, 1.0, &table}});
      }));
    }
    {
      const SpinIsospinSpace other = spinIsospinSpace(4, 0, 0);
      CHECK(throws([&] {
        (void)momentumExplicitPairOperator(
            3, basis, other, table, {{&table.s1s0, 0, 0, 1, 1.0, &table}});
      }));
    }
    CHECK(throws([&] {
      (void)momentumExplicitPairOperator(3, basis, space, table,
                                         {{&table.s1s0, 0, 2, 1, 1.0, &table}});
    }));
    CHECK(throws([&] {
      (void)momentumExplicitPairOperator(
          3, basis, space, table, {{&table.s1s0, -1, 1, 0, 1.0, &table}});
    }));
    CHECK(throws([&] {
      (void)momentumExplicitPairOperator(
          3, basis, space, table, {{&table.s1s0, -1, 0, 1, 1.0, &table}});
    }));
    CHECK(throws([&] {
      (void)momentumExplicitPairOperator(
          3, basis, space, table,
          {{&table.s1s0, 0, 0, 1, std::numeric_limits<double>::quiet_NaN(),
            &table}});
    }));
    CHECK(throws([&] {
      (void)momentumExplicitPairOperator(3, basis, space, table,
                                         {{nullptr, 0, 0, 1, 1.0, &table}});
    }));
    {
      const std::vector<double> shortBlock(4, 1.0);
      CHECK(throws([&] {
        (void)momentumExplicitPairOperator(
            3, basis, space, table, {{&shortBlock, 0, 0, 1, 1.0, &table}});
      }));
    }
    {
      std::vector<double> nanBlock = table.s1s0;
      nanBlock[3] = std::numeric_limits<double>::quiet_NaN();
      CHECK(throws([&] {
        (void)momentumExplicitPairOperator(3, basis, space, table,
                                           {{&nanBlock, 0, 0, 1, 1.0, &table}});
      }));
      CHECK(throws([&] {
        (void)momentumExplicitPairOperator(3, basis, space, table,
                                           {{&nanBlock, 0, 0, 1, 0.0, &table}});
      }));
    }
    {
      NNTable bad = table;
      bad.p[0] = 0.0;
      CHECK(throws([&] {
        (void)momentumExplicitPairOperator(3, basis, space, bad,
                                           {{&bad.s1s0, 0, 0, 1, 1.0, &bad}});
      }));
      NNTable badW = table;
      badW.w[2] = -1.0;
      CHECK(throws([&] {
        (void)momentumExplicitPairOperator(3, basis, space, badW,
                                           {{&badW.s1s0, 0, 0, 1, 1.0, &badW}});
      }));
    }
    // Term block grid sources are validated.
    CHECK(throws([&] {
      (void)momentumExplicitPairOperator(
          3, basis, space, table, {{&table.s1s0, 0, 0, 1, 1.0, nullptr}});
    }));
    {
      NNTable other = table;
      other.p[0] += 0.25;
      CHECK(throws([&] {
        (void)momentumExplicitPairOperator(
            3, basis, space, table, {{&other.s1s0, 0, 0, 1, 1.0, &other}});
      }));
    }
    // Empty term list gives the zero matrix.
    const std::vector<double> zero =
        momentumExplicitPairOperator(3, basis, space, table, {});
    CHECK(zero.size() == (size_t)(space.dim * 1) * (space.dim * 1));
    CHECK(maxAbs(zero) == 0.0);
  }

  // 2. A=2 reduction: the explicit S-wave operator equals the pair orbital
  //    potential of DWave for l=0 (the normalized-primitive kernel matches
  //    N_B' N_B exactly, so the ratio is 1).
  {
    const NNTable table = manufacturedTable(gSmall, -4.0, -2.5);
    const std::vector<double> widths = {0.35, 0.7, 1.3, 2.2};
    Basis basis;
    basis.particles = 2;
    basis.dim = 1;
    basis.shapes = (int)widths.size();
    basis.widths = widths;
    basis.directions.assign(widths.size(), 0.0);
    std::vector<PairOrbitalState> states;
    for (double b : widths)
      states.push_back({b, 0});
    // (twoS, twoJ, twoT): 1S0 and 3S1 S-wave channels.
    const int channels[2][3] = {{0, 0, 2}, {2, 2, 0}};
    const std::vector<double> *blocks[2] = {&table.s1s0, &table.s3s1};
    const int ss[2] = {0, 1};
    const int tt[2] = {1, 0};
    for (int c = 0; c < 2; ++c) {
      const SpinIsospinSpace space =
          spinIsospinSpace(2, channels[c][0], channels[c][2]);
      const std::vector<double> op = momentumExplicitPairOperator(
          2, basis, space, table, {{blocks[c], 0, ss[c], tt[c], 1.0, &table}});
      const PairOrbitalOperators ref = pairOrbitalOperators(
          states, table, channels[c][0], channels[c][1], channels[c][2]);
      const int n = (int)widths.size();
      const double err = relDiff(op, ref.potential);
      std::printf("  A=2 reduction (2S=%d,2T=%d): rel diff %.3e\n",
                  channels[c][0], channels[c][2], err);
      CHECK(err < 1e-12);
      CHECK(n == 4);
    }
  }

  // 3. Singlet pair weights and the equal-strength SU(4) reduction:
  //    e^T V^st e = (1/2) F_i F_j C_SU4 on the SU(4)-singlet internal state
  //    for each S-wave channel; equal blocks reduce to C_SU4; the partner
  //    ([21] x [21]) components are nonzero (the weights are not universal).
  {
    const NNTable table = manufacturedTable(gSmall, -4.0, -2.5);
    NNTable equal = table;
    equal.s3s1 = equal.s1s0;
    for (int particles : {3, 4}) {
      const int twoS = particles == 3 ? 1 : 0;
      const int twoT = particles == 3 ? 1 : 0;
      const Basis basis = makeBasis(
          particles, particles == 3 ? kTritonWidths : kAlphaWidths, 2);
      const SpinIsospinSpace space = spinIsospinSpace(particles, twoS, twoT);
      const int dim = space.dim, n = basis.shapes;
      const ExplicitSectorMatrices m =
          buildExplicitSectorMatrices(particles, basis, twoS, twoT, 0);
      const std::vector<double> e = singletVector(particles, twoS, twoT);
      CHECK(dim == 4);
      CHECK((int)m.overlap.size() == dim * n * dim * n);
      auto checkProj = [&](const std::vector<double> &v,
                           const std::vector<double> &su4, double weight,
                           const char *what) {
        const std::vector<double> p = restrictToSinglet(v, e, dim, n);
        double err = 0.0, scale = 0.0;
        for (int i = 0; i < n; ++i)
          for (int j = 0; j < n; ++j) {
            const double want =
                weight * primitiveScale(basis, i, j) * su4[(size_t)i * n + j];
            scale = std::max(scale, std::fabs(want));
            err = std::max(err, std::fabs(p[(size_t)i * n + j] - want));
          }
        std::printf("  A=%d %s singlet projection err %.3e (scale %.3e)\n",
                    particles, what, err, scale);
        CHECK(err <= 1e-10 * std::max(scale, 1e-30));
      };
      const std::vector<double> v1 =
          momentumExplicitPairOperator(particles, basis, space, table,
                                       {{&table.s1s0, 0, 0, 1, 1.0, &table}});
      const std::vector<double> v3 =
          momentumExplicitPairOperator(particles, basis, space, table,
                                       {{&table.s3s1, 0, 1, 0, 1.0, &table}});
      checkProj(v1,
                momentumPairOperator(particles, basis, table, NNBlock::S1S0),
                0.5, "1S0");
      checkProj(v3,
                momentumPairOperator(particles, basis, table, NNBlock::S3S1),
                0.5, "3S1");
      // Pair weights are not the universal 1/2 off the singlet: find a
      // direction orthogonal to e and check V^1S0 has nonzero partner
      // matrix elements.
      std::vector<double> ePerp((size_t)dim, 0.0);
      ePerp[0] = -e[1];
      ePerp[1] = e[0];
      const int N = dim * n;
      double partner = 0.0;
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          for (int a = 0; a < dim; ++a)
            for (int b = 0; b < dim; ++b)
              partner = std::max(
                  partner,
                  std::fabs(v1[(size_t)(dim * i + a) * N + (dim * j + b)] *
                            e[(size_t)b] * ePerp[(size_t)a]));
      std::printf("  A=%d 1S0 singlet-partner weight %.3e\n", particles,
                  partner);
      CHECK(partner > 1e-3);
      // Equal-strength reduction: V(1S0) + V(3S1) with equal blocks equals
      // the SU(4) contraction F_i F_j C_SU4 on the singlet.
      const std::vector<double> veq =
          momentumExplicitPairOperator(particles, basis, space, equal,
                                       {{&equal.s1s0, 0, 0, 1, 1.0, &equal},
                                        {&equal.s3s1, 0, 1, 0, 1.0, &equal}});
      checkProj(veq,
                momentumPairOperator(particles, basis, equal, NNBlock::S3S1),
                1.0, "equal-strength");
      // The other S-wave projector weights on the singlet are checked by
      // the position-space reference of test 4: identity (all four
      // channels) and sigma.sigma.
    }
  }

  // 4. Position-space reference (A=3, anisotropic spectator correlations):
  //    the local Gaussian table's partial-wave sum with the four (s,t)
  //    projectors reproduces the explicit position-space local slots
  //    (identity -> central, sigma.sigma -> spin).
  {
    const RadialGrid gRef = glTailGrid(64, 48, 12.0);
    const int lmax = 8;
    const NNTable local = localGaussianTable(gRef, 1.0, 1.0, lmax);
    const Basis basis = makeBasis(3, kTritonWidths, 2);
    const SpinIsospinSpace space = spinIsospinSpace(3, 1, 1);
    const ExplicitSectorMatrices m =
        buildExplicitSectorMatrices(3, basis, 1, 1, 0);
    struct ChannelWeight {
      int s, t;
      double identity, sigma;
    };
    // sigma.sigma = 2 P^s - 1 = -3 on s=0 pairs and +1 on s=1 pairs.
    const ChannelWeight channels[4] = {{0, 1, 1.0, -3.0},
                                       {1, 0, 1.0, 1.0},
                                       {0, 0, 1.0, -3.0},
                                       {1, 1, 1.0, 1.0}};
    std::vector<ExplicitPairTerm> idTerms, sigmaTerms;
    for (int l = 0; l <= lmax; ++l) {
      for (const ChannelWeight &c : channels) {
        idTerms.push_back(
            {&local.scalar[(size_t)l], l, c.s, c.t, c.identity, &local});
        sigmaTerms.push_back(
            {&local.scalar[(size_t)l], l, c.s, c.t, c.sigma, &local});
      }
    }
    const std::vector<double> vid =
        momentumExplicitPairOperator(3, basis, space, local, idTerms);
    const std::vector<double> vsig =
        momentumExplicitPairOperator(3, basis, space, local, sigmaTerms);
    const double errId = relDiff(vid, m.central);
    const double errSig = relDiff(vsig, m.spin);
    std::printf("  local Gaussian reference (lmax=%d): identity rel %.3e, "
                "sigma.sigma rel %.3e\n",
                lmax, errId, errSig);
    CHECK(errId < 1e-7);
    CHECK(errSig < 1e-7);
  }

  // 5. One-sided (pair-summed) assembly equals the explicit (A!)^2
  //    two-sided permutation sum.
  {
    const RadialGrid g = glTailGrid(12, 6, 8.0);
    const NNTable table = manufacturedTable(g, -3.1, -1.7);
    for (int particles : {3, 4}) {
      const int twoS = particles == 3 ? 1 : 0;
      const int twoT = particles == 3 ? 1 : 0;
      const int shapes = particles == 3 ? 2 : 1;
      const Basis basis = makeBasis(
          particles, particles == 3 ? kTritonWidths : kAlphaWidths, shapes);
      const SpinIsospinSpace space = spinIsospinSpace(particles, twoS, twoT);
      const std::vector<ExplicitPairTerm> terms = {
          {&table.s1s0, 0, 0, 1, 1.0, &table},
          {&table.s3s1, 0, 1, 0, 0.6, &table}};
      const std::vector<double> one =
          momentumExplicitPairOperator(particles, basis, space, table, terms);
      const std::vector<double> two =
          twoSidedOperator(particles, basis, space, table, terms);
      const double err = relDiff(one, two);
      std::printf("  A=%d one-sided vs two-sided: rel %.3e\n", particles, err);
      CHECK(err < 1e-12);
    }
  }

  // 6. Blocks adapter: explicitPairApply through blockMatrix equals
  //    C^T M C of the metric map, and the block is symmetric.
  {
    const NNTable table = manufacturedTable(gSmall, -4.0, -2.5);
    const Basis basis = makeBasis(3, kTritonWidths, 2);
    const SpinIsospinSpace space = spinIsospinSpace(3, 1, 1);
    const std::vector<ExplicitPairTerm> terms = {
        {&table.s1s0, 0, 0, 1, 1.0, &table},
        {&table.s3s1, 0, 1, 0, 1.0, &table}};
    const std::vector<double> M =
        momentumExplicitPairOperator(3, basis, space, table, terms);
    const int N = space.dim * basis.shapes;
    CHECK((int)M.size() == N * N);
    // Symmetry of the primitive matrix.
    double asym = 0.0;
    for (int r = 0; r < N; ++r)
      for (int c = 0; c < N; ++c)
        asym = std::max(asym,
                        std::fabs(M[(size_t)r * N + c] - M[(size_t)c * N + r]));
    CHECK(asym <= 1e-11 * std::max(maxAbs(M), 1e-30));
    const MetricMap map = explicitSectorMap(3, basis, 1, 1, 1e-8, 0, 0.0);
    const BlockMatrix block =
        blockMatrix(map, map, explicitPairApply(3, basis, space, table, terms));
    CHECK(block.rows == map.rank && block.cols == map.rank);
    // Direct C^T M C (map.C: inputShapes x rank, row-major).
    double err = 0.0, scale = 0.0;
    for (int r = 0; r < map.rank; ++r)
      for (int c = 0; c < map.rank; ++c) {
        double v = 0.0;
        for (int a = 0; a < N; ++a)
          for (int b = 0; b < N; ++b)
            v += map.C[(size_t)a * map.rank + r] * M[(size_t)a * N + b] *
                 map.C[(size_t)b * map.rank + c];
        scale = std::max(scale, std::fabs(v));
        err = std::max(err, std::fabs(block.at(r, c) - v));
      }
    std::printf("  Blocks adapter: rank %d, C^T M C err %.3e (scale %.3e)\n",
                map.rank, err, scale);
    CHECK(err <= 1e-9 * std::max(scale, 1e-30));
    const BlockMatrix adj = transposeBlock(block);
    double symErr = 0.0;
    for (int r = 0; r < map.rank; ++r)
      for (int c = 0; c < map.rank; ++c)
        symErr = std::max(symErr, std::fabs(adj.at(r, c) - block.at(r, c)));
    CHECK(symErr <= 1e-9 * std::max(scale, 1e-30));
  }

  // 7a. Projected level: the singlet-band restriction of the equal-strength
  //     explicit problem gives the SU(4)-path energies with the combined
  //     table s3s1 = (s1s0 + s3s1)/2.
  {
    const NNTable table = manufacturedTable(gSmall, -4.0, -2.5);
    NNTable combined = table;
    for (size_t z = 0; z < combined.s3s1.size(); ++z)
      combined.s3s1[z] = 0.5 * (table.s1s0[z] + table.s3s1[z]);
    const PhysConst pc;
    for (int particles : {3, 4}) {
      const int twoS = particles == 3 ? 1 : 0;
      const int twoT = particles == 3 ? 1 : 0;
      const Basis basis = makeBasis(
          particles, particles == 3 ? kTritonWidths : kAlphaWidths, 2);
      const SpinIsospinSpace space = spinIsospinSpace(particles, twoS, twoT);
      const int dim = space.dim, n = basis.shapes;
      const ExplicitSectorMatrices m =
          buildExplicitSectorMatrices(particles, basis, twoS, twoT, 0);
      const std::vector<double> veq =
          momentumExplicitPairOperator(particles, basis, space, table,
                                       {{&table.s1s0, 0, 0, 1, 1.0, &table},
                                        {&table.s3s1, 0, 1, 0, 1.0, &table}});
      const std::vector<double> h = explicitHamiltonian(m, veq, 0.0, pc);
      const std::vector<double> e = singletVector(particles, twoS, twoT);
      const std::vector<double> n00 = restrictToSinglet(m.overlap, e, dim, n);
      const std::vector<double> h00 = restrictToSinglet(h, e, dim, n);
      const DenseSolution ex = denseSolve(n00, h00, n, 1e-8);
      Interaction fsu4 = defaultInteraction("separable");
      fsu4.rangeFm = 1.0;
      fsu4.strengthMev = 0.0;
      fsu4.nn = std::make_shared<NNTable>(combined);
      const SolveResult su =
          solveNucleus(particles, {0.0}, fsu4, basis, 2, 1e-8, "0", 0.0);
      std::printf("  A=%d SU(4) path %.9f/%.9f vs explicit singlet %.9f/"
                  "%.9f\n",
                  particles, su.levels.at(0).energyMev,
                  su.levels.at(1).energyMev, ex.energies.at(0),
                  ex.energies.at(1));
      CHECK(ex.rank == n && su.rank == n);
      CHECK_CLOSE(ex.energies.at(0), su.levels.at(0).energyMev, 1e-9);
      CHECK_CLOSE(ex.energies.at(1), su.levels.at(1).energyMev, 1e-9);
    }
  }

  // 7b. Projected level: the explicit S-wave operator with 1S0/3S1 pair
  //     projectors reproduces the spin-local momentum path
  //     (momentumSpinLocalPotential) for A=3,4 with anisotropic widths.
  {
    const NNTable table = manufacturedTable(gSmall, -4.0, -2.5);
    const PhysConst pc;
    const Interaction spinBase = defaultInteraction("spin-local");
    for (int particles : {3, 4}) {
      const int twoS = particles == 3 ? 1 : 0;
      const int twoT = particles == 3 ? 1 : 0;
      const Basis spinBasis = makeBasis(
          particles, particles == 3 ? kTritonWidths : kAlphaWidths, 2);
      const double R = spinBase.rangeFm;
      Basis phys = spinBasis;
      for (double &b : phys.widths)
        b /= R * R;
      const SpinIsospinSpace space = spinIsospinSpace(particles, twoS, twoT);
      const ExplicitSectorMatrices m =
          buildExplicitSectorMatrices(particles, phys, twoS, twoT, 0);
      const std::vector<double> v =
          momentumExplicitPairOperator(particles, phys, space, table,
                                       {{&table.s1s0, 0, 0, 1, 1.0, &table},
                                        {&table.s3s1, 0, 1, 0, 1.0, &table}});
      using std::make_shared;
      Interaction force = spinBase;
      force.strengthMev = 0.0;
      force.spinMev = 0.0;
      force.nn = make_shared<NNTable>(table);
      for (double h0 : {0.0, 5.0}) {
        const std::vector<double> h = explicitHamiltonian(m, v, h0, pc);
        const int N = m.internalDim * m.shapes;
        const DenseSolution ex = denseSolve(m.overlap, h, N, 2e-8);
        const SolveResult sl =
            solveNucleus(particles, {h0}, force, spinBasis, 3, 1e-8, "0", 2e-8);
        std::printf("  A=%d h0=%g spin-local %.9f/%.9f/%.9f vs explicit "
                    "%.9f/%.9f/%.9f (rank %d/%d)\n",
                    particles, h0, sl.levels.at(0).energyMev,
                    sl.levels.at(1).energyMev, sl.levels.at(2).energyMev,
                    ex.energies.at(0), ex.energies.at(1), ex.energies.at(2),
                    sl.rank, ex.rank);
        CHECK(sl.rank == ex.rank);
        for (int lv = 0; lv < 3; ++lv)
          CHECK_CLOSE(sl.levels.at(lv).energyMev, ex.energies.at(lv), 1e-8);
      }
    }
  }

  // 8. Physics smoke (native-only numbers, printed): S-wave-only triton and
  //    alpha energies with the committed producer table mmwly_600_lo and
  //    with the analytic power-2 OPE table. References in tests 2-7 are
  //    manufactured; only this smoke uses the producer table. The S-wave
  //    part of the LO table does not bind the deuteron (the full 3S1-3D1
  //    deuteron is bound at -2.2325 MeV, TestEftOperators), so the S-wave
  //    triton and alpha are unbound too; the analytic OPE alone is
  //    repulsive in the S-wave channels.
  {
    const PhysConst pc;
    auto smokeBasis = [](int particles) {
      const int d = particles - 1;
      const double ladder[] = {0.02, 0.04, 0.08, 0.16, 0.32, 0.64, 1.28, 2.56};
      std::vector<std::vector<double>> widths;
      for (double b : ladder) {
        std::vector<double> w((size_t)d * d, 0.0);
        for (int a = 0; a < d; ++a)
          w[(size_t)a * d + a] = b * (a == d - 1 ? 1.3 : 0.8);
        widths.push_back(w);
      }
      return widths;
    };
    const std::string path = (std::filesystem::path(GAUSSCODE_SOURCE_DIR) /
                              "cpp/tests/fixtures/nn/mmwly_600_lo.txt")
                                 .string();
    const NNTable mmwly = readNNTable(path);
    // S-wave-only deuteron with the same table (l=0 states only).
    {
      std::vector<PairOrbitalState> states;
      for (double b :
           {0.01, 0.02, 0.04, 0.08, 0.16, 0.32, 0.64, 1.28, 2.56, 5.12}) {
        states.push_back({b, 0});
      }
      const double e10 = solvePairOrbital(states, mmwly, 0, 0, 2, 0.0, 1, 1e-8)
                             .at(0)
                             .energyMev;
      const double e30 = solvePairOrbital(states, mmwly, 2, 2, 0, 0.0, 1, 1e-8)
                             .at(0)
                             .energyMev;
      std::printf("  smoke mmwly_600_lo: S-wave-only deuteron 1S0 %.6f MeV, "
                  "3S1 %.6f MeV (unbound without the 3S1-3D1 tensor)\n",
                  e10, e30);
      CHECK(std::isfinite(e10) && std::isfinite(e30));
      CHECK(e10 > 0.0 && e30 > 0.0);
    }
    // Analytic static OPE with the standard Gaussian regulator (power 2).
    const EftRegulator reg{600.0, 2, 197.3269804};
    const RadialGrid opeGrid = glTailGrid(12, 6, reg.lambdaFm());
    const NNTable ope =
        eftOpeTable(opeGrid, EftOpeConstants{}, reg, EftOpePart::Both, 8);
    const std::pair<const NNTable *, const char *> tables[2] = {
        {&mmwly, "mmwly_600_lo"}, {&ope, "analytic-OPE-power2"}};
    double energy[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
    for (int it = 0; it < 2; ++it) {
      const NNTable &table = *tables[it].first;
      const int particlesList[2] = {3, 4};
      for (int idx = 0; idx < 2; ++idx) {
        const int particles = particlesList[idx];
        const int twoS = particles == 3 ? 1 : 0;
        const int twoT = particles == 3 ? 1 : 0;
        const Basis basis = makeBasis(particles, smokeBasis(particles), 8);
        const SpinIsospinSpace space = spinIsospinSpace(particles, twoS, twoT);
        const ExplicitSectorMatrices m =
            buildExplicitSectorMatrices(particles, basis, twoS, twoT, 0);
        const std::vector<double> v =
            momentumExplicitPairOperator(particles, basis, space, table,
                                         {{&table.s1s0, 0, 0, 1, 1.0, &table},
                                          {&table.s3s1, 0, 1, 0, 1.0, &table}});
        const std::vector<double> h = explicitHamiltonian(m, v, 0.0, pc);
        const DenseSolution ex =
            denseSolve(m.overlap, h, m.internalDim * m.shapes, 1e-8);
        energy[it][idx] = ex.energies.empty() ? 0.0 : ex.energies.at(0);
      }
      std::printf("  smoke %s: S-wave-only triton %.6f MeV, alpha %.6f MeV\n",
                  tables[it].second, energy[it][0], energy[it][1]);
      CHECK(std::isfinite(energy[it][0]) && std::isfinite(energy[it][1]));
      CHECK(energy[it][0] > 0.0 && energy[it][1] > 0.0);
    }
    // The attractive contacts lower both nuclei relative to OPE alone, and
    // the repulsive OPE energy grows with the pair count.
    CHECK(energy[0][0] < energy[1][0]);
    CHECK(energy[0][1] < energy[1][1]);
    CHECK(energy[1][1] > energy[1][0]);
  }
  return gausscode_test::finish("TestExplicitMomentum");
}
