// P5-2 many-body L=0 matrix elements of momentum-space pair operators in the
// explicit (S,T) sectors: pair spin-isospin projectors, signed permutation
// action and the normalized pair spectral kernel (CG_FewBody
// [eq:sector-momentum], [eq:singlet-pair-weights]).
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <lapacke.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <unistd.h>

#include "gausscode/Blocks.h"
#include "gausscode/DWave.h"
#include "gausscode/EftOperators.h"
#include "gausscode/ExplicitMomentum.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/ExplicitTensor.h"
#include "gausscode/Geometry.h"
#include "gausscode/Interaction.h"
#include "gausscode/L2Coupled.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Momentum.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Projector.h"
#include "gausscode/Sector.h"
#include "gausscode/Solver.h"
#include "gausscode/SpinLocal.h"
#include "gausscode/Symmetry.h"

#include "gausscode/extended/TableKernels.h"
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

// Independent small-basis reference for the R60 A=3 component-0 D3D1
// operator: the spectral Wick polynomial and spin-angular kernel are
// integrated directly over the two pair-direction spheres with an
// independent Gauss-Legendre x uniform-phi quadrature (no Bessel/Gaunt
// tables). Only the fully spin-polarized S=3/2 sector at T=1/2 is used, so
// the pair spin m_s=+1 projector is the identity and the spin-isospin
// block is the public pair projector times the signed permutation matrix.
std::complex<double> quadY2(int m, const double *u) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  const std::complex<double> up(u[0], u[1]);
  const std::complex<double> um(u[0], -u[1]);
  if (m == 0)
    return std::complex<double>(
        std::sqrt(5.0 / (16.0 * kPi)) * (3.0 * u[2] * u[2] - 1.0), 0.0);
  if (m == 1)
    return -std::sqrt(15.0 / (8.0 * kPi)) * u[2] * up;
  if (m == -1)
    return std::sqrt(15.0 / (8.0 * kPi)) * u[2] * um;
  if (m == 2)
    return std::sqrt(15.0 / (32.0 * kPi)) * up * up;
  return std::sqrt(15.0 / (32.0 * kPi)) * um * um;
}

void gaussLegendreNodes(int n, std::vector<double> &nodes,
                        std::vector<double> &weights) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  nodes.resize((size_t)n);
  weights.resize((size_t)n);
  for (int i = 0; i < n; ++i) {
    double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
    for (int iter = 0; iter < 100; ++iter) {
      double p1 = 1.0, p2 = 0.0;
      for (int j = 1; j <= n; ++j) {
        const double p3 = p2;
        p2 = p1;
        p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
      }
      const double dp = n * (z * p1 - p2) / (z * z - 1.0);
      const double zNew = z - p1 / dp;
      if (std::fabs(zNew - z) < 1e-15) {
        z = zNew;
        break;
      }
      z = zNew;
    }
    double p1 = 1.0, p2 = 0.0;
    for (int j = 1; j <= n; ++j) {
      const double p3 = p2;
      p2 = p1;
      p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
    }
    const double dp = n * (z * p1 - p2) / (z * z - 1.0);
    nodes[(size_t)i] = z;
    weights[(size_t)i] = 2.0 / ((1.0 - z * z) * dp * dp);
  }
}

struct QuadNode {
  double n[3];
  double w;
  std::complex<double> y2[3]; // m = -2,-1,0 (m_s=+1 keeps only these)
};

void pairFrame2(const double *B, const double *F, double &a, double &b,
                double &C) {
  double Bf[4] = {};
  for (int r = 0; r < 2; ++r)
    for (int c = 0; c < 2; ++c) {
      double s = 0.0;
      for (int p = 0; p < 2; ++p)
        for (int q = 0; q < 2; ++q)
          s += F[r * 2 + p] * B[p * 2 + q] * F[c * 2 + q];
      Bf[r * 2 + c] = s;
    }
  a = Bf[3];
  b = Bf[1];
  C = Bf[0];
}

void pairFrameDir2(const double *u, const double *F, double &uz, double &us) {
  double uf[2] = {};
  for (int r = 0; r < 2; ++r)
    for (int p = 0; p < 2; ++p)
      uf[r] += F[r * 2 + p] * u[p];
  uz = uf[0];
  us = uf[1];
}

std::vector<std::complex<double>>
directD3D1A3Quadrature(const Basis &basis, const SpinIsospinSpace &space,
                       const NNTable &table, const std::vector<double> &block,
                       int nCos, int nPhi, int braComponent = 0,
                       int ketComponent = 0) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  const int A = 3, d = 2, dim = space.dim, np = table.size();
  const double *B = &basis.widths[0];
  const double *u = &basis.directions[0];
  const double detB = B[0] * B[3] - B[1] * B[2];
  const double invB[4] = {B[3] / detB, -B[1] / detB, -B[2] / detB, B[0] / detB};
  const double qshape = 0.5 * (u[0] * invB[0] * u[0] + u[0] * invB[1] * u[1] +
                               u[1] * invB[2] * u[0] + u[1] * invB[3] * u[1]);
  const double shapeScale = std::sqrt(4.0 * kPi / 15.0) / qshape;
  const Geometry geo(A);
  const auto &frames = geo.frames();
  const auto &jac = geo.jacobiT();
  const int npair = geo.nPairs();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const CartesianWeight wBra = solidHarmonicWeight(braComponent);
  const CartesianWeight wKet = solidHarmonicWeight(ketComponent);
  double wB[9], wK[9], W[9] = {};
  for (int z = 0; z < 9; ++z) {
    wB[z] = wBra[(size_t)z];
    wK[z] = wKet[(size_t)z];
  }
  double tr = 0.0;
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 3; ++b) {
      tr += wB[a * 3 + b] * wK[b * 3 + a];
      for (int c = 0; c < 3; ++c)
        W[a * 3 + b] += wB[a * 3 + c] * wK[c * 3 + b];
    }

  // Independent pair-direction quadrature.
  std::vector<double> x, wx;
  gaussLegendreNodes(nCos, x, wx);
  std::vector<QuadNode> nodes;
  for (int ix = 0; ix < nCos; ++ix) {
    const double s =
        std::sqrt(std::max(0.0, 1.0 - x[(size_t)ix] * x[(size_t)ix]));
    for (int ip = 0; ip < nPhi; ++ip) {
      const double phi = 2.0 * kPi * ip / nPhi;
      QuadNode nd;
      nd.n[0] = s * std::cos(phi);
      nd.n[1] = s * std::sin(phi);
      nd.n[2] = x[(size_t)ix];
      nd.w = wx[(size_t)ix] * (2.0 * kPi / nPhi);
      nd.y2[0] = quadY2(-2, nd.n);
      nd.y2[1] = quadY2(-1, nd.n);
      nd.y2[2] = quadY2(0, nd.n);
      nodes.push_back(nd);
    }
  }
  double cg2[3] = {};
  for (int k = 0; k < 3; ++k) {
    const int ml = -2 + k;
    const double cg = clebschGordan(4, 2, 2 * ml, 2, 2, 2 * (ml + 1));
    cg2[k] = cg * cg;
  }

  const int nN = (int)nodes.size();
  std::vector<double> ndot((size_t)nN * nN);
  for (int i = 0; i < nN; ++i)
    for (int j = 0; j < nN; ++j)
      ndot[(size_t)i * nN + j] = nodes[(size_t)i].n[0] * nodes[(size_t)j].n[0] +
                                 nodes[(size_t)i].n[1] * nodes[(size_t)j].n[1] +
                                 nodes[(size_t)i].n[2] * nodes[(size_t)j].n[2];
  const int N = dim; // one shape
  std::vector<std::complex<double>> out((size_t)N * N,
                                        std::complex<double>(0.0, 0.0));
  auto multiply2 = [&](const std::vector<double> &X,
                       const std::vector<double> &Y) {
    std::vector<double> r((size_t)dim * dim, 0.0);
    for (int a = 0; a < dim; ++a)
      for (int b = 0; b < dim; ++b) {
        double s = 0.0;
        for (int c = 0; c < dim; ++c)
          s += X[(size_t)a * dim + c] * Y[(size_t)c * dim + b];
        r[(size_t)a * dim + b] = s;
      }
    return r;
  };
  for (int q = 0; q < nperm; ++q) {
    double O[4] = {};
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b) {
        double s = 0.0;
        for (int t = 0; t < A; ++t)
          s += jac[(size_t)sw.labels[q][(size_t)t] * d + a] *
               jac[(size_t)t * d + b];
        O[a * 2 + b] = s;
      }
    double Brot[4] = {}, OB[4] = {};
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b)
        for (int c = 0; c < 2; ++c)
          OB[a * 2 + b] += O[a * 2 + c] * B[c * 2 + b];
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b)
        for (int c = 0; c < 2; ++c)
          Brot[a * 2 + b] += OB[a * 2 + c] * O[b * 2 + c];
    double urot[2] = {};
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b)
        urot[a] += O[a * 2 + b] * u[b];
    const std::vector<double> permMat =
        space.permutationMatrix(sw.labels[q], true);
    const double pairNorm =
        std::pow(std::pow(2.0, 2) * std::sqrt(detB * detB), 1.5) * shapeScale *
        shapeScale;
    for (int k = 0; k < npair; ++k) {
      const double *F = &frames[(size_t)k * d * d];
      double ai = 0.0, aj = 0.0, bi = 0.0, bj = 0.0, Ci = 0.0, Cj = 0.0;
      pairFrame2(B, F, ai, bi, Ci);
      pairFrame2(Brot, F, aj, bj, Cj);
      double uzi = 0.0, usi = 0.0, uzj = 0.0, usj = 0.0;
      pairFrameDir2(u, F, uzi, usi);
      pairFrameDir2(urot, F, uzj, usj);
      const double Cri = Ci - bi * bi / ai;
      const double Crj = Cj - bj * bj / aj;
      const double Nm = Cri + Crj;
      const double xi = bi / Nm, xj = bj / Nm;
      const double rhoi = usi / ai, rhoj = usj / aj;
      const double wi = uzi - rhoi * bi, wj = uzj - rhoj * bj;
      const double xwj = wj / Nm;
      const double betaI = xi / ai, betaJ = xj / aj;
      const double alphaII = wi * betaI, alphaIJ = wi * betaJ;
      const double alphaJJ = wj * betaJ, alphaJI = wj * betaI;
      const double cov = wi * xwj;
      const double coefAi = alphaIJ;
      const double coefBi = rhoi - alphaII;
      const double coefAj = alphaJJ - rhoj;
      const double coefBj = -alphaJI;
      const double bMbI = bi * xi, bMbJ = bj * xj, bMbIJ = bj * xi;
      const double aEff = 1.0 / ai + bMbI / (ai * ai);
      const double bEff = 1.0 / aj + bMbJ / (aj * aj);
      const double cEff = 2.0 * bMbIJ / (aj * ai);
      const double norm =
          pairNorm * std::pow(kPi, -1.5) * std::pow(ai * aj * Nm, -1.5);
      std::complex<double> spatial(0.0, 0.0);
      const double sqrt2 = std::sqrt(2.0);
      for (int a = 0; a < np; ++a) {
        const double pp = table.p[a];
        const double wda = table.w[a] * pp * pp;
        for (int b = 0; b < np; ++b) {
          const double p = table.p[b];
          const double wdb = table.w[b] * p * p;
          const double UI1 = coefAi * sqrt2 * p;
          const double UI2 = coefBi * sqrt2 * pp;
          const double UJ1 = coefAj * sqrt2 * p;
          const double UJ2 = coefBj * sqrt2 * pp;
          const double xval = cEff * pp * p;
          std::complex<double> ang(0.0, 0.0);
          for (int in = 0; in < nN; ++in) {
            const QuadNode &nb = nodes[(size_t)in];
            for (int jn = 0; jn < nN; ++jn) {
              const QuadNode &nk = nodes[(size_t)jn];
              auto quadForm = [](const double M[9], const double *x,
                                 const double *y) {
                double s = 0.0;
                for (int a = 0; a < 3; ++a)
                  for (int b = 0; b < 3; ++b)
                    s += x[a] * M[a * 3 + b] * y[b];
                return s;
              };
              const double zbi = quadForm(wB, nb.n, nb.n);
              const double zbiK = quadForm(wB, nk.n, nk.n);
              const double mi = quadForm(wB, nb.n, nk.n);
              const double zbj = quadForm(wK, nb.n, nb.n);
              const double zbjK = quadForm(wK, nk.n, nk.n);
              const double mj = quadForm(wK, nb.n, nk.n);
              const double Qi =
                  UI1 * UI1 * zbiK + 2.0 * UI1 * UI2 * mi + UI2 * UI2 * zbi;
              const double Qj =
                  UJ1 * UJ1 * zbjK + 2.0 * UJ1 * UJ2 * mj + UJ2 * UJ2 * zbj;
              double Vi[3], Vj[3];
              for (int c = 0; c < 3; ++c) {
                Vi[c] = UI1 * nk.n[c] + UI2 * nb.n[c];
                Vj[c] = UJ1 * nk.n[c] + UJ2 * nb.n[c];
              }
              double ViWj = 0.0;
              for (int c = 0; c < 3; ++c)
                for (int d = 0; d < 3; ++d)
                  ViWj += Vi[c] * W[c * 3 + d] * Vj[d];
              const double Ptot =
                  Qi * Qj - 4.0 * cov * ViWj + 2.0 * cov * cov * tr;
              std::complex<double> M(0.0, 0.0);
              for (int c = 0; c < 3; ++c)
                M += cg2[c] * nb.y2[c] * std::conj(nk.y2[c]);
              const double ex =
                  (xval == 0.0) ? 1.0
                                : std::exp(xval * ndot[(size_t)in * nN + jn]);
              ang += nb.w * nk.w * ex * Ptot * M;
            }
          }
          spatial += wda * wdb * block[(size_t)a * np + b] * norm *
                     std::exp(-aEff * pp * pp - bEff * p * p) * ang;
        }
      }
      const std::vector<double> pairProj = space.pairProjector(k, 1, 0);
      const std::vector<double> blocks = multiply2(pairProj, permMat);
      const std::complex<double> coeff = sw.weights[(size_t)q] * spatial;
      for (int z = 0; z < dim * dim; ++z)
        out[(size_t)z] += coeff * blocks[(size_t)z];
    }
  }
  return out;
}

// R270 consistency check (not an independent normalization reference): a
// one-shape A=3 direct double-sphere quadrature for the linear-primitive
// diagonal S-wave pair operator. The pair-frame source polynomial is built
// from the inverse-width blocks and integrated over the two pair-direction
// spheres without the Gaunt/Bessel reduction. It encodes the same corrected
// 2(mean products)+contraction moment and 3/(4 pi) harmonic factor as the
// production kernel; the independent guards are the A=3/4 analytic separable
// parity test in section 2b2 and the position-space reference in
// checkIndependentPositionReference (including the P/F channel).
std::vector<double> directLinearS0A3Quadrature(const Basis &basis,
                                               const SpinIsospinSpace &space,
                                               const NNTable &table,
                                               const std::vector<double> &block,
                                               int nCos, int nPhi) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  const int A = 3, d = 2, dim = space.dim, np = table.size();
  const double *B = &basis.widths[0];
  const double *u = &basis.directions[0];
  const double detB = B[0] * B[3] - B[1] * B[2];
  const double invB[4] = {B[3] / detB, -B[1] / detB, -B[2] / detB, B[0] / detB};
  const double qshape = 0.5 * (u[0] * invB[0] * u[0] + u[0] * invB[1] * u[1] +
                               u[1] * invB[2] * u[0] + u[1] * invB[3] * u[1]);
  const double shapeScale = std::sqrt(4.0 * kPi / 3.0) / std::sqrt(qshape);
  const double overall = 3.0 / (4.0 * kPi);
  const Geometry geo(A);
  const auto &frames = geo.frames();
  const auto &jac = geo.jacobiT();
  const int npair = geo.nPairs();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();

  std::vector<double> x, wx;
  gaussLegendreNodes(nCos, x, wx);
  std::vector<QuadNode> nodes;
  nodes.reserve((size_t)(nCos * nPhi));
  for (int ix = 0; ix < nCos; ++ix) {
    const double s =
        std::sqrt(std::max(0.0, 1.0 - x[(size_t)ix] * x[(size_t)ix]));
    for (int ip = 0; ip < nPhi; ++ip) {
      const double phi = 2.0 * kPi * ip / nPhi;
      QuadNode nd;
      nd.n[0] = s * std::cos(phi);
      nd.n[1] = s * std::sin(phi);
      nd.n[2] = x[(size_t)ix];
      nd.w = wx[(size_t)ix] * (2.0 * kPi / nPhi);
      nodes.push_back(nd);
    }
  }
  const int nN = (int)nodes.size();
  std::vector<double> ndot((size_t)nN * nN);
  for (int in = 0; in < nN; ++in)
    for (int jn = 0; jn < nN; ++jn)
      ndot[(size_t)in * nN + jn] =
          nodes[(size_t)in].n[0] * nodes[(size_t)jn].n[0] +
          nodes[(size_t)in].n[1] * nodes[(size_t)jn].n[1] +
          nodes[(size_t)in].n[2] * nodes[(size_t)jn].n[2];

  auto multiplyMat = [&](const std::vector<double> &X,
                         const std::vector<double> &Y) {
    std::vector<double> r((size_t)dim * dim, 0.0);
    for (int a = 0; a < dim; ++a)
      for (int b = 0; b < dim; ++b) {
        double s = 0.0;
        for (int c = 0; c < dim; ++c)
          s += X[(size_t)a * dim + c] * Y[(size_t)c * dim + b];
        r[(size_t)a * dim + b] = s;
      }
    return r;
  };
  auto frameBlocks = [&](const double inv[4], const double *F, double &a,
                         double &b, double &C) {
    double Q[4] = {};
    for (int r = 0; r < 2; ++r)
      for (int c = 0; c < 2; ++c)
        for (int p = 0; p < 2; ++p)
          for (int q = 0; q < 2; ++q)
            Q[r * 2 + c] += F[r * 2 + p] * inv[p * 2 + q] * F[c * 2 + q];
    a = Q[3];
    b = Q[1];
    C = Q[0];
  };
  auto frameW = [&](const double inv[4], const double *dir, const double *F,
                    double *w) {
    double invu[2] = {};
    for (int r = 0; r < 2; ++r)
      for (int c = 0; c < 2; ++c)
        invu[r] += inv[r * 2 + c] * dir[c];
    for (int r = 0; r < 2; ++r)
      w[r] = F[r * 2] * invu[0] + F[r * 2 + 1] * invu[1];
  };

  std::vector<double> out((size_t)dim * dim, 0.0);
  for (int q = 0; q < nperm; ++q) {
    double O[4] = {};
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b) {
        double s = 0.0;
        for (int t = 0; t < A; ++t)
          s += jac[(size_t)sw.labels[q][(size_t)t] * d + a] *
               jac[(size_t)t * d + b];
        O[a * 2 + b] = s;
      }
    double Brot[4] = {}, OB[4] = {};
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b)
        for (int c = 0; c < 2; ++c)
          OB[a * 2 + b] += O[a * 2 + c] * B[c * 2 + b];
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b)
        for (int c = 0; c < 2; ++c)
          Brot[a * 2 + b] += OB[a * 2 + c] * O[b * 2 + c];
    const double detK = Brot[0] * Brot[3] - Brot[1] * Brot[2];
    const double invK[4] = {Brot[3] / detK, -Brot[1] / detK, -Brot[2] / detK,
                            Brot[0] / detK};
    double urot[2] = {};
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b)
        urot[a] += O[a * 2 + b] * u[b];
    const std::vector<double> permMat =
        space.permutationMatrix(sw.labels[q], true);
    for (int k = 0; k < npair; ++k) {
      const double *F = &frames[(size_t)k * d * d];
      double ai = 0.0, aj = 0.0, bi = 0.0, bj = 0.0, Ci = 0.0, Cj = 0.0;
      frameBlocks(invB, F, ai, bi, Ci);
      frameBlocks(invK, F, aj, bj, Cj);
      (void)ai;
      (void)aj;
      const double Nm = Ci + Cj;
      const double xi = bi / Nm, xj = bj / Nm;
      double wi[2] = {}, wj[2] = {};
      frameW(invB, u, F, wi);
      frameW(invK, urot, F, wj);
      const double ownI = wi[1] - wi[0] * xi;
      const double otherI = -wi[0] * xj;
      const double ownJ = wj[1] - wj[0] * xj;
      const double otherJ = -wj[0] * xi;
      const double coeffPP = ownI * otherJ;
      const double coeffCross = ownI * ownJ + otherI * otherJ;
      const double coeffQQ = otherI * ownJ;
      const double contraction = wi[0] * wj[0] / Nm;
      const SpectralKernel sk = pairSpectralKernel(B, Brot, 2, F, true);
      double spatial = 0.0;
      for (int a = 0; a < np; ++a) {
        const double pp = table.p[(size_t)a];
        const double wda = table.w[(size_t)a] * pp * pp;
        for (int b = 0; b < np; ++b) {
          const double p = table.p[(size_t)b];
          const double wdb = table.w[(size_t)b] * p * p;
          const double xval = sk.c * pp * p;
          double ang = 0.0;
          for (int in = 0; in < nN; ++in) {
            const QuadNode &nb = nodes[(size_t)in];
            for (int jn = 0; jn < nN; ++jn) {
              const QuadNode &nk = nodes[(size_t)jn];
              const double npx = nb.n[0], nx = nk.n[0];
              const double S = 2.0 * (coeffPP * pp * pp * npx * npx +
                                      coeffCross * pp * p * npx * nx +
                                      coeffQQ * p * p * nx * nx) +
                               contraction;
              const double ex =
                  xval == 0.0 ? 1.0
                              : std::exp(xval * ndot[(size_t)in * nN + jn]);
              ang += nb.w * nk.w * ex * S;
            }
          }
          spatial += wda * wdb * block[(size_t)a * np + b] * sk.norm *
                     std::exp(-sk.a * pp * pp - sk.b * p * p) *
                     (ang / (4.0 * kPi));
        }
      }
      spatial *= shapeScale * shapeScale * overall;
      const std::vector<double> pairProj = space.pairProjector(k, 0, 1);
      const std::vector<double> blocks = multiplyMat(pairProj, permMat);
      const double coeff = sw.weights[(size_t)q] * spatial;
      for (int z = 0; z < dim * dim; ++z)
        out[(size_t)z] += coeff * blocks[(size_t)z];
    }
  }
  return out;
}

// Standard complex spherical harmonics, same convention as the production
// projection cache, for the independent direct quadrature checks.
std::complex<double> quadHarmonicY(int l, int m, const double *u) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  if (l < 0 || l > 8 || std::abs(m) > l)
    throw std::invalid_argument("quadHarmonicY: unsupported l or m");
  if (l == 0)
    return {1.0 / std::sqrt(4.0 * kPi), 0.0};
  if (l <= 2) {
    const std::complex<double> up(u[0], u[1]);
    const std::complex<double> um(u[0], -u[1]);
    if (l == 1) {
      if (m == 0)
        return {std::sqrt(3.0 / (4.0 * kPi)) * u[2], 0.0};
      if (m == 1)
        return -std::sqrt(3.0 / (8.0 * kPi)) * up;
      return std::sqrt(3.0 / (8.0 * kPi)) * um;
    }
    if (m == 0)
      return {std::sqrt(5.0 / (16.0 * kPi)) * (3.0 * u[2] * u[2] - 1.0), 0.0};
    if (m == 1)
      return -std::sqrt(15.0 / (8.0 * kPi)) * u[2] * up;
    if (m == -1)
      return std::sqrt(15.0 / (8.0 * kPi)) * u[2] * um;
    if (m == 2)
      return std::sqrt(15.0 / (32.0 * kPi)) * up * up;
    return std::sqrt(15.0 / (32.0 * kPi)) * um * um;
  }
  const double z = std::max(-1.0, std::min(1.0, u[2]));
  const double st = std::sqrt(std::max(0.0, 1.0 - z * z));
  const int am = std::abs(m);
  double pmm = 1.0;
  for (int k = 1; k <= am; ++k)
    pmm *= -(2.0 * k - 1.0) * st;
  double plm = pmm;
  if (l != am) {
    double prev = pmm;
    double cur = z * (2.0 * am + 1.0) * pmm;
    for (int ll = am + 2; ll <= l; ++ll) {
      const double next =
          ((2.0 * ll - 1.0) * z * cur - (ll + am - 1.0) * prev) /
          (double)(ll - am);
      prev = cur;
      cur = next;
    }
    plm = cur;
  }
  double fact = 1.0;
  for (int k = l - am + 1; k <= l + am; ++k)
    fact /= (double)k;
  const double amp = std::sqrt((2.0 * l + 1.0) / (4.0 * kPi) * fact) * plm;
  const double phi = std::atan2(u[1], u[0]);
  const std::complex<double> pos(amp * std::cos(am * phi),
                                 amp * std::sin(am * phi));
  return m < 0 ? (am % 2 ? -std::conj(pos) : std::conj(pos)) : pos;
}

void pairFrameInverse2(const double B[4], const double *F, double &a, double &b,
                       double &C) {
  const double det = B[0] * B[3] - B[1] * B[2];
  const double inv[4] = {B[3] / det, -B[1] / det, -B[2] / det, B[0] / det};
  double Q[4] = {};
  for (int r = 0; r < 2; ++r)
    for (int c = 0; c < 2; ++c)
      for (int p = 0; p < 2; ++p)
        for (int q = 0; q < 2; ++q)
          Q[r * 2 + c] += F[r * 2 + p] * inv[p * 2 + q] * F[c * 2 + q];
  a = Q[3];
  b = Q[1];
  C = Q[0];
}

// R270 consistency check (not an independent normalization reference) for
// generic quadratic and linear-linear A=3 pair-wave kernels. Linear mode uses
// the same corrected 2(mean products)+contraction moment and 3/(4 pi)
// harmonic factor as production; independent coverage is the A=3/4 analytic
// separable parity test (section 2b2) and the position-space reference in
// checkIndependentPositionReference (including the lp=1,l=3 P/F channel).
std::vector<double>
directPairWaveA3Quadrature(const Basis &basis, const SpinIsospinSpace &braSpace,
                           const SpinIsospinSpace &ketSpace,
                           const NNTable &table, const ExplicitTensorTerm &term,
                           int component, bool linearMode, int nCos, int nPhi) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  const int A = 3, d = 2, dimB = braSpace.dim, dimK = ketSpace.dim;
  const int np = table.size();
  const double *B = &basis.widths[0];
  const double *u = &basis.directions[0];
  const double detB = B[0] * B[3] - B[1] * B[2];
  const double invB[4] = {B[3] / detB, -B[1] / detB, -B[2] / detB, B[0] / detB};
  double qshape = 0.0;
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b)
      qshape += 0.5 * u[a] * invB[a * d + b] * u[b];
  const double shapeScale = linearMode
                                ? std::sqrt(4.0 * kPi / 3.0) / std::sqrt(qshape)
                                : std::sqrt(4.0 * kPi / 15.0) / qshape;
  const double overall = linearMode ? 3.0 / (4.0 * kPi) : 2.0;
  const std::complex<double> phase =
      (!linearMode && (component == 2 || component == 4))
          ? std::complex<double>(0.0, 1.0)
          : std::complex<double>(1.0, 0.0);
  const Geometry geo(A);
  const auto &frames = geo.frames();
  const auto &jac = geo.jacobiT();
  const int npair = geo.nPairs();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const CartesianWeight wComp = solidHarmonicWeight(component);

  std::vector<double> x, wx;
  gaussLegendreNodes(nCos, x, wx);
  std::vector<QuadNode> nodes;
  for (int ix = 0; ix < nCos; ++ix) {
    const double st =
        std::sqrt(std::max(0.0, 1.0 - x[(size_t)ix] * x[(size_t)ix]));
    for (int ip = 0; ip < nPhi; ++ip) {
      const double phi = 2.0 * kPi * ip / nPhi;
      QuadNode nd;
      nd.n[0] = st * std::cos(phi);
      nd.n[1] = st * std::sin(phi);
      nd.n[2] = x[(size_t)ix];
      nd.w = wx[(size_t)ix] * (2.0 * kPi / nPhi);
      nodes.push_back(nd);
    }
  }
  const int nN = (int)nodes.size();
  const int lmax = std::max(term.lp, term.l);
  std::vector<std::vector<std::complex<double>>> Y((size_t)lmax + 1);
  for (int l = 0; l <= lmax; ++l) {
    Y[(size_t)l].assign((size_t)nN * (size_t)(2 * l + 1),
                        std::complex<double>(0.0, 0.0));
    for (int iq = 0; iq < nN; ++iq)
      for (int m = -l; m <= l; ++m)
        Y[(size_t)l][(size_t)iq * (size_t)(2 * l + 1) + (size_t)(m + l)] =
            quadHarmonicY(l, m, nodes[(size_t)iq].n);
  }
  auto yval = [&](int l, int m, int iq) -> std::complex<double> {
    return Y[(size_t)l][(size_t)iq * (size_t)(2 * l + 1) + (size_t)(m + l)];
  };
  const int spinCount = term.s == 0 ? 1 : 3;
  const int kSpinM[3] = {1, 0, -1};
  // Precompute the spherical-harmonic + CG angular kernel for each spin
  // transition: H_{mp,ms}(n',n) = sum CG CG Y_lp,m'(n') conj(Y_l,m(n)).
  std::vector<std::vector<std::complex<double>>> H(
      (size_t)spinCount * spinCount,
      std::vector<std::complex<double>>((size_t)nN * nN,
                                        std::complex<double>(0.0, 0.0)));
  for (int mp = 0; mp < spinCount; ++mp) {
    const int ma = term.s == 1 ? kSpinM[mp] : 0;
    for (int ms = 0; ms < spinCount; ++ms) {
      const int mb = term.s == 1 ? kSpinM[ms] : 0;
      auto &h = H[(size_t)(mp * spinCount + ms)];
      for (int mlp = -term.lp; mlp <= term.lp; ++mlp) {
        const int m = mlp + ma;
        if (std::abs(m) > term.j)
          continue;
        const double cgb = clebschGordan(2 * term.lp, 2 * term.s, 2 * mlp,
                                         2 * ma, 2 * term.j, 2 * m);
        if (cgb == 0.0)
          continue;
        for (int ml = -term.l; ml <= term.l; ++ml) {
          if (ml + mb != m)
            continue;
          const double cgk = clebschGordan(2 * term.l, 2 * term.s, 2 * ml,
                                           2 * mb, 2 * term.j, 2 * m);
          if (cgk == 0.0)
            continue;
          const double fac = cgb * cgk;
          for (int in = 0; in < nN; ++in) {
            const std::complex<double> yp = yval(term.lp, mlp, in);
            for (int jn = 0; jn < nN; ++jn)
              h[(size_t)in * nN + jn] +=
                  fac * yp * std::conj(yval(term.l, ml, jn));
          }
        }
      }
    }
  }

  auto multiplyMat = [&](const std::vector<double> &X,
                         const std::vector<double> &Yv) {
    std::vector<double> r((size_t)dimB * dimK, 0.0);
    for (int a = 0; a < dimB; ++a)
      for (int b = 0; b < dimK; ++b)
        for (int c = 0; c < dimK; ++c)
          r[(size_t)a * dimK + b] +=
              X[(size_t)a * dimK + c] * Yv[(size_t)c * dimK + b];
    return r;
  };
  std::vector<double> out((size_t)dimB * dimK, 0.0);
  for (int q = 0; q < nperm; ++q) {
    double O[4] = {};
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b)
        for (int t = 0; t < A; ++t)
          O[a * 2 + b] += jac[(size_t)sw.labels[q][(size_t)t] * d + a] *
                          jac[(size_t)t * d + b];
    double Brot[4] = {}, OB[4] = {};
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b)
        for (int c = 0; c < 2; ++c)
          OB[a * 2 + b] += O[a * 2 + c] * B[c * 2 + b];
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b)
        for (int c = 0; c < 2; ++c)
          Brot[a * 2 + b] += OB[a * 2 + c] * O[b * 2 + c];
    double urot[2] = {};
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b)
        urot[a] += O[a * 2 + b] * u[b];
    const double detK = Brot[0] * Brot[3] - Brot[1] * Brot[2];
    const double invK[4] = {Brot[3] / detK, -Brot[1] / detK, -Brot[2] / detK,
                            Brot[0] / detK};
    const std::vector<double> permMat =
        ketSpace.permutationMatrix(sw.labels[q], true);
    for (int k = 0; k < npair; ++k) {
      const double *F = &frames[(size_t)k * d * d];
      double ai = 0.0, aj = 0.0, bi = 0.0, bj = 0.0, Ci = 0.0, Cj = 0.0;
      pairFrameInverse2(B, F, ai, bi, Ci);
      pairFrameInverse2(Brot, F, aj, bj, Cj);
      (void)ai;
      (void)aj;
      const double Ninv = 1.0 / (Ci + Cj);
      double invu[2] = {}, invuK[2] = {}, wi[2] = {}, wj[2] = {};
      for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b) {
          invu[a] += invB[a * 2 + b] * u[b];
          invuK[a] += invK[a * 2 + b] * urot[b];
        }
      for (int r = 0; r < 2; ++r) {
        wi[r] = F[r * 2] * invu[0] + F[r * 2 + 1] * invu[1];
        wj[r] = F[r * 2] * invuK[0] + F[r * 2 + 1] * invuK[1];
      }
      double alphaBra = 0.0, alphaKet = 0.0;
      double coeffPP = 0.0, coeffCross = 0.0, coeffQQ = 0.0, contraction = 0.0;
      if (!linearMode) {
        alphaBra = -wj[0] * Ninv * bi;
        alphaKet = wj[1] - wj[0] * Ninv * bj;
      } else {
        const double ownI = wi[1] - wi[0] * Ninv * bi;
        const double otherI = -wi[0] * Ninv * bj;
        const double ownJ = wj[1] - wj[0] * Ninv * bj;
        const double otherJ = -wj[0] * Ninv * bi;
        coeffPP = ownI * otherJ;
        coeffCross = ownI * ownJ + otherI * otherJ;
        coeffQQ = otherI * ownJ;
        contraction = wi[0] * Ninv * wj[0];
      }
      const SpectralKernel sk = pairSpectralKernel(B, Brot, 2, F, true);
      for (int a = 0; a < np; ++a) {
        const double pp = table.p[(size_t)a];
        const double wda = table.w[(size_t)a] * pp * pp;
        for (int b = 0; b < np; ++b) {
          const double p = table.p[(size_t)b];
          const double wdb = table.w[(size_t)b] * p * p;
          const double vb = term.strength * (*term.block)[(size_t)a * np + b];
          if (vb == 0.0)
            continue;
          std::vector<std::complex<double>> spinAng(
              (size_t)spinCount * spinCount, std::complex<double>(0.0, 0.0));
          for (int in = 0; in < nN; ++in) {
            const QuadNode &nb = nodes[(size_t)in];
            for (int jn = 0; jn < nN; ++jn) {
              const QuadNode &nk = nodes[(size_t)jn];
              const double ndot =
                  nb.n[0] * nk.n[0] + nb.n[1] * nk.n[1] + nb.n[2] * nk.n[2];
              const double ex =
                  sk.c == 0.0 ? 1.0 : std::exp(sk.c * pp * p * ndot);
              double S = 0.0;
              if (!linearMode) {
                double v[3] = {};
                for (int c = 0; c < 3; ++c)
                  v[c] = alphaBra * pp * nb.n[c] + alphaKet * p * nk.n[c];
                for (int c1 = 0; c1 < 3; ++c1)
                  for (int c2 = 0; c2 < 3; ++c2)
                    S += wComp[(size_t)(c1 * 3 + c2)] * v[c1] * v[c2];
              } else {
                const double npc = nb.n[component];
                const double nkc = nk.n[component];
                S = 2.0 * (coeffPP * pp * pp * npc * npc +
                           coeffCross * pp * p * npc * nkc +
                           coeffQQ * p * p * nkc * nkc) +
                    contraction;
              }
              const double base = nb.w * nk.w * ex * S;
              const size_t z = (size_t)in * nN + jn;
              for (size_t si = 0; si < spinAng.size(); ++si)
                spinAng[si] += base * H[si][z];
            }
          }
          const double radial =
              sw.weights[(size_t)q] *
              (linearMode ? shapeScale * shapeScale : shapeScale) * overall *
              sk.norm * std::exp(-sk.a * pp * pp - sk.b * p * p) * wda * wdb *
              vb;
          for (int mp = 0; mp < spinCount; ++mp)
            for (int ms = 0; ms < spinCount; ++ms) {
              const size_t si = (size_t)(mp * spinCount + ms);
              const double val = radial * std::real(phase * spinAng[si]);
              if (val == 0.0)
                continue;
              const std::vector<double> T = spinIsospinPairSpinTransition(
                  braSpace, ketSpace, k, term.s, term.t, mp, ms);
              const std::vector<double> blk = multiplyMat(T, permMat);
              for (int ra = 0; ra < dimB; ++ra)
                for (int cb = 0; cb < dimK; ++cb)
                  out[(size_t)ra * dimK + cb] +=
                      val * blk[(size_t)ra * dimK + cb];
            }
        }
      }
    }
  }
  return out;
}

// Direct double-sphere reference for the general quadratic-quadratic pair-wave
// kernel, using the pair-frame polynomial P_total and direct angular
// integration (no monomial/Gaunt projection cache). Single basis shape.
std::vector<std::complex<double>> directPairWaveQuadraticQuadratic(
    int particles, const Basis &basis, const SpinIsospinSpace &braSpace,
    const SpinIsospinSpace &ketSpace, const NNTable &table,
    const ExplicitTensorTerm &term, int braComponent, int ketComponent,
    int nCos, int nPhi) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  const int A = particles, d = A - 1;
  const int dimB = braSpace.dim, dimK = ketSpace.dim;
  const int np = table.size();
  const double *B = &basis.widths[0];
  const double *u = &basis.directions[0];
  double invB[9] = {};
  double detB = B[0];
  if (d == 1) {
    invB[0] = 1.0 / B[0];
  } else {
    detB = inverseDeterminant(B, d, invB);
  }
  double qshape = 0.0;
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b)
      qshape += 0.5 * u[a] * invB[a * d + b] * u[b];
  const double shapeScale = std::sqrt(4.0 * kPi / 15.0) / qshape;
  const CartesianWeight wBra = solidHarmonicWeight(braComponent);
  const CartesianWeight wKet = solidHarmonicWeight(ketComponent);
  double W[9] = {};
  double trW = 0.0;
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 3; ++b) {
      double sum = 0.0;
      for (int c = 0; c < 3; ++c)
        sum += wBra[(size_t)(a * 3 + c)] * wKet[(size_t)(c * 3 + b)];
      W[a * 3 + b] = sum;
      trW += wBra[(size_t)(a * 3 + b)] * wKet[(size_t)(b * 3 + a)];
    }

  const Geometry geo(A);
  const auto &frames = geo.frames();
  const auto &jac = geo.jacobiT();
  const int npair = geo.nPairs();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();

  std::vector<double> x, wx;
  gaussLegendreNodes(nCos, x, wx);
  std::vector<QuadNode> nodes;
  for (int ix = 0; ix < nCos; ++ix) {
    const double st =
        std::sqrt(std::max(0.0, 1.0 - x[(size_t)ix] * x[(size_t)ix]));
    for (int ip = 0; ip < nPhi; ++ip) {
      const double phi = 2.0 * kPi * ip / nPhi;
      QuadNode nd;
      nd.n[0] = st * std::cos(phi);
      nd.n[1] = st * std::sin(phi);
      nd.n[2] = x[(size_t)ix];
      nd.w = wx[(size_t)ix] * (2.0 * kPi / nPhi);
      nodes.push_back(nd);
    }
  }
  const int nN = (int)nodes.size();
  const int lmax = std::max(term.lp, term.l);
  std::vector<std::vector<std::complex<double>>> Y((size_t)lmax + 1);
  for (int l = 0; l <= lmax; ++l) {
    Y[(size_t)l].assign((size_t)nN * (size_t)(2 * l + 1),
                        std::complex<double>(0.0, 0.0));
    for (int iq = 0; iq < nN; ++iq)
      for (int m = -l; m <= l; ++m)
        Y[(size_t)l][(size_t)iq * (size_t)(2 * l + 1) + (size_t)(m + l)] =
            quadHarmonicY(l, m, nodes[(size_t)iq].n);
  }
  auto yval = [&](int l, int m, int iq) -> std::complex<double> {
    return Y[(size_t)l][(size_t)iq * (size_t)(2 * l + 1) + (size_t)(m + l)];
  };
  const int spinCount = term.s == 0 ? 1 : 3;
  const int kSpinM[3] = {1, 0, -1};
  std::vector<std::vector<std::complex<double>>> H(
      (size_t)spinCount * spinCount,
      std::vector<std::complex<double>>((size_t)nN * nN,
                                        std::complex<double>(0.0, 0.0)));
  for (int mp = 0; mp < spinCount; ++mp) {
    const int ma = term.s == 1 ? kSpinM[mp] : 0;
    for (int ms = 0; ms < spinCount; ++ms) {
      const int mb = term.s == 1 ? kSpinM[ms] : 0;
      auto &h = H[(size_t)(mp * spinCount + ms)];
      for (int mlp = -term.lp; mlp <= term.lp; ++mlp) {
        const int m = mlp + ma;
        if (std::abs(m) > term.j)
          continue;
        const double cgb = clebschGordan(2 * term.lp, 2 * term.s, 2 * mlp,
                                         2 * ma, 2 * term.j, 2 * m);
        if (cgb == 0.0)
          continue;
        for (int ml = -term.l; ml <= term.l; ++ml) {
          if (ml + mb != m)
            continue;
          const double cgk = clebschGordan(2 * term.l, 2 * term.s, 2 * ml,
                                           2 * mb, 2 * term.j, 2 * m);
          if (cgk == 0.0)
            continue;
          const double fac = cgb * cgk;
          for (int in = 0; in < nN; ++in) {
            const std::complex<double> yp = yval(term.lp, mlp, in);
            for (int jn = 0; jn < nN; ++jn)
              h[(size_t)in * nN + jn] +=
                  fac * yp * std::conj(yval(term.l, ml, jn));
          }
        }
      }
    }
  }
  auto multiplyMat = [&](const std::vector<double> &X,
                         const std::vector<double> &Yv) {
    std::vector<double> r((size_t)dimB * dimK, 0.0);
    for (int a = 0; a < dimB; ++a)
      for (int b = 0; b < dimK; ++b)
        for (int c = 0; c < dimK; ++c)
          r[(size_t)a * dimK + b] +=
              X[(size_t)a * dimK + c] * Yv[(size_t)c * dimK + b];
    return r;
  };
  std::vector<std::complex<double>> out((size_t)dimB * dimK,
                                        std::complex<double>(0.0, 0.0));
  const double sqrt2 = std::sqrt(2.0);
  for (int q = 0; q < nperm; ++q) {
    double O[9] = {};
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b)
        for (int t = 0; t < A; ++t)
          O[a * d + b] += jac[(size_t)sw.labels[(size_t)q][(size_t)t] * d + a] *
                          jac[(size_t)t * d + b];
    double Brot[9] = {}, OB[9] = {};
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b)
        for (int c = 0; c < d; ++c)
          OB[a * d + b] += O[a * d + c] * B[c * d + b];
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b)
        for (int c = 0; c < d; ++c)
          Brot[a * d + b] += OB[a * d + c] * O[b * d + c];
    double urot[3] = {};
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b)
        urot[a] += O[a * d + b] * u[b];
    const std::vector<double> permMat =
        ketSpace.permutationMatrix(sw.labels[(size_t)q], true);
    for (int k = 0; k < npair; ++k) {
      const double *F = &frames[(size_t)k * d * d];
      double Bfi[9] = {}, Bfj[9] = {};
      for (int r = 0; r < d; ++r)
        for (int c = 0; c < d; ++c) {
          double si = 0.0, sj = 0.0;
          for (int p = 0; p < d; ++p)
            for (int qq = 0; qq < d; ++qq) {
              si += F[r * d + p] * B[p * d + qq] * F[c * d + qq];
              sj += F[r * d + p] * Brot[p * d + qq] * F[c * d + qq];
            }
          Bfi[r * d + c] = si;
          Bfj[r * d + c] = sj;
        }
      const int dm = d - 1;
      double ai = Bfi[(d - 1) * d + (d - 1)];
      double aj = Bfj[(d - 1) * d + (d - 1)];
      double bi[3] = {}, bj[3] = {}, Ci[9] = {}, Cj[9] = {};
      for (int r = 0; r < dm; ++r) {
        bi[r] = Bfi[r * d + (d - 1)];
        bj[r] = Bfj[r * d + (d - 1)];
        for (int c = 0; c < dm; ++c) {
          Ci[r * dm + c] = Bfi[r * d + c];
          Cj[r * dm + c] = Bfj[r * d + c];
        }
      }
      double ufi[3] = {}, ufj[3] = {};
      for (int r = 0; r < d; ++r) {
        double si = 0.0, sj = 0.0;
        for (int p = 0; p < d; ++p) {
          si += F[r * d + p] * u[p];
          sj += F[r * d + p] * urot[p];
        }
        ufi[r] = si;
        ufj[r] = sj;
      }
      const double usi = ufi[d - 1], usj = ufj[d - 1];
      const double rhoi = usi / ai, rhoj = usj / aj;
      double aEff = 0.0, bEff = 0.0, cEff = 0.0;
      double coefAi = 0.0, coefBi = 0.0, coefAj = 0.0, coefBj = 0.0;
      double cov = 0.0, norm = 0.0;
      const double pairNorm =
          std::pow(std::pow(2.0, d) * std::sqrt(detB * detB), 1.5) *
          shapeScale * shapeScale;
      if (dm == 0) {
        aEff = 1.0 / ai;
        bEff = 1.0 / aj;
        cEff = 0.0;
        coefAi = 0.0;
        coefBi = rhoi;
        coefAj = -rhoj;
        coefBj = 0.0;
        cov = 0.0;
        norm = pairNorm * std::pow(kPi, -1.5) * std::pow(ai * aj, -1.5);
      } else {
        double Cri[9] = {}, Crj[9] = {}, Nmat[9] = {};
        for (int r = 0; r < dm; ++r)
          for (int c = 0; c < dm; ++c) {
            Cri[r * dm + c] = Ci[r * dm + c] - bi[r] * bi[c] / ai;
            Crj[r * dm + c] = Cj[r * dm + c] - bj[r] * bj[c] / aj;
            Nmat[r * dm + c] = Cri[r * dm + c] + Crj[r * dm + c];
          }
        const double detN = symmetricDeterminant(Nmat, dm);
        double xi[3] = {}, xj[3] = {}, wi[3] = {}, wj[3] = {}, xwj[3] = {};
        solveSymmetric(Nmat, dm, bi, xi);
        solveSymmetric(Nmat, dm, bj, xj);
        for (int r = 0; r < dm; ++r) {
          wi[r] = ufi[r] - rhoi * bi[r];
          wj[r] = ufj[r] - rhoj * bj[r];
        }
        solveSymmetric(Nmat, dm, wj, xwj);
        double betaI[3] = {}, betaJ[3] = {};
        for (int r = 0; r < dm; ++r) {
          betaI[r] = xi[r] / ai;
          betaJ[r] = xj[r] / aj;
        }
        double alphaII = 0.0, alphaIJ = 0.0, alphaJJ = 0.0, alphaJI = 0.0;
        for (int r = 0; r < dm; ++r) {
          alphaII += wi[r] * betaI[r];
          alphaIJ += wi[r] * betaJ[r];
          alphaJJ += wj[r] * betaJ[r];
          alphaJI += wj[r] * betaI[r];
        }
        cov = 0.0;
        for (int r = 0; r < dm; ++r)
          cov += wi[r] * xwj[r];
        coefAi = alphaIJ;
        coefBi = rhoi - alphaII;
        coefAj = alphaJJ - rhoj;
        coefBj = -alphaJI;
        double bMbI = 0.0, bMbJ = 0.0, bMbIJ = 0.0;
        for (int r = 0; r < dm; ++r) {
          bMbI += bi[r] * xi[r];
          bMbJ += bj[r] * xj[r];
          bMbIJ += bj[r] * xi[r];
        }
        aEff = 1.0 / ai + bMbI / (ai * ai);
        bEff = 1.0 / aj + bMbJ / (aj * aj);
        cEff = 2.0 * bMbIJ / (aj * ai);
        norm = pairNorm * std::pow(kPi, -1.5) * std::pow(ai * aj * detN, -1.5);
      }
      for (int a = 0; a < np; ++a) {
        const double pp = table.p[a];
        const double wda = table.w[a] * pp * pp;
        for (int b = 0; b < np; ++b) {
          const double p = table.p[b];
          const double wdb = table.w[b] * p * p;
          const double vb = term.strength * (*term.block)[(size_t)a * np + b];
          if (vb == 0.0)
            continue;
          const double kappa = sqrt2 * p;
          const double kappap = sqrt2 * pp;
          const double UI1 = coefAi * kappa;
          const double UI2 = coefBi * kappap;
          const double UJ1 = coefAj * kappa;
          const double UJ2 = coefBj * kappap;
          std::vector<std::complex<double>> spinAng(
              (size_t)spinCount * spinCount, std::complex<double>(0.0, 0.0));
          for (int in = 0; in < nN; ++in) {
            const QuadNode &nb = nodes[(size_t)in];
            const double nbv[3] = {nb.n[0], nb.n[1], nb.n[2]};
            for (int jn = 0; jn < nN; ++jn) {
              const QuadNode &nk = nodes[(size_t)jn];
              const double nkv[3] = {nk.n[0], nk.n[1], nk.n[2]};
              double VA[3] = {}, VB[3] = {};
              for (int c = 0; c < 3; ++c) {
                VA[c] = UI1 * nkv[c] + UI2 * nbv[c];
                VB[c] = UJ1 * nkv[c] + UJ2 * nbv[c];
              }
              double QA = 0.0, QB = 0.0, WC = 0.0;
              for (int c1 = 0; c1 < 3; ++c1)
                for (int c2 = 0; c2 < 3; ++c2) {
                  QA += VA[c1] * wBra[(size_t)(c1 * 3 + c2)] * VA[c2];
                  QB += VB[c1] * wKet[(size_t)(c1 * 3 + c2)] * VB[c2];
                  WC += VA[c1] * W[c1 * 3 + c2] * VB[c2];
                }
              const double P = QA * QB - 4.0 * cov * WC + 2.0 * cov * cov * trW;
              const double ndot =
                  nb.n[0] * nk.n[0] + nb.n[1] * nk.n[1] + nb.n[2] * nk.n[2];
              const double ex =
                  cEff == 0.0 ? 1.0 : std::exp(cEff * pp * p * ndot);
              const double base = nb.w * nk.w * ex * P;
              const size_t z = (size_t)in * nN + jn;
              for (size_t si = 0; si < spinAng.size(); ++si)
                spinAng[si] += base * H[si][z];
            }
          }
          const double radial = sw.weights[(size_t)q] * norm *
                                std::exp(-aEff * pp * pp - bEff * p * p) * wda *
                                wdb * vb;
          for (int mp = 0; mp < spinCount; ++mp)
            for (int ms = 0; ms < spinCount; ++ms) {
              const size_t si = (size_t)(mp * spinCount + ms);
              const std::complex<double> val = radial * spinAng[si];
              if (val == std::complex<double>(0.0, 0.0))
                continue;
              const std::vector<double> T = spinIsospinPairSpinTransition(
                  braSpace, ketSpace, k, term.s, term.t, mp, ms);
              const std::vector<double> blk = multiplyMat(T, permMat);
              for (int ra = 0; ra < dimB; ++ra)
                for (int cb = 0; cb < dimK; ++cb)
                  out[(size_t)ra * dimK + cb] +=
                      val * blk[(size_t)ra * dimK + cb];
            }
        }
      }
    }
  }
  return out;
}

// Complex spherical-weight combination for one L=2 magnetic channel m
// (the PerturbativeSector convention: sum_c R(c,m) w_c, conjugated for the
// ket side).
std::array<std::complex<double>, 9> quadraticSphericalWeight(int m,
                                                             bool conjugate) {
  std::array<std::complex<double>, 9> out{};
  for (int c = 0; c < 5; ++c) {
    std::complex<double> coeff = l2HarmonicOverlap(c, m);
    if (conjugate)
      coeff = std::conj(coeff);
    const CartesianWeight w = solidHarmonicWeight(c);
    for (int z = 0; z < 9; ++z)
      out[(size_t)z] += coeff * w[(size_t)z];
  }
  return out;
}

// Rotational-consistency gates for the quadratic-quadratic pair-wave
// kernel (O43/R72): Hermiticity of the summed Hermitian channel sets,
// reality after J-coupling, M_J independence and J-block diagonality (a
// scalar pair operator conserves the total J of the L=2 (x) S'=A/2
// space). Channel sets pair off-diagonal orientations with equal blocks.
void checkQuadraticPairWaveConsistency() {
  struct Chan {
    int lp, l, s, j, t;
  };
  const std::vector<std::vector<Chan>> sets = {
      {{2, 2, 1, 1, 0}},                  // D3D1
      {{1, 1, 1, 0, 1}},                  // 3P0
      {{1, 1, 1, 1, 1}},                  // 3P1
      {{2, 2, 1, 2, 0}},                  // 3D2
      {{1, 3, 1, 2, 1}, {3, 1, 1, 2, 1}}, // 3P2-3F2 pair
      {{2, 0, 1, 1, 0}, {0, 2, 1, 1, 0}}, // DS/SD pair
  };
  const RadialGrid g = glTailGrid(8, 4, 8.0);
  const int np = (int)g.p.size();
  std::vector<double> blk((size_t)np * np);
  for (int i = 0; i < np; ++i)
    for (int j = 0; j < np; ++j) {
      const double pp = g.p[i], p = g.p[j];
      blk[(size_t)i * np + j] =
          -1.3 * std::exp(-0.24 * (pp * pp + p * p)) *
          (1.0 + 0.11 * pp * p + 0.03 * (pp * pp + p * p));
    }
  NNTable table;
  table.p = g.p;
  table.w = g.w;
  table.d3d1 = blk;
  for (int A : {3, 4}) {
    const int twoSp = A; // master partner spin S' = A/2
    const int twoT = A == 3 ? 1 : 0;
    const int twoMJ = A == 3 ? 1 : 2; // smallest positive 2 M_J
    Basis b;
    b.particles = A;
    b.dim = A - 1;
    b.shapes = 1;
    if (A == 3) {
      b.widths = {1.1, 0.4, 0.4, 0.9};
      b.directions = {0.8, 0.4};
    } else {
      b.widths = {0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8};
      b.directions = {1.0, 0.2, -0.3};
    }
    std::vector<int> twoJs;
    for (int twoJ = std::abs(4 - twoSp); twoJ <= 4 + twoSp; twoJ += 2)
      twoJs.push_back(twoJ);
    for (const auto &channelSet : sets) {
      std::vector<ExplicitTensorTerm> terms;
      for (const Chan &c : channelSet)
        terms.push_back({&table.d3d1, c.lp, c.l, c.s, c.j, c.t, 1.0, &table});
      struct Site {
        int twoMSp{0}, m{0};
        SpinIsospinSpace space;
        std::array<std::complex<double>, 9> wb, wk;
      };
      std::vector<std::array<std::vector<std::complex<double>>, 2>> coupled(
          twoJs.size());
      double hermErr = 0.0, imagErr = 0.0, mjErr = 0.0, offErr = 0.0,
             scale = 0.0;
      for (int sgn = 0; sgn < 2; ++sgn) {
        const int pmj = sgn == 0 ? twoMJ : -twoMJ;
        std::vector<Site> sites;
        for (int twoMSp = -twoSp; twoMSp <= twoSp; twoMSp += 2) {
          const int numer = pmj - twoMSp;
          if (numer % 2 != 0)
            continue;
          const int m = numer / 2;
          if (m < -2 || m > 2)
            continue;
          Site site;
          site.twoMSp = twoMSp;
          site.m = m;
          site.space = spinIsospinSpace(A, twoSp, twoT, twoMSp, twoT);
          site.wb = quadraticSphericalWeight(m, false);
          site.wk = quadraticSphericalWeight(m, true);
          sites.push_back(std::move(site));
        }
        const int ns = (int)sites.size();
        const int dim = sites[0].space.dim;
        std::vector<std::vector<std::complex<double>>> K((size_t)ns * ns);
        for (int ib = 0; ib < ns; ++ib)
          for (int ik = 0; ik < ns; ++ik) {
            K[(size_t)ib * ns + ik] =
                explicitPairWavePrimitiveQuadraticQuadratic(
                    A, b, sites[(size_t)ib].space, sites[(size_t)ib].wb, b,
                    sites[(size_t)ik].space, sites[(size_t)ik].wk, table,
                    terms);
            CHECK((int)K[(size_t)ib * ns + ik].size() == dim * dim);
          }
        if (sgn == 0) {
          for (int ib = 0; ib < ns; ++ib)
            for (int ik = 0; ik < ns; ++ik)
              for (int a = 0; a < dim; ++a)
                for (int bb = 0; bb < dim; ++bb) {
                  const std::complex<double> x =
                      K[(size_t)ib * ns + ik][(size_t)a * dim + bb];
                  const std::complex<double> y =
                      K[(size_t)ik * ns + ib][(size_t)bb * dim + a];
                  hermErr = std::max(hermErr, std::abs(x - std::conj(y)));
                  scale = std::max(scale, std::abs(x));
                }
        }
        // J-coupled matrix for each total J.
        for (size_t jj = 0; jj < twoJs.size(); ++jj) {
          std::vector<std::complex<double>> acc((size_t)dim * dim,
                                                std::complex<double>(0, 0));
          for (int ib = 0; ib < ns; ++ib)
            for (int ik = 0; ik < ns; ++ik) {
              const double cgb =
                  clebschGordan(4, twoSp, 2 * sites[(size_t)ib].m,
                                sites[(size_t)ib].twoMSp, twoJs[jj], pmj);
              const double cgk =
                  clebschGordan(4, twoSp, 2 * sites[(size_t)ik].m,
                                sites[(size_t)ik].twoMSp, twoJs[jj], pmj);
              if (cgb == 0.0 || cgk == 0.0)
                continue;
              const std::vector<std::complex<double>> &op =
                  K[(size_t)ib * ns + ik];
              for (size_t z = 0; z < acc.size(); ++z)
                acc[z] += (cgb * cgk) * op[z];
            }
          coupled[jj][(size_t)sgn] = std::move(acc);
          for (const std::complex<double> &v : coupled[jj][(size_t)sgn])
            imagErr = std::max(imagErr, std::abs(v.imag()));
        }
        if (sgn == 0) {
          // Off-diagonal J blocks must vanish for a scalar operator.
          for (size_t j1 = 0; j1 < twoJs.size(); ++j1)
            for (size_t j2 = 0; j2 < twoJs.size(); ++j2) {
              if (j1 == j2)
                continue;
              std::vector<std::complex<double>> acc((size_t)dim * dim,
                                                    std::complex<double>(0, 0));
              for (int ib = 0; ib < ns; ++ib)
                for (int ik = 0; ik < ns; ++ik) {
                  const double cgb =
                      clebschGordan(4, twoSp, 2 * sites[(size_t)ib].m,
                                    sites[(size_t)ib].twoMSp, twoJs[j1], pmj);
                  const double cgk =
                      clebschGordan(4, twoSp, 2 * sites[(size_t)ik].m,
                                    sites[(size_t)ik].twoMSp, twoJs[j2], pmj);
                  if (cgb == 0.0 || cgk == 0.0)
                    continue;
                  const std::vector<std::complex<double>> &op =
                      K[(size_t)ib * ns + ik];
                  for (size_t z = 0; z < acc.size(); ++z)
                    acc[z] += (cgb * cgk) * op[z];
                }
              for (const std::complex<double> &v : acc)
                offErr = std::max(offErr, std::abs(v));
            }
        }
      }
      for (size_t jj = 0; jj < twoJs.size(); ++jj)
        for (size_t z = 0; z < coupled[jj][0].size(); ++z)
          mjErr =
              std::max(mjErr, std::abs(coupled[jj][0][z] - coupled[jj][1][z]));
      CHECK(scale > 1e-12);
      const double tol = 1e-10 * scale;
      CHECK(hermErr < tol);
      CHECK(imagErr < std::max(tol, 1e-15));
      CHECK(mjErr < tol);
      CHECK(offErr < tol);
      std::printf("  A=%d quadratic-quadratic consistency (%zu-term set): "
                  "herm %.1e imag %.1e M_J %.1e J-off %.1e (scale %.2e)\n",
                  A, channelSet.size(), hermErr / scale, imagErr / scale,
                  mjErr / scale, offErr / scale, scale);
    }
  }
}

// ---------------------------------------------------------------------------
// Independent position-space separable reference (R73). The production
// kernels reduce the momentum-space pair potential and the primitive matrix
// elements analytically; this reference instead evaluates the position-space
// integral directly. The separable kernel V(p',p) = p'^{lp} p^l
// exp(-beta(p'^2+p^2)) Y_{lp} Y_l maps to the relative-pair form factors
// chi_{lp}(s') chi_l(s)^*, and the bra/ket primitives multiplied by those
// form factors give a 9-dimensional (three 3-vectors: pair coordinate s',
// pair coordinate s, shared spectator Z) Gaussian-times-polynomial integral.
// We integrate it by Gauss-Hermite quadrature after conditioning the
// 3x3 role covariance on Z (s' and s are conditionally independent).
using RefCd = std::complex<double>;
constexpr double kRefPi = 3.14159265358979323846264338327950288;

// Gauss-Hermite nodes/weights for int dt exp(-t^2) f(t) using bracket
// bisection on the physicists' Hermite polynomial and the exact weight
// 2^{n-1} n! sqrt(pi) / (n^2 H_{n-1}(t_i)^2).
void refGaussHermite(int n, std::vector<double> &x, std::vector<double> &w) {
  auto H = [&](double t) {
    if (n == 0)
      return 1.0;
    double h0 = 1.0, h1 = 2.0 * t;
    for (int k = 2; k <= n; ++k) {
      const double h2 = 2.0 * t * h1 - 2.0 * (k - 1) * h0;
      h0 = h1;
      h1 = h2;
    }
    return h1;
  };
  const double R = std::sqrt(2.0 * n + 1.0) + 2.0;
  std::vector<double> roots;
  const int M = 4000;
  double px = -R, pf = H(px);
  for (int i = 1; i <= M && (int)roots.size() < n; ++i) {
    const double t = -R + 2.0 * R * i / M;
    const double f = H(t);
    if ((pf < 0.0 && f >= 0.0) || (pf > 0.0 && f <= 0.0)) {
      double a = px, b = t, fa = pf;
      for (int it = 0; it < 200; ++it) {
        const double m = 0.5 * (a + b);
        const double fm = H(m);
        if ((fa < 0.0 && fm < 0.0) || (fa > 0.0 && fm > 0.0)) {
          a = m;
          fa = fm;
        } else {
          b = m;
        }
      }
      roots.push_back(0.5 * (a + b));
    }
    px = t;
    pf = f;
  }
  x = roots;
  w.assign((size_t)n, 0.0);
  for (int i = 0; i < n; ++i) {
    const double t = roots[(size_t)i];
    double h0 = 1.0, h1 = 2.0 * t;
    for (int k = 2; k <= n - 1; ++k) {
      const double h2 = 2.0 * t * h1 - 2.0 * (k - 1) * h0;
      h0 = h1;
      h1 = h2;
    }
    const double hnm1 = (n == 1) ? 1.0 : ((n == 2) ? 2.0 * t : h1);
    double fact = 1.0;
    for (int k = 2; k <= n; ++k)
      fact *= k;
    w[(size_t)i] =
        std::pow(2.0, n - 1) * fact * std::sqrt(kRefPi) / (n * n * hnm1 * hnm1);
  }
}

// Regular solid harmonics H_{lm}(p) = |p|^l Y_{lm}(p_hat), all |m| <= l.
void refSolidHarmonics(int lmax, double x, double y, double z,
                       std::vector<std::vector<RefCd>> &out) {
  const double r2 = x * x + y * y + z * z;
  const RefCd plus(x, y);
  std::vector<std::vector<RefCd>> th((size_t)lmax + 1);
  for (int l = 0; l <= lmax; ++l)
    th[(size_t)l].assign((size_t)l + 1, RefCd(0, 0));
  th[0][0] = RefCd(1.0, 0.0);
  RefCd powp(1.0, 0.0);
  double dfact = 1.0;
  for (int l = 1; l <= lmax; ++l) {
    powp *= plus;
    dfact *= (2.0 * l - 1.0);
    th[(size_t)l][(size_t)l] = ((l % 2) ? -1.0 : 1.0) * dfact * powp;
    for (int m = l - 1; m >= 0; --m) {
      RefCd v = (2.0 * l - 1.0) * z * th[(size_t)(l - 1)][(size_t)m];
      if (l - 2 >= m)
        v -= (l + m - 1.0) * r2 * th[(size_t)(l - 2)][(size_t)m];
      v /= (double)(l - m);
      th[(size_t)l][(size_t)m] = v;
    }
  }
  out.assign((size_t)lmax + 1, {});
  for (int l = 0; l <= lmax; ++l) {
    out[(size_t)l].assign((size_t)(2 * l + 1), RefCd(0, 0));
    for (int m = 0; m <= l; ++m) {
      double fact = 1.0;
      for (int k = l - m + 1; k <= l + m; ++k)
        fact /= (double)k;
      const double norm = std::sqrt((2.0 * l + 1.0) / (4.0 * kRefPi) * fact);
      const RefCd h = norm * th[(size_t)l][(size_t)m];
      out[(size_t)l][(size_t)(m + l)] = h;
      if (m > 0)
        out[(size_t)l][(size_t)(l - m)] =
            RefCd((m % 2) ? -1.0 : 1.0, 0.0) * std::conj(h);
    }
  }
}

double refDet2(const double *B) { return B[0] * B[3] - B[1] * B[2]; }
void refInv2(const double *B, double *I) {
  const double dt = refDet2(B);
  I[0] = B[3] / dt;
  I[1] = -B[1] / dt;
  I[2] = -B[2] / dt;
  I[3] = B[0] / dt;
}

enum class RefPrimitiveKind { Scalar, Linear, Quadratic };

// Position-space pair-wave matrix element for one term (lp,l,s,j,t) between
// scalar, linear or quadratic primitives. The returned vector is in the raw
// position-space normalization; callers apply the channel phase and the
// 2^{-3/2} prefix matching the production convention. For a linear
// primitive the Cartesian component selects (u^T X)_component, matching
// explicitPairWavePrimitiveLinearLinear's component convention.
std::vector<RefCd>
independentPositionPairWave(int lp, int l, int s, int j, int t,
                            const Basis &bra, RefPrimitiveKind braKind,
                            int braComponent, const std::array<RefCd, 9> &wBra,
                            const Basis &ket, RefPrimitiveKind ketKind,
                            int ketComponent, const std::array<RefCd, 9> &wKet,
                            const SpinIsospinSpace &braSpace,
                            const SpinIsospinSpace &ketSpace, double beta) {
  if (bra.particles != 3 || ket.particles != 3 || bra.shapes != 1 ||
      ket.shapes != 1)
    throw std::invalid_argument("independent reference is A=3, one shape");
  const int A = 3, d = 2, npair = 3;
  const Geometry geo(A);
  const auto &frames = geo.frames();
  const auto &jac = geo.jacobiT();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const double *B0 = bra.widths.data();
  const double *B2 = ket.widths.data();
  const double *u0 = bra.directions.data();
  const double *u2 = ket.directions.data();
  const double Nbra = std::pow(std::pow(2.0, d) * refDet2(B0), 0.75) *
                      std::pow(2.0 * kRefPi, -0.75 * d);
  const double Nket = std::pow(std::pow(2.0, d) * refDet2(B2), 0.75) *
                      std::pow(2.0 * kRefPi, -0.75 * d);
  auto shapeScale = [&](const double *B, const double *u,
                        RefPrimitiveKind kind) {
    double I[4];
    refInv2(B, I);
    double q = 0.0;
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b)
        q += 0.5 * u[a] * I[a * d + b] * u[b];
    if (kind == RefPrimitiveKind::Linear)
      return std::sqrt(4.0 * kRefPi / 3.0) / std::sqrt(q);
    return std::sqrt(4.0 * kRefPi / 15.0) / q;
  };
  const bool braQuad = braKind == RefPrimitiveKind::Quadratic;
  const bool ketQuad = ketKind == RefPrimitiveKind::Quadratic;
  const bool braLin = braKind == RefPrimitiveKind::Linear;
  const bool ketLin = ketKind == RefPrimitiveKind::Linear;
  if (braLin && (braComponent < 0 || braComponent > 2))
    throw std::invalid_argument("independent reference: bad bra component");
  if (ketLin && (ketComponent < 0 || ketComponent > 2))
    throw std::invalid_argument("independent reference: bad ket component");
  const double scaleBra =
      (braQuad || braLin) ? shapeScale(B0, u0, braKind) : 1.0;
  const double scaleKet =
      (ketQuad || ketLin) ? shapeScale(B2, u2, ketKind) : 1.0;
  const int sc = s == 1 ? 3 : 1;
  const int kSpinM[3] = {1, 0, -1};
  const int dimB = braSpace.dim, dimK = ketSpace.dim;
  std::vector<RefCd> out((size_t)dimB * dimK, RefCd(0, 0));
  auto chiC = [&](int ll) {
    return std::pow(2.0, 1.5 * ll) * std::pow(beta, ll - 1.5);
  };
  for (int q = 0; q < nperm; ++q) {
    double O[4] = {};
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        double ssum = 0.0;
        for (int tt = 0; tt < A; ++tt)
          ssum += jac[(size_t)sw.labels[q][(size_t)tt] * d + a] *
                  jac[(size_t)tt * d + b];
        O[a * 2 + b] = ssum;
      }
    double Brot[4], urot[2];
    {
      double OB[4];
      for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
          OB[a * 2 + b] = O[a * 2] * B2[b] + O[a * 2 + 1] * B2[2 + b];
      for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
          Brot[a * 2 + b] = OB[a * 2] * O[b * 2] + OB[a * 2 + 1] * O[b * 2 + 1];
      for (int a = 0; a < 2; ++a)
        urot[a] = O[a * 2] * u2[0] + O[a * 2 + 1] * u2[1];
    }
    const std::vector<double> Uq =
        ketSpace.permutationMatrix(sw.labels[q], true);
    const double wq = sw.weights[q];
    for (int k = 0; k < npair; ++k) {
      const double *F = &frames[(size_t)k * d * d];
      auto frameBlocks = [&](const double *B, double &a, double &b, double &C) {
        double Q[4] = {};
        for (int r = 0; r < 2; ++r)
          for (int cc = 0; cc < 2; ++cc)
            for (int p = 0; p < 2; ++p)
              for (int qq = 0; qq < 2; ++qq)
                Q[r * 2 + cc] += F[r * 2 + p] * B[p * 2 + qq] * F[cc * 2 + qq];
        a = Q[3];
        b = Q[1];
        C = Q[0];
      };
      double ab = 0, bb = 0, Cb = 0, ak = 0, bk = 0, Ck = 0;
      frameBlocks(B0, ab, bb, Cb);
      frameBlocks(Brot, ak, bk, Ck);
      const double u0p[2] = {F[0] * u0[0] + F[1] * u0[1],
                             F[2] * u0[0] + F[3] * u0[1]};
      const double ukp[2] = {F[0] * urot[0] + F[1] * urot[1],
                             F[2] * urot[0] + F[3] * urot[1]};
      const double A_b = ab + 1.0 / beta;
      const double A_k = ak + 1.0 / beta;
      const double C = Cb + Ck;
      const double C_eff = C - bb * bb / A_b - bk * bk / A_k;
      if (!(A_b > 0.0) || !(A_k > 0.0) || !(C_eff > 0.0))
        throw std::runtime_error("independent reference: non-SPD covariance");
      const double nodePref =
          std::pow(A_b * A_k * C_eff, -1.5) * std::pow(2.0, 4.5);
      const int braDeg = braQuad ? 2 : (braLin ? 1 : 0);
      const int ketDeg = ketQuad ? 2 : (ketLin ? 1 : 0);
      const int degU = lp + braDeg;
      const int degV = l + ketDeg;
      const int degZ = lp + l + braDeg + ketDeg;
      const int nU = (degU + 2) / 2, nV = (degV + 2) / 2, nZ = (degZ + 2) / 2;
      std::vector<double> xU, wU, xV, wV, xZ, wZ;
      refGaussHermite(nU, xU, wU);
      refGaussHermite(nV, xV, wV);
      refGaussHermite(nZ, xZ, wZ);
      const double sUb = std::sqrt(2.0 / A_b), sVk = std::sqrt(2.0 / A_k),
                   sZc = std::sqrt(2.0 / C_eff);
      const double mb = -bb / A_b, mk = -bk / A_k;
      const int nlp = 2 * lp + 1, nl = 2 * l + 1;
      std::vector<RefCd> I((size_t)nlp * nl, RefCd(0, 0));
      for (int iz = 0; iz < nZ; ++iz)
        for (int ix = 0; ix < nZ; ++ix)
          for (int iy = 0; iy < nZ; ++iy) {
            const double Zv[3] = {sZc * xZ[(size_t)iz], sZc * xZ[(size_t)ix],
                                  sZc * xZ[(size_t)iy]};
            const double wZt = wZ[(size_t)iz] * wZ[(size_t)ix] * wZ[(size_t)iy];
            for (int iu0 = 0; iu0 < nU; ++iu0)
              for (int iu1 = 0; iu1 < nU; ++iu1)
                for (int iu2 = 0; iu2 < nU; ++iu2) {
                  const double sp[3] = {mb * Zv[0] + sUb * xU[(size_t)iu0],
                                        mb * Zv[1] + sUb * xU[(size_t)iu1],
                                        mb * Zv[2] + sUb * xU[(size_t)iu2]};
                  const double wu =
                      wU[(size_t)iu0] * wU[(size_t)iu1] * wU[(size_t)iu2];
                  RefCd Pb(1.0, 0.0);
                  if (braQuad || braLin) {
                    double U[3];
                    for (int al = 0; al < 3; ++al)
                      U[al] = u0p[0] * Zv[al] + u0p[1] * sp[al];
                    if (braLin) {
                      Pb = U[braComponent] * scaleBra;
                    } else {
                      RefCd qv(0, 0);
                      for (int a = 0; a < 3; ++a)
                        for (int b = 0; b < 3; ++b)
                          qv += wBra[(size_t)(a * 3 + b)] * U[a] * U[b];
                      Pb = qv * scaleBra;
                    }
                  }
                  const RefCd preB = Nbra * Pb * chiC(lp);
                  std::vector<std::vector<RefCd>> Hlp;
                  refSolidHarmonics(lp, sp[0], sp[1], sp[2], Hlp);
                  for (int kz = 0; kz < nV; ++kz)
                    for (int kx = 0; kx < nV; ++kx)
                      for (int ky = 0; ky < nV; ++ky) {
                        const double sv[3] = {mk * Zv[0] + sVk * xV[(size_t)kz],
                                              mk * Zv[1] + sVk * xV[(size_t)kx],
                                              mk * Zv[2] +
                                                  sVk * xV[(size_t)ky]};
                        const double wv =
                            wV[(size_t)kz] * wV[(size_t)kx] * wV[(size_t)ky];
                        RefCd Pk(1.0, 0.0);
                        if (ketQuad || ketLin) {
                          double U[3];
                          for (int al = 0; al < 3; ++al)
                            U[al] = ukp[0] * Zv[al] + ukp[1] * sv[al];
                          if (ketLin) {
                            Pk = U[ketComponent] * scaleKet;
                          } else {
                            RefCd qv(0, 0);
                            for (int a = 0; a < 3; ++a)
                              for (int b = 0; b < 3; ++b)
                                qv += wKet[(size_t)(a * 3 + b)] * U[a] * U[b];
                            Pk = qv * scaleKet;
                          }
                        }
                        const RefCd preK = Nket * Pk * chiC(l);
                        std::vector<std::vector<RefCd>> Hl;
                        refSolidHarmonics(l, sv[0], sv[1], sv[2], Hl);
                        const double wgt = nodePref * wZt * wu * wv;
                        for (int mp = 0; mp < nlp; ++mp) {
                          const RefCd A = preB * Hlp[(size_t)lp][(size_t)mp];
                          if (A == RefCd(0, 0))
                            continue;
                          for (int mk2 = 0; mk2 < nl; ++mk2) {
                            const RefCd Bv =
                                preK * std::conj(Hl[(size_t)l][(size_t)mk2]);
                            I[(size_t)mp * nl + (size_t)mk2] += wgt * A * Bv;
                          }
                        }
                      }
                }
          }
      const int dl = ((l - lp) % 4 + 4) % 4;
      const RefCd phaseLen = dl == 0   ? RefCd(1, 0)
                             : dl == 2 ? RefCd(-1, 0)
                             : dl == 1 ? RefCd(0, 1)
                                       : RefCd(0, -1);
      for (RefCd &v : I)
        v *= phaseLen;
      for (int mp = 0; mp < sc; ++mp)
        for (int ms = 0; ms < sc; ++ms) {
          const int ma = s == 1 ? kSpinM[mp] : 0;
          const int mb2 = s == 1 ? kSpinM[ms] : 0;
          RefCd val(0, 0);
          for (int mlp = -lp; mlp <= lp; ++mlp) {
            const int m = mlp + ma;
            if (std::abs(m) > j)
              continue;
            const double cgb =
                clebschGordan(2 * lp, 2 * s, 2 * mlp, 2 * ma, 2 * j, 2 * m);
            if (cgb == 0.0)
              continue;
            for (int ml = -l; ml <= l; ++ml) {
              if (ml + mb2 != m)
                continue;
              const double cgk =
                  clebschGordan(2 * l, 2 * s, 2 * ml, 2 * mb2, 2 * j, 2 * m);
              if (cgk == 0.0)
                continue;
              val += cgb * cgk * I[(size_t)(mlp + lp) * nl + (size_t)(ml + l)];
            }
          }
          if (val == RefCd(0, 0))
            continue;
          const std::vector<double> T = spinIsospinPairSpinTransition(
              braSpace, ketSpace, k, s, t, mp, ms);
          for (int a = 0; a < dimB; ++a)
            for (int b = 0; b < dimK; ++b) {
              double ssum = 0.0;
              for (int e = 0; e < dimK; ++e)
                ssum += T[(size_t)a * dimK + e] * Uq[(size_t)e * dimK + b];
              out[(size_t)a * dimK + b] += wq * val * ssum;
            }
        }
    }
  }
  return out;
}

// A=3 comparison of the position-space reference with both analytic
// production kernels on an analytic separable Gaussian block.
void checkIndependentPositionReference() {
  const double beta = 0.5;
  const RadialGrid grid = glTailGrid(24, 12, 6.0);
  const int np = (int)grid.p.size();
  Basis b0;
  b0.particles = 3;
  b0.dim = 2;
  b0.shapes = 1;
  b0.widths = {1.1, 0.4, 0.4, 0.9};
  b0.directions = {0.6, -0.7};
  Basis b2;
  b2.particles = 3;
  b2.dim = 2;
  b2.shapes = 1;
  b2.widths = {1.2, -0.15, -0.15, 0.7};
  b2.directions = {0.8, 0.4};

  auto makeTable = [&](int lp, int l, NNTable &tab) {
    tab.p = grid.p;
    tab.w = grid.w;
    tab.sd.assign((size_t)np * np, 0.0);
    for (int a = 0; a < np; ++a)
      for (int b = 0; b < np; ++b) {
        const double pa = grid.p[(size_t)a], pb = grid.p[(size_t)b];
        tab.sd[(size_t)a * np + b] = std::pow(pa, lp) * std::pow(pb, l) *
                                     std::exp(-beta * (pa * pa + pb * pb));
      }
  };
  struct Chan {
    int lp, l, s, j, t;
    const char *name;
  };

  // Scalar L=0 bra -> quadratic L=2 ket.
  {
    const SpinIsospinSpace spB = spinIsospinSpace(3, 1, 1);
    const SpinIsospinSpace spK = spinIsospinSpace(3, 3, 1, 3, 1);
    const Chan chans[] = {
        {0, 2, 1, 1, 0, "SD(0,2)"}, {2, 0, 1, 1, 0, "DS(2,0)"},
        {1, 1, 1, 0, 1, "3P0"},     {1, 1, 1, 1, 1, "3P1"},
        {1, 1, 1, 2, 1, "3P2"},     {2, 2, 1, 2, 0, "3D2"},
        {1, 3, 1, 2, 1, "3P2-3F2"}, {2, 4, 1, 3, 0, "3D3-3G3"},
        {1, 1, 0, 1, 0, "1P1 zero"}};
    for (const Chan &c : chans) {
      const int comp = std::string(c.name) == "3P0" ? 2 : 1;
      NNTable tab;
      makeTable(c.lp, c.l, tab);
      ExplicitTensorTerm term{&tab.sd, c.lp, c.l, c.s, c.j, c.t, 1.0, &tab};
      const std::vector<double> prod = explicitPairWavePrimitiveQuadratic(
          3, b0, spB, b2, spK, tab, {term}, comp);
      std::array<RefCd, 9> wK{};
      const CartesianWeight wc = solidHarmonicWeight(comp);
      for (int z = 0; z < 9; ++z)
        wK[(size_t)z] = RefCd(wc[(size_t)z], 0.0);
      const std::vector<RefCd> refRaw = independentPositionPairWave(
          c.lp, c.l, c.s, c.j, c.t, b0, RefPrimitiveKind::Scalar, 0, {}, b2,
          RefPrimitiveKind::Quadratic, 0, wK, spB, spK, beta);
      const RefCd compPhase =
          (comp == 2 || comp == 4) ? RefCd(0, 1) : RefCd(1, 0);
      const double pref = -std::pow(2.0, -1.5);
      double err = 0.0, scale = 0.0, imag = 0.0;
      for (size_t z = 0; z < prod.size(); ++z) {
        const RefCd expected = compPhase * pref * refRaw[z];
        err = std::max(err, std::abs(RefCd(prod[z], 0.0) - expected));
        scale = std::max(scale, std::abs(prod[z]));
        imag = std::max(imag, std::abs(expected.imag()));
      }
      if (std::string(c.name) == "1P1 zero") {
        double refScale = 0.0;
        for (const RefCd &v : refRaw)
          refScale = std::max(refScale, std::abs(v));
        CHECK(scale < 1e-10);
        CHECK(refScale < 1e-10);
        std::printf("  independent position scalar %-9s zero (scale %.1e)\n",
                    c.name, scale);
      } else {
        CHECK(scale > 1e-8);
        CHECK(err < 1e-6 * scale);
        CHECK(imag < 1e-6 * scale);
        std::printf("  independent position scalar %-9s c=%d rel %.2e "
                    "scale %.2e\n",
                    c.name, comp, err / std::max(scale, 1e-30), scale);
      }
    }
  }

  // Linear L=1 bra -> linear L=1 ket, including the generic lp=1,l=3
  // P/F channel (quartet spin sector) that exercises the mean-product
  // terms and spectator contraction independently of the tabulated kernel.
  {
    struct LinChan {
      int lp, l, s, j, t, twoS;
      const char *name;
    };
    const LinChan chans[] = {{1, 3, 1, 2, 1, 3, "3P2-3F2"},
                             {1, 1, 1, 0, 1, 1, "3P0"},
                             {1, 1, 1, 2, 1, 1, "3P2"},
                             {2, 2, 1, 2, 0, 1, "3D2"}};
    // The reference uses the normalized-linear shape scale per side; the
    // production kernel additionally carries the shared 3/(4 pi) harmonic
    // factor and the 2^{-3/2} Fourier/phase prefactor.
    const double linPref = (3.0 / (4.0 * kRefPi)) * std::pow(2.0, -1.5);
    for (const LinChan &c : chans) {
      NNTable tab;
      makeTable(c.lp, c.l, tab);
      ExplicitTensorTerm term{&tab.sd, c.lp, c.l, c.s, c.j, c.t, 1.0, &tab};
      const SpinIsospinSpace sp = spinIsospinSpace(3, c.twoS, 1);
      for (int comp = 0; comp < 3; ++comp) {
        const std::vector<double> prod = explicitPairWavePrimitiveLinearLinear(
            3, b0, sp, b2, sp, tab, {term}, comp);
        const std::vector<RefCd> refRaw = independentPositionPairWave(
            c.lp, c.l, c.s, c.j, c.t, b0, RefPrimitiveKind::Linear, comp, {},
            b2, RefPrimitiveKind::Linear, comp, {}, sp, sp, beta);
        CHECK(prod.size() == refRaw.size());
        double err = 0.0, scale = 0.0, imag = 0.0;
        for (size_t z = 0; z < prod.size() && z < refRaw.size(); ++z) {
          const RefCd expected = linPref * refRaw[z];
          err = std::max(err, std::fabs(prod[z] - expected.real()));
          scale = std::max(scale, std::fabs(expected.real()));
          imag = std::max(imag, std::fabs(expected.imag()));
        }
        CHECK(scale > 1e-8);
        CHECK(err < 1e-6 * scale);
        CHECK(imag < 1e-6 * scale);
        if (comp == 0 || comp == 2)
          std::printf("  independent position linear %-9s c=%d rel %.2e "
                      "scale %.2e\n",
                      c.name, comp, err / std::max(scale, 1e-30), scale);
      }
    }
  }

  // Quadratic L=2 bra -> quadratic L=2 ket.
  {
    const SpinIsospinSpace sp = spinIsospinSpace(3, 3, 1, 3, 1);
    const Chan chans[] = {{2, 2, 1, 1, 0, "D3D1"},    {1, 1, 1, 0, 1, "3P0"},
                          {1, 1, 1, 2, 1, "3P2"},     {2, 2, 1, 2, 0, "3D2"},
                          {1, 3, 1, 2, 1, "3P2-3F2"}, {2, 0, 1, 1, 0, "DS"},
                          {0, 2, 1, 1, 0, "SD"}};
    for (const Chan &c : chans) {
      const int comp = std::string(c.name) == "D3D1" ? 2 : 1;
      NNTable tab;
      makeTable(c.lp, c.l, tab);
      ExplicitTensorTerm term{&tab.sd, c.lp, c.l, c.s, c.j, c.t, 1.0, &tab};
      const CartesianWeight wc = solidHarmonicWeight(comp);
      std::array<RefCd, 9> w{};
      for (int z = 0; z < 9; ++z)
        w[(size_t)z] = RefCd(wc[(size_t)z], 0.0);
      const std::vector<RefCd> prod =
          explicitPairWavePrimitiveQuadraticQuadratic(3, b0, sp, w, b2, sp, w,
                                                      tab, {term});
      const std::vector<RefCd> refRaw = independentPositionPairWave(
          c.lp, c.l, c.s, c.j, c.t, b0, RefPrimitiveKind::Quadratic, 0, w, b2,
          RefPrimitiveKind::Quadratic, 0, w, sp, sp, beta);
      const double pref = std::pow(2.0, -1.5);
      double err = 0.0, scale = 0.0;
      for (size_t z = 0; z < prod.size(); ++z) {
        const RefCd expected = pref * refRaw[z];
        err = std::max(err, std::abs(prod[z] - expected));
        scale = std::max(scale, std::abs(expected));
      }
      CHECK(scale > 1e-8);
      CHECK(err < 1e-6 * scale);
      std::printf("  independent position quadratic %-7s c=%d rel %.2e "
                  "scale %.2e\n",
                  c.name, comp, err / std::max(scale, 1e-30), scale);
    }
  }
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

  // 2b. Stage C A=2 calibration: scalar L=0 -> quadratic L=2 general
  //     pair-wave transition for the SD block against DWave pair orbitals.
  {
    const NNTable base = manufacturedTable(gSmall, -4.0, -2.5);
    NNTable table = base;
    const int np = (int)gSmall.p.size();
    table.sd.assign((size_t)np * np, 0.0);
    for (int a = 0; a < np; ++a)
      for (int b = 0; b < np; ++b) {
        const double pp = gSmall.p[a], p = gSmall.p[b];
        table.sd[(size_t)a * np + b] =
            -2.0 * std::exp(-0.27 * (pp * pp + p * p)) * (1.0 + 0.12 * pp * p);
      }
    table.ds = table.sd;
    table.d3d1.assign((size_t)np * np, 0.0);
    const double Bi = 0.7, Bj = 1.1;
    Basis bra;
    bra.particles = 2;
    bra.dim = 1;
    bra.shapes = 1;
    bra.widths = {Bi};
    bra.directions = {1.0};
    Basis ket = bra;
    ket.widths = {Bj};
    ket.directions = {1.0};
    const SpinIsospinSpace sp = spinIsospinSpace(2, 2, 0, 2, 0);
    ExplicitTensorTerm term{&table.sd, 0, 2, 1, 1, 0, 1.0, &table};
    const std::vector<double> got = explicitPairWavePrimitiveQuadratic(
        2, bra, sp, ket, sp, table, {term}, 0);
#ifdef _OPENMP
    {
      const int originalThreads = omp_get_max_threads();
      Basis manyBra = bra;
      manyBra.shapes = 4;
      manyBra.widths = {0.6, 1.0, 1.7, 3.0};
      manyBra.directions = {1.0, -0.5, 0.25, 0.75};
      Basis manyKet = manyBra;
      omp_set_num_threads(1);
      const std::vector<double> serial = explicitPairWavePrimitiveQuadratic(
          2, manyBra, sp, manyKet, sp, table, {term}, 0);
      omp_set_num_threads(4);
      const std::vector<double> parallel = explicitPairWavePrimitiveQuadratic(
          2, manyBra, sp, manyKet, sp, table, {term}, 0);
      omp_set_num_threads(originalThreads);
      CHECK(serial.size() == parallel.size());
      double diff = 0.0;
      for (size_t z = 0; z < std::min(serial.size(), parallel.size()); ++z)
        diff = std::max(diff, std::fabs(serial[z] - parallel[z]));
      const double scale = std::max(maxAbs(serial), maxAbs(parallel));
      CHECK(diff <= 1e-12 * std::max(1.0, scale));
    }
#endif
    const PairOrbitalOperators ref =
        pairOrbitalOperators({{Bi, 0}, {Bj, 2}}, table, 2, 2, 0);
    const double radial = ref.potential[(size_t)0 * 2 + 1];
    const double cg =
        clebschGordan(0, 2, 0, 2, 2, 2) * clebschGordan(4, 2, 0, 2, 2, 2);
    const double want = cg * radial;
    std::printf("  Stage C A=2 SD calibration: got %.12g want %.12g "
                "ratio %.6g (radial %.12g cg %.12g)\n",
                got[0], want, got[0] / want, radial, cg);
    CHECK(got.size() == 1);
    CHECK_CLOSE(got[0], want, 1e-11 * std::max(1.0, std::fabs(want)));
    // L=1 linear-linear 3P0 control calibration.
    table.p30.assign((size_t)np * np, 0.0);
    for (int a = 0; a < np; ++a)
      for (int b = 0; b < np; ++b) {
        const double pp = gSmall.p[a], p = gSmall.p[b];
        table.p30[(size_t)a * np + b] =
            -1.7 * std::exp(-0.23 * (pp * pp + p * p)) * (1.0 - 0.08 * pp * p);
      }
    Basis lin = bra;
    lin.widths = {Bi};
    lin.directions = {1.0};
    Basis linK = lin;
    linK.widths = {Bj};
    linK.directions = {1.0};
    const SpinIsospinSpace spP = spinIsospinSpace(2, 2, 2, 2, 2);
    ExplicitTensorTerm tP{&table.p30, 1, 1, 1, 0, 1, 1.0, &table};
    const PairOrbitalOperators refP =
        pairOrbitalOperators({{Bi, 1}, {Bj, 1}}, table, 2, 0, 2);
    const double radialP = refP.potential[(size_t)0 * 2 + 1];
    // The Cartesian x component is (Y_{1,-1}-Y_{1,1})/sqrt(2); for 3P0
    // and fixed m_s=+1 only the m_l=-1 channel contributes, giving
    // |CG(1,-1;1,+1|0,0)|^2 / 2 = 1/6 of the radial block.
    const double cgP30 = clebschGordan(2, 2, -2, 2, 0, 0);
    const double wantLin = 0.5 * cgP30 * cgP30 * radialP;
    const std::vector<double> gotLin = explicitPairWavePrimitiveLinearLinear(
        2, lin, spP, linK, spP, table, {tP}, 0);
    const std::vector<double> gotLinY = explicitPairWavePrimitiveLinearLinear(
        2, lin, spP, linK, spP, table, {tP}, 1);
    const std::vector<double> gotLinZ = explicitPairWavePrimitiveLinearLinear(
        2, lin, spP, linK, spP, table, {tP}, 2);
    std::printf("  Stage C L=1 3P0 calibration: got %.12g want %.12g\n",
                gotLin[0], wantLin);
    CHECK_CLOSE(gotLin[0], wantLin, 1e-11 * std::max(1.0, std::fabs(wantLin)));
    CHECK_CLOSE(gotLinY[0], wantLin, 1e-11 * std::max(1.0, std::fabs(wantLin)));
    CHECK_CLOSE(gotLinZ[0], 0.0, 1e-12 * std::max(1.0, std::fabs(radialP)));
#ifdef _OPENMP
    {
      const int originalThreads = omp_get_max_threads();
      Basis many = lin;
      many.shapes = 4;
      many.widths = {0.6, 1.0, 1.7, 3.0};
      many.directions = {1.0, -0.5, 0.25, 0.75};
      omp_set_num_threads(1);
      const std::vector<double> serial = explicitPairWavePrimitiveLinearLinear(
          2, many, spP, many, spP, table, {tP}, 0);
      omp_set_num_threads(4);
      const std::vector<double> parallel =
          explicitPairWavePrimitiveLinearLinear(2, many, spP, many, spP, table,
                                                {tP}, 0);
      omp_set_num_threads(originalThreads);
      CHECK(serial.size() == parallel.size());
      double diff = 0.0;
      for (size_t z = 0; z < std::min(serial.size(), parallel.size()); ++z)
        diff = std::max(diff, std::fabs(serial[z] - parallel[z]));
      const double scale = std::max(maxAbs(serial), maxAbs(parallel));
      CHECK(diff <= 1e-12 * std::max(1.0, scale));
    }
#endif
    // The S-wave pair block has no l=1 component for A=2.
    const SpinIsospinSpace spS0 = spinIsospinSpace(2, 0, 0);
    ExplicitTensorTerm tS0{&table.s1s0, 0, 0, 0, 0, 1, 1.0, &table};
    const std::vector<double> zeroLin = explicitPairWavePrimitiveLinearLinear(
        2, lin, spS0, linK, spS0, table, {tS0}, 0);
    CHECK(zeroLin.size() == 1);
    CHECK(maxAbs(zeroLin) < 1e-14);
    // Spin-isospin spaces must match the particle count.
    const SpinIsospinSpace spMismatch = spinIsospinSpace(3, 1, 1);
    bool threwSpace = false;
    try {
      (void)explicitPairWavePrimitiveQuadratic(2, bra, spMismatch, ket,
                                               spMismatch, table, {term}, 0);
    } catch (const std::invalid_argument &) {
      threwSpace = true;
    }
    CHECK(threwSpace);
    threwSpace = false;
    try {
      (void)explicitPairWavePrimitiveLinearLinear(2, lin, spMismatch, linK,
                                                  spMismatch, table, {tP}, 0);
    } catch (const std::invalid_argument &) {
      threwSpace = true;
    }
    CHECK(threwSpace);
  }

  // 2b2. R270 explicit A=3/4 L=1 linear-primitive table kernel parity with
  //      the analytic separable-pair projector. This is the independent
  //      guard for the Gaussian-moment mean-product factor 2 and the
  //      normalized-linear harmonic factor 3/(4 pi).
  {
    const double Rref = 2.0;
    const double R = 1.7;
    const RadialGrid grid = glTailGrid(64, 32, 8.0);
    const NNTable unit = separableTable(grid, 1.0, R);
    NNTable tab;
    tab.p = grid.p;
    tab.w = grid.w;
    tab.s1s0.resize(unit.s1s0.size());
    tab.s3s1.resize(unit.s3s1.size());
    const double gs = -12.0, gt = -6.0;
    for (size_t z = 0; z < unit.s1s0.size(); ++z) {
      tab.s1s0[z] = gs * unit.s1s0[z];
      tab.s3s1[z] = gt * unit.s3s1[z];
    }
    const SeparablePairForce sep{gs, R, gt, R};
    struct ParityCase {
      int particles;
      Basis basis;
      std::vector<std::pair<int, int>> sectors;
    };
    Basis xb3 =
        makeBasis(3, {{1.1, 0.35, 0.35, 0.85}, {0.9, -0.2, -0.2, 1.2}}, 2);
    xb3.directions = {0.8, -0.3, -0.4, 0.6};
    Basis xb4 = makeBasis(4,
                          {{0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8},
                           {0.6, -0.15, 0.05, -0.15, 1.3, 0.1, 0.05, 0.1, 1.0}},
                          2);
    xb4.directions = {0.8, -0.3, 0.4, 0.1, 0.5, -0.2};
    const std::vector<ParityCase> cases = {{3, xb3, {{1, 1}, {1, 3}}},
                                           {4, xb4, {{0, 0}}}};
    for (const ParityCase &pc : cases) {
      Basis phys = pc.basis;
      for (double &v : phys.widths)
        v /= (Rref * Rref);
      for (const auto &[twoS, twoT] : pc.sectors) {
        const SpinIsospinSpace sp = spinIsospinSpace(pc.particles, twoS, twoT);
        const std::vector<ExplicitPairTerm> terms = {
            {&tab.s1s0, 0, 0, 1, 1.0, &tab}, {&tab.s3s1, 0, 1, 0, 1.0, &tab}};
        const std::vector<double> a0 = explicitSeparablePairPotential(
            pc.particles, pc.basis, Rref, twoS, twoT, 0, sep);
        const std::vector<double> t0 =
            momentumExplicitPairOperator(pc.particles, phys, sp, tab, terms);
        const std::vector<double> a1 = explicitSeparablePairPotential(
            pc.particles, pc.basis, Rref, twoS, twoT, 1, sep);
        const std::vector<double> t1 = momentumExplicitLinearPairOperator(
            pc.particles, phys, sp, tab, terms, 0);
        CHECK(a0.size() == t0.size() && a1.size() == t1.size());
        CHECK(maxAbs(a0) > 1e-8 && maxAbs(a1) > 1e-8);
        CHECK(relDiff(a0, t0) < 1e-10);
        CHECK(relDiff(a1, t1) < 1e-10);
        std::printf("  A=%d explicit L=1 parity (%d,%d): scalar %.2e linear "
                    "%.2e\n",
                    pc.particles, twoS, twoT, relDiff(a0, t0), relDiff(a1, t1));
      }
    }
  }

  // 2c. Stage C L=1 diagonal table H0 operator: zero for A=2 (pure pair
  //     p-wave has no S-wave component), symmetric and component/direction
  //     invariant for A=3, and linear in the weighted table blocks.
  {
    const NNTable base = manufacturedTable(gSmall, -4.0, -2.5);
    NNTable table = base;
    const int np = (int)gSmall.p.size();
    table.p30.assign((size_t)np * np, 0.0);
    Basis lin2;
    lin2.particles = 2;
    lin2.dim = 1;
    lin2.shapes = 1;
    lin2.widths = {0.7};
    lin2.directions = {1.0};
    const SpinIsospinSpace sp20 = spinIsospinSpace(2, 0, 0);
    const std::vector<double> z2 = momentumExplicitLinearPairOperator(
        2, lin2, sp20, table, {{&table.s1s0, 0, 0, 1, 1.0, &table}});
    CHECK(z2.size() == 1);
    CHECK(maxAbs(z2) < 1e-14);

    Basis lin3 =
        makeBasis(3, {{1.1, 0.35, 0.35, 0.85}, {0.9, -0.2, -0.2, 1.2}}, 2);
    lin3.directions = {0.8, -0.3, -0.4, 0.6};
    const SpinIsospinSpace sp3 = spinIsospinSpace(3, 1, 1);
    const std::vector<ExplicitPairTerm> terms = {
        {&table.s1s0, 0, 0, 1, 1.0, &table},
        {&table.s3s1, 0, 1, 0, 1.0, &table}};
    const std::vector<double> op0 =
        momentumExplicitLinearPairOperator(3, lin3, sp3, table, terms, 0);
    const int N = sp3.dim * lin3.shapes;
    CHECK((int)op0.size() == N * N);
    double asym = 0.0;
    for (int r = 0; r < N; ++r)
      for (int c = 0; c < N; ++c)
        asym = std::max(
            asym, std::fabs(op0[(size_t)r * N + c] - op0[(size_t)c * N + r]));
    CHECK(asym <= 1e-11 * std::max(maxAbs(op0), 1e-30));
    double scale = maxAbs(op0);
    CHECK(scale > 1e-8);
    for (int comp = 1; comp < 3; ++comp) {
      const std::vector<double> opc =
          momentumExplicitLinearPairOperator(3, lin3, sp3, table, terms, comp);
      CHECK(relDiff(op0, opc) < 1e-11);
    }
    Basis lin3s = lin3;
    for (double &u : lin3s.directions)
      u *= -2.7;
    const std::vector<double> ops =
        momentumExplicitLinearPairOperator(3, lin3s, sp3, table, terms, 0);
    CHECK(relDiff(op0, ops) < 1e-11);
    const std::vector<double> opBoth = momentumExplicitLinearPairOperator(
        3, lin3, sp3, table,
        {{&table.s1s0, 0, 0, 1, 0.5, &table},
         {&table.s3s1, 0, 1, 0, 0.25, &table}});
    const std::vector<double> opSplit = momentumExplicitLinearPairOperator(
        3, lin3, sp3, table, {{&table.s1s0, 0, 0, 1, 0.5, &table}});
    const std::vector<double> opS3 = momentumExplicitLinearPairOperator(
        3, lin3, sp3, table, {{&table.s3s1, 0, 1, 0, 0.25, &table}});
    double addErr = 0.0, addScale = 0.0;
    for (size_t z = 0; z < opBoth.size(); ++z) {
      addScale = std::max(addScale, std::fabs(opSplit[z] + opS3[z]));
      addErr = std::max(addErr, std::fabs(opBoth[z] - (opSplit[z] + opS3[z])));
    }
    CHECK(addErr <= 1e-11 * std::max(1.0, addScale));
    bool threw = false;
    try {
      (void)momentumExplicitLinearPairOperator(
          3, lin3, sp3, table, {{&table.p30, 1, 1, 1, 1.0, &table}});
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    std::printf("  Stage C L=1 diagonal H0: scale %.6g asym rel %.2e dir "
                "rel %.2e\n",
                scale, asym / std::max(scale, 1e-30), relDiff(op0, ops));
  }

  // 2d. Direct double-sphere quadrature consistency check for the A=3
  //     linear S-wave pair operator with anisotropic widths (exercises the
  //     spectator contraction term; see the helper caveat above).
  {
    NNTable qt;
    qt.p = {0.30, 0.60, 0.90};
    qt.w = {0.30, 0.25, 0.20};
    const int qnp = (int)qt.p.size();
    qt.s1s0.assign((size_t)qnp * qnp, 0.0);
    for (int a = 0; a < qnp; ++a)
      for (int b = 0; b < qnp; ++b) {
        const double pp = qt.p[a], p = qt.p[b];
        qt.s1s0[(size_t)a * qnp + b] =
            -2.1 * std::exp(-0.27 * (pp * pp + p * p)) * (1.0 + 0.15 * pp * p);
      }
    Basis b;
    b.particles = 3;
    b.dim = 2;
    b.shapes = 1;
    b.widths = {1.15, 0.32, 0.32, 0.86};
    b.directions = {0.9, 0.4};
    const SpinIsospinSpace sp = spinIsospinSpace(3, 1, 1);
    const std::vector<double> op = momentumExplicitLinearPairOperator(
        3, b, sp, qt, {{&qt.s1s0, 0, 0, 1, 1.0, &qt}});
    const std::vector<double> ref =
        directLinearS0A3Quadrature(b, sp, qt, qt.s1s0, 12, 24);
    const double err = relDiff(op, ref);
    std::printf("  A=3 linear S-wave direct quadrature: rel %.3e (scale "
                "%.3e)\n",
                err, std::max(maxAbs(op), maxAbs(ref)));
    CHECK(maxAbs(ref) > 1e-8);
    CHECK(err < 1e-8);
  }

  // 2e. A=3 direct double-sphere quadrature consistency checks for general
  //     quadratic and linear-linear pair-wave kernels on P/F/off-diagonal
  //     channels (independent coverage is in
  //     checkIndependentPositionReference).
  {
    NNTable qt;
    qt.p = {0.30, 0.60, 0.90};
    qt.w = {0.30, 0.25, 0.20};
    const int qnp = (int)qt.p.size();
    std::vector<double> vals((size_t)qnp * qnp, 0.0);
    for (int a = 0; a < qnp; ++a)
      for (int b = 0; b < qnp; ++b) {
        const double pp = qt.p[a], p = qt.p[b];
        vals[(size_t)a * qnp + b] =
            -1.3 * std::exp(-0.24 * (pp * pp + p * p)) * (1.0 + 0.11 * pp * p);
      }
    Basis b;
    b.particles = 3;
    b.dim = 2;
    b.shapes = 1;
    b.widths = {1.15, 0.32, 0.32, 0.86};
    b.directions = {0.9, 0.4};
    const SpinIsospinSpace sp = spinIsospinSpace(3, 3, 1);
    const SpinIsospinSpace spRef = spinIsospinSpace(3, 1, 1);
    const ExplicitTensorTerm tP30{&vals, 1, 1, 1, 0, 1, 1.0, &qt};
    const ExplicitTensorTerm tPF{&vals, 1, 3, 1, 2, 1, 1.0, &qt};
    for (const ExplicitTensorTerm &term : {tP30, tPF}) {
      // Reference S=1/2 highest weight to the S'=3/2 partner; choose the
      // magnetic sector carrying the requested L=2 component.
      for (int c = 0; c < 5; ++c) {
        const int twoMSp = c == 0 ? 1 : (c <= 2 ? 3 : -3);
        const SpinIsospinSpace ketSpace = spinIsospinSpace(3, 3, 1, twoMSp, 1);
        const std::vector<double> qgot = explicitPairWavePrimitiveQuadratic(
            3, b, spRef, b, ketSpace, qt, {term}, c);
        const std::vector<double> qref = directPairWaveA3Quadrature(
            b, spRef, ketSpace, qt, term, c, false, 10, 20);
        const double qerr = relDiff(qgot, qref);
        CHECK(maxAbs(qref) > 1e-8);
        CHECK(qerr < 1e-6);
        if (c == 0 || c == 2 || c == 4)
          std::printf("  A=3 pair-wave quadrature P/F (lp=%d,l=%d,c=%d): "
                      "quad %.2e scale %.2e\n",
                      term.lp, term.l, c, qerr, maxAbs(qref));
      }
      for (int c = 0; c < 3; ++c) {
        const std::vector<double> lgot = explicitPairWavePrimitiveLinearLinear(
            3, b, sp, b, sp, qt, {term}, c);
        const std::vector<double> lref =
            directPairWaveA3Quadrature(b, sp, sp, qt, term, c, true, 10, 20);
        const double lerr = relDiff(lgot, lref);
        CHECK(maxAbs(lref) > 1e-8);
        CHECK(lerr < 1e-6);
        if (c == 0 || c == 1 || c == 2)
          std::printf("  A=3 pair-wave quadrature P/F (lp=%d,l=%d,lin c=%d): "
                      "lin %.2e scale %.2e\n",
                      term.lp, term.l, c, lerr, maxAbs(lref));
      }
      // General quadratic-quadratic kernel against direct double-sphere
      // integration (real component weights; diagonal components nonzero).
      for (const auto &cc :
           {std::pair<int, int>{0, 0}, std::pair<int, int>{2, 2},
            std::pair<int, int>{3, 3}}) {
        const CartesianWeight wb = solidHarmonicWeight(cc.first);
        const CartesianWeight wk = solidHarmonicWeight(cc.second);
        std::array<std::complex<double>, 9> awb{}, awk{};
        for (int z = 0; z < 9; ++z) {
          awb[(size_t)z] = std::complex<double>(wb[(size_t)z], 0.0);
          awk[(size_t)z] = std::complex<double>(wk[(size_t)z], 0.0);
        }
        const auto qq = explicitPairWavePrimitiveQuadraticQuadratic(
            3, b, sp, awb, b, sp, awk, qt, {term});
        const auto qqref = directPairWaveQuadraticQuadratic(
            3, b, sp, sp, qt, term, cc.first, cc.second, 8, 16);
        double err = 0.0, scale = 0.0;
        for (size_t z = 0; z < qq.size() && z < qqref.size(); ++z) {
          err = std::max(err, std::abs(qq[z] - qqref[z]));
          scale = std::max(scale, std::abs(qqref[z]));
        }
        const double qerr = err / std::max(scale, 1e-30);
        CHECK(qq.size() == qqref.size());
        CHECK(scale > 1e-8);
        CHECK(qerr < 1e-5);
        if (cc.first == 0 || cc.first == 2)
          std::printf("  A=3 pair-wave quadrature P/F (lp=%d,l=%d,qq c=%d): "
                      "rel %.2e scale %.2e\n",
                      term.lp, term.l, cc.first, qerr, scale);
      }
    }
  }

  // 2e2. Rotational-consistency gates for the quadratic-quadratic kernel.
  checkQuadraticPairWaveConsistency();

  // 2e3. Independent position-space separable reference (no production
  // angular reduction).
  checkIndependentPositionReference();

  // 2f. General quadratic-quadratic pair-wave kernel matches the dedicated
  //     D3D1 weighted primitive (A=3, all components plus a cross
  //     component; A=4 geometry).
  {
    const RadialGrid gq = glTailGrid(8, 4, 8.0);
    NNTable tq = separableTable(gq, -8.0, 1.5);
    const int npq = tq.size();
    tq.d3d1.assign((size_t)npq * npq, 0.0);
    for (int a = 0; a < npq; ++a)
      for (int b = 0; b < npq; ++b) {
        const double pp = gq.p[a], p = gq.p[b];
        tq.d3d1[(size_t)a * npq + b] =
            -1.4 * std::exp(-0.24 * (pp * pp + p * p)) * (1.0 + 0.08 * pp * p);
      }
    Basis b3;
    b3.particles = 3;
    b3.dim = 2;
    b3.shapes = 1;
    b3.widths = {1.15, 0.32, 0.32, 0.86};
    b3.directions = {0.9, 0.4};
    {
      const SpinIsospinSpace sp3 = spinIsospinSpace(3, 3, 1);
      ExplicitPairTerm tp{&tq.d3d1, 2, 1, 0, 1.0, &tq};
      ExplicitTensorTerm tt{&tq.d3d1, 2, 2, 1, 1, 0, 1.0, &tq};
      for (int trial = 0; trial < 6; ++trial) {
        const int cb = trial < 5 ? trial : 1;
        const int ck = trial < 5 ? trial : 2;
        const auto oldM = momentumExplicitQuadraticD3D1Primitive(
            3, b3, sp3, cb, b3, sp3, ck, tq, {tp});
        const CartesianWeight wb = solidHarmonicWeight(cb);
        const CartesianWeight wk = solidHarmonicWeight(ck);
        std::array<std::complex<double>, 9> awb{}, awk{};
        for (int z = 0; z < 9; ++z) {
          awb[(size_t)z] = std::complex<double>(wb[(size_t)z], 0.0);
          awk[(size_t)z] = std::complex<double>(wk[(size_t)z], 0.0);
        }
        const auto newM = explicitPairWavePrimitiveQuadraticQuadratic(
            3, b3, sp3, awb, b3, sp3, awk, tq, {tt});
        CHECK(oldM.size() == newM.size());
        double err = 0.0, scale = 0.0;
        for (size_t z = 0; z < oldM.size() && z < newM.size(); ++z) {
          err = std::max(err, std::abs(oldM[z] - newM[z]));
          scale = std::max(scale, std::abs(oldM[z]));
        }
        CHECK(err < 1e-11 * std::max(1.0, scale));
        if (trial == 0) {
          CHECK(scale > 1e-10);
          std::printf("  A=3 quadratic-quadratic D3D1 match: err %.2e "
                      "(scale %.2e)\n",
                      err, scale);
        }
      }
    }
    {
      Basis b4;
      b4.particles = 4;
      b4.dim = 3;
      b4.shapes = 1;
      b4.widths = {0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8};
      b4.directions = {1.0, 0.2, -0.3};
      const SpinIsospinSpace sp4 = spinIsospinSpace(4, 4, 0);
      ExplicitPairTerm tp{&tq.d3d1, 2, 1, 0, 1.0, &tq};
      ExplicitTensorTerm tt{&tq.d3d1, 2, 2, 1, 1, 0, 1.0, &tq};
      const auto oldM = momentumExplicitQuadraticD3D1Primitive(
          4, b4, sp4, 0, b4, sp4, 0, tq, {tp});
      const CartesianWeight w0 = solidHarmonicWeight(0);
      std::array<std::complex<double>, 9> aw{};
      for (int z = 0; z < 9; ++z)
        aw[(size_t)z] = std::complex<double>(w0[(size_t)z], 0.0);
      const auto newM = explicitPairWavePrimitiveQuadraticQuadratic(
          4, b4, sp4, aw, b4, sp4, aw, tq, {tt});
      double err = 0.0, scale = 0.0;
      for (size_t z = 0; z < oldM.size() && z < newM.size(); ++z) {
        err = std::max(err, std::abs(oldM[z] - newM[z]));
        scale = std::max(scale, std::abs(oldM[z]));
      }
      CHECK(oldM.size() == newM.size());
      CHECK(scale > 1e-10);
      CHECK(err < 1e-11 * std::max(1.0, scale));
      // Independent A=4 direct double-sphere quadrature for a P-wave term.
      NNTable q4;
      q4.p = {0.30, 0.60};
      q4.w = {0.30, 0.25};
      q4.s3s1 = {-1.2, -0.4, -0.4, -0.7};
      ExplicitTensorTerm t4{&q4.s3s1, 1, 1, 1, 0, 1, 1.0, &q4};
      const CartesianWeight w4 = solidHarmonicWeight(0);
      std::array<std::complex<double>, 9> a4{};
      for (int z = 0; z < 9; ++z)
        a4[(size_t)z] = std::complex<double>(w4[(size_t)z], 0.0);
      const auto got4 = explicitPairWavePrimitiveQuadraticQuadratic(
          4, b4, sp4, a4, b4, sp4, a4, q4, {t4});
      const auto ref4 = directPairWaveQuadraticQuadratic(4, b4, sp4, sp4, q4,
                                                         t4, 0, 0, 6, 12);
      double errQ4 = 0.0, scaleQ4 = 0.0;
      for (size_t z = 0; z < got4.size() && z < ref4.size(); ++z) {
        errQ4 = std::max(errQ4, std::abs(got4[z] - ref4[z]));
        scaleQ4 = std::max(scaleQ4, std::abs(ref4[z]));
      }
      CHECK(got4.size() == ref4.size());
      CHECK(scaleQ4 > 1e-10);
      CHECK(errQ4 < 1e-8 * scaleQ4);
      // The D3D1 "match" above is an aliasing/regression check (both kernels
      // share the arithmetic order for this channel at A=4); the P-wave
      // quadrature is the independent angular check.
      std::printf("  A=4 quadratic-quadratic D3D1 aliasing err %.2e "
                  "(scale %.2e); P-wave quadrature rel %.2e\n",
                  err, scale, errQ4 / std::max(scaleQ4, 1e-30));
    }
    // A=2 quadratic-quadratic direct quadrature for the D3D1 block.
    {
      Basis b2;
      b2.particles = 2;
      b2.dim = 1;
      b2.shapes = 1;
      b2.widths = {0.7};
      b2.directions = {1.0};
      const SpinIsospinSpace sp2 = spinIsospinSpace(2, 2, 0, 2, 0);
      NNTable q2;
      q2.p = {0.30, 0.60, 0.90};
      q2.w = {0.30, 0.25, 0.20};
      q2.d3d1 = {0.4, -0.2, 0.1, -0.2, 0.5, 0.3, 0.1, 0.3, -0.6};
      ExplicitTensorTerm t2{&q2.d3d1, 2, 2, 1, 1, 0, 1.0, &q2};
      const CartesianWeight w2 = solidHarmonicWeight(0);
      std::array<std::complex<double>, 9> a2{};
      for (int z = 0; z < 9; ++z)
        a2[(size_t)z] = std::complex<double>(w2[(size_t)z], 0.0);
      const auto got2 = explicitPairWavePrimitiveQuadraticQuadratic(
          2, b2, sp2, a2, b2, sp2, a2, q2, {t2});
      const auto ref2 = directPairWaveQuadraticQuadratic(2, b2, sp2, sp2, q2,
                                                         t2, 0, 0, 8, 16);
      double errQ2 = 0.0, scaleQ2 = 0.0;
      for (size_t z = 0; z < got2.size() && z < ref2.size(); ++z) {
        errQ2 = std::max(errQ2, std::abs(got2[z] - ref2[z]));
        scaleQ2 = std::max(scaleQ2, std::abs(ref2[z]));
      }
      CHECK(got2.size() == ref2.size());
      CHECK(scaleQ2 > 1e-10);
      CHECK(errQ2 < 1e-8 * scaleQ2);
      std::printf("  A=2 quadratic-quadratic direct quadrature rel %.2e\n",
                  errQ2 / std::max(scaleQ2, 1e-30));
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
      std::vector<double> extra =
          momentumPairOperator(particles, basis, combined, NNBlock::S3S1);
      SolveExtras extras;
      extras.extraPotentials[0] = &extra;
      const SolveResult su = solveNucleus(
          particles, {0.0}, fsu4, basis, 2, 1e-8, "0", 0.0, nullptr, nullptr,
          nullptr, EigenOptions{}, nullptr, PhysConst{}, extras);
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
      std::vector<double> extra = momentumSpinLocalPotential(
          particles, spinBasis, table, force.rangeFm);
      SolveExtras extras;
      extras.extraPotentials[0] = &extra;
      for (double h0 : {0.0, 5.0}) {
        const std::vector<double> h = explicitHamiltonian(m, v, h0, pc);
        const int N = m.internalDim * m.shapes;
        const DenseSolution ex = denseSolve(m.overlap, h, N, 2e-8);
        const SolveResult sl = solveNucleus(
            particles, {h0}, force, spinBasis, 3, 1e-8, "0", 2e-8, nullptr,
            nullptr, nullptr, EigenOptions{}, nullptr, PhysConst{}, extras);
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

  // 9. P6d-2 (R60): L=2 diagonal l=2 (D3D1) pair-orbital kernel on
  //    quadratic primitives.
  {
    const RadialGrid gD = glTailGrid(18, 8, 8.0);
    const int npD = (int)gD.p.size();
    NNTable table;
    table.p = gD.p;
    table.w = gD.w;
    const size_t nn = (size_t)npD * npD;
    table.s1s0.assign(nn, 0.0);
    table.s3s1.assign(nn, 0.0);
    table.d3d1.assign(nn, 0.0);
    for (int a = 0; a < npD; ++a)
      for (int b = 0; b < npD; ++b) {
        const double pp = gD.p[a], p = gD.p[b];
        table.d3d1[(size_t)a * npD + b] =
            -3.2 * std::exp(-0.21 * (pp * pp + p * p)) *
            (1.0 + 0.17 * pp * p - 0.08 * pp * pp * p * p);
      }
    auto throws = [](auto fn) {
      bool threw = false;
      try {
        fn();
      } catch (const std::invalid_argument &) {
        threw = true;
      }
      return threw;
    };
    {
      Basis b3 = makeBasis(3, kTritonWidths, 1);
      b3.directions = {1.0, 0.0};
      // Basis directions are required for the L=2 quadratic sectors.
      Basis noDir = b3;
      noDir.directions.clear();
      CHECK(throws([&] {
        (void)momentumExplicitQuadraticPairOperator(
            3, noDir, spinIsospinSpace(3, 1, 1), table,
            {{&table.d3d1, 2, 1, 0, 1.0, &table}});
      }));
      // l = 2 only supports the D3D1 channel (s=1,t=0), and l other than
      // 0/2 is rejected.
      const SpinIsospinSpace sp = spinIsospinSpace(3, 1, 1);
      CHECK(throws([&] {
        (void)momentumExplicitQuadraticPairOperator(
            3, b3, sp, table, {{&table.d3d1, 2, 0, 1, 1.0, &table}});
      }));
      CHECK(throws([&] {
        (void)momentumExplicitQuadraticPairOperator(
            3, b3, sp, table, {{&table.d3d1, 2, 1, 1, 1.0, &table}});
      }));
      CHECK(throws([&] {
        (void)momentumExplicitQuadraticPairOperator(
            3, b3, sp, table, {{&table.d3d1, 1, 1, 0, 1.0, &table}});
      }));
      CHECK(throws([&] {
        (void)momentumExplicitQuadraticPairOperator(
            3, b3, sp, table, {{&table.d3d1, 2, 1, 0, 1.0, nullptr}});
      }));
      // Empty or zero-strength l = 2 term gives the zero matrix.
      const auto z =
          momentumExplicitQuadraticPairOperator(3, b3, sp, table, {});
      CHECK(z.size() == (size_t)(sp.dim * 1) * (sp.dim * 1));
      CHECK(maxAbs(z) == 0.0);
      const auto z0 = momentumExplicitQuadraticPairOperator(
          3, b3, sp, table, {{&table.d3d1, 2, 1, 0, 0.0, &table}});
      CHECK(maxAbs(z0) == 0.0);
    }

    // 9a. A=2 reduction: the product |l=2,m_l=0; S=1,M_S=1> diagonal
    //     D3D1 matrix element is CG(2 0 1 1|1 1)^2 = 1/10 times the
    //     coupled radial block of pairOrbitalOperators. For M_S=0 the
    //     factor is CG(2 0 1 0|1 0)^2 = 4/10.
    {
      const std::vector<double> widths = {0.35, 0.7, 1.3, 2.2};
      for (double dirScale : {1.0, -1.7}) {
        Basis basis;
        basis.particles = 2;
        basis.dim = 1;
        basis.shapes = (int)widths.size();
        basis.widths = widths;
        basis.directions.assign(widths.size(), dirScale);
        std::vector<PairOrbitalState> states;
        for (double b : widths)
          states.push_back({b, 2});
        const PairOrbitalOperators ref =
            pairOrbitalOperators(states, table, 2, 2, 0);
        for (int twoMS : {2, 0}) {
          const SpinIsospinSpace sp = spinIsospinSpace(2, 2, 0, twoMS, 0);
          const std::vector<double> op = momentumExplicitQuadraticPairOperator(
              2, basis, sp, table, {{&table.d3d1, 2, 1, 0, 1.0, &table}});
          const double factor = twoMS == 2 ? 0.1 : 0.4;
          double err = 0.0, scale = 0.0;
          for (size_t z = 0; z < op.size(); ++z) {
            const double want = factor * ref.potential[z];
            scale = std::max(scale, std::fabs(want));
            err = std::max(err, std::fabs(op[z] - want));
          }
          std::printf("  A=2 D3D1 M_S=%d/2 (dir %.1f): rel %.3e (factor "
                      "%.1f)\n",
                      twoMS, dirScale, err / std::max(scale, 1e-30), factor);
          CHECK(err < 1e-10 * std::max(scale, 1e-30));
        }
      }
    }

    // 9a2. Component independence: summing the A=2 matrix element over
    //      the three spin magnetic sectors (a trace over pair spin) gives
    //      the spin-scalar part (2j+1)/(2l+1) = 3/5 of the radial DWave
    //      block for every solid-harmonic component c = 0..4.
    {
      const std::vector<double> widths = {0.35, 0.7, 1.3, 2.2};
      Basis basis;
      basis.particles = 2;
      basis.dim = 1;
      basis.shapes = (int)widths.size();
      basis.widths = widths;
      basis.directions.assign(widths.size(), 1.0);
      std::vector<PairOrbitalState> states;
      for (double b : widths)
        states.push_back({b, 2});
      const PairOrbitalOperators ref =
          pairOrbitalOperators(states, table, 2, 2, 0);
      const int n = (int)widths.size();
      std::vector<double> firstTrace((size_t)n * n, 0.0);
      double compDiff = 0.0;
      for (int comp = 0; comp < 5; ++comp) {
        std::vector<double> trace((size_t)n * n, 0.0);
        for (int twoMS : {-2, 0, 2}) {
          const SpinIsospinSpace sp = spinIsospinSpace(2, 2, 0, twoMS, 0);
          const std::vector<double> op = momentumExplicitQuadraticPairOperator(
              2, basis, sp, table, {{&table.d3d1, 2, 1, 0, 1.0, &table}}, comp);
          for (size_t z = 0; z < trace.size(); ++z)
            trace[z] += op[z];
        }
        double err = 0.0, scale = 0.0;
        for (size_t z = 0; z < trace.size(); ++z) {
          const double want = 0.6 * ref.potential[z];
          scale = std::max(scale, std::fabs(want));
          err = std::max(err, std::fabs(trace[z] - want));
        }
        if (comp == 0)
          firstTrace = trace;
        else
          for (size_t z = 0; z < trace.size(); ++z)
            compDiff = std::max(compDiff, std::fabs(trace[z] - firstTrace[z]));
        std::printf("  A=2 D3D1 component %d spin-trace rel %.3e\n", comp,
                    err / std::max(scale, 1e-30));
        CHECK(err < 1e-10 * std::max(scale, 1e-30));
      }
      const double traceScale = std::max(maxAbs(firstTrace), 1e-30);
      CHECK(compDiff <= 1e-10 * traceScale);
      // The spin-trace is also independent of the quadratic component c
      // to 1e-10 by the rotational trace identity above.
      std::printf("  A=2 D3D1 component trace max diff %.3e\n", compDiff);
    }

    // 9b. Hermiticity, direction independence, M_T independence and
    //     l=0/l=2 additivity for A=3 and A=4 quadratic sectors.
    {
      for (int particles : {3, 4}) {
        const int twoS = particles == 3 ? 1 : 0;
        const int twoT = particles == 3 ? 1 : 0;
        const Basis base = makeBasis(
            particles, particles == 3 ? kTritonWidths : kAlphaWidths, 2);
        Basis basis = base;
        if (particles == 3)
          basis.directions = {1.0, 0.0, 0.7, -0.4};
        else
          basis.directions = {0.9, 0.2, -0.3, 0.4, -0.8, 0.5};
        const SpinIsospinSpace sp = spinIsospinSpace(particles, twoS, twoT);
        const std::vector<ExplicitPairTerm> terms = {
            {&table.d3d1, 2, 1, 0, 1.0, &table}};
        const std::vector<double> op = momentumExplicitQuadraticPairOperator(
            particles, basis, sp, table, terms);
        const int N = sp.dim * basis.shapes;
        double asym = 0.0;
        for (int r = 0; r < N; ++r)
          for (int c = 0; c < N; ++c)
            asym = std::max(
                asym, std::fabs(op[(size_t)r * N + c] - op[(size_t)c * N + r]));
        CHECK(asym <= 1e-11 * std::max(maxAbs(op), 1e-30));
        // Scaling/negating every global direction cancels between the
        // quadratic primitive and its shape normalization.
        Basis scaled = basis;
        for (double &u : scaled.directions)
          u *= 2.3;
        const std::vector<double> opScaled =
            momentumExplicitQuadraticPairOperator(particles, scaled, sp, table,
                                                  terms);
        CHECK(relDiff(op, opScaled) < 1e-11);
        double mtErr = 0.0;
        for (int twoMT : {-twoT, twoT}) {
          const SpinIsospinSpace spT =
              spinIsospinSpace(particles, twoS, twoT, twoS, twoMT);
          const std::vector<double> opT = momentumExplicitQuadraticPairOperator(
              particles, basis, spT, table, terms);
          mtErr = std::max(mtErr, relDiff(op, opT));
          CHECK(relDiff(op, opT) < 1e-11);
        }
        const std::vector<double> opL0 = momentumExplicitQuadraticPairOperator(
            particles, basis, sp, table, {{&table.d3d1, 0, 1, 0, 1.0, &table}});
        const std::vector<double> opBoth =
            momentumExplicitQuadraticPairOperator(
                particles, basis, sp, table,
                {{&table.d3d1, 0, 1, 0, 1.0, &table},
                 {&table.d3d1, 2, 1, 0, 1.0, &table}});
        double addErr = 0.0, addScale = 0.0;
        for (size_t z = 0; z < op.size(); ++z) {
          addScale = std::max(addScale, std::fabs(op[z] + opL0[z]));
          addErr = std::max(addErr, std::fabs(opBoth[z] - (op[z] + opL0[z])));
        }
        std::printf("  A=%d D3D1: asym %.2e, dir rel %.2e, M_T rel %.2e, "
                    "mixed rel %.2e\n",
                    particles, asym / std::max(maxAbs(op), 1e-30),
                    relDiff(op, opScaled), mtErr,
                    addErr / std::max(addScale, 1e-30));
        CHECK(addErr <= 1e-11 * std::max(addScale, 1e-30));
      }
    }

    // 9c. Direct double-sphere angular quadrature on a small one-shape
    //     A=3 basis (fully spin-polarized S=3/2,T=1/2 sector): the full
    //     Wick polynomial and spin-angular kernel are integrated
    //     numerically without the Bessel/Gaunt reduction.
    {
      NNTable qt;
      qt.p = {0.30, 0.60, 0.90};
      qt.w = {0.30, 0.25, 0.20};
      const int qnp = (int)qt.p.size();
      qt.d3d1.assign((size_t)qnp * qnp, 0.0);
      for (int a = 0; a < qnp; ++a)
        for (int b = 0; b < qnp; ++b) {
          const double pp = qt.p[a], p = qt.p[b];
          qt.d3d1[(size_t)a * qnp + b] =
              -2.4 * std::exp(-0.32 * (pp * pp + p * p)) *
              (1.0 + 0.25 * pp * p - 0.10 * pp * pp * p * p);
        }
      Basis basis;
      basis.particles = 3;
      basis.dim = 2;
      basis.shapes = 1;
      basis.widths = {1.15, 0.32, 0.32, 0.86};
      basis.directions = {1.0, 0.0};
      const SpinIsospinSpace sp = spinIsospinSpace(3, 3, 1);
      CHECK(sp.dim == 2);
      const std::vector<double> op = momentumExplicitQuadraticPairOperator(
          3, basis, sp, qt, {{&qt.d3d1, 2, 1, 0, 1.0, &qt}});
      const std::vector<std::complex<double>> refC =
          directD3D1A3Quadrature(basis, sp, qt, qt.d3d1, 8, 16);
      std::vector<double> ref(refC.size());
      double imagRef = 0.0;
      for (size_t z = 0; z < ref.size(); ++z) {
        ref[z] = refC[z].real();
        imagRef = std::max(imagRef, std::fabs(refC[z].imag()));
      }
      const double err = relDiff(op, ref);
      std::printf("  A=3 D3D1 direct quadrature: rel %.3e (scale %.3e)\n", err,
                  std::max(maxAbs(op), maxAbs(ref)));
      CHECK(maxAbs(ref) > 1e-8);
      CHECK(imagRef < 1e-10 * std::max(maxAbs(ref), 1e-30));
      CHECK(err < 1e-7);
    }
  }

  // 10. P6d-3 (R61a): cross-channel D3D1 primitive matrix and J-coupled
  //     L=2 partner sectors.
  {
    NNTable qt;
    qt.p = {0.40, 0.80};
    qt.w = {0.30, 0.20};
    const int qnp = (int)qt.p.size();
    qt.d3d1.assign((size_t)qnp * qnp, 0.0);
    for (int a = 0; a < qnp; ++a)
      for (int b = 0; b < qnp; ++b) {
        const double pp = qt.p[a], p = qt.p[b];
        qt.d3d1[(size_t)a * qnp + b] =
            -1.7 * std::exp(-0.25 * (pp * pp + p * p)) * (1.0 + 0.2 * pp * p);
      }
    // 10a. Same component/space matches the R60 primitive matrix for
    //      component 0 and component 2 at A=3.
    {
      Basis b3 = makeBasis(3, kTritonWidths, 1);
      b3.directions = {1.0, 0.0};
      const SpinIsospinSpace sp = spinIsospinSpace(3, 3, 1);
      const std::vector<ExplicitPairTerm> terms = {
          {&qt.d3d1, 2, 1, 0, 1.0, &qt}};
      for (int comp : {0, 2}) {
        const std::vector<double> r60 =
            momentumExplicitQuadraticPairOperator(3, b3, sp, qt, terms, comp);
        const std::vector<std::complex<double>> cross =
            momentumExplicitQuadraticD3D1Primitive(3, b3, sp, comp, b3, sp,
                                                   comp, qt, terms);
        std::vector<double> crossRe(cross.size());
        double maxIm = 0.0;
        for (size_t z = 0; z < cross.size(); ++z) {
          crossRe[z] = cross[z].real();
          maxIm = std::max(maxIm, std::fabs(cross[z].imag()));
        }
        CHECK(relDiff(r60, crossRe) < 1e-10);
        CHECK(maxIm < 1e-10 * std::max(maxAbs(r60), 1e-30));
      }
      bool threw = false;
      try {
        (void)momentumExplicitQuadraticD3D1Primitive(
            3, b3, sp, 0, b3, sp, 0, qt, {{&qt.d3d1, 0, 1, 0, 1.0, &qt}});
      } catch (const std::invalid_argument &) {
        threw = true;
      }
      CHECK(threw);
    }

    // 10b. A=2 cross-channel matrix elements: for every bra/ket component
    //      and spin magnetic pair, the primitive matrix equals the CG /
    //      solid-harmonic factor T times the radial DWave block.
    const std::vector<double> widths = {0.55, 1.10};
    const int nA = (int)widths.size();
    Basis b2;
    b2.particles = 2;
    b2.dim = 1;
    b2.shapes = nA;
    b2.widths = widths;
    b2.directions.assign(nA, 1.0);
    std::vector<PairOrbitalState> states;
    for (double b : widths)
      states.push_back({b, 2});
    const PairOrbitalOperators ref = pairOrbitalOperators(states, qt, 2, 2, 0);
    auto expectedT = [](int cb, int twoMSb, int ck, int twoMSk) {
      std::complex<double> sum(0.0, 0.0);
      for (int ml = -2; ml <= 2; ++ml) {
        const int twoMtot = 2 * ml + twoMSb;
        if (std::abs(twoMtot) > 2)
          continue;
        const double cgb = clebschGordan(4, 2, 2 * ml, twoMSb, 2, twoMtot);
        if (cgb == 0.0)
          continue;
        for (int mlk = -2; mlk <= 2; ++mlk) {
          if (2 * mlk + twoMSk != twoMtot)
            continue;
          const double cgk = clebschGordan(4, 2, 2 * mlk, twoMSk, 2, twoMtot);
          if (cgk == 0.0)
            continue;
          sum += cgb * cgk * std::conj(l2HarmonicOverlap(cb, ml)) *
                 l2HarmonicOverlap(ck, mlk);
        }
      }
      return sum;
    };
    const int twoMSVals[3] = {-2, 0, 2};
    double maxImagT = 0.0, worst = 0.0;
    const int nCh = 15;
    std::vector<std::complex<double>> TmatComplex((size_t)nCh * nCh);
    for (int cb = 0; cb < 5; ++cb)
      for (int ib = 0; ib < 3; ++ib)
        for (int ck = 0; ck < 5; ++ck)
          for (int ik = 0; ik < 3; ++ik) {
            const int twoMSb = twoMSVals[ib];
            const int twoMSk = twoMSVals[ik];
            const std::complex<double> T = expectedT(cb, twoMSb, ck, twoMSk);
            maxImagT = std::max(maxImagT, std::fabs(T.imag()));
            const SpinIsospinSpace spB = spinIsospinSpace(2, 2, 0, twoMSb, 0);
            const SpinIsospinSpace spK = spinIsospinSpace(2, 2, 0, twoMSk, 0);
            const std::vector<std::complex<double>> op =
                momentumExplicitQuadraticD3D1Primitive(
                    2, b2, spB, cb, b2, spK, ck, qt,
                    {{&qt.d3d1, 2, 1, 0, 1.0, &qt}});
            for (int i = 0; i < nA; ++i)
              for (int j = 0; j < nA; ++j) {
                const std::complex<double> want =
                    T * ref.potential[(size_t)i * nA + j];
                const std::complex<double> got = op[(size_t)i * nA + j];
                worst = std::max(worst, std::abs(got - want));
              }
            const int chb = ib * 5 + cb;
            const int chk = ik * 5 + ck;
            TmatComplex[(size_t)chb * nCh + chk] = T;
          }
    const double scale = ref.potential[0] > 0.0 ? ref.potential[0] : 1.0;
    std::printf("  R61a A=2 cross D3D1: rel %.2e\n",
                worst / std::max(std::fabs(scale), 1e-30));
    CHECK(worst < 1e-9 * std::max(std::fabs(scale), 1e-30));

    // Hermiticity of the product-channel angular matrix T_{bk} =
    // conj(T_{kb}) and the stored phase convention.
    double hermErr = 0.0;
    for (int a = 0; a < nCh; ++a)
      for (int b = 0; b < nCh; ++b) {
        hermErr = std::max(
            hermErr, std::abs(TmatComplex[(size_t)a * nCh + b] -
                              std::conj(TmatComplex[(size_t)b * nCh + a])));
      }
    CHECK(hermErr < 1e-12 * std::max(1.0, scale));
    CHECK(std::abs(l2ComponentPhase(0) - 1.0) < 1e-15);
    CHECK(std::abs(l2ComponentPhase(2) - std::complex<double>(0.0, 1.0)) <
          1e-15);

    // 10c. J-coupled transform unitarity and A=2 selection: in the
    //      J-coupled basis D3D1 is diagonal in J' and reproduces the
    //      coupled radial {3}D{1} block only for J=1.
    const auto transforms = l2CoupledTransforms(2, 2, 2);
    CHECK(transforms.size() == 3);
    double orthErr = 0.0;
    for (size_t a = 0; a < transforms.size(); ++a)
      for (size_t b = 0; b < transforms.size(); ++b) {
        std::complex<double> ov(0.0, 0.0);
        for (int ch = 0; ch < nCh; ++ch) {
          const std::complex<double> ua(transforms[a].re[(size_t)ch],
                                        transforms[a].im[(size_t)ch]);
          const std::complex<double> ub(transforms[b].re[(size_t)ch],
                                        transforms[b].im[(size_t)ch]);
          ov += std::conj(ua) * ub;
        }
        const double want = (a == b) ? 1.0 : 0.0;
        orthErr = std::max(orthErr, std::fabs(std::abs(ov) - want));
      }
    double jWorst = 0.0, jDiag = 0.0;
    for (size_t a = 0; a < transforms.size(); ++a)
      for (size_t b = 0; b < transforms.size(); ++b) {
        std::complex<double> val(0.0, 0.0);
        for (int chb = 0; chb < nCh; ++chb)
          for (int chk = 0; chk < nCh; ++chk) {
            const std::complex<double> ua(transforms[a].re[(size_t)chb],
                                          transforms[a].im[(size_t)chb]);
            const std::complex<double> ub(transforms[b].re[(size_t)chk],
                                          transforms[b].im[(size_t)chk]);
            val += std::conj(ua) * TmatComplex[(size_t)chb * nCh + chk] * ub;
          }
        if (a == 0 && b == 0) {
          jDiag = val.real();
          CHECK(std::fabs(val.imag()) < 1e-10);
          CHECK_CLOSE(jDiag, 1.0, 1e-10);
        } else {
          jWorst = std::max(jWorst, std::abs(val));
        }
      }
    std::printf("  R61a J-coupled A=2: orth %.2e, J=1 factor %.6g, "
                "other max %.2e\n",
                orthErr, jDiag, jWorst);
    CHECK(orthErr < 1e-11);
    CHECK(jWorst < 1e-10);
    // Triton (A=3, S'=3/2, M_J=1/2) and alpha (A=4, S'=2, M_J=0)
    // transform multiplicities and unitarity.
    for (int particles : {3, 4}) {
      const int twoSp = particles;
      const int twoMJ = particles == 3 ? 1 : 0;
      const auto ts = l2CoupledTransforms(particles, twoSp, twoMJ);
      const int expectedJ = particles == 3 ? 4 : 5;
      CHECK((int)ts.size() == expectedJ);
      const int nC = (int)ts[0].channels.size();
      for (size_t a = 0; a < ts.size(); ++a)
        for (size_t b = 0; b < ts.size(); ++b) {
          std::complex<double> ov(0.0, 0.0);
          for (int ch = 0; ch < nC; ++ch)
            ov += std::conj(std::complex<double>(ts[a].re[(size_t)ch],
                                                 ts[a].im[(size_t)ch])) *
                  std::complex<double>(ts[b].re[(size_t)ch],
                                       ts[b].im[(size_t)ch]);
          CHECK(std::fabs(std::abs(ov) - (a == b ? 1.0 : 0.0)) < 1e-11);
        }
    }
    bool threw = false;
    try {
      (void)l2CoupledTransforms(3, 2, 1);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)l2CoupledTransforms(3, 3, 0);
    } catch (const std::invalid_argument &e) {
      threw = std::string(e.what()).find("parity") != std::string::npos;
    }
    CHECK(threw);

    // 10d. Independent double-sphere quadrature of the A=2 cross-component
    //      angular factor for (c_b,M_s')=(0,+1), (c_k,M_s)=(2,0).
    {
      const int cb = 0, twoMSb = 2, ck = 2, twoMSk = 0;
      std::vector<double> xq, wq;
      gaussLegendreNodes(8, xq, wq);
      std::vector<QuadNode> nodes;
      for (int ix = 0; ix < 8; ++ix) {
        const double s =
            std::sqrt(std::max(0.0, 1.0 - xq[(size_t)ix] * xq[(size_t)ix]));
        for (int ip = 0; ip < 16; ++ip) {
          const double phi = 2.0 * 3.14159265358979323846 * ip / 16.0;
          QuadNode nd;
          nd.n[0] = s * std::cos(phi);
          nd.n[1] = s * std::sin(phi);
          nd.n[2] = xq[(size_t)ix];
          nd.w = wq[(size_t)ix] * (2.0 * 3.14159265358979323846 / 16.0);
          nd.y2[0] = quadY2(-2, nd.n);
          nd.y2[1] = quadY2(-1, nd.n);
          nd.y2[2] = quadY2(0, nd.n);
          nodes.push_back(nd);
        }
      }
      const CartesianWeight wb = solidHarmonicWeight(cb);
      const CartesianWeight wk = solidHarmonicWeight(ck);
      const int nN = (int)nodes.size();
      std::vector<double> zb((size_t)nN), zk((size_t)nN);
      for (int i = 0; i < nN; ++i) {
        for (int a = 0; a < 3; ++a)
          for (int b = 0; b < 3; ++b) {
            zb[(size_t)i] += wb[(size_t)(a * 3 + b)] * nodes[(size_t)i].n[a] *
                             nodes[(size_t)i].n[b];
            zk[(size_t)i] += wk[(size_t)(a * 3 + b)] * nodes[(size_t)i].n[a] *
                             nodes[(size_t)i].n[b];
          }
      }
      std::complex<double> Tdirect(0.0, 0.0);
      for (int i = 0; i < nN; ++i) {
        const QuadNode &nb = nodes[(size_t)i];
        for (int j = 0; j < nN; ++j) {
          const QuadNode &nk = nodes[(size_t)j];
          std::complex<double> M(0.0, 0.0);
          for (int mlp = -2; mlp <= 2; ++mlp) {
            const int twoMtot = 2 * mlp + twoMSb;
            if (std::abs(twoMtot) > 2)
              continue;
            const double cgb = clebschGordan(4, 2, 2 * mlp, twoMSb, 2, twoMtot);
            if (cgb == 0.0)
              continue;
            for (int mlk = -2; mlk <= 2; ++mlk) {
              if (2 * mlk + twoMSk != twoMtot)
                continue;
              const double cgk =
                  clebschGordan(4, 2, 2 * mlk, twoMSk, 2, twoMtot);
              if (cgk == 0.0)
                continue;
              M += cgb * cgk * quadY2(mlp, nb.n) * std::conj(quadY2(mlk, nk.n));
            }
          }
          Tdirect += nb.w * nk.w * zb[(size_t)i] * zk[(size_t)j] * M;
        }
      }
      const std::complex<double> Texact = expectedT(cb, twoMSb, ck, twoMSk);
      std::printf("  R61a A=2 cross direct angular quadrature: err %.2e\n",
                  std::abs(Tdirect - Texact));
      CHECK(std::abs(Tdirect - Texact) < 1e-10);
    }

    // 10e. P6d-3 (R61b): weighted primitive bilinearity and the factorized
    //      J-coupled D3D1 contraction (complex spherical weights and CG
    //      factors) against the direct product-channel contraction.
    {
      const SpinIsospinSpace spB = spinIsospinSpace(2, 2, 0, 2, 0);
      const SpinIsospinSpace spK = spinIsospinSpace(2, 2, 0, 0, 0);
      const std::vector<double> alpha = {0.2, -0.3, 0.1, 0.25, -0.15};
      const std::vector<double> beta = {-0.1, 0.4, -0.2, 0.3, 0.05};
      std::array<std::complex<double>, 9> wB{}, wK{};
      for (int c = 0; c < 5; ++c) {
        const CartesianWeight w = solidHarmonicWeight(c);
        for (int z = 0; z < 9; ++z) {
          wB[(size_t)z] +=
              std::complex<double>(alpha[(size_t)c], 0.0) * w[(size_t)z];
          wK[(size_t)z] +=
              std::complex<double>(beta[(size_t)c], 0.0) * w[(size_t)z];
        }
      }
      const std::vector<ExplicitPairTerm> terms = {
          {&qt.d3d1, 2, 1, 0, 1.0, &qt}};
      const std::vector<std::complex<double>> wsum =
          momentumExplicitQuadraticD3D1WeightedPrimitive(2, b2, spB, wB, b2,
                                                         spK, wK, qt, terms);
      std::vector<std::complex<double>> direct(wsum.size(),
                                               std::complex<double>(0.0, 0.0));
      for (int cb = 0; cb < 5; ++cb)
        for (int ck = 0; ck < 5; ++ck) {
          const auto op = momentumExplicitQuadraticD3D1Primitive(
              2, b2, spB, cb, b2, spK, ck, qt, terms);
          const std::complex<double> fac(alpha[(size_t)cb] * beta[(size_t)ck],
                                         0.0);
          for (size_t z = 0; z < direct.size(); ++z)
            direct[z] += fac * op[z];
        }
      double bilErr = 0.0, bilScale = 0.0;
      for (size_t z = 0; z < direct.size(); ++z) {
        bilErr = std::max(bilErr, std::abs(wsum[z] - direct[z]));
        bilScale = std::max(bilScale, std::abs(direct[z]));
      }
      CHECK(bilErr < 1e-10 * std::max(bilScale, 1e-30));

      // Factorized J=1 contraction at A=2 M_J=1.
      const auto ts2 = l2CoupledTransforms(2, 2, 2);
      const size_t jIdx = 0; // twoJ = 2 (J=1)
      const int twoMJ = 2;
      struct Site {
        int twoMSp;
        int m;
        SpinIsospinSpace sp;
        std::array<std::complex<double>, 9> braW;
        std::array<std::complex<double>, 9> ketW;
      };
      std::vector<Site> sites;
      for (int twoMSp = -2; twoMSp <= 2; twoMSp += 2) {
        const int m = (twoMJ - twoMSp) / 2;
        if (m < -2 || m > 2)
          continue;
        Site site;
        site.twoMSp = twoMSp;
        site.m = m;
        site.sp = spinIsospinSpace(2, 2, 0, twoMSp, 0);
        for (int c = 0; c < 5; ++c) {
          const CartesianWeight w = solidHarmonicWeight(c);
          const std::complex<double> rb = l2HarmonicOverlap(c, m);
          for (int z = 0; z < 9; ++z) {
            site.braW[(size_t)z] += rb * w[(size_t)z];
            site.ketW[(size_t)z] += std::conj(rb) * w[(size_t)z];
          }
        }
        sites.push_back(std::move(site));
      }
      std::vector<std::complex<double>> facMat(wsum.size(),
                                               std::complex<double>(0.0, 0.0));
      for (const Site &sb : sites)
        for (const Site &sk : sites) {
          const auto K = momentumExplicitQuadraticD3D1WeightedPrimitive(
              2, b2, sb.sp, sb.braW, b2, sk.sp, sk.ketW, qt, terms);
          const double cgb =
              clebschGordan(4, 2, 2 * sb.m, sb.twoMSp, ts2[jIdx].twoJ, twoMJ);
          const double cgk =
              clebschGordan(4, 2, 2 * sk.m, sk.twoMSp, ts2[jIdx].twoJ, twoMJ);
          const std::complex<double> fac(cgb * cgk, 0.0);
          for (size_t z = 0; z < facMat.size(); ++z)
            facMat[z] += fac * K[z];
        }
      std::vector<int> nz;
      for (int ch = 0; ch < nCh; ++ch) {
        const std::complex<double> u(ts2[jIdx].re[(size_t)ch],
                                     ts2[jIdx].im[(size_t)ch]);
        if (std::abs(u) > 1e-14)
          nz.push_back(ch);
      }
      std::vector<std::complex<double>> directJ(wsum.size(),
                                                std::complex<double>(0.0, 0.0));
      for (int chb : nz)
        for (int chk : nz) {
          const auto &cb = ts2[jIdx].channels[(size_t)chb];
          const auto &ck = ts2[jIdx].channels[(size_t)chk];
          const SpinIsospinSpace spb = spinIsospinSpace(2, 2, 0, cb.twoMSp, 0);
          const SpinIsospinSpace spk = spinIsospinSpace(2, 2, 0, ck.twoMSp, 0);
          const auto op = momentumExplicitQuadraticD3D1Primitive(
              2, b2, spb, cb.c, b2, spk, ck.c, qt, terms);
          const std::complex<double> ub(ts2[jIdx].re[(size_t)chb],
                                        ts2[jIdx].im[(size_t)chb]);
          const std::complex<double> uk(ts2[jIdx].re[(size_t)chk],
                                        ts2[jIdx].im[(size_t)chk]);
          const std::complex<double> fac = std::conj(ub) * uk;
          for (size_t z = 0; z < directJ.size(); ++z)
            directJ[z] += fac * op[z];
        }
      double jErr = 0.0, jScale = 0.0;
      for (size_t z = 0; z < directJ.size(); ++z) {
        jErr = std::max(jErr, std::abs(facMat[z] - directJ[z]));
        jScale = std::max(jScale, std::abs(directJ[z]));
      }
      std::printf("  R61b weighted bilinearity rel %.2e, J-coupled factor "
                  "rel %.2e\n",
                  bilErr / std::max(bilScale, 1e-30),
                  jErr / std::max(jScale, 1e-30));
      CHECK(jErr < 1e-9 * std::max(jScale, 1e-30));
    }
  }

  // 8. Physics smoke (native-only numbers, printed): S-wave-only triton and
  //    alpha energies with the committed producer table mmwly_600_h0 and
  //    with the analytic power-2 OPE table. References in tests 2-7 are
  //    manufactured; only this smoke uses the producer table. The S-wave
  //    part of the H0 table does not bind the deuteron (the full 3S1-3D1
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
                              "cpp/tests/fixtures/nn/mmwly_600_h0.txt")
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
      std::printf("  smoke mmwly_600_h0: S-wave-only deuteron 1S0 %.6f MeV, "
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
        {&mmwly, "mmwly_600_h0"}, {&ope, "analytic-OPE-power2"}};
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
