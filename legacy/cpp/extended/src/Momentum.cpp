// Momentum-space pair kernels and the NN partial-wave contraction (P4a).
// Formulas: CG_FewBody [eq:partial-fourier], [eq:H]; plan sec. 6 P4a and
// sec. 13; docs/archive/audit.md finding 4 (2^(3/4) per transformed side).
//
// Convention: the primitive exp(-1/2 tr X^T B X) in the orthogonal pair
// frame (spectators Z, pair direction n_ij) has the full Jacobi momentum
// transform exp(-1/2 K^T B^{-1} K). With the pair momentum k = sqrt(2) p
// conjugate to s = X^T n_ij and the spectator momenta integrated out, the
// transition density of primitives (B', B) is
//   K(p',p) = norm exp(-a p'^2 - b p^2 + c p'.p),
//   a = a' - b'^T N^-1 b', b = a - b^T N^-1 b, c = 2 b'^T N^-1 b,
// where (C~, b~, a~) are the blocks of Q B^{-1} Q^T and N = C~' + C~.
// The prefactor includes the 2^(3/4) leg factor of each side and the
// (2 pi)^(-3/2) of the dropped (2 pi)^(3d/2) convention (SU(4) kernels);
// normalized primitives (spin-local path) multiply by det(2B')^(3/4)
// det(2B)^(3/4). The pair partial-wave projection of a diagonal component
// l is norm exp(-a p'^2 - b p^2) 4 pi i_l(c p' p).
// This file provides the radial grid, scaled Bessel functions, spectral
// kernel, manufactured tables, text table I/O (with SHA-256) and the SU(4)
// pair/scalar contractions used by Solver.cpp and TestMomentum.
#include "gausscode/Momentum.h"

#include <algorithm>
#include <cerrno>
#include <charconv>
#include <cstdlib>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

#include "gausscode/Geometry.h"
#include "gausscode/Hash.h"
#include "gausscode/Solver.h"
#include "gausscode/Version.h"
#include "gausscode/TablePotential.h"

namespace gausscode {

namespace {

// pi to double precision (avoids relying on M_PI portability).
constexpr double kPi = 3.14159265358979323846;

// --- Gauss-Legendre on [-1, 1] (ascending nodes, weights) ----------------
// Newton iteration from the Chebyshev-like initial guess; the recurrence
// computes P_n and its derivative. Nodes are stored in ascending order.
void gaussLegendre(int n, std::vector<double> &x, std::vector<double> &w) {
  if (n < 1)
    throw std::invalid_argument("gaussLegendre needs n >= 1");
  x.assign(n, 0.0);
  w.assign(n, 0.0);
  const int half = (n + 1) / 2;
  for (int i = 0; i < half; ++i) {
    double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
    double dp = 0.0;
    for (int it = 0; it < 100; ++it) {
      double p1 = 1.0, p2 = 0.0;
      for (int k = 0; k < n; ++k) {
        const double p3 = p2;
        p2 = p1;
        p1 = ((2.0 * k + 1.0) * z * p2 - k * p3) / (k + 1.0);
      }
      dp = n * (z * p1 - p2) / (z * z - 1.0);
      const double dz = p1 / dp;
      z -= dz;
      if (std::fabs(dz) < 1e-16)
        break;
    }
    x[i] = -z;
    x[n - 1 - i] = z;
    w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * dp * dp);
  }
}

// Cholesky inverse and determinant of an SPD d x d matrix (row-major).
// The lower factor L (A = L L^T) gives det = prod L_ii^2; its inverse is
// built explicitly by triangular inversion and A^-1 = L^-T L^-1.
double invertSpd(const double *A, int d, double *inv) {
  if (d < 1 || d > 5)
    throw std::invalid_argument("invertSpd: dimension out of range");
  std::vector<double> L((size_t)d * d, 0.0);
  for (int i = 0; i < d; ++i)
    for (int j = 0; j <= i; ++j) {
      double s = A[(size_t)i * d + j];
      for (int k = 0; k < j; ++k)
        s -= L[(size_t)i * d + k] * L[(size_t)j * d + k];
      if (i == j) {
        if (!(s > 0.0))
          throw std::runtime_error(
              "momentum kernel: width matrix is not positive definite");
        L[(size_t)i * d + j] = std::sqrt(s);
      } else {
        L[(size_t)i * d + j] = s / L[(size_t)j * d + j];
      }
    }
  double det = 1.0;
  for (int i = 0; i < d; ++i)
    det *= L[(size_t)i * d + i] * L[(size_t)i * d + i];
  std::vector<double> Linv((size_t)d * d, 0.0);
  for (int i = 0; i < d; ++i) {
    Linv[(size_t)i * d + i] = 1.0 / L[(size_t)i * d + i];
    for (int j = 0; j < i; ++j) {
      double s = 0.0;
      for (int k = j; k < i; ++k)
        s += L[(size_t)i * d + k] * Linv[(size_t)k * d + j];
      Linv[(size_t)i * d + j] = -s / L[(size_t)i * d + i];
    }
  }
  for (int i = 0; i < d; ++i)
    for (int j = 0; j < d; ++j) {
      double s = 0.0;
      for (int k = std::max(i, j); k < d; ++k)
        s += Linv[(size_t)k * d + i] * Linv[(size_t)k * d + j];
      inv[(size_t)i * d + j] = s;
    }
  return det;
}

// Series i_l(x) for moderate x (all terms positive), scaled by exp(-x) to
// avoid overflow; the series is summed until the term drops below 1e-18.
double scaledSeries(int l, double x) {
  double term = 1.0;
  double sum = 1.0;
  // i_l(x) = x^l/(2l+1)!! sum_k x^(2k) / (2^k k! prod_{j=1..k}(2l+2j+1))
  if (l > 0) {
    double dfact = 1.0;
    for (int j = 1; j <= l; ++j)
      dfact *= 2 * j + 1;
    term = std::pow(x, l) / dfact;
    sum = term;
  }
  for (int k = 1; k < 200; ++k) {
    term *= x * x / (2.0 * k * (2.0 * l + 2.0 * k + 1.0));
    sum += term;
    if (term < 1e-18 * sum)
      break;
  }
  return sum * std::exp(-x);
}

} // namespace

// Radial grid on [0, inf): n Gauss-Legendre nodes on [0, lambda] followed
// by nTail nodes on the tangent tail rho = lambda + lambda tan(pi u/2).
// Nodes are in fm^-1 and weights integrate dp; the change of variables gives
// drho/du = lambda (pi/2) sec^2(theta), u = 2x-1 maps GL [-1,1] to [0,1].
RadialGrid glTailGrid(int n, int nTail, double lambda) {
  if (n < 1 || nTail < 1 || !(lambda > 0.0))
    throw std::invalid_argument(
        "glTailGrid needs n, nTail >= 1 and lambda > 0");
  std::vector<double> x, wg;
  RadialGrid grid;
  grid.scheme = "gl_tail";
  grid.lambda = lambda;
  gaussLegendre(n, x, wg);
  grid.p.reserve(n + nTail);
  grid.w.reserve(n + nTail);
  for (int k = 0; k < n; ++k) {
    const double u = 0.5 * (x[k] + 1.0);
    grid.p.push_back(lambda * u);
    grid.w.push_back(0.5 * wg[k] * lambda);
  }
  gaussLegendre(nTail, x, wg);
  for (int k = 0; k < nTail; ++k) {
    const double u = 0.5 * (x[k] + 1.0);
    const double theta = 0.5 * kPi * u;
    const double c = std::cos(theta);
    const double rho = lambda + lambda * std::tan(theta);
    grid.p.push_back(rho);
    // drho/du = lambda (pi/2) sec^2(theta)
    grid.w.push_back(0.5 * wg[k] * lambda * 0.5 * kPi / (c * c));
  }
  return grid;
}

// s_l(x) = exp(-|x|) i_l(x). Three regimes: x=0 limits, positive series for
// x < 1 or x <= l+3, and closed forms for i_0/i_1 plus upward recurrence for
// x > l+3 (stable because a > l). Parity i_l(-x) = (-1)^l i_l(x) is applied
// at the end.
double scaledModifiedSphericalBessel(int l, double x) {
  if (l < 0)
    throw std::invalid_argument("modifiedSphericalBessel: l must be >= 0");
  const double a = std::fabs(x);
  double s = 0.0;
  if (a == 0.0) {
    s = l == 0 ? 1.0 : 0.0;
  } else if (a < 1.0 || a <= l + 3.0) {
    s = scaledSeries(l, a);
  } else {
    // Closed forms for l = 0, 1 and upward recurrence (stable for a > l).
    const double e = std::exp(-2.0 * a);
    double s0 = (1.0 - e) / (2.0 * a);
    if (l == 0) {
      s = s0;
    } else {
      double s1 = (a * (1.0 + e) - (1.0 - e)) / (2.0 * a * a);
      if (l == 1) {
        s = s1;
      } else {
        double prev = s0, cur = s1;
        for (int k = 1; k < l; ++k) {
          const double next = prev - (2.0 * k + 1.0) / a * cur;
          prev = cur;
          cur = next;
        }
        s = cur;
      }
    }
  }
  if (x < 0.0 && (l % 2))
    s = -s;
  return s;
}

// Unscaled i_l(x) (may overflow for large arguments; the kernel uses the
// scaled form).
double modifiedSphericalBessel(int l, double x) {
  return std::exp(std::fabs(x)) * scaledModifiedSphericalBessel(l, x);
}

// Angular projection kernel int dOmega' dOmega Y_lm Y*_lm exp(c p'.p) /
// (unit-normalized Y) = 4 pi i_l(c p' p). Evaluated as 4 pi exp(x) s_l(x)
// so the scaled Bessel series handles large x; sign follows (-1)^l for c<0.
double angularFactor(int l, double c, double pp, double p) {
  const double x = std::fabs(c) * pp * p;
  double s = scaledModifiedSphericalBessel(l, x);
  if (c < 0.0 && (l % 2))
    s = -s;
  // 4 pi exp(x) s_l(x); for large x this can overflow like i_l itself.
  return 4.0 * kPi * std::exp(x) * s;
}

// Spectral kernel of two primitives after eliminating the d-1 spectator
// momenta in the pair frame (last frame row is n_ij). The blocks of
// Q B^-1 Q^T are (C~, b~, a~); N = C~' + C~ gives the reduced coefficients
// a = a' - b'^T N^-1 b', b = a - b^T N^-1 b, c = 2 b'^T N^-1 b and the
// norm (2^(3/2) (2 pi)^(-3/2)) (det B' det B det N)^(-3/2).
// normalized=true multiplies by det(2B')^(3/4) det(2B)^(3/4) for the
// spin-local normalized-primitive convention.
SpectralKernel pairSpectralKernel(const double *Bbra, const double *Bket,
                                  int dim, const double *frame,
                                  bool normalized) {
  if (dim < 1 || dim > 5)
    throw std::invalid_argument("pairSpectralKernel: dimension out of range");
  const int d = dim;
  // Invert both width matrices; the inverse blocks are contracted with the
  // pair frame below.
  double invBra[25], invKet[25];
  const double detBra = invertSpd(Bbra, d, invBra);
  const double detKet = invertSpd(Bket, d, invKet);
  // Blocks of Q B^-1 Q^T in the pair frame (last row = pair direction);
  // [eq:spectral-kernel] forms N = C' + C and eliminates the spectators.
  double ctBra[25] = {}, bBra[5] = {}, aBra = 0.0;
  double ctKet[25] = {}, bKet[5] = {}, aKet = 0.0;
  // Project inv onto the pair frame: Q = F B^-1 F^T; extract the last
  // diagonal (pair), last column (b~) and spectator block (C~).
  auto blocks = [&](const double *inv, double *ct, double *bt, double *at) {
    double q[25];
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        double s = 0.0;
        for (int c = 0; c < d; ++c)
          for (int e = 0; e < d; ++e)
            s += frame[a * d + c] * inv[c * d + e] * frame[b * d + e];
        q[a * d + b] = s;
      }
    *at = q[(d - 1) * d + (d - 1)];
    for (int a = 0; a < d - 1; ++a)
      bt[a] = q[a * d + (d - 1)];
    for (int a = 0; a < d - 1; ++a)
      for (int b = 0; b < d - 1; ++b)
        ct[a * (d - 1) + b] = q[a * d + b];
  };
  blocks(invBra, ctBra, bBra, &aBra);
  blocks(invKet, ctKet, bKet, &aKet);

  SpectralKernel k;
  const double base = std::pow(2.0, 1.5) * std::pow(2.0 * kPi, -1.5);
  if (d == 1) {
    // d=1 has no spectators: the two primitives share only the pair
    // momentum, so c=0 and the norm is the product of determinant factors.
    k.a = aBra;
    k.b = aKet;
    k.c = 0.0;
    k.norm = base * std::pow(detBra * detKet, -1.5);
  } else {
    // m=d-1 spectators: N = C~' + C~ is SPD; N^-1 supplies all three
    // quadratic contractions. detB', detB and detN enter the norm.
    const int m = d - 1;
    double N[25], Nt[25];
    for (int a = 0; a < m; ++a)
      for (int b = 0; b < m; ++b)
        N[a * m + b] = ctBra[a * m + b] + ctKet[a * m + b];
    const double detN = invertSpd(N, m, Nt);
    auto quad = [&](const double *u, const double *v) {
      double s = 0.0;
      for (int a = 0; a < m; ++a)
        for (int b = 0; b < m; ++b)
          s += u[a] * Nt[a * m + b] * v[b];
      return s;
    };
    k.a = aBra - quad(bBra, bBra);
    k.b = aKet - quad(bKet, bKet);
    k.c = 2.0 * quad(bBra, bKet);
    k.norm = base * std::pow(detBra * detKet * detN, -1.5);
  }
  // Normalized primitives (spin-local): det(2B)^(3/4) per side, since
  // 2^d det B = det(2B).
  if (normalized)
    k.norm *= std::pow(std::pow(2.0, d) * detBra, 0.75) *
              std::pow(std::pow(2.0, d) * detKet, 0.75);
  return k;
}

// Convenience overload: look up the pair frame from Geometry for pair index
// (lexicographic order) and forward to the frame-based kernel.
SpectralKernel pairSpectralKernel(const double *Bbra, const double *Bket,
                                  int particles, int pair, bool normalized) {
  const Geometry geo(particles);
  const int d = particles - 1;
  if (pair < 0 || pair >= geo.nPairs())
    throw std::invalid_argument("pairSpectralKernel: invalid pair index");
  const auto &frames = geo.frames();
  return pairSpectralKernel(Bbra, Bket, d, &frames[(size_t)pair * d * d],
                            normalized);
}

// CG_FewBody [eq:spectral-angular]: norm exp(-a p'^2 - b p^2) 4 pi i_l.
// Written as norm * 4 pi exp(-a pp^2 - b p^2 + |c| pp p) * s_l(|c| pp p)
// with the sign (-1)^l for negative c, avoiding overflow when c pp p is large.
double spectralKernelValue(const SpectralKernel &k, int l, double pp,
                           double p) {
  const double x = std::fabs(k.c) * pp * p;
  double s = scaledModifiedSphericalBessel(l, x);
  if (k.c < 0.0 && (l % 2))
    s = -s;
  const double expo = -k.a * pp * pp - k.b * p * p + x;
  return k.norm * 4.0 * kPi * std::exp(expo) * s;
}

namespace {

// Manufactured separable S-wave form factor of CG_FewBody
// [eq:separable-force]: u_0(p) = sqrt(4 pi) (2/(pi Lambda^2))^(3/4)
// exp(-p^2/Lambda^2) with Lambda = 2/R (normalized in the p^2 dp measure).
double u0(double p, double lambda) {
  const double lam2 = lambda * lambda;
  return std::sqrt(4.0 * kPi) * std::pow(2.0 / (kPi * lam2), 0.75) *
         std::exp(-p * p / lam2);
}

} // namespace

// Manufactured separable table V(p',p) = g u_0(p') u_0(p) on the grid;
// used by TestMomentum to reproduce the position-space separable pair kernel.
// The 1S0 and 3S1 S-S blocks are identical and scalar[0] mirrors them.
NNTable separableTable(const RadialGrid &grid, double gMev, double rangeFm) {
  const int np = (int)grid.p.size();
  if (np < 1 || (int)grid.w.size() != np)
    throw std::invalid_argument("separableTable: inconsistent grid");
  if (!(rangeFm > 0.0))
    throw std::invalid_argument("separableTable: range must be positive");
  const double lambda = 2.0 / rangeFm;
  NNTable table;
  table.p = grid.p;
  table.w = grid.w;
  table.s3s1.assign((size_t)np * np, 0.0);
  for (int i = 0; i < np; ++i)
    for (int j = 0; j < np; ++j)
      table.s3s1[(size_t)i * np + j] =
          gMev * u0(grid.p[i], lambda) * u0(grid.p[j], lambda);
  table.s1s0 = table.s3s1;
  table.scalar = {table.s3s1};
  return table;
}

// Manufactured local Gaussian table for g exp(-r^2/R^2): Y-projected
// diagonal blocks of all partial waves 0..lmax,
//   scalar[l] = pref exp(-(p'-p)^2/Lambda^2) s_l(2 p' p/Lambda^2),
// with Lambda=2/R and pref = g pi^(3/2) R^3/(2 pi^2); l=0 blocks mirror
// 3S1/1S0. Evaluated in scaled form to avoid overflow on tail nodes.
NNTable localGaussianTable(const RadialGrid &grid, double gMev, double rangeFm,
                           int lmax) {
  const int np = (int)grid.p.size();
  if (np < 1 || (int)grid.w.size() != np)
    throw std::invalid_argument("localGaussianTable: inconsistent grid");
  if (!(rangeFm > 0.0))
    throw std::invalid_argument("localGaussianTable: range must be positive");
  const double lambda = 2.0 / rangeFm;
  NNTable table;
  table.p = grid.p;
  table.w = grid.w;
  table.s3s1.assign((size_t)np * np, 0.0);
  // V = g/(2 sqrt2) u_0(p') u_0(p) i_0(2 p'p / Lambda^2)
  //   = g pi^{3/2} R^3/(2 pi^2) exp(-(p'-p)^2/Lambda^2) s_0(2p'p/Lambda^2),
  // evaluated in scaled form so tail nodes do not overflow.
  if (lmax < 0)
    throw std::invalid_argument("localGaussianTable: lmax must be >= 0");
  const double pref = gMev * std::pow(kPi, 1.5) * rangeFm * rangeFm * rangeFm /
                      (2.0 * kPi * kPi);
  const double lam2 = lambda * lambda;
  table.scalar.assign((size_t)lmax + 1, std::vector<double>((size_t)np * np));
  for (int l = 0; l <= lmax; ++l)
    for (int i = 0; i < np; ++i)
      for (int j = 0; j < np; ++j) {
        const double d = grid.p[i] - grid.p[j];
        table.scalar[(size_t)l][(size_t)i * np + j] =
            pref * std::exp(-d * d / lam2) *
            scaledModifiedSphericalBessel(l,
                                          2.0 * grid.p[i] * grid.p[j] / lam2);
      }
  table.s3s1 = table.scalar[0];
  table.s1s0 = table.scalar[0];
  return table;
}

namespace {

// CG_FewBody [eq:momentum-contraction]: contract a list of (block,
// angular l, weight) terms with the SU(4) L=0 pair kernel: sum over
// stored ket entries w_p, pairs k and grid (a, b) of
// w_a p_a^2 w_b p_b^2 K(B_i, B_entry; pair k)^{(l)}(p_a,p_b) V_l(p_a,p_b).
std::vector<double>
contractPairTerms(int particles, const Basis &basis, const NNTable &table,
                  const std::vector<std::pair<const std::vector<double> *,
                                              std::pair<int, double>>> &terms) {
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument("momentum operator: inconsistent table grid");
  for (const auto &term : terms) {
    const std::vector<double> *block = term.first;
    if (!block || block->empty() || (int)block->size() != np * np)
      throw std::invalid_argument("momentum operator: missing table block");
  }
  // Validate the grid and pre-weight each block by its scalar weight and the
  // radial measure d_a d_b = (w_a p_a^2)(w_b p_b^2), once per contraction,
  // instead of recomputing inside the openmp row loop. Only nonzero-weight
  // terms are kept, aligned with `active`.
  for (int a = 0; a < np; ++a)
    if (!std::isfinite(table.p[a]) || !std::isfinite(table.w[a]) ||
        !(table.p[a] > 0.0) || !(table.w[a] > 0.0))
      throw std::invalid_argument("momentum operator: invalid table grid");
  std::vector<std::pair<const std::vector<double> *, std::pair<int, double>>>
      active;
  std::vector<std::vector<double>> weighted;
  active.reserve(terms.size());
  weighted.reserve(terms.size());
  for (const auto &term : terms) {
    const double weight = term.second.second;
    if (weight == 0.0)
      continue;
    std::vector<double> vw((size_t)np * np);
    const std::vector<double> &block = *term.first;
    for (int a = 0; a < np; ++a)
      for (int b = 0; b < np; ++b) {
        const double val = block[(size_t)a * np + b];
        if (!std::isfinite(val))
          throw std::invalid_argument(
              "momentum operator: non-finite table value");
        const double da = table.w[a] * table.p[a] * table.p[a];
        const double db = table.w[b] * table.p[b] * table.p[b];
        vw[(size_t)a * np + b] = weight * da * db * val;
      }
    weighted.push_back(std::move(vw));
    active.push_back(term);
  }
  // Reuse the SU(4) ket buffers (rotated ket widths and stored permutation
  // entries) and pair frames from Geometry; store the matrix row-major n x n.
  const KetBuffers kb = ketBuffers(particles, basis, true);
  const Geometry geo(particles);
  const int d = kb.dim, n = kb.shapes, npair = geo.nPairs();
  const auto &frames = geo.frames();
  std::vector<double> out((size_t)n * n, 0.0);
  // Rows are independent (each i writes only out[i][j]); dynamic scheduling
  // balances the varying number of stored ket entries. The bra primitive is
  // basis.widths[i] and the ket uses each rotated entry in kb.
#pragma omp parallel for schedule(dynamic, 1)
  for (int i = 0; i < n; ++i) {
    const double *Bi = &basis.widths[(size_t)i * d * d];
    for (int j = 0; j < n; ++j) {
      double acc = 0.0;
      for (int e = kb.offsets[j]; e < kb.offsets[j + 1]; ++e) {
        const double entryWeight = kb.weights[e];
        if (entryWeight == 0.0)
          continue;
        const double *Be = &kb.widths[(size_t)e * d * d];
        double entry = 0.0;
        for (int k = 0; k < npair; ++k) {
          // Spectral kernel in the SU(4) unnormalized convention; contract
          // every requested angular component (l, weight) with its table.
          const SpectralKernel sk =
              pairSpectralKernel(Bi, Be, d, &frames[(size_t)k * d * d], false);
          for (size_t t = 0; t < active.size(); ++t) {
            const int l = active[t].second.first;
            const std::vector<double> &vw = weighted[t];
            double sum = 0.0;
            for (int a = 0; a < np; ++a) {
              const double pa = table.p[a];
              for (int b = 0; b < np; ++b) {
                const double val = vw[(size_t)a * np + b];
                if (val == 0.0)
                  continue;
                sum += val * spectralKernelValue(sk, l, pa, table.p[b]);
              }
            }
            entry += sum;
          }
        }
        acc += entryWeight * entry;
      }
      out[(size_t)i * n + j] = acc;
    }
  }
  return out;
}

} // namespace

// L=0 SU(4) pair operator for one table block (CG_FewBody
// [eq:momentum-contraction]): weight 1, angular l=0. D-wave blocks require
// the P4b orbital space and are rejected rather than silently mis-contracted.
std::vector<double> momentumPairOperator(int particles, const Basis &basis,
                                         const NNTable &table, NNBlock block) {
  const std::vector<double> *chosen = nullptr;
  switch (block) {
  case NNBlock::S1S0:
    chosen = &table.s1s0;
    break;
  case NNBlock::S3S1:
    chosen = &table.s3s1;
    break;
  case NNBlock::SD:
  case NNBlock::DS:
  case NNBlock::D3D1:
    throw std::invalid_argument(
        "momentumPairOperator: D-wave blocks require the P4b orbital space");
  }
  // One pair partial-wave component (l = 0): weight 1, no m sum.
  std::vector<std::pair<const std::vector<double> *, std::pair<int, double>>>
      terms;
  terms.push_back({chosen, {0, 1.0}});
  return contractPairTerms(particles, basis, table, terms);
}

// Scalar (spin-independent) potential contraction: sum over l of
// (2l+1) times the l-projected pair operator, accounting for all magnetic m
// of a scalar kernel (the scalar blocks already hold the l-projection).
std::vector<double> momentumScalarOperator(int particles, const Basis &basis,
                                           const NNTable &table) {
  if (table.scalar.empty())
    throw std::invalid_argument("momentumScalarOperator: no scalar blocks");
  std::vector<std::pair<const std::vector<double> *, std::pair<int, double>>>
      terms;
  for (size_t l = 0; l < table.scalar.size(); ++l)
    terms.push_back({&table.scalar[l], {(int)l, (double)(2 * l + 1)}});
  return contractPairTerms(particles, basis, table, terms);
}

namespace {

// Shortest round-trip number formatting for tables; integral finite values
// get ".0" to match the other table writers.
std::string fmtNumber(double value) {
  char buf[64];
  const auto res = std::to_chars(buf, buf + sizeof buf, value);
  if (res.ec != std::errc())
    throw std::runtime_error("number formatting failed");
  std::string s(buf, res.ptr);
  if (std::isfinite(value) && s.find_first_of(".eE") == std::string::npos)
    s += ".0";
  return s;
}

double parseTableNumber(const std::string &token, const std::string &path) {
  // std::stod rejects subnormal underflow with out_of_range although the
  // text is a valid double (tiny Gaussian tail values); use strtod. Reject
  // NaN/inf so malformed tables fail at import instead of poisoning solves.
  errno = 0;
  char *end = nullptr;
  const double value = std::strtod(token.c_str(), &end);
  if (end == token.c_str() || *end != '\0' || !std::isfinite(value))
    throw std::runtime_error("NN table: bad number '" + token + "': " + path);
  return value;
}

// Whitespace tokenizer for table header and body rows.
std::vector<std::string> splitTokens(const std::string &line) {
  std::istringstream ss(line);
  std::vector<std::string> out;
  std::string tok;
  while (ss >> tok)
    out.push_back(tok);
  return out;
}

// SHA-256 of the non-comment header lines except the two hash lines
// (sha256 and manifest_sha256). Writers and the reader build the same
// canonical text so header provenance is tamper-evident.
std::string manifestDigest(const std::vector<std::string> &lines,
                           size_t count) {
  std::string data;
  for (size_t i = 0; i < count && i < lines.size(); ++i) {
    const std::string &line = lines[i];
    if (line.empty() || line[0] == '#')
      continue;
    const auto t = splitTokens(line);
    if (t.empty() || t[0] == "sha256" || t[0] == "manifest_sha256")
      continue;
    data += line;
    data += "\n";
  }
  return sha256Hex(data);
}

bool isSha256Hex(const std::string &s) {
  if (s.size() != 64)
    return false;
  for (char c : s)
    if (!((c >= '0' && c <= '9') || (c >= 'a' && c <= 'f')))
      return false;
  return true;
}

} // namespace

const std::vector<double> *NNTable::findBlock(int lp, int l, int s, int j,
                                              int t) const {
  auto named =
      [](const std::vector<double> &block) -> const std::vector<double> * {
    return block.empty() ? nullptr : &block;
  };
  if (lp == 0 && l == 0 && s == 0 && j == 0 && t == 1)
    return named(s1s0);
  if (lp == 0 && l == 0 && s == 1 && j == 1 && t == 0)
    return named(s3s1);
  if (lp == 0 && l == 2 && s == 1 && j == 1 && t == 0)
    return named(sd);
  if (lp == 2 && l == 0 && s == 1 && j == 1 && t == 0)
    return named(ds);
  if (lp == 2 && l == 2 && s == 1 && j == 1 && t == 0)
    return named(d3d1);
  if (lp == 1 && l == 1 && s == 1 && j == 0 && t == 1)
    return named(p30);
  for (const PWBlock &b : pw)
    if (b.lp == lp && b.l == l && b.s == s && b.j == j && b.t == t)
      return named(b.values);
  return nullptr;
}

namespace {

bool standardChannel(int lp, int l, int s, int j, int t) {
  return (lp == 0 && l == 0 && s == 0 && j == 0 && t == 1) ||
         (lp == 0 && l == 0 && s == 1 && j == 1 && t == 0) ||
         (lp == 0 && l == 2 && s == 1 && j == 1 && t == 0) ||
         (lp == 2 && l == 0 && s == 1 && j == 1 && t == 0) ||
         (lp == 2 && l == 2 && s == 1 && j == 1 && t == 0) ||
         (lp == 1 && l == 1 && s == 1 && j == 0 && t == 1);
}

std::string checkSymmetricBlock(const std::vector<double> &block, int np,
                                const std::string &name) {
  if (block.empty())
    return {};
  if ((int)block.size() != np * np)
    return name + " has wrong size";
  double scale = 0.0;
  for (double v : block)
    scale = std::max(scale, std::fabs(v));
  const double tol = 1e-10 * std::max(scale, 1e-30);
  for (int i = 0; i < np; ++i)
    for (int j = i + 1; j < np; ++j)
      if (std::fabs(block[(size_t)i * np + j] - block[(size_t)j * np + i]) >
          tol)
        return name + " block is not symmetric";
  return {};
}

std::string checkAdjointBlocks(const std::vector<double> &a,
                               const std::vector<double> &b, int np,
                               const std::string &name) {
  if ((int)a.size() != np * np || (int)b.size() != np * np)
    return name + " adjoint blocks have wrong size";
  double scale = 0.0;
  for (double v : a)
    scale = std::max(scale, std::fabs(v));
  for (double v : b)
    scale = std::max(scale, std::fabs(v));
  const double tol = 1e-10 * std::max(scale, 1e-30);
  for (int i = 0; i < np; ++i)
    for (int j = 0; j < np; ++j)
      if (std::fabs(a[(size_t)i * np + j] - b[(size_t)j * np + i]) > tol)
        return name + " adjoint blocks are not Hermitian";
  return {};
}

// Validate Hermiticity, pair antisymmetry parity and generic block
// semantics before serialising or after parsing a table.
std::string validateNNTableBlocks(const NNTable &table) {
  const int np = table.size();
  for (const auto &named :
       std::vector<std::pair<const std::vector<double> *, std::string>>{
           {&table.s1s0, "1S0"},
           {&table.s3s1, "3S1"},
           {&table.d3d1, "D3D1"},
           {&table.p30, "3P0"}}) {
    const std::string err = checkSymmetricBlock(*named.first, np, named.second);
    if (!err.empty())
      return err;
  }
  if (table.sd.empty() != table.ds.empty())
    return "SD/DS adjoint block is missing";
  if (!table.sd.empty()) {
    const std::string err = checkAdjointBlocks(table.sd, table.ds, np, "SD/DS");
    if (!err.empty())
      return err;
  }
  for (size_t l = 0; l < table.scalar.size(); ++l) {
    const std::string err =
        checkSymmetricBlock(table.scalar[l], np, "scalar:" + std::to_string(l));
    if (!err.empty())
      return err;
  }
  for (size_t bi = 0; bi < table.pw.size(); ++bi) {
    const PWBlock &b = table.pw[bi];
    if (b.values.empty())
      continue;
    const std::string name = "pw:" + std::to_string(b.lp) + "," +
                             std::to_string(b.l) + "," + std::to_string(b.s) +
                             "," + std::to_string(b.j) + "," +
                             std::to_string(b.t);
    if (b.lp < 0 || b.l < 0 || b.lp > 64 || b.l > 64 || b.s < 0 || b.s > 1 ||
        b.j < 0 || b.t < 0 || b.t > 1)
      return name + " has invalid quantum numbers";
    if (b.j < std::abs(b.lp - b.s) || b.j > b.lp + b.s ||
        b.j < std::abs(b.l - b.s) || b.j > b.l + b.s)
      return name + " violates the triangle rule";
    if (((b.lp + b.s + b.t) % 2) != 1 || ((b.l + b.s + b.t) % 2) != 1)
      return name + " violates pair antisymmetry parity";
    if (standardChannel(b.lp, b.l, b.s, b.j, b.t))
      return name + " duplicates a named block";
    for (size_t prev = 0; prev < bi; ++prev) {
      const PWBlock &q = table.pw[prev];
      if (q.lp == b.lp && q.l == b.l && q.s == b.s && q.j == b.j && q.t == b.t)
        return name + " is a duplicate block";
    }
    if (b.lp == b.l) {
      const std::string err = checkSymmetricBlock(b.values, np, name);
      if (!err.empty())
        return err;
    } else {
      const std::vector<double> *adj =
          table.findBlock(b.l, b.lp, b.s, b.j, b.t);
      if (!adj || adj->empty())
        return name + " adjoint block is missing";
      const std::string err = checkAdjointBlocks(b.values, *adj, np, name);
      if (!err.empty())
        return err;
    }
  }
  return {};
}

} // namespace

// Write the gausscode-nn-table v1 text file. The body (block sections) is
// serialized first so its SHA-256 can be placed in the header before writing;
// empty optional blocks are omitted (readNNTable leaves them empty, and
// callers that require a block reject missing data).
void writeNNTable(const std::string &path, const NNTable &table) {
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument("writeNNTable: inconsistent grid");
  const std::string validation = validateNNTableBlocks(table);
  if (!validation.empty())
    throw std::invalid_argument("writeNNTable: " + validation);
  std::ostringstream body;
  auto writeBlock = [&](const std::string &token,
                        const std::vector<double> &block) {
    if (block.empty())
      return;
    if ((int)block.size() != np * np)
      throw std::invalid_argument("writeNNTable: block size mismatch");
    for (double value : block)
      if (!std::isfinite(value))
        throw std::invalid_argument("writeNNTable: non-finite table value");
    body << "block " << token << "\n";
    for (int i = 0; i < np; ++i) {
      for (int j = 0; j < np; ++j) {
        if (j)
          body << ' ';
        body << fmtNumber(block[(size_t)i * np + j]);
      }
      body << "\n";
    }
  };
  writeBlock("1S0", table.s1s0);
  writeBlock("3S1", table.s3s1);
  writeBlock("SD", table.sd);
  writeBlock("DS", table.ds);
  writeBlock("D3D1", table.d3d1);
  writeBlock("3P0", table.p30);
  for (size_t l = 0; l < table.scalar.size(); ++l)
    writeBlock("scalar:" + std::to_string(l), table.scalar[l]);
  for (const PWBlock &b : table.pw) {
    if (b.values.empty())
      continue;
    if (b.lp < 0 || b.l < 0 || b.l > 64 || b.lp > 64 || b.s < 0 || b.s > 1 ||
        b.j < 0 || b.t < 0 || b.t > 1)
      throw std::invalid_argument("writeNNTable: invalid partial-wave block");
    writeBlock("pw:" + std::to_string(b.lp) + "," + std::to_string(b.l) + "," +
                   std::to_string(b.s) + "," + std::to_string(b.j) + "," +
                   std::to_string(b.t),
               b.values);
  }
  const std::string bodyText = body.str();
  const std::string preset =
      table.preset.empty() ? "manufactured" : table.preset;
  const std::string producer =
      table.producer.empty() ? "gausscode" : table.producer;
  const std::string regulator =
      table.regulator.empty() ? "none" : table.regulator;
  int power = table.gaussianPower;
  if (power == 0 && regulator.rfind("gaussian", 0) == 0) {
    try {
      power = std::stoi(regulator.substr(8));
    } catch (const std::exception &) {
      power = 0;
    }
  }
  const std::string version =
      table.codeVersion.empty() ? codeVersion() : table.codeVersion;
  const std::string commit =
      table.codeCommit.empty() ? codeCommit() : table.codeCommit;
  const std::string job = table.job.empty() ? "writeNNTable" : table.job;
  const std::string params =
      table.parametersSha256.empty() ? "-" : table.parametersSha256;
  const std::string channels = table.channels.empty() ? "-" : table.channels;
  if (channels.find_first_of("\r\n") != std::string::npos ||
      job.find_first_of("\r\n") != std::string::npos)
    throw std::invalid_argument("writeNNTable: invalid channels/job line");
  std::vector<std::string> header;
  header.push_back("schema gausscode-nn-table v1");
  header.push_back("preset " + preset);
  header.push_back("code_version " + version);
  header.push_back("code_commit " + commit);
  header.push_back("producer " + producer);
  header.push_back("regulator " + regulator);
  header.push_back("gaussian_power " + std::to_string(power));
  header.push_back("nz " + std::to_string(table.nz));
  header.push_back("lambda_reg " + fmtNumber(table.lambdaRegMev));
  header.push_back("job " + job);
  header.push_back("parameters_sha256 " + params);
  header.push_back("physconst hbarC=" + fmtNumber(table.hbarC) +
                   " mN=" + fmtNumber(table.massN));
  header.push_back("mesh scheme=gl_tail n=" + std::to_string(np));
  header.push_back("channels " + channels);
  {
    std::string line = "p";
    for (int i = 0; i < np; ++i)
      line += " " + fmtNumber(table.p[i]);
    header.push_back(line);
  }
  {
    std::string line = "w";
    for (int i = 0; i < np; ++i)
      line += " " + fmtNumber(table.w[i]);
    header.push_back(line);
  }
  const std::string manifest = manifestDigest(header, header.size());
  std::ofstream out(path, std::ios::binary);
  if (!out)
    throw std::runtime_error("cannot write NN table " + path);
  out << "# gausscode-nn-table v1\n";
  for (const std::string &line : header)
    out << line << "\n";
  out << "sha256 " << sha256Hex(bodyText) << "\n";
  out << "manifest_sha256 " << manifest << "\n";
  out << bodyText;
  if (!out)
    throw std::runtime_error("cannot write NN table " + path);
}

// Parse a gausscode-nn-table v1 file. The header is read first (key/value
// lines, unknown keys rejected), then the body hash is verified before any
// block parsing; p must be positive ascending, weights positive and block
// rows exactly np numbers. Scalar blocks allow arbitrary l up to 64.
NNTable readNNTable(const std::string &path) {
  std::ifstream in(path, std::ios::binary);
  if (!in)
    throw std::runtime_error("cannot open NN table " + path);
  std::ostringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  std::vector<std::string> lines;
  {
    std::istringstream ls(text);
    std::string line;
    while (std::getline(ls, line)) {
      if (!line.empty() && line.back() == '\r')
        line.pop_back();
      lines.push_back(line);
    }
  }
  // Locate the first "block ..." line: everything before is the manifest
  // header, everything from there is the hashed body.
  size_t firstBlock = lines.size();
  for (size_t k = 0; k < lines.size(); ++k)
    if (lines[k].rfind("block ", 0) == 0) {
      firstBlock = k;
      break;
    }
  if (firstBlock == lines.size())
    throw std::runtime_error("NN table lacks blocks: " + path);
  std::string body;
  for (size_t k = firstBlock; k < lines.size(); ++k)
    body += lines[k] + "\n";

  NNTable table;
  std::string sha, manifestSha;
  bool haveP = false, haveW = false, haveSchema = false;
  bool havePreset = false, haveCodeVersion = false;
  bool haveCodeCommit = false, haveProducer = false, haveRegulator = false;
  bool haveGaussianPower = false, haveNz = false, haveLambdaReg = false;
  bool haveJob = false, haveParametersSha = false, haveChannels = false;
  bool haveManifestSha = false;
  for (size_t k = 0; k < firstBlock; ++k) {
    const std::string &line = lines[k];
    if (line.empty() || line[0] == '#')
      continue;
    const auto t = splitTokens(line);
    if (t.empty())
      continue;
    if (t[0] == "schema") {
      if (t.size() < 2 || t[1] != "gausscode-nn-table")
        throw std::runtime_error("NN table: unsupported schema in " + path);
      haveSchema = true;
    } else if (t[0] == "preset") {
      if (t.size() != 2)
        throw std::runtime_error("NN table: bad preset line: " + path);
      table.preset = t[1] == "-" ? "" : t[1];
      havePreset = true;
    } else if (t[0] == "order") {
      // Legacy header key from earlier exported tables; parse and ignore
      // it (placement is recorded by the operator inventory, not the table).
      if (t.size() != 2)
        throw std::runtime_error("NN table: bad legacy header line: " + path);
    } else if (t[0] == "code_version") {
      if (t.size() != 2)
        throw std::runtime_error("NN table: bad code_version line: " + path);
      table.codeVersion = t[1];
      haveCodeVersion = true;
    } else if (t[0] == "code_commit") {
      if (t.size() != 2)
        throw std::runtime_error("NN table: bad code_commit line: " + path);
      table.codeCommit = t[1];
      haveCodeCommit = true;
    } else if (t[0] == "producer") {
      if (t.size() != 2)
        throw std::runtime_error("NN table: bad producer line: " + path);
      table.producer = t[1] == "-" ? "" : t[1];
      haveProducer = true;
    } else if (t[0] == "regulator") {
      table.regulator.clear();
      for (size_t j = 1; j < t.size(); ++j)
        table.regulator += (j > 1 ? " " : "") + t[j];
      haveRegulator = true;
    } else if (t[0] == "gaussian_power") {
      if (t.size() != 2)
        throw std::runtime_error("NN table: bad gaussian_power line: " + path);
      table.gaussianPower = std::stoi(t[1]);
      haveGaussianPower = true;
    } else if (t[0] == "nz") {
      if (t.size() != 2)
        throw std::runtime_error("NN table: bad nz line: " + path);
      table.nz = std::stoi(t[1]);
      haveNz = true;
    } else if (t[0] == "lambda_reg") {
      if (t.size() != 2)
        throw std::runtime_error("NN table: bad lambda_reg line: " + path);
      table.lambdaRegMev = parseTableNumber(t[1], path);
      if (!(table.lambdaRegMev >= 0.0))
        throw std::runtime_error("NN table: negative lambda_reg: " + path);
      haveLambdaReg = true;
    } else if (t[0] == "job") {
      table.job.clear();
      for (size_t j = 1; j < t.size(); ++j)
        table.job += (j > 1 ? " " : "") + t[j];
      haveJob = true;
    } else if (t[0] == "parameters_sha256") {
      if (t.size() != 2)
        throw std::runtime_error("NN table: bad parameters_sha256 line: " +
                                 path);
      table.parametersSha256 = t[1] == "-" ? "" : t[1];
      haveParametersSha = true;
    } else if (t[0] == "manifest_sha256") {
      if (t.size() != 2)
        throw std::runtime_error("NN table: bad manifest_sha256 line: " + path);
      manifestSha = t[1];
      haveManifestSha = true;
    } else if (t[0] == "physconst") {
      bool haveH = false, haveM = false;
      for (size_t j = 1; j < t.size(); ++j) {
        const size_t eq = t[j].find('=');
        if (eq == std::string::npos)
          throw std::runtime_error("NN table: bad physconst entry: " + path);
        const std::string key = t[j].substr(0, eq);
        const double val = parseTableNumber(t[j].substr(eq + 1), path);
        if (key == "hbarC") {
          table.hbarC = val;
          haveH = true;
        } else if (key == "mN") {
          table.massN = val;
          haveM = true;
        } else {
          throw std::runtime_error("NN table: unknown physconst key '" + key +
                                   "': " + path);
        }
      }
      if (!haveH || !haveM)
        throw std::runtime_error("NN table: incomplete physconst line: " +
                                 path);
    } else if (t[0] == "mesh") {
      // scheme=<name> n=<np> [lambda=<mesh cutoff>]; grid size checked
      // from the p line.
    } else if (t[0] == "channels") {
      if (t.size() == 2 && t[1] == "-") {
        table.channels.clear();
      } else {
        if (t.size() < 2)
          throw std::runtime_error("NN table: empty channels line: " + path);
        table.channels.clear();
        for (size_t j = 1; j < t.size(); ++j)
          table.channels += (j > 1 ? " " : "") + t[j];
      }
      haveChannels = true;
    } else if (t[0] == "p") {
      if (t.size() < 2)
        throw std::runtime_error("NN table: empty p line: " + path);
      table.p.clear();
      for (size_t j = 1; j < t.size(); ++j)
        table.p.push_back(parseTableNumber(t[j], path));
      haveP = true;
    } else if (t[0] == "w") {
      if (t.size() < 2)
        throw std::runtime_error("NN table: empty w line: " + path);
      table.w.clear();
      for (size_t j = 1; j < t.size(); ++j)
        table.w.push_back(parseTableNumber(t[j], path));
      haveW = true;
    } else if (t[0] == "sha256") {
      if (t.size() != 2)
        throw std::runtime_error("NN table: bad sha256 line: " + path);
      sha = t[1];
    } else {
      throw std::runtime_error("NN table: unknown header key '" + t[0] +
                               "': " + path);
    }
  }
  if (!haveSchema || !haveP || !haveW || sha.empty())
    throw std::runtime_error("NN table: incomplete header: " + path);
  if (!haveManifestSha || !isSha256Hex(manifestSha) ||
      manifestDigest(lines, firstBlock) != manifestSha)
    throw std::runtime_error(
        "NN table: manifest_sha256 missing or mismatch (header tampered or "
        "incomplete file): " +
        path);
  table.manifestSha256 = manifestSha;
  if (!isSha256Hex(sha))
    throw std::runtime_error("NN table: bad sha256 digest: " + path);
  // Required provenance fields.
  if (!havePreset || table.preset.empty())
    throw std::runtime_error("NN table: missing preset: " + path);
  if (!haveCodeVersion || table.codeVersion.empty())
    throw std::runtime_error("NN table: missing code_version: " + path);
  if (!haveCodeCommit || table.codeCommit.empty())
    throw std::runtime_error("NN table: missing code_commit: " + path);
  if (!haveProducer || table.producer.empty())
    throw std::runtime_error("NN table: missing producer: " + path);
  if (!haveRegulator || table.regulator.empty() || table.regulator == "-")
    throw std::runtime_error("NN table: missing regulator: " + path);
  if (!haveGaussianPower || table.gaussianPower < 0)
    throw std::runtime_error("NN table: missing gaussian_power: " + path);
  if (!haveNz || table.nz < 0)
    throw std::runtime_error("NN table: missing nz: " + path);
  if (!haveLambdaReg)
    throw std::runtime_error("NN table: missing lambda_reg: " + path);
  if (!haveJob || table.job.empty() || table.job == "-")
    throw std::runtime_error("NN table: missing job: " + path);
  if (!haveParametersSha)
    throw std::runtime_error("NN table: missing parameters_sha256: " + path);
  if (!table.parametersSha256.empty() && !isSha256Hex(table.parametersSha256))
    throw std::runtime_error("NN table: bad parameters_sha256: " + path);
  if (!haveChannels)
    throw std::runtime_error("NN table: missing channels line: " + path);
  if (table.producer.rfind("fdv2@", 0) == 0) {
    if (!(table.lambdaRegMev > 0.0))
      throw std::runtime_error(
          "NN table: fdv2 table lacks positive lambda_reg: " + path);
    if (table.gaussianPower < 1 || table.nz < 1)
      throw std::runtime_error(
          "NN table: fdv2 table lacks gaussian_power/nz: " + path);
    if (table.parametersSha256.empty())
      throw std::runtime_error(
          "NN table: fdv2 table lacks parameters_sha256: " + path);
    if (table.channels.empty())
      throw std::runtime_error("NN table: fdv2 table lacks channels: " + path);
  }
  const int np = (int)table.p.size();
  if ((int)table.w.size() != np || np < 1)
    throw std::runtime_error("NN table: inconsistent grid: " + path);
  for (int i = 0; i < np; ++i) {
    if (!(table.p[i] > 0.0) || (i > 0 && !(table.p[i] > table.p[i - 1])))
      throw std::runtime_error(
          "NN table: p nodes must be positive and ascending: " + path);
    if (!(table.w[i] > 0.0))
      throw std::runtime_error("NN table: weights must be positive: " + path);
  }
  // Integrity check before parsing potentially large block matrices.
  if (sha256Hex(body) != sha)
    throw std::runtime_error("NN table: sha256 mismatch (tampered or "
                             "incomplete file): " +
                             path);

  // Parse block sections sequentially; each readBlock consumes np body lines
  // and rejects truncation or wrong row lengths.
  size_t lineIndex = firstBlock;
  auto readBlock = [&](std::vector<double> &block) {
    block.assign((size_t)np * np, 0.0);
    for (int i = 0; i < np; ++i) {
      if (++lineIndex >= lines.size())
        throw std::runtime_error("NN table: truncated block: " + path);
      const auto row = splitTokens(lines[lineIndex]);
      if ((int)row.size() != np)
        throw std::runtime_error("NN table: block row size mismatch: " + path);
      for (int j = 0; j < np; ++j)
        block[(size_t)i * np + j] = parseTableNumber(row[j], path);
    }
  };
  while (lineIndex < lines.size()) {
    const auto t = splitTokens(lines[lineIndex]);
    if (t.empty()) {
      ++lineIndex;
      continue;
    }
    if (t[0] != "block" || t.size() != 2)
      throw std::runtime_error("NN table: expected block line: " + path);
    const std::string &token = t[1];
    if (token == "1S0") {
      readBlock(table.s1s0);
    } else if (token == "3S1") {
      readBlock(table.s3s1);
    } else if (token == "SD") {
      readBlock(table.sd);
    } else if (token == "DS") {
      readBlock(table.ds);
    } else if (token == "D3D1") {
      readBlock(table.d3d1);
    } else if (token == "3P0") {
      readBlock(table.p30);
    } else if (token.rfind("scalar:", 0) == 0) {
      // scalar:<l> angular block; resize the scalar vector to hold index l.
      const int l = std::stoi(token.substr(7));
      if (l < 0 || l > 64)
        throw std::runtime_error(
            "NN table: scalar angular index out of range: " + path);
      if ((int)table.scalar.size() <= l)
        table.scalar.resize((size_t)l + 1);
      readBlock(table.scalar[(size_t)l]);
    } else if (token.rfind("pw:", 0) == 0) {
      // pw:<lp>,<l>,<s>,<j>,<t>: generic partial-wave block (P4a-4).
      const std::string fields = token.substr(3);
      int vals[5] = {0, 0, 0, 0, 0};
      size_t pos = 0;
      for (int f = 0; f < 5; ++f) {
        const size_t comma =
            (f < 4) ? fields.find(',', pos) : std::string::npos;
        if ((f < 4 && comma == std::string::npos) ||
            (f == 4 && comma != std::string::npos))
          throw std::runtime_error("NN table: malformed partial-wave token '" +
                                   token + "': " + path);
        const std::string field =
            fields.substr(pos, f < 4 ? comma - pos : std::string::npos);
        if (field.empty() || field.size() > 3)
          throw std::runtime_error("NN table: malformed partial-wave token '" +
                                   token + "': " + path);
        for (char ch : field)
          if (ch < '0' || ch > '9')
            throw std::runtime_error(
                "NN table: malformed partial-wave token '" + token +
                "': " + path);
        vals[f] = std::stoi(field);
        if (f < 4)
          pos = comma + 1;
      }
      PWBlock blk;
      blk.lp = vals[0];
      blk.l = vals[1];
      blk.s = vals[2];
      blk.j = vals[3];
      blk.t = vals[4];
      if (blk.lp > 64 || blk.l > 64 || blk.s < 0 || blk.s > 1 || blk.t < 0 ||
          blk.t > 1 || blk.j < std::abs(blk.lp - blk.s) ||
          blk.j > blk.lp + blk.s || blk.j < std::abs(blk.l - blk.s) ||
          blk.j > blk.l + blk.s)
        throw std::runtime_error("NN table: invalid partial-wave block '" +
                                 token + "': " + path);
      const bool standardChannel =
          (blk.lp == 0 && blk.l == 0 && blk.s == 0 && blk.j == 0 &&
           blk.t == 1) ||
          (blk.lp == 0 && blk.l == 0 && blk.s == 1 && blk.j == 1 &&
           blk.t == 0) ||
          (blk.lp == 0 && blk.l == 2 && blk.s == 1 && blk.j == 1 &&
           blk.t == 0) ||
          (blk.lp == 2 && blk.l == 0 && blk.s == 1 && blk.j == 1 &&
           blk.t == 0) ||
          (blk.lp == 2 && blk.l == 2 && blk.s == 1 && blk.j == 1 &&
           blk.t == 0) ||
          (blk.lp == 1 && blk.l == 1 && blk.s == 1 && blk.j == 0 && blk.t == 1);
      if (standardChannel)
        throw std::runtime_error(
            "NN table: partial-wave block duplicates a named block: " + path);
      for (const PWBlock &prev : table.pw)
        if (prev.lp == blk.lp && prev.l == blk.l && prev.s == blk.s &&
            prev.j == blk.j && prev.t == blk.t)
          throw std::runtime_error("NN table: duplicate partial-wave block '" +
                                   token + "': " + path);
      readBlock(blk.values);
      table.pw.push_back(std::move(blk));
    } else {
      throw std::runtime_error("NN table: unknown block token '" + token +
                               "': " + path);
    }
    ++lineIndex;
  }
  const std::string validation = validateNNTableBlocks(table);
  if (!validation.empty())
    throw std::runtime_error("NN table: " + validation + ": " + path);
  table.sha256 = sha;
  return table;
}

// Bilinear interpolation of a table block at (pp, p) between grid nodes.
// Throws out_of_range outside [p.front(), p.back()] so callers do not
// extrapolate a compact table; used by TestNNProducer's withheld-point check.
double interpolateTable(const NNTable &table, const std::vector<double> &block,
                        double pp, double p) {
  const int np = table.size();
  if (np < 2 || (int)block.size() != np * np)
    throw std::invalid_argument("interpolateTable: inconsistent table");
  if (!std::isfinite(pp) || !std::isfinite(p))
    throw std::invalid_argument("interpolateTable: non-finite momentum");
  if (pp < table.p.front() || pp > table.p.back() || p < table.p.front() ||
      p > table.p.back())
    throw std::out_of_range("interpolateTable: momentum outside the grid");
  // Locate the lower grid interval, clamping the endpoints to avoid an
  // out-of-range index when x equals the last node.
  auto locate = [&](double x) {
    int i = (int)(std::upper_bound(table.p.begin(), table.p.end(), x) -
                  table.p.begin()) -
            1;
    if (i < 0)
      i = 0;
    if (i > np - 2)
      i = np - 2;
    return i;
  };
  const int i = locate(pp), j = locate(p);
  // Fractional coordinates in the cell [p_i, p_{i+1}] x [p_j, p_{j+1}].
  const double tx = (pp - table.p[i]) / (table.p[i + 1] - table.p[i]);
  const double ty = (p - table.p[j]) / (table.p[j + 1] - table.p[j]);
  const double a = block[(size_t)i * np + j];
  const double b = block[(size_t)(i + 1) * np + j];
  const double c = block[(size_t)i * np + j + 1];
  const double d = block[(size_t)(i + 1) * np + j + 1];
  if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(c) ||
      !std::isfinite(d))
    throw std::invalid_argument("interpolateTable: non-finite table value");
  return (1 - tx) * (1 - ty) * a + tx * (1 - ty) * b + (1 - tx) * ty * c +
         tx * ty * d;
}

// Deterministic SHA-256 of a table grid and blocks (declared in
// TablePotential.h; kept in Momentum.cpp so SVM/two-runner callers do not
// need to pull the legacy TablePotential object).
std::string tableContentDigest(const NNTable &table) {
  std::ostringstream os;
  os.precision(17);
  auto append = [&](const char *name, const std::vector<double> &v) {
    os << name << '=';
    for (double x : v)
      os << x << ',';
    os << ';';
  };
  append("p", table.p);
  append("w", table.w);
  append("s1s0", table.s1s0);
  append("s3s1", table.s3s1);
  append("sd", table.sd);
  append("ds", table.ds);
  append("d3d1", table.d3d1);
  append("p30", table.p30);
  for (size_t l = 0; l < table.scalar.size(); ++l)
    append(("scalar" + std::to_string(l)).c_str(), table.scalar[l]);
  for (const PWBlock &b : table.pw) {
    os << "pw=" << b.lp << ',' << b.l << ',' << b.s << ',' << b.j << ',' << b.t
       << ':';
    for (double x : b.values)
      os << x << ',';
    os << ';';
  }
  return sha256Hex(os.str());
}

} // namespace gausscode
