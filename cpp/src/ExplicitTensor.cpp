// P5-3b spin rank-2 tensor / S-D many-body transitions between the
// explicit total-L=0 scalar-Gaussian sectors and the total-L=2 quadratic
// global-vector sectors (CG_FewBody [eq:tensor-transition]).
//
// For a pair term (lp, l, s=1, j, t) the Y-projected spin-angular kernel
// is traced against the real solid-harmonic spin tensor S^c.  After
// eliminating the spectator momenta with a linear source (the quadratic
// ket becomes -2 w^c : (alpha_b p' + alpha_k p)^2 times the scalar
// spectral Gaussian), the pair-angle integrals reduce to single-sphere
// Gaunt projections and the scalar spectral angular factors 4 pi i_L(c p'p).
#include "gausscode/ExplicitTensor.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <map>
#include <numeric>
#include <tuple>
#include <stdexcept>
#include <vector>

#include "gausscode/Angular.h"
#include "gausscode/Cluster.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Geometry.h"
#include "gausscode/Orbital.h"
#include "gausscode/Solver.h"
#include "gausscode/SpinLocal.h"
#include "gausscode/Symmetry.h"

namespace gausscode {

namespace {

constexpr double kPi = 3.14159265358979323846264338327950288;
using Complex = std::complex<double>;
constexpr int kSpinM[3] = {1, 0, -1};

// ---------------------------------------------------------------- vectors
// Inverse and determinant of a d x d SPD matrix (d = 1..3; A = 2..4).
double invertSpdSmall(const double *B, int d, double *inv) {
  if (d == 1) {
    if (!(std::isfinite(B[0]) && B[0] > 0.0))
      throw std::invalid_argument(
          "explicit tensor transition requires positive-definite widths");
    inv[0] = 1.0 / B[0];
    return B[0];
  }
  double L[25] = {};
  for (int i = 0; i < d; ++i)
    for (int j = 0; j <= i; ++j) {
      double s = B[i * d + j];
      for (int k = 0; k < j; ++k)
        s -= L[i * d + k] * L[j * d + k];
      if (i == j) {
        if (!(std::isfinite(s) && s > 0.0))
          throw std::invalid_argument(
              "explicit tensor transition requires positive-definite widths");
        L[i * d + j] = std::sqrt(s);
      } else {
        L[i * d + j] = s / L[j * d + j];
      }
    }
  double det = 1.0;
  for (int i = 0; i < d; ++i)
    det *= L[i * d + i] * L[i * d + i];
  double Linv[25] = {};
  for (int i = 0; i < d; ++i) {
    Linv[i * d + i] = 1.0 / L[i * d + i];
    for (int j = 0; j < i; ++j) {
      double s = 0.0;
      for (int k = j; k < i; ++k)
        s += L[i * d + k] * Linv[k * d + j];
      Linv[i * d + j] = -s / L[i * d + i];
    }
  }
  for (int i = 0; i < d; ++i)
    for (int j = 0; j < d; ++j) {
      double s = 0.0;
      for (int k = std::max(i, j); k < d; ++k)
        s += Linv[k * d + i] * Linv[k * d + j];
      inv[i * d + j] = s;
    }
  return det;
}

void validateWidth(const double *B, int d) {
  const double scale = [&] {
    double s = 0.0;
    for (int k = 0; k < d * d; ++k) {
      if (!std::isfinite(B[k]))
        throw std::invalid_argument(
            "explicit tensor transition requires finite widths");
      s = std::max(s, std::fabs(B[k]));
    }
    return s;
  }();
  if (!(scale > 0.0))
    throw std::invalid_argument(
        "explicit tensor transition requires positive-definite widths");
  for (int a = 0; a < d; ++a)
    for (int b = a + 1; b < d; ++b)
      if (std::fabs(B[a * d + b] - B[b * d + a]) > 1e-12 * scale)
        throw std::invalid_argument(
            "explicit tensor transition requires symmetric widths");
  double inv[9];
  (void)invertSpdSmall(B, d, inv);
}

void gaussLegendreNodes(int n, std::vector<double> &nodes,
                        std::vector<double> &weights) {
  nodes.resize(n);
  weights.resize(n);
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
    nodes[i] = z;
    weights[i] = 2.0 / ((1.0 - z * z) * dp * dp);
  }
}

// Complex spherical harmonic Y_lm(u), Condon-Shortley phase, l <= 8.
Complex sphericalHarmonic(int l, int m, const double *u) {
  if (l < 0 || l > 8 || std::abs(m) > l)
    throw std::invalid_argument("sphericalHarmonic: unsupported l or m");
  if (l == 0)
    return Complex(1.0 / std::sqrt(4.0 * kPi), 0.0);
  if (l <= 2) {
    const Complex up(u[0], u[1]);
    const Complex um(u[0], -u[1]);
    if (l == 1) {
      if (m == 0)
        return Complex(std::sqrt(3.0 / (4.0 * kPi)) * u[2], 0.0);
      if (m == 1)
        return -std::sqrt(3.0 / (8.0 * kPi)) * up;
      return std::sqrt(3.0 / (8.0 * kPi)) * um;
    }
    if (m == 0)
      return Complex(std::sqrt(5.0 / (16.0 * kPi)) * (3.0 * u[2] * u[2] - 1.0),
                     0.0);
    if (m == 1)
      return -std::sqrt(15.0 / (8.0 * kPi)) * u[2] * up;
    if (m == -1)
      return std::sqrt(15.0 / (8.0 * kPi)) * u[2] * um;
    if (m == 2)
      return std::sqrt(15.0 / (32.0 * kPi)) * up * up;
    return std::sqrt(15.0 / (32.0 * kPi)) * um * um;
  }
  const double z = std::max(-1.0, std::min(1.0, u[2]));
  const double sinTheta = std::sqrt(std::max(0.0, 1.0 - z * z));
  const int am = std::abs(m);
  double pmm = 1.0;
  for (int k = 1; k <= am; ++k)
    pmm *= -(2.0 * k - 1.0) * sinTheta;
  double plm = 0.0;
  if (l == am) {
    plm = pmm;
  } else {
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
  const double norm = std::sqrt((2.0 * l + 1.0) / (4.0 * kPi) * fact);
  const double amp = norm * plm;
  const double phi = std::atan2(u[1], u[0]);
  const Complex pos(amp * std::cos((double)am * phi),
                    amp * std::sin((double)am * phi));
  return m < 0 ? (am % 2 ? -std::conj(pos) : std::conj(pos)) : pos;
}

// Single-sphere Gaunt projections
//   A0(l,m,L,M)  = int dOmega Y_lm Y_LM
//   AV[a](...)   = int dOmega n_a Y_lm Y_LM
//   AT[ab](...)  = int dOmega n_a n_b Y_lm Y_LM
//   AZ[c](...)   = int dOmega Z_c(n) Y_lm Y_LM
// The ket-side projections are their complex conjugates.  Polynomial
// products up to degree 2 are exact with the fixed quadrature below.
struct ProjectionCache {
  static constexpr int kLMax = 6; // pair l covered
  static constexpr int kBigLMax = 8;
  static constexpr int kCos = 24;
  static constexpr int kPhi = 40;
  int lMax{kLMax};
  int bigL{kBigLMax};
  int lmWidth{2 * kLMax + 1};
  int LmWidth{2 * kBigLMax + 1};
  std::vector<Complex> a0, av[3], at[9], az[5];

  size_t index(int l, int m, int L, int M) const {
    return (((size_t)l * lmWidth + (m + lMax)) * (bigL + 1) + L) * LmWidth +
           (M + bigL);
  }

  ProjectionCache() {
    std::vector<double> x, wx;
    gaussLegendreNodes(kCos, x, wx);
    std::vector<std::array<double, 3>> dirs;
    std::vector<double> weights;
    for (int ix = 0; ix < kCos; ++ix) {
      const double s = std::sqrt(std::max(0.0, 1.0 - x[ix] * x[ix]));
      for (int ip = 0; ip < kPhi; ++ip) {
        const double phi = 2.0 * kPi * ip / kPhi;
        dirs.push_back({s * std::cos(phi), s * std::sin(phi), x[ix]});
        weights.push_back(wx[ix] * (2.0 * kPi / kPhi));
      }
    }
    const int n = (int)dirs.size();
    std::vector<std::vector<std::vector<Complex>>> Y(bigL + 1);
    for (int L = 0; L <= bigL; ++L) {
      Y[L].resize(2 * L + 1);
      for (int M = -L; M <= L; ++M) {
        Y[L][M + L].resize(n);
        for (int q = 0; q < n; ++q)
          Y[L][M + L][q] = sphericalHarmonic(L, M, dirs[q].data());
      }
    }
    const size_t total = (size_t)(lMax + 1) * lmWidth * (bigL + 1) * LmWidth;
    a0.assign(total, Complex(0.0, 0.0));
    for (int a = 0; a < 3; ++a)
      av[a].assign(total, Complex(0.0, 0.0));
    for (int a = 0; a < 9; ++a)
      at[a].assign(total, Complex(0.0, 0.0));
    for (int l = 0; l <= lMax; ++l)
      for (int m = -l; m <= l; ++m) {
        const int Lend = std::min(bigL, l + 2);
        for (int q = 0; q < n; ++q) {
          const Complex y1 = Y[l][m + l][q];
          const double *u = dirs[q].data();
          for (int L = 0; L <= Lend; ++L) {
            for (int M = -L; M <= L; ++M) {
              const Complex base = weights[q] * y1 * Y[L][M + L][q];
              const size_t idx = index(l, m, L, M);
              a0[idx] += base;
              for (int a = 0; a < 3; ++a)
                av[a][idx] += base * u[a];
              for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b)
                  at[a * 3 + b][idx] += base * u[a] * u[b];
            }
          }
        }
      }
    for (int c = 0; c < 5; ++c) {
      az[c].assign(total, Complex(0.0, 0.0));
      const CartesianWeight w = solidHarmonicWeight(c);
      for (size_t z = 0; z < total; ++z) {
        Complex sum(0.0, 0.0);
        for (int a = 0; a < 3; ++a)
          for (int b = 0; b < 3; ++b)
            if (w[a * 3 + b] != 0.0)
              sum += w[a * 3 + b] * at[a * 3 + b][z];
        az[c][z] = sum;
      }
    }
  }
};

const ProjectionCache &projections() {
  static const ProjectionCache cache;
  return cache;
}

// Pair spin tensor S^c in the pair spin-1 basis |1,m_s>, m_s = +1,0,-1,
// built from the same operator as SpinIsospinSpace::pairTensor (row = bra
// m_s, column = ket m_s).
const std::array<Complex, 9> &spinTensorThree(int component) {
  static const std::array<std::array<Complex, 9>, 5> cache = [] {
    std::array<std::array<Complex, 9>, 5> out{};
    for (int c = 0; c < 5; ++c) {
      for (int ia = 0; ia < 3; ++ia)
        for (int ib = 0; ib < 3; ++ib) {
          const SpinIsospinSpace bra =
              spinIsospinSpace(2, 2, 0, 2 * kSpinM[ia], 0);
          const SpinIsospinSpace ket =
              spinIsospinSpace(2, 2, 0, 2 * kSpinM[ib], 0);
          const auto block = spinIsospinPairTensor(bra, ket, 0, c);
          out[c][ia * 3 + ib] = block[0];
        }
    }
    return out;
  }();
  return cache[component];
}

struct AngularCoeffs {
  int lmaxL{0};
  std::array<std::vector<Complex>, 3> c; // C1, C2, C3 by L (0..lmaxL)
};

AngularCoeffs angularCoeffs(const ExplicitTensorTerm &term, int spinComponent,
                            int ketComponent) {
  AngularCoeffs out;
  out.lmaxL = std::max(term.lp, term.l) + 2;
  if (term.lp > ProjectionCache::kLMax || term.l > ProjectionCache::kLMax ||
      out.lmaxL > ProjectionCache::kBigLMax)
    throw std::invalid_argument("explicit tensor term: orbital l too large");
  for (int k = 0; k < 3; ++k)
    out.c[k].assign((size_t)out.lmaxL + 1, Complex(0.0, 0.0));
  if (term.s != 1)
    return out;
  const auto &pc = projections();
  const auto &S3 = spinTensorThree(spinComponent);
  const CartesianWeight wk = solidHarmonicWeight(ketComponent);
  const int lp = term.lp, l = term.l, j = term.j;
  for (int ai = 0; ai < 3; ++ai) {
    const int ma = kSpinM[ai];
    for (int bi = 0; bi < 3; ++bi) {
      const int mb = kSpinM[bi];
      const Complex sFactor = S3[bi * 3 + ai];
      if (std::abs(sFactor) < 1e-16)
        continue;
      for (int mlp = -lp; mlp <= lp; ++mlp) {
        const int m = mlp + ma;
        if (std::abs(m) > j)
          continue;
        for (int ml = -l; ml <= l; ++ml) {
          if (ml + mb != m)
            continue;
          const double cgBra =
              clebschGordan(2 * lp, 2, 2 * mlp, 2 * ma, 2 * j, 2 * m);
          if (cgBra == 0.0)
            continue;
          const double cgKet =
              clebschGordan(2 * l, 2, 2 * ml, 2 * mb, 2 * j, 2 * m);
          if (cgKet == 0.0)
            continue;
          const Complex fac = sFactor * (cgBra * cgKet);
          for (int L = 0; L <= out.lmaxL; ++L) {
            for (int M = -L; M <= L; ++M) {
              const size_t ib = pc.index(lp, mlp, L, M);
              const size_t ik = pc.index(l, ml, L, M);
              // P_bra Z_k on the bra side, scalar on the ket side.
              out.c[0][L] +=
                  fac * pc.az[ketComponent][ib] * std::conj(pc.a0[ik]);
              // Mixed term n'_a n_b contracted with w^c.
              Complex mixed(0.0, 0.0);
              for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b)
                  if (wk[a * 3 + b] != 0.0)
                    mixed +=
                        wk[a * 3 + b] * pc.av[a][ib] * std::conj(pc.av[b][ik]);
              out.c[1][L] += fac * mixed;
              // Scalar on the bra side, Z_k on the ket side.
              out.c[2][L] +=
                  fac * pc.a0[ib] * std::conj(pc.az[ketComponent][ik]);
            }
          }
        }
      }
    }
  }
  return out;
}

// General pair partial-wave coupling coefficients (Stage C): fixed pair
// spin magnetic transition ms' -> ms (s = 0 or 1), no extra rank-2 spin
// tensor. c[0..2] are the quadratic-source polynomial angular coefficients
// on the bra/ket pair momentum directions.
struct GeneralCouplingCoeffs {
  int lmaxL{0};
  std::array<std::vector<Complex>, 3> c;
};

GeneralCouplingCoeffs generalAngularCoeffs(const ExplicitTensorTerm &term,
                                           int msPrime, int ms,
                                           int ketComponent) {
  if (term.s < 0 || term.s > 1)
    throw std::invalid_argument("explicitPairWave: pair spin must be 0 or 1");
  if (term.s == 0 && (msPrime != 0 || ms != 0))
    throw std::invalid_argument("explicitPairWave: s=0 has only ms=0");
  if (term.s == 1 && (msPrime < 0 || msPrime > 2 || ms < 0 || ms > 2))
    throw std::invalid_argument("explicitPairWave: s=1 ms index must be 0..2");
  GeneralCouplingCoeffs out;
  out.lmaxL = std::max(term.lp, term.l) + 2;
  if (term.lp > ProjectionCache::kLMax || term.l > ProjectionCache::kLMax ||
      out.lmaxL > ProjectionCache::kBigLMax)
    throw std::invalid_argument("explicitPairWave: orbital l too large");
  for (int k = 0; k < 3; ++k)
    out.c[k].assign((size_t)out.lmaxL + 1, Complex(0.0, 0.0));
  const auto &pc = projections();
  const CartesianWeight wk = solidHarmonicWeight(ketComponent);
  const int ma = term.s == 1 ? kSpinM[msPrime] : 0;
  const int mb = term.s == 1 ? kSpinM[ms] : 0;
  const int lp = term.lp, l = term.l, j = term.j;
  for (int mlp = -lp; mlp <= lp; ++mlp) {
    const int m = mlp + ma;
    if (std::abs(m) > j)
      continue;
    for (int ml = -l; ml <= l; ++ml) {
      if (ml + mb != m)
        continue;
      const double cgBra =
          clebschGordan(2 * lp, 2 * term.s, 2 * mlp, 2 * ma, 2 * j, 2 * m);
      if (cgBra == 0.0)
        continue;
      const double cgKet =
          clebschGordan(2 * l, 2 * term.s, 2 * ml, 2 * mb, 2 * j, 2 * m);
      if (cgKet == 0.0)
        continue;
      const double fac = cgBra * cgKet;
      for (int L = 0; L <= out.lmaxL; ++L) {
        for (int M = -L; M <= L; ++M) {
          const size_t ib = pc.index(lp, mlp, L, M);
          const size_t ik = pc.index(l, ml, L, M);
          out.c[0][L] += fac * pc.az[ketComponent][ib] * std::conj(pc.a0[ik]);
          Complex mixed(0.0, 0.0);
          for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
              if (wk[a * 3 + b] != 0.0)
                mixed += wk[a * 3 + b] * pc.av[a][ib] * std::conj(pc.av[b][ik]);
          out.c[1][L] += fac * mixed;
          out.c[2][L] += fac * pc.a0[ib] * std::conj(pc.az[ketComponent][ik]);
        }
      }
    }
  }
  return out;
}

// Rotated ket width R = O B O^T and rotated global vector u' = O u for the
// permutation rotation O = J P J^T.
void permutationRotation(const std::vector<double> &jac,
                         const std::vector<int> &lab, int A, int d, double *O) {
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b) {
      double sum = 0.0;
      for (int j = 0; j < A; ++j)
        sum += jac[(size_t)lab[j] * d + a] * jac[(size_t)j * d + b];
      O[a * d + b] = sum;
    }
}

// Per-shape L=2 unit normalization det(2B)^{3/4} sqrt(4 pi/15)/q with
// q = u^T (2B)^-1 u, plus the shape validation of ExplicitSpin.
std::vector<double> l2ShapeNormalization(const Basis &basis, int d, int n) {
  const double harmonicNorm = std::sqrt(4.0 * kPi / 15.0);
  std::vector<double> scale((size_t)n, 1.0);
  for (int k = 0; k < n; ++k) {
    const double *B = &basis.widths[(size_t)k * d * d];
    validateWidth(B, d);
    double invB[9];
    (void)invertSpdSmall(B, d, invB);
    const double *u = &basis.directions[(size_t)k * d];
    double q = 0.0;
    for (int a = 0; a < d; ++a) {
      if (!std::isfinite(u[a]))
        throw std::invalid_argument(
            "explicit tensor transition requires finite directions");
      for (int b = 0; b < d; ++b)
        q += 0.5 * u[a] * invB[a * d + b] * u[b];
    }
    if (!(q > 0.0) || !std::isfinite(q))
      throw std::invalid_argument(
          "L=2 explicit sector requires nonzero global vectors (directions)");
    scale[k] = harmonicNorm / q;
  }
  return scale;
}

// Per-shape L=1 normalization sqrt(4 pi/3)/sqrt(q), q = u^T (2B)^-1 u.
std::vector<double> l1ShapeNormalization(const Basis &basis, int d, int n) {
  const double harmonicNorm = std::sqrt(4.0 * kPi / 3.0);
  std::vector<double> scale((size_t)n, 1.0);
  for (int k = 0; k < n; ++k) {
    const double *B = &basis.widths[(size_t)k * d * d];
    validateWidth(B, d);
    double invB[9];
    (void)invertSpdSmall(B, d, invB);
    const double *u = &basis.directions[(size_t)k * d];
    double q = 0.0;
    for (int a = 0; a < d; ++a) {
      if (!std::isfinite(u[a]))
        throw std::invalid_argument(
            "explicit pair-wave transition requires finite directions");
      for (int b = 0; b < d; ++b)
        q += 0.5 * u[a] * invB[a * d + b] * u[b];
    }
    if (!(q > 0.0) || !std::isfinite(q))
      throw std::invalid_argument(
          "L=1 explicit sector requires nonzero global vectors (directions)");
    scale[(size_t)k] = harmonicNorm / std::sqrt(q);
  }
  return scale;
}

// In pair frame F, compute Q = F B^-1 F^T.  Returns pair block a, cross
// vector b (length m) and spectator block C (m x m).
void pairFrameInverseBlocks(const double *B, const double *F, int d,
                            double &aPair, double *bVec, double *C) {
  double invB[25];
  (void)invertSpdSmall(B, d, invB);
  double q[25] = {};
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b) {
      double s = 0.0;
      for (int c = 0; c < d; ++c)
        for (int e = 0; e < d; ++e)
          s += F[a * d + c] * invB[c * d + e] * F[b * d + e];
      q[a * d + b] = s;
    }
  const int m = d - 1;
  aPair = q[m * d + m];
  for (int a = 0; a < m; ++a) {
    bVec[a] = q[a * d + m];
    for (int b = 0; b < m; ++b)
      C[a * m + b] = q[a * d + b];
  }
}

} // namespace

ExplicitTensorKernel
buildExplicitTensorKernel(int particles, const Basis &braBasis,
                          const Basis &ketBasis, const NNTable &table,
                          const std::vector<ExplicitTensorTerm> &terms,
                          int spinComponent, int ketComponent) {
  const int A = particles, d = A - 1;
  if (A < 2 || A > 4)
    throw std::invalid_argument("explicitTensorTransition supports A=2,3,4");
  if (spinComponent < 0 || spinComponent > 4 || ketComponent < 0 ||
      ketComponent > 4)
    throw std::invalid_argument(
        "explicitTensorTransition: component must be 0..4");
  if (braBasis.particles != A || braBasis.dim != d || ketBasis.particles != A ||
      ketBasis.dim != d)
    throw std::invalid_argument(
        "explicitTensorTransition: basis dimensions do not match");
  const int nB = braBasis.shapes, nK = ketBasis.shapes;
  if (nB < 1 || nK < 1 || (int)braBasis.widths.size() != nB * d * d ||
      (int)ketBasis.widths.size() != nK * d * d ||
      (int)ketBasis.directions.size() != nK * d)
    throw std::invalid_argument(
        "explicitTensorTransition: basis arrays do not match shapes");
  for (int i = 0; i < nB; ++i)
    validateWidth(&braBasis.widths[(size_t)i * d * d], d);
  const std::vector<double> shapeScaleK = l2ShapeNormalization(ketBasis, d, nK);

  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument(
        "explicitTensorTransition: inconsistent table grid");
  for (int a = 0; a < np; ++a)
    if (!(std::isfinite(table.p[a]) && std::isfinite(table.w[a]) &&
          table.p[a] > 0.0 && table.w[a] > 0.0))
      throw std::invalid_argument(
          "explicitTensorTransition: invalid table grid");

  struct ActiveTerm {
    ExplicitTensorTerm term;
    AngularCoeffs coeff;
  };
  std::vector<ActiveTerm> active;
  for (const ExplicitTensorTerm &term : terms) {
    if (term.lp < 0 || term.l < 0 || term.j < 0)
      throw std::invalid_argument(
          "explicitTensorTransition: invalid pair quantum numbers");
    if (term.s < 0 || term.s > 1 || term.t < 0 || term.t > 1)
      throw std::invalid_argument(
          "explicitTensorTransition: pair spin/isospin must be 0 or 1");
    if (term.lp > ProjectionCache::kLMax || term.l > ProjectionCache::kLMax)
      throw std::invalid_argument(
          "explicitTensorTransition: pair orbital l above 6");
    if (std::abs(term.lp - term.s) > term.j || term.j > term.lp + term.s ||
        std::abs(term.l - term.s) > term.j || term.j > term.l + term.s)
      throw std::invalid_argument(
          "explicitTensorTransition: pair-channel triangle violation");
    if (((term.lp + term.s + term.t) % 2) != 1 ||
        ((term.l + term.s + term.t) % 2) != 1)
      throw std::invalid_argument(
          "explicitTensorTransition: pair-channel parity violation");
    if (!std::isfinite(term.strength))
      throw std::invalid_argument(
          "explicitTensorTransition: non-finite strength");
    if (!term.table || (int)term.table->p.size() != np ||
        (int)term.table->w.size() != np || term.table->p != table.p ||
        term.table->w != table.w)
      throw std::invalid_argument(
          "explicitTensorTransition: term block grid does not match table");
    if (!term.block || term.block->empty() ||
        (int)term.block->size() != np * np)
      throw std::invalid_argument(
          "explicitTensorTransition: missing table block");
    for (double v : *term.block)
      if (!std::isfinite(v))
        throw std::invalid_argument(
            "explicitTensorTransition: non-finite table value");
    if (term.strength == 0.0 || term.s == 0)
      continue;
    ActiveTerm at;
    at.term = term;
    at.coeff = angularCoeffs(term, spinComponent, ketComponent);
    active.push_back(std::move(at));
  }

  int lmaxTerm = 0;
  for (const ActiveTerm &at : active)
    lmaxTerm = std::max(lmaxTerm, at.coeff.lmaxL);

  ExplicitTensorKernel kernel;
  kernel.particles = A;
  kernel.braShapes = nB;
  kernel.ketShapes = nK;
  const Geometry geo(A);
  const auto &frames = geo.frames();
  const auto &jac = geo.jacobiT();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const int npair = geo.nPairs();
  kernel.nperm = nperm;
  kernel.npair = npair;
  kernel.braWidths = braBasis.widths;
  kernel.ketWidths = ketBasis.widths;
  kernel.ketDirections = ketBasis.directions;
  kernel.orbital.assign((size_t)2 * nperm * npair * nB * nK, 0.0);
  if (active.empty())
    return kernel;

  auto orbIndex = [&](int t, int q, int k, int i, int j) {
    return (size_t)((((t * nperm + q) * npair + k) * nB + i) * nK + j);
  };
  std::vector<double> rotatedWidth((size_t)nperm * nK * d * d);
  std::vector<double> rotatedU((size_t)nperm * nK * d);
  for (int q = 0; q < nperm; ++q) {
    double O[9] = {};
    permutationRotation(jac, sw.labels[q], A, d, O);
    for (int j = 0; j < nK; ++j) {
      const double *B = &ketBasis.widths[(size_t)j * d * d];
      double OB[9] = {}, R[9] = {};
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
      std::copy_n(R, d * d, &rotatedWidth[((size_t)q * nK + j) * d * d]);
      const double *u = &ketBasis.directions[(size_t)j * d];
      double *ud = &rotatedU[((size_t)q * nK + j) * d];
      for (int a = 0; a < d; ++a) {
        double s = 0.0;
        for (int b = 0; b < d; ++b)
          s += O[a * d + b] * u[b];
        ud[a] = s;
      }
    }
  }

  // Spin trace norm Tr_{spin-1}(S_c^2); the same for all five real
  // components and equal to 15/(32 pi).
  const Complex spinNormC = [&] {
    const auto &S = spinTensorThree(0);
    Complex s(0.0, 0.0);
    for (int r = 0; r < 3; ++r)
      for (int c = 0; c < 3; ++c)
        s += S[r * 3 + c] * S[c * 3 + r];
    return s;
  }();
  const double spinNorm = spinNormC.real();
  if (!(spinNorm > 0.0))
    throw std::logic_error("explicitTensorTransition: bad spin norm");

  // Pair-frame source coefficients for the quadratic ket and the scalar
  // bra/ket spectral kernels.
  std::vector<double> wd((size_t)np);
  for (int a = 0; a < np; ++a)
    wd[a] = table.w[a] * table.p[a] * table.p[a];

  std::vector<double> skvals((size_t)lmaxTerm + 1);
  for (int q = 0; q < nperm; ++q) {
    const double wq = sw.weights[q];
    for (int k = 0; k < npair; ++k) {
      const double *F = &frames[(size_t)k * d * d];
      for (int i = 0; i < nB; ++i) {
        const double *Bi = &braBasis.widths[(size_t)i * d * d];
        double aBraPair = 0.0, bBra[9] = {}, CBra[9] = {};
        pairFrameInverseBlocks(Bi, F, d, aBraPair, bBra, CBra);
        for (int j = 0; j < nK; ++j) {
          const double *Brot = &rotatedWidth[((size_t)q * nK + j) * d * d];
          const double *uRot = &rotatedU[((size_t)q * nK + j) * d];
          const SpectralKernel sk = pairSpectralKernel(Bi, Brot, d, F, true);
          double aKetPair = 0.0, bKet[9] = {}, CKet[9] = {};
          pairFrameInverseBlocks(Brot, F, d, aKetPair, bKet, CKet);
          const int m = d - 1;
          double alphaBra = 0.0, alphaKet = 0.0;
          if (m == 0) {
            double invB[9];
            (void)invertSpdSmall(Brot, d, invB);
            // w_ket = (F B_rot^-1 F^T)(F u_rot) in the pair coordinate.
            double up = 0.0;
            for (int b = 0; b < d; ++b)
              up += F[b] * uRot[b];
            const double w0 = invB[0] * up;
            alphaBra = 0.0;
            alphaKet = w0;
          } else {
            double invB[9];
            (void)invertSpdSmall(Brot, d, invB);
            // w_pair = F B_rot^-1 u_rot.
            double invu[3] = {0, 0, 0};
            for (int a = 0; a < d; ++a)
              for (int b = 0; b < d; ++b)
                invu[a] += invB[a * d + b] * uRot[b];
            double w[3] = {0, 0, 0};
            for (int a = 0; a < d; ++a)
              for (int b = 0; b < d; ++b)
                w[a] += F[a * d + b] * invu[b];
            double N[9] = {}, Ninv[9] = {};
            for (int a = 0; a < m; ++a)
              for (int b = 0; b < m; ++b)
                N[a * m + b] = CBra[a * m + b] + CKet[a * m + b];
            (void)invertSpdSmall(N, m, Ninv);
            double betaBra = 0.0, betaKet = 0.0;
            for (int a = 0; a < m; ++a)
              for (int b = 0; b < m; ++b) {
                betaBra += w[a] * Ninv[a * m + b] * bBra[b];
                betaKet += w[a] * Ninv[a * m + b] * bKet[b];
              }
            alphaBra = -betaBra;
            alphaKet = w[m] - betaKet;
          }
          (void)aBraPair;
          (void)aKetPair;
          const double alphaBra2 = alphaBra * alphaBra;
          const double alphaKet2 = alphaKet * alphaKet;
          const double cross = 2.0 * alphaBra * alphaKet;
          Complex sumByT[2] = {Complex(0.0, 0.0), Complex(0.0, 0.0)};
          for (int a = 0; a < np; ++a) {
            const double pa = table.p[a];
            for (int b = 0; b < np; ++b) {
              const double pb = table.p[b];
              const double wab = wd[a] * wd[b];
              bool any = false;
              for (const ActiveTerm &at : active) {
                const double vb =
                    at.term.strength * (*at.term.block)[(size_t)a * np + b];
                if (vb != 0.0) {
                  any = true;
                  break;
                }
              }
              if (!any)
                continue;
              for (int L = 0; L <= lmaxTerm; ++L)
                skvals[(size_t)L] = spectralKernelValue(sk, L, pa, pb);
              const double pp2 = pa * pa, pp = pa * pb, p2 = pb * pb;
              for (const ActiveTerm &at : active) {
                const double vb =
                    at.term.strength * (*at.term.block)[(size_t)a * np + b];
                if (vb == 0.0)
                  continue;
                const double base = wab * vb;
                for (int L = 0; L <= at.coeff.lmaxL; ++L) {
                  const Complex poly =
                      alphaBra2 * pp2 * at.coeff.c[0][(size_t)L] +
                      cross * pp * at.coeff.c[1][(size_t)L] +
                      alphaKet2 * p2 * at.coeff.c[2][(size_t)L];
                  sumByT[at.term.t] += base * skvals[(size_t)L] * poly;
                }
              }
            }
          }
          for (int t = 0; t < 2; ++t) {
            const double gamma = wq * shapeScaleK[(size_t)j] * (-2.0) *
                                 sumByT[t].real() / spinNorm;
            kernel.orbital[orbIndex(t, q, k, i, j)] = gamma;
          }
        }
      }
    }
  }
  return kernel;
}

namespace {

struct LinearCouplingCoeffs {
  int lmaxL{0};
  std::array<std::vector<Complex>, 4> c; // pp2, p'p, p2, const
};

LinearCouplingCoeffs generalLinearAngularCoeffs(const ExplicitTensorTerm &term,
                                                int msPrime, int ms,
                                                int component) {
  if (term.s < 0 || term.s > 1)
    throw std::invalid_argument(
        "explicitPairWaveLinear: pair spin must be 0 or 1");
  if (term.s == 0 && (msPrime != 0 || ms != 0))
    throw std::invalid_argument("explicitPairWaveLinear: s=0 has only ms=0");
  if (term.s == 1 && (msPrime < 0 || msPrime > 2 || ms < 0 || ms > 2))
    throw std::invalid_argument(
        "explicitPairWaveLinear: s=1 ms index must be 0..2");
  LinearCouplingCoeffs out;
  out.lmaxL = std::max(term.lp, term.l) + 2;
  if (term.lp > ProjectionCache::kLMax || term.l > ProjectionCache::kLMax ||
      out.lmaxL > ProjectionCache::kBigLMax)
    throw std::invalid_argument("explicitPairWaveLinear: orbital l too large");
  for (auto &v : out.c)
    v.assign((size_t)out.lmaxL + 1, Complex(0.0, 0.0));
  const auto &pc = projections();
  const int ma = term.s == 1 ? kSpinM[msPrime] : 0;
  const int mb = term.s == 1 ? kSpinM[ms] : 0;
  const int lp = term.lp, l = term.l, j = term.j;
  for (int mlp = -lp; mlp <= lp; ++mlp) {
    const int m = mlp + ma;
    if (std::abs(m) > j)
      continue;
    for (int ml = -l; ml <= l; ++ml) {
      if (ml + mb != m)
        continue;
      const double cgBra =
          clebschGordan(2 * lp, 2 * term.s, 2 * mlp, 2 * ma, 2 * j, 2 * m);
      if (cgBra == 0.0)
        continue;
      const double cgKet =
          clebschGordan(2 * l, 2 * term.s, 2 * ml, 2 * mb, 2 * j, 2 * m);
      if (cgKet == 0.0)
        continue;
      const double fac = cgBra * cgKet;
      for (int L = 0; L <= out.lmaxL; ++L) {
        for (int M = -L; M <= L; ++M) {
          const size_t ib = pc.index(lp, mlp, L, M);
          const size_t ik = pc.index(l, ml, L, M);
          out.c[0][L] +=
              fac * pc.at[component * 3 + component][ib] * std::conj(pc.a0[ik]);
          out.c[1][L] +=
              fac * pc.av[component][ib] * std::conj(pc.av[component][ik]);
          out.c[2][L] +=
              fac * pc.a0[ib] * std::conj(pc.at[component * 3 + component][ik]);
          out.c[3][L] += fac * pc.a0[ib] * std::conj(pc.a0[ik]);
        }
      }
    }
  }
  return out;
}

struct LinearSideCoeffs {
  double own{0.0};
  double other{0.0};
  double uz[5] = {0, 0, 0, 0, 0};
};

LinearSideCoeffs linearSideCoeffs(const double *Bside, const double *uSide,
                                  const double *F, int d, const double *bSide,
                                  const double *bOther, const double *Ninv) {
  LinearSideCoeffs out;
  double invB[25];
  (void)invertSpdSmall(Bside, d, invB);
  double invu[5] = {};
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b)
      invu[a] += invB[a * d + b] * uSide[b];
  double w[5] = {};
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b)
      w[a] += F[a * d + b] * invu[b];
  const int m = d - 1;
  for (int r = 0; r < m; ++r)
    out.uz[r] = w[r];
  if (m == 0) {
    out.own = w[0];
    out.other = 0.0;
    return out;
  }
  double betaSide = 0.0, betaOther = 0.0;
  for (int a = 0; a < m; ++a)
    for (int b = 0; b < m; ++b) {
      betaSide += w[a] * Ninv[a * m + b] * bSide[b];
      betaOther += w[a] * Ninv[a * m + b] * bOther[b];
    }
  out.own = w[m] - betaSide;
  out.other = -betaOther;
  return out;
}

} // namespace

std::vector<double> explicitPairWavePrimitiveLinearLinear(
    int particles, const Basis &braBasis, const SpinIsospinSpace &braSpace,
    const Basis &ketBasis, const SpinIsospinSpace &ketSpace,
    const NNTable &table, const std::vector<ExplicitTensorTerm> &terms,
    int component) {
  const int A = particles, d = A - 1;
  if (A < 2 || A > 4)
    throw std::invalid_argument("explicitPairWaveLinear: supports A=2,3,4");
  if (component < 0 || component > 2)
    throw std::invalid_argument(
        "explicitPairWaveLinear: component must be 0..2");
  if (braBasis.particles != A || braBasis.dim != d || ketBasis.particles != A ||
      ketBasis.dim != d)
    throw std::invalid_argument(
        "explicitPairWaveLinear: basis dimensions do not match");
  if (braSpace.particles != A || ketSpace.particles != A ||
      braSpace.wordCount != ketSpace.wordCount)
    throw std::invalid_argument(
        "explicitPairWaveLinear: spin-isospin spaces do not match");
  const int nB = braBasis.shapes, nK = ketBasis.shapes;
  if (nB < 1 || nK < 1 || (int)braBasis.widths.size() != nB * d * d ||
      (int)ketBasis.widths.size() != nK * d * d ||
      (int)braBasis.directions.size() != nB * d ||
      (int)ketBasis.directions.size() != nK * d)
    throw std::invalid_argument(
        "explicitPairWaveLinear: linear basis arrays do not match shapes");
  for (int i = 0; i < nB; ++i)
    validateWidth(&braBasis.widths[(size_t)i * d * d], d);
  const std::vector<double> shapeScaleBra =
      l1ShapeNormalization(braBasis, d, nB);
  const std::vector<double> shapeScaleKet =
      l1ShapeNormalization(ketBasis, d, nK);
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument(
        "explicitPairWaveLinear: inconsistent table grid");
  for (int a = 0; a < np; ++a)
    if (!(std::isfinite(table.p[a]) && std::isfinite(table.w[a]) &&
          table.p[a] > 0.0 && table.w[a] > 0.0))
      throw std::invalid_argument("explicitPairWaveLinear: invalid table grid");

  struct ActiveTerm {
    ExplicitTensorTerm term;
    int spinCount{1};
    std::vector<LinearCouplingCoeffs> coeff;
  };
  std::vector<ActiveTerm> active;
  for (const ExplicitTensorTerm &term : terms) {
    if (term.lp < 0 || term.l < 0 || term.j < 0)
      throw std::invalid_argument(
          "explicitPairWaveLinear: invalid pair quantum numbers");
    if (term.s < 0 || term.s > 1 || term.t < 0 || term.t > 1)
      throw std::invalid_argument(
          "explicitPairWaveLinear: pair spin/isospin must be 0 or 1");
    if (term.lp > ProjectionCache::kLMax || term.l > ProjectionCache::kLMax)
      throw std::invalid_argument(
          "explicitPairWaveLinear: pair orbital l above 6");
    if (std::abs(term.lp - term.s) > term.j || term.j > term.lp + term.s ||
        std::abs(term.l - term.s) > term.j || term.j > term.l + term.s)
      throw std::invalid_argument(
          "explicitPairWaveLinear: pair-channel triangle violation");
    if (((term.lp + term.s + term.t) % 2) != 1 ||
        ((term.l + term.s + term.t) % 2) != 1)
      throw std::invalid_argument(
          "explicitPairWaveLinear: pair-channel parity violation");
    if (!std::isfinite(term.strength))
      throw std::invalid_argument(
          "explicitPairWaveLinear: non-finite strength");
    if (!term.table || (int)term.table->p.size() != np ||
        (int)term.table->w.size() != np || term.table->p != table.p ||
        term.table->w != table.w)
      throw std::invalid_argument(
          "explicitPairWaveLinear: term block grid does not match table");
    if (!term.block || term.block->empty() ||
        (int)term.block->size() != np * np)
      throw std::invalid_argument(
          "explicitPairWaveLinear: missing table block");
    for (double v : *term.block)
      if (!std::isfinite(v))
        throw std::invalid_argument(
            "explicitPairWaveLinear: non-finite table value");
    if (term.strength == 0.0)
      continue;
    ActiveTerm at;
    at.term = term;
    at.spinCount = term.s == 1 ? 3 : 1;
    at.coeff.resize((size_t)at.spinCount * at.spinCount);
    for (int mp = 0; mp < at.spinCount; ++mp)
      for (int ms = 0; ms < at.spinCount; ++ms)
        at.coeff[(size_t)(mp * at.spinCount + ms)] =
            generalLinearAngularCoeffs(term, mp, ms, component);
    active.push_back(std::move(at));
  }
  const int dimB = braSpace.dim, dimK = ketSpace.dim;
  const int rows = dimB * nB, cols = dimK * nK;
  std::vector<double> out((size_t)rows * cols, 0.0);
  if (active.empty())
    return out;
  int lmaxTerm = 0;
  for (const ActiveTerm &at : active)
    for (const auto &cf : at.coeff)
      lmaxTerm = std::max(lmaxTerm, cf.lmaxL);

  const Geometry geo(A);
  const auto &frames = geo.frames();
  const auto &jac = geo.jacobiT();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const int npair = geo.nPairs();
  std::vector<double> rotatedWidth((size_t)nperm * nK * d * d);
  std::vector<double> rotatedU((size_t)nperm * nK * d);
  std::vector<std::vector<double>> permU(nperm);
  for (int q = 0; q < nperm; ++q) {
    double O[9] = {};
    permutationRotation(jac, sw.labels[q], A, d, O);
    for (int j = 0; j < nK; ++j) {
      const double *B = &ketBasis.widths[(size_t)j * d * d];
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
      std::copy_n(R, d * d, &rotatedWidth[((size_t)q * nK + j) * d * d]);
      const double *u = &ketBasis.directions[(size_t)j * d];
      double *ud = &rotatedU[((size_t)q * nK + j) * d];
      for (int a = 0; a < d; ++a) {
        double sum = 0.0;
        for (int b = 0; b < d; ++b)
          sum += O[a * d + b] * u[b];
        ud[a] = sum;
      }
    }
    permU[(size_t)q] = ketSpace.permutationMatrix(sw.labels[q], true);
  }
  std::vector<std::vector<std::vector<double>>> spinBlocks(active.size());
  for (size_t ti = 0; ti < active.size(); ++ti) {
    const ActiveTerm &at = active[ti];
    const int sc = at.spinCount;
    spinBlocks[ti].resize((size_t)sc * sc * nperm * npair);
    for (int mp = 0; mp < sc; ++mp)
      for (int ms = 0; ms < sc; ++ms) {
        const int si = mp * sc + ms;
        for (int q = 0; q < nperm; ++q) {
          const std::vector<double> &U = permU[(size_t)q];
          for (int k = 0; k < npair; ++k) {
            const std::vector<double> T = spinIsospinPairSpinTransition(
                braSpace, ketSpace, k, at.term.s, at.term.t, mp, ms);
            std::vector<double> blk((size_t)dimB * dimK, 0.0);
            for (int a = 0; a < dimB; ++a)
              for (int b = 0; b < dimK; ++b) {
                double sum = 0.0;
                for (int c = 0; c < dimK; ++c)
                  sum += T[(size_t)a * dimK + c] * U[(size_t)c * dimK + b];
                blk[(size_t)a * dimK + b] = sum;
              }
            spinBlocks[ti][(((size_t)si * nperm + q) * npair + k)] =
                std::move(blk);
          }
        }
      }
  }
  std::vector<double> wd((size_t)np);
  for (int a = 0; a < np; ++a)
    wd[a] = table.w[a] * table.p[a] * table.p[a];
  std::vector<Complex> acc((size_t)rows * cols, Complex(0.0, 0.0));
  const double harm = 3.0 / (4.0 * kPi);
  // Normalized linear primitives carry the same 3/(4 pi) harmonic factor
  // as Orbital.cpp [eq:linear] and separablePairSpatial (R225/R270).
  const double overall = harm;
  for (int q = 0; q < nperm; ++q) {
    const double wq = sw.weights[q];
    for (int k = 0; k < npair; ++k) {
      const double *F = &frames[(size_t)k * d * d];
#pragma omp parallel for schedule(dynamic, 1)
      for (int i = 0; i < nB; ++i) {
        const double *Bi = &braBasis.widths[(size_t)i * d * d];
        const double *ui = &braBasis.directions[(size_t)i * d];
        for (int j = 0; j < nK; ++j) {
          const double *Brot = &rotatedWidth[((size_t)q * nK + j) * d * d];
          const double *uRot = &rotatedU[((size_t)q * nK + j) * d];
          const SpectralKernel sk = pairSpectralKernel(Bi, Brot, d, F, true);
          double aBi = 0.0, aBk = 0.0;
          double bBra[9] = {}, bKet[9] = {}, CBra[9] = {}, CKet[9] = {};
          pairFrameInverseBlocks(Bi, F, d, aBi, bBra, CBra);
          pairFrameInverseBlocks(Brot, F, d, aBk, bKet, CKet);
          const int m = d - 1;
          double Ninv[9] = {};
          if (m > 0) {
            double N[9] = {};
            for (int a = 0; a < m; ++a)
              for (int b = 0; b < m; ++b)
                N[a * m + b] = CBra[a * m + b] + CKet[a * m + b];
            (void)invertSpdSmall(N, m, Ninv);
          }
          const LinearSideCoeffs bra =
              linearSideCoeffs(Bi, ui, F, d, bBra, bKet, Ninv);
          const LinearSideCoeffs ket =
              linearSideCoeffs(Brot, uRot, F, d, bKet, bBra, Ninv);
          const double coeffPP = bra.own * ket.other;
          const double coeffCross = bra.own * ket.own + bra.other * ket.other;
          const double coeffQQ = bra.other * ket.own;
          double contraction = 0.0;
          for (int a = 0; a < m; ++a)
            for (int b = 0; b < m; ++b)
              contraction += bra.uz[a] * Ninv[a * m + b] * ket.uz[b];
          std::vector<double> skvals((size_t)lmaxTerm + 1);
          std::vector<Complex> sumBy(active.size() * 9, Complex(0.0, 0.0));
          for (int a = 0; a < np; ++a) {
            const double pa = table.p[a];
            for (int b = 0; b < np; ++b) {
              const double pb = table.p[b];
              const double wab = wd[a] * wd[b];
              bool any = false;
              for (const ActiveTerm &at : active)
                if (at.term.strength * (*at.term.block)[(size_t)a * np + b] !=
                    0.0) {
                  any = true;
                  break;
                }
              if (!any)
                continue;
              for (int L = 0; L <= lmaxTerm; ++L)
                skvals[(size_t)L] = spectralKernelValue(sk, L, pa, pb);
              const double pp2 = pa * pa, pp = pa * pb, p2 = pb * pb;
              for (size_t ti = 0; ti < active.size(); ++ti) {
                const ActiveTerm &at = active[ti];
                const double vb =
                    at.term.strength * (*at.term.block)[(size_t)a * np + b];
                if (vb == 0.0)
                  continue;
                const size_t sc = (size_t)at.spinCount * at.spinCount;
                for (size_t si = 0; si < sc; ++si) {
                  const LinearCouplingCoeffs &cf = at.coeff[si];
                  Complex poly(0.0, 0.0);
                  // The Gaussian moment of two linear primitive factors has
                  // 2*(mean products) plus the spectator contraction;
                  // CG_FewBody [eq:coord-ct-a5p-projector] parity with the
                  // analytic explicit-sector L=1 separable kernel requires the
                  // factor 2.
                  for (int L = 0; L <= cf.lmaxL; ++L) {
                    poly += skvals[(size_t)L] *
                            (2.0 * (coeffPP * pp2 * cf.c[0][(size_t)L] +
                                    coeffCross * pp * cf.c[1][(size_t)L] +
                                    coeffQQ * p2 * cf.c[2][(size_t)L]) +
                             contraction * cf.c[3][(size_t)L]);
                  }
                  sumBy[ti * 9 + si] += wab * vb * poly;
                }
              }
            }
          }
          const double scale = wq * overall * shapeScaleBra[(size_t)i] *
                               shapeScaleKet[(size_t)j];
          for (size_t ti = 0; ti < active.size(); ++ti) {
            const ActiveTerm &at = active[ti];
            const int sc = at.spinCount;
            for (int mp = 0; mp < sc; ++mp)
              for (int ms = 0; ms < sc; ++ms) {
                const int si = mp * sc + ms;
                const double val = scale * sumBy[ti * 9 + (size_t)si].real();
                if (val == 0.0)
                  continue;
                const std::vector<double> &blk =
                    spinBlocks[ti][(((size_t)si * nperm + q) * npair + k)];
                for (int a = 0; a < dimB; ++a)
                  for (int b = 0; b < dimK; ++b) {
                    const double v = val * blk[(size_t)a * dimK + b];
                    if (v != 0.0)
                      acc[(size_t)(dimB * i + a) * cols + (dimK * j + b)] +=
                          Complex(v, 0.0);
                  }
              }
          }
        }
      }
    }
  }
  for (size_t z = 0; z < out.size(); ++z)
    out[z] = std::real(acc[z]);
  return out;
}

// A=5 L=1 cluster counterpart of buildClusterPairWavePotential: generic
// pair partial-wave blocks (lp,l,s,j,t) between linear global-vector
// primitives in the unnormalized physical cluster convention (no
// shapeScale, pairSpectralKernel false). The 3-argument entry collects all
// nonempty named/pw blocks of the table; the explicit-term overload is used
// by tests and by the cluster perturbative driver.
std::vector<double> buildClusterLinearPairWavePotential(
    int particles, const Basis &basis, const NNTable &table,
    const std::vector<ExplicitTensorTerm> &terms, int component) {
  const int A = particles, d = A - 1, n = basis.shapes;
  if (A != 5)
    throw std::invalid_argument(
        "buildClusterLinearPairWavePotential supports A=5");
  if (basis.particles != A || basis.dim != d || n < 1 ||
      (int)basis.widths.size() != n * d * d ||
      (int)basis.directions.size() != n * d)
    throw std::invalid_argument(
        "buildClusterLinearPairWavePotential: basis requires widths and "
        "directions");
  if (component < 0 || component > 2)
    throw std::invalid_argument(
        "buildClusterLinearPairWavePotential: component must be 0..2");
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument(
        "buildClusterLinearPairWavePotential: inconsistent table grid");
  for (int a = 0; a < np; ++a)
    if (!std::isfinite(table.p[a]) || !std::isfinite(table.w[a]) ||
        !(table.p[a] > 0.0) || !(table.w[a] > 0.0))
      throw std::invalid_argument(
          "buildClusterLinearPairWavePotential: invalid table grid");
  struct Active {
    ExplicitTensorTerm term;
    int spinCount{1};
    std::vector<LinearCouplingCoeffs> coeff;
  };
  std::vector<Active> active;
  for (const ExplicitTensorTerm &term : terms) {
    if (term.lp < 0 || term.l < 0 || term.j < 0)
      throw std::invalid_argument(
          "buildClusterLinearPairWavePotential: invalid pair quantum "
          "numbers");
    if (term.s < 0 || term.s > 1 || term.t < 0 || term.t > 1)
      throw std::invalid_argument(
          "buildClusterLinearPairWavePotential: pair spin/isospin must be "
          "0 or 1");
    if (term.lp > ProjectionCache::kLMax || term.l > ProjectionCache::kLMax)
      throw std::invalid_argument(
          "buildClusterLinearPairWavePotential: pair orbital l above 6");
    if (std::abs(term.lp - term.s) > term.j || term.j > term.lp + term.s ||
        std::abs(term.l - term.s) > term.j || term.j > term.l + term.s)
      throw std::invalid_argument(
          "buildClusterLinearPairWavePotential: pair-channel triangle "
          "violation");
    if (((term.lp + term.s + term.t) % 2) != 1 ||
        ((term.l + term.s + term.t) % 2) != 1)
      throw std::invalid_argument(
          "buildClusterLinearPairWavePotential: pair-channel parity "
          "violation");
    if (!std::isfinite(term.strength))
      throw std::invalid_argument(
          "buildClusterLinearPairWavePotential: non-finite strength");
    if (!term.table || (int)term.table->p.size() != np ||
        (int)term.table->w.size() != np || term.table->p != table.p ||
        term.table->w != table.w)
      throw std::invalid_argument(
          "buildClusterLinearPairWavePotential: term block grid does not "
          "match table");
    if (!term.block || term.block->empty() ||
        (int)term.block->size() != np * np)
      throw std::invalid_argument(
          "buildClusterLinearPairWavePotential: missing table block");
    for (double v : *term.block)
      if (!std::isfinite(v))
        throw std::invalid_argument(
            "buildClusterLinearPairWavePotential: non-finite table value");
    if (term.strength == 0.0)
      continue;
    Active at;
    at.term = term;
    at.spinCount = term.s == 1 ? 3 : 1;
    at.coeff.resize((size_t)at.spinCount * at.spinCount);
    bool any = false;
    for (int mp = 0; mp < at.spinCount; ++mp)
      for (int ms = 0; ms < at.spinCount; ++ms) {
        LinearCouplingCoeffs cf =
            generalLinearAngularCoeffs(term, mp, ms, component);
        for (const auto &vec : cf.c)
          for (const Complex &z : vec)
            if (std::abs(z) > 1e-14)
              any = true;
        at.coeff[(size_t)(mp * at.spinCount + ms)] = std::move(cf);
      }
    if (any)
      active.push_back(std::move(at));
  }
  const auto states = clusterInternalStates(A);
  const int nint = (int)states.size();
  const int N = n * nint;
  std::vector<double> out((size_t)N * N, 0.0);
  if (active.empty())
    return out;

  // Transition blocks are shared between terms with the same (s,t,mp,ms).
  std::map<std::tuple<int, int, int, int>,
           std::shared_ptr<const ClusterPairTransitionBlocks>>
      cache;
  auto getBlocks = [&](int s, int t, int mp,
                       int ms) -> const ClusterPairTransitionBlocks & {
    const auto key = std::make_tuple(s, t, mp, ms);
    auto it = cache.find(key);
    if (it == cache.end())
      it =
          cache.emplace(key, clusterPairTransitionBlocksCached(A, s, t, mp, ms))
              .first;
    return *it->second;
  };
  struct Trans {
    size_t activeIdx{0};
    const LinearCouplingCoeffs *coeff{nullptr};
    const ClusterPairTransitionBlocks *blocks{nullptr};
  };
  std::vector<Trans> trans;
  for (size_t ti = 0; ti < active.size(); ++ti) {
    const Active &at = active[ti];
    for (int mp = 0; mp < at.spinCount; ++mp)
      for (int ms = 0; ms < at.spinCount; ++ms) {
        const LinearCouplingCoeffs &cf =
            at.coeff[(size_t)(mp * at.spinCount + ms)];
        bool nonzero = false;
        for (const auto &vec : cf.c)
          for (const Complex &z : vec)
            if (std::abs(z) > 1e-14)
              nonzero = true;
        if (!nonzero)
          continue;
        trans.push_back({ti, &cf, &getBlocks(at.term.s, at.term.t, mp, ms)});
      }
  }
  if (trans.empty())
    return out;

  const int nperm = (int)spatialWeights(A).labels.size();
  const Geometry geo(A);
  const auto &frames = geo.frames();
  const int npair = geo.nPairs();
  const std::vector<int> pairMap = clusterPairPermutationMap(A);
  const KetBuffers kb = ketBuffers(A, basis, false, nullptr);
  std::vector<double> wd((size_t)np);
  for (int a = 0; a < np; ++a)
    wd[(size_t)a] = table.w[a] * table.p[a] * table.p[a];
  // The cluster linear primitives are raw (u^T X) G_B polynomials with no
  // shapeScale; the analytic separable linear kernel carries unit harmonic
  // factor in this convention (CG_FewBody [eq:primitive]).
  const double overall = 1.0;
  int lmaxTerm = 0;
  for (const Active &at : active)
    for (const auto &cf : at.coeff)
      lmaxTerm = std::max(lmaxTerm, cf.lmaxL);
#pragma omp parallel for schedule(dynamic, 1)
  for (int i = 0; i < n; ++i) {
    const double *Bi = &basis.widths[(size_t)i * d * d];
    const double *ui = &basis.directions[(size_t)i * d];
    std::vector<double> skvals((size_t)lmaxTerm + 1);
    std::vector<Complex> sumBy(trans.size());
    for (int j = 0; j < n; ++j) {
      for (int q = 0; q < nperm; ++q) {
        const int entry = kb.offsets[(size_t)j] + q;
        const double *Brot = &kb.widths[(size_t)entry * d * d];
        const double *uq = &kb.directions[(size_t)entry * d];
        for (int k = 0; k < npair; ++k) {
          const double *F = &frames[(size_t)k * d * d];
          const SpectralKernel sk = pairSpectralKernel(Bi, Brot, d, F, false);
          double aBi = 0.0, aBk = 0.0;
          double bBra[9] = {}, bKet[9] = {}, CBra[9] = {}, CKet[9] = {};
          pairFrameInverseBlocks(Bi, F, d, aBi, bBra, CBra);
          pairFrameInverseBlocks(Brot, F, d, aBk, bKet, CKet);
          const int m = d - 1;
          double Ninv[9] = {};
          if (m > 0) {
            double NN[9] = {};
            for (int a = 0; a < m; ++a)
              for (int b2 = 0; b2 < m; ++b2)
                NN[a * m + b2] = CBra[a * m + b2] + CKet[a * m + b2];
            (void)invertSpdSmall(NN, m, Ninv);
          }
          const LinearSideCoeffs bra =
              linearSideCoeffs(Bi, ui, F, d, bBra, bKet, Ninv);
          const LinearSideCoeffs ket =
              linearSideCoeffs(Brot, uq, F, d, bKet, bBra, Ninv);
          const double coeffPP = bra.own * ket.other;
          const double coeffCross = bra.own * ket.own + bra.other * ket.other;
          const double coeffQQ = bra.other * ket.own;
          double contraction = 0.0;
          for (int a = 0; a < m; ++a)
            for (int b2 = 0; b2 < m; ++b2)
              contraction += bra.uz[a] * Ninv[a * m + b2] * ket.uz[b2];
          std::fill(sumBy.begin(), sumBy.end(), Complex(0.0, 0.0));
          for (int a = 0; a < np; ++a) {
            const double pa = table.p[a];
            for (int b2 = 0; b2 < np; ++b2) {
              const double pb = table.p[b2];
              const double wab = wd[(size_t)a] * wd[(size_t)b2];
              bool any = false;
              for (const Active &at : active)
                if (at.term.strength * (*at.term.block)[(size_t)a * np + b2] !=
                    0.0) {
                  any = true;
                  break;
                }
              if (!any)
                continue;
              for (int L = 0; L <= lmaxTerm; ++L)
                skvals[(size_t)L] = spectralKernelValue(sk, L, pa, pb);
              const double pp2 = pa * pa, pp = pa * pb, p2 = pb * pb;
              for (size_t ti = 0; ti < trans.size(); ++ti) {
                const Trans &tr = trans[ti];
                const Active &at = active[tr.activeIdx];
                const double vb =
                    at.term.strength * (*at.term.block)[(size_t)a * np + b2];
                if (vb == 0.0)
                  continue;
                Complex poly(0.0, 0.0);
                // The Gaussian moment of two linear primitive factors has
                // 2*(mean products) plus the spectator contraction; the
                // factor 2 is required by the A=5 cluster linear-projector
                // parity gate (CG_FewBody [eq:coord-ct-a5p-projector]).
                for (int L = 0; L <= tr.coeff->lmaxL; ++L)
                  poly += skvals[(size_t)L] *
                          (2.0 * (coeffPP * pp2 * tr.coeff->c[0][(size_t)L] +
                                  coeffCross * pp * tr.coeff->c[1][(size_t)L] +
                                  coeffQQ * p2 * tr.coeff->c[2][(size_t)L]) +
                           contraction * tr.coeff->c[3][(size_t)L]);
                sumBy[ti] += wab * vb * poly;
              }
            }
          }
          const double scale = overall;
          for (size_t ti = 0; ti < trans.size(); ++ti) {
            const double val = scale * sumBy[ti].real();
            if (val == 0.0)
              continue;
            const ClusterPairTransitionBlocks &blocks = *trans[ti].blocks;
            for (int ca = 0; ca < nint; ++ca)
              for (int cb = 0; cb < nint; ++cb) {
                const double blk =
                    blocks.at(q, pairMap[(size_t)q * npair + k], ca, cb);
                if (blk != 0.0)
                  out[(size_t)(ca * n + i) * N + (size_t)(cb * n + j)] +=
                      val * blk;
              }
          }
        }
      }
    }
  }
  for (int r = 0; r < N; ++r)
    for (int c = r + 1; c < N; ++c) {
      const double val =
          0.5 * (out[(size_t)r * N + c] + out[(size_t)c * N + r]);
      out[(size_t)r * N + c] = val;
      out[(size_t)c * N + r] = val;
    }
  return out;
}

std::vector<double> buildClusterLinearPairWavePotential(int particles,
                                                        const Basis &basis,
                                                        const NNTable &table) {
  const int A = particles, d = A - 1, n = basis.shapes;
  if (A != 5)
    throw std::invalid_argument(
        "buildClusterLinearPairWavePotential supports A=5");
  if (basis.particles != A || basis.dim != d || n < 1 ||
      (int)basis.widths.size() != n * d * d ||
      (int)basis.directions.size() != n * d)
    throw std::invalid_argument(
        "buildClusterLinearPairWavePotential: basis requires widths and "
        "directions");
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument(
        "buildClusterLinearPairWavePotential: inconsistent table grid");
  std::vector<ExplicitTensorTerm> terms;
  auto add = [&](const std::vector<double> *block, int lp, int l, int s, int j,
                 int t) {
    if (!block || block->empty())
      return;
    if ((int)block->size() != np * np)
      throw std::invalid_argument(
          "buildClusterLinearPairWavePotential: block grid mismatch");
    bool nz = false;
    for (double v : *block)
      if (v != 0.0) {
        nz = true;
        break;
      }
    if (nz)
      terms.push_back({block, lp, l, s, j, t, 1.0, &table});
  };
  add(&table.s1s0, 0, 0, 0, 0, 1);
  add(&table.s3s1, 0, 0, 1, 1, 0);
  add(&table.p30, 1, 1, 1, 0, 1);
  add(&table.sd, 0, 2, 1, 1, 0);
  add(&table.ds, 2, 0, 1, 1, 0);
  add(&table.d3d1, 2, 2, 1, 1, 0);
  for (const PWBlock &b : table.pw)
    add(&b.values, b.lp, b.l, b.s, b.j, b.t);
  for (size_t l = 0; l < table.scalar.size() && l <= 6; ++l) {
    const std::vector<double> &block = table.scalar[l];
    const int L = (int)l;
    add(&block, L, L, 0, L, (L + 1) % 2);
    for (int j = std::abs(L - 1); j <= L + 1; ++j)
      add(&block, L, L, 1, j, L % 2);
  }
  if (terms.empty())
    throw std::invalid_argument(
        "buildClusterLinearPairWavePotential: table has no supported "
        "partial-wave block");
  return buildClusterLinearPairWavePotential(A, basis, table, terms, 0);
}

std::vector<double> buildClusterScalarQuadraticPairWavePotential(
    int particles, const Basis &braBasis, const Basis &ketBasis,
    const NNTable &table, const std::vector<ExplicitTensorTerm> &terms,
    int component) {
  const int A = particles, d = A - 1;
  if (A != 5 && A != 6)
    throw std::invalid_argument(
        "buildClusterScalarQuadraticPairWavePotential supports A=5,6");
  if (component < 0 || component > 4)
    throw std::invalid_argument(
        "buildClusterScalarQuadraticPairWavePotential: component must be "
        "0..4");
  const int nB = braBasis.shapes, nK = ketBasis.shapes;
  if (braBasis.particles != A || braBasis.dim != d || ketBasis.particles != A ||
      ketBasis.dim != d || nB < 1 || nK < 1 ||
      (int)braBasis.widths.size() != nB * d * d ||
      (int)ketBasis.widths.size() != nK * d * d ||
      (int)ketBasis.directions.size() != nK * d)
    throw std::invalid_argument(
        "buildClusterScalarQuadraticPairWavePotential: basis arrays do not "
        "match shapes");
  for (int i = 0; i < nB; ++i) {
    double inv[25];
    (void)invertSpdSmall(&braBasis.widths[(size_t)i * d * d], d, inv);
  }
  for (int i = 0; i < nK; ++i) {
    double inv[25];
    (void)invertSpdSmall(&ketBasis.widths[(size_t)i * d * d], d, inv);
  }
  for (int z = 0; z < (int)ketBasis.directions.size(); ++z)
    if (!std::isfinite(ketBasis.directions[(size_t)z]))
      throw std::invalid_argument(
          "buildClusterScalarQuadraticPairWavePotential: non-finite ket "
          "direction");
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument(
        "buildClusterScalarQuadraticPairWavePotential: inconsistent table "
        "grid");
  for (int a = 0; a < np; ++a)
    if (!(std::isfinite(table.p[a]) && std::isfinite(table.w[a]) &&
          table.p[a] > 0.0 && table.w[a] > 0.0))
      throw std::invalid_argument(
          "buildClusterScalarQuadraticPairWavePotential: invalid table grid");
  struct Active {
    ExplicitTensorTerm term;
    int spinCount{1};
    std::vector<GeneralCouplingCoeffs> coeff;
  };
  std::vector<Active> active;
  for (const ExplicitTensorTerm &term : terms) {
    if (term.lp < 0 || term.l < 0 || term.j < 0)
      throw std::invalid_argument(
          "buildClusterScalarQuadraticPairWavePotential: invalid pair "
          "quantum numbers");
    if (term.s < 0 || term.s > 1 || term.t < 0 || term.t > 1)
      throw std::invalid_argument(
          "buildClusterScalarQuadraticPairWavePotential: pair spin/isospin "
          "must be 0 or 1");
    if (term.lp > ProjectionCache::kLMax || term.l > ProjectionCache::kLMax)
      throw std::invalid_argument(
          "buildClusterScalarQuadraticPairWavePotential: pair orbital l "
          "above 6");
    if (std::abs(term.lp - term.s) > term.j || term.j > term.lp + term.s ||
        std::abs(term.l - term.s) > term.j || term.j > term.l + term.s)
      throw std::invalid_argument(
          "buildClusterScalarQuadraticPairWavePotential: pair-channel "
          "triangle violation");
    if (((term.lp + term.s + term.t) % 2) != 1 ||
        ((term.l + term.s + term.t) % 2) != 1)
      throw std::invalid_argument(
          "buildClusterScalarQuadraticPairWavePotential: pair-channel "
          "parity violation");
    if (!std::isfinite(term.strength))
      throw std::invalid_argument(
          "buildClusterScalarQuadraticPairWavePotential: non-finite "
          "strength");
    if (!term.table || (int)term.table->p.size() != np ||
        (int)term.table->w.size() != np || term.table->p != table.p ||
        term.table->w != table.w)
      throw std::invalid_argument(
          "buildClusterScalarQuadraticPairWavePotential: term block grid "
          "does not match table");
    if (!term.block || term.block->empty() ||
        (int)term.block->size() != np * np)
      throw std::invalid_argument(
          "buildClusterScalarQuadraticPairWavePotential: missing table "
          "block");
    for (double v : *term.block)
      if (!std::isfinite(v))
        throw std::invalid_argument(
            "buildClusterScalarQuadraticPairWavePotential: non-finite table "
            "value");
    if (term.strength == 0.0)
      continue;
    Active at;
    at.term = term;
    at.spinCount = term.s == 1 ? 3 : 1;
    at.coeff.resize((size_t)at.spinCount * at.spinCount);
    for (int mp = 0; mp < at.spinCount; ++mp)
      for (int ms = 0; ms < at.spinCount; ++ms)
        at.coeff[(size_t)(mp * at.spinCount + ms)] =
            generalAngularCoeffs(term, mp, ms, component);
    active.push_back(std::move(at));
  }
  const int nint = (int)clusterInternalStates(A).size();
  const int rows = nint * nB, cols = nint * nK;
  std::vector<double> out((size_t)rows * cols, 0.0);
  if (active.empty())
    return out;
  std::map<std::tuple<int, int, int, int>, ClusterPairTransitionBlocks> cache;
  auto getBlocks = [&](int s, int t, int mp,
                       int ms) -> const ClusterPairTransitionBlocks & {
    const auto key = std::make_tuple(s, t, mp, ms);
    auto it = cache.find(key);
    if (it == cache.end())
      it = cache.emplace(key, clusterPairTransitionBlocks(A, s, t, mp, ms))
               .first;
    return it->second;
  };
  struct Trans {
    size_t activeIdx{0};
    const GeneralCouplingCoeffs *coeff{nullptr};
    const ClusterPairTransitionBlocks *blocks{nullptr};
  };
  std::vector<Trans> trans;
  int lmaxTerm = 0;
  for (size_t ti = 0; ti < active.size(); ++ti) {
    const Active &at = active[ti];
    for (int mp = 0; mp < at.spinCount; ++mp)
      for (int ms = 0; ms < at.spinCount; ++ms) {
        const GeneralCouplingCoeffs &cf =
            at.coeff[(size_t)(mp * at.spinCount + ms)];
        lmaxTerm = std::max(lmaxTerm, cf.lmaxL);
        bool nonzero = false;
        for (const auto &vec : cf.c)
          for (const Complex &z : vec)
            if (std::abs(z) > 1e-14)
              nonzero = true;
        if (nonzero)
          trans.push_back({ti, &cf, &getBlocks(at.term.s, at.term.t, mp, ms)});
      }
  }
  if (trans.empty())
    return out;
  const Geometry geo(A);
  const auto &frames = geo.frames();
  const int npair = geo.nPairs();
  const std::vector<int> pairMap = clusterPairPermutationMap(A);
  const KetBuffers kb = ketBuffers(A, ketBasis, false, nullptr);
  const int nperm = (int)kb.offsets.size() > 1
                        ? kb.offsets[1] - kb.offsets[0]
                        : (int)spatialWeights(A).labels.size();
  std::vector<double> wd((size_t)np);
  for (int a = 0; a < np; ++a)
    wd[(size_t)a] = table.w[a] * table.p[a] * table.p[a];
  std::vector<Complex> acc((size_t)rows * cols, Complex(0.0, 0.0));
  for (int q = 0; q < nperm; ++q) {
    for (int k = 0; k < npair; ++k) {
      const double *F = &frames[(size_t)k * d * d];
#pragma omp parallel for schedule(dynamic, 1)
      for (int i = 0; i < nB; ++i) {
        const double *Bi = &braBasis.widths[(size_t)i * d * d];
        std::vector<double> skvals((size_t)lmaxTerm + 1);
        std::vector<Complex> sumBy(trans.size());
        for (int j = 0; j < nK; ++j) {
          const int entry = kb.offsets[(size_t)j] + q;
          const double *Brot = &kb.widths[(size_t)entry * d * d];
          const double *uRot = &kb.directions[(size_t)entry * d];
          const SpectralKernel sk = pairSpectralKernel(Bi, Brot, d, F, false);
          double aBraPair = 0.0, aKetPair = 0.0;
          double bBra[25] = {}, bKet[25] = {}, CBra[25] = {}, CKet[25] = {};
          pairFrameInverseBlocks(Bi, F, d, aBraPair, bBra, CBra);
          pairFrameInverseBlocks(Brot, F, d, aKetPair, bKet, CKet);
          const int m = d - 1;
          double invB[25] = {};
          (void)invertSpdSmall(Brot, d, invB);
          double alphaBra = 0.0, alphaKet = 0.0;
          if (m == 0) {
            double up = 0.0;
            for (int b = 0; b < d; ++b)
              up += F[b] * uRot[b];
            alphaKet = invB[0] * up;
          } else {
            double invu[5] = {}, w[5] = {}, N[25] = {}, Ninv[25] = {};
            for (int a = 0; a < d; ++a)
              for (int b = 0; b < d; ++b)
                invu[a] += invB[a * d + b] * uRot[b];
            for (int a = 0; a < d; ++a)
              for (int b = 0; b < d; ++b)
                w[a] += F[a * d + b] * invu[b];
            for (int a = 0; a < m; ++a)
              for (int b = 0; b < m; ++b)
                N[a * m + b] = CBra[a * m + b] + CKet[a * m + b];
            (void)invertSpdSmall(N, m, Ninv);
            double betaBra = 0.0, betaKet = 0.0;
            for (int a = 0; a < m; ++a)
              for (int b = 0; b < m; ++b) {
                betaBra += w[a] * Ninv[a * m + b] * bBra[b];
                betaKet += w[a] * Ninv[a * m + b] * bKet[b];
              }
            alphaBra = -betaBra;
            alphaKet = w[m] - betaKet;
          }
          (void)aBraPair;
          (void)aKetPair;
          const double aB2 = alphaBra * alphaBra;
          const double aK2 = alphaKet * alphaKet;
          const double cross = 2.0 * alphaBra * alphaKet;
          std::fill(sumBy.begin(), sumBy.end(), Complex(0.0, 0.0));
          for (int a = 0; a < np; ++a) {
            const double pa = table.p[a];
            for (int b = 0; b < np; ++b) {
              const double pb = table.p[b];
              const double wab = wd[(size_t)a] * wd[(size_t)b];
              bool any = false;
              for (const Active &at : active)
                if (at.term.strength * (*at.term.block)[(size_t)a * np + b] !=
                    0.0) {
                  any = true;
                  break;
                }
              if (!any)
                continue;
              for (int L = 0; L <= lmaxTerm; ++L)
                skvals[(size_t)L] = spectralKernelValue(sk, L, pa, pb);
              const double pp2 = pa * pa, pp = pa * pb, p2 = pb * pb;
              for (size_t ti = 0; ti < trans.size(); ++ti) {
                const Trans &tr = trans[ti];
                const Active &at = active[tr.activeIdx];
                const double vb =
                    at.term.strength * (*at.term.block)[(size_t)a * np + b];
                if (vb == 0.0)
                  continue;
                Complex poly(0.0, 0.0);
                for (int L = 0; L <= tr.coeff->lmaxL; ++L)
                  poly += skvals[(size_t)L] *
                          (aB2 * pp2 * tr.coeff->c[0][(size_t)L] +
                           cross * pp * tr.coeff->c[1][(size_t)L] +
                           aK2 * p2 * tr.coeff->c[2][(size_t)L]);
                sumBy[ti] += wab * vb * poly;
              }
            }
          }
          for (size_t ti = 0; ti < trans.size(); ++ti) {
            const Complex val = 2.0 * sumBy[ti];
            if (val == Complex(0.0, 0.0))
              continue;
            const ClusterPairTransitionBlocks &blocks = *trans[ti].blocks;
            for (int ca = 0; ca < nint; ++ca)
              for (int cb = 0; cb < nint; ++cb) {
                const double blk =
                    blocks.at(q, pairMap[(size_t)q * npair + k], ca, cb);
                if (blk != 0.0)
                  acc[(size_t)(ca * nB + i) * cols + (size_t)(cb * nK + j)] +=
                      val * blk;
              }
          }
        }
      }
    }
  }
  const Complex phase = (component == 2 || component == 4) ? Complex(0.0, 1.0)
                                                           : Complex(1.0, 0.0);
  for (size_t z = 0; z < out.size(); ++z)
    out[z] = std::real(phase * acc[z]);
  return out;
}

std::vector<double> explicitPairWavePrimitiveQuadratic(
    int particles, const Basis &braBasis, const SpinIsospinSpace &braSpace,
    const Basis &ketBasis, const SpinIsospinSpace &ketSpace,
    const NNTable &table, const std::vector<ExplicitTensorTerm> &terms,
    int component) {
  const int A = particles, d = A - 1;
  if (A < 2 || A > 4)
    throw std::invalid_argument("explicitPairWave: supports A=2,3,4");
  if (component < 0 || component > 4)
    throw std::invalid_argument("explicitPairWave: component must be 0..4");
  if (braBasis.particles != A || braBasis.dim != d || ketBasis.particles != A ||
      ketBasis.dim != d)
    throw std::invalid_argument(
        "explicitPairWave: basis dimensions do not match");
  if (braSpace.particles != A || ketSpace.particles != A ||
      braSpace.wordCount != ketSpace.wordCount)
    throw std::invalid_argument(
        "explicitPairWave: spin-isospin spaces do not match");
  const int nB = braBasis.shapes, nK = ketBasis.shapes;
  if (nB < 1 || nK < 1 || (int)braBasis.widths.size() != nB * d * d ||
      (int)ketBasis.widths.size() != nK * d * d ||
      (int)ketBasis.directions.size() != nK * d)
    throw std::invalid_argument(
        "explicitPairWave: basis arrays do not match shapes");
  for (int i = 0; i < nB; ++i)
    validateWidth(&braBasis.widths[(size_t)i * d * d], d);
  const std::vector<double> shapeScaleK = l2ShapeNormalization(ketBasis, d, nK);
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument("explicitPairWave: inconsistent table grid");
  for (int a = 0; a < np; ++a)
    if (!(std::isfinite(table.p[a]) && std::isfinite(table.w[a]) &&
          table.p[a] > 0.0 && table.w[a] > 0.0))
      throw std::invalid_argument("explicitPairWave: invalid table grid");

  struct ActiveTerm {
    ExplicitTensorTerm term;
    int spinCount{1};
    std::vector<GeneralCouplingCoeffs> coeff;
  };
  std::vector<ActiveTerm> active;
  for (const ExplicitTensorTerm &term : terms) {
    if (term.lp < 0 || term.l < 0 || term.j < 0)
      throw std::invalid_argument(
          "explicitPairWave: invalid pair quantum numbers");
    if (term.s < 0 || term.s > 1 || term.t < 0 || term.t > 1)
      throw std::invalid_argument(
          "explicitPairWave: pair spin/isospin must be 0 or 1");
    if (term.lp > ProjectionCache::kLMax || term.l > ProjectionCache::kLMax)
      throw std::invalid_argument("explicitPairWave: pair orbital l above 6");
    if (std::abs(term.lp - term.s) > term.j || term.j > term.lp + term.s ||
        std::abs(term.l - term.s) > term.j || term.j > term.l + term.s)
      throw std::invalid_argument(
          "explicitPairWave: pair-channel triangle violation");
    if (((term.lp + term.s + term.t) % 2) != 1 ||
        ((term.l + term.s + term.t) % 2) != 1)
      throw std::invalid_argument(
          "explicitPairWave: pair-channel parity violation");
    if (!std::isfinite(term.strength))
      throw std::invalid_argument("explicitPairWave: non-finite strength");
    if (!term.table || (int)term.table->p.size() != np ||
        (int)term.table->w.size() != np || term.table->p != table.p ||
        term.table->w != table.w)
      throw std::invalid_argument(
          "explicitPairWave: term block grid does not match table");
    if (!term.block || term.block->empty() ||
        (int)term.block->size() != np * np)
      throw std::invalid_argument("explicitPairWave: missing table block");
    for (double v : *term.block)
      if (!std::isfinite(v))
        throw std::invalid_argument("explicitPairWave: non-finite table value");
    if (term.strength == 0.0)
      continue;
    ActiveTerm at;
    at.term = term;
    at.spinCount = term.s == 1 ? 3 : 1;
    at.coeff.resize((size_t)at.spinCount * at.spinCount);
    for (int mp = 0; mp < at.spinCount; ++mp)
      for (int ms = 0; ms < at.spinCount; ++ms)
        at.coeff[(size_t)(mp * at.spinCount + ms)] =
            generalAngularCoeffs(term, mp, ms, component);
    active.push_back(std::move(at));
  }
  const int dimB = braSpace.dim, dimK = ketSpace.dim;
  const int rows = dimB * nB, cols = dimK * nK;
  std::vector<double> out((size_t)rows * cols, 0.0);
  if (active.empty())
    return out;
  int lmaxTerm = 0;
  for (const ActiveTerm &at : active)
    for (const auto &cf : at.coeff)
      lmaxTerm = std::max(lmaxTerm, cf.lmaxL);

  const Geometry geo(A);
  const auto &frames = geo.frames();
  const auto &jac = geo.jacobiT();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const int npair = geo.nPairs();
  std::vector<double> rotatedWidth((size_t)nperm * nK * d * d);
  std::vector<double> rotatedU((size_t)nperm * nK * d);
  std::vector<std::vector<double>> permU(nperm);
  for (int q = 0; q < nperm; ++q) {
    double O[9] = {};
    permutationRotation(jac, sw.labels[q], A, d, O);
    for (int j = 0; j < nK; ++j) {
      const double *B = &ketBasis.widths[(size_t)j * d * d];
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
      std::copy_n(R, d * d, &rotatedWidth[((size_t)q * nK + j) * d * d]);
      const double *u = &ketBasis.directions[(size_t)j * d];
      double *ud = &rotatedU[((size_t)q * nK + j) * d];
      for (int a = 0; a < d; ++a) {
        double sum = 0.0;
        for (int b = 0; b < d; ++b)
          sum += O[a * d + b] * u[b];
        ud[a] = sum;
      }
    }
    permU[(size_t)q] = ketSpace.permutationMatrix(sw.labels[q], true);
  }
  // Pair spin transition blocks times permutation action for each term,
  // permutation, pair and spin magnetic transition.
  std::vector<std::vector<std::vector<double>>> spinBlocks;
  spinBlocks.resize(active.size());
  for (size_t ti = 0; ti < active.size(); ++ti) {
    const ActiveTerm &at = active[ti];
    const int sc = at.spinCount;
    spinBlocks[ti].resize((size_t)sc * sc * nperm * npair);
    for (int mp = 0; mp < sc; ++mp)
      for (int ms = 0; ms < sc; ++ms) {
        const int si = mp * sc + ms;
        for (int q = 0; q < nperm; ++q) {
          const std::vector<double> &U = permU[(size_t)q];
          for (int k = 0; k < npair; ++k) {
            const std::vector<double> T = spinIsospinPairSpinTransition(
                braSpace, ketSpace, k, at.term.s, at.term.t, mp, ms);
            std::vector<double> blk((size_t)dimB * dimK, 0.0);
            for (int a = 0; a < dimB; ++a)
              for (int b = 0; b < dimK; ++b) {
                double sum = 0.0;
                for (int c = 0; c < dimK; ++c)
                  sum += T[(size_t)a * dimK + c] * U[(size_t)c * dimK + b];
                blk[(size_t)a * dimK + b] = sum;
              }
            spinBlocks[ti][(((size_t)si * nperm + q) * npair + k)] =
                std::move(blk);
          }
        }
      }
  }
  std::vector<double> wd((size_t)np);
  for (int a = 0; a < np; ++a)
    wd[a] = table.w[a] * table.p[a] * table.p[a];
  std::vector<Complex> acc((size_t)rows * cols, Complex(0.0, 0.0));
  for (int q = 0; q < nperm; ++q) {
    const double wq = sw.weights[q];
    for (int k = 0; k < npair; ++k) {
      const double *F = &frames[(size_t)k * d * d];
#pragma omp parallel for schedule(dynamic, 1)
      for (int i = 0; i < nB; ++i) {
        const double *Bi = &braBasis.widths[(size_t)i * d * d];
        for (int j = 0; j < nK; ++j) {
          const double *Brot = &rotatedWidth[((size_t)q * nK + j) * d * d];
          const double *uRot = &rotatedU[((size_t)q * nK + j) * d];
          const SpectralKernel sk = pairSpectralKernel(Bi, Brot, d, F, true);
          double aBraPair = 0.0, aKetPair = 0.0;
          double bBra[9] = {}, bKet[9] = {}, CBra[9] = {}, CKet[9] = {};
          pairFrameInverseBlocks(Bi, F, d, aBraPair, bBra, CBra);
          pairFrameInverseBlocks(Brot, F, d, aKetPair, bKet, CKet);
          const int m = d - 1;
          double alphaBra = 0.0, alphaKet = 0.0;
          double invB[9];
          (void)invertSpdSmall(Brot, d, invB);
          if (m == 0) {
            double up = 0.0;
            for (int b = 0; b < d; ++b)
              up += F[b] * uRot[b];
            alphaBra = 0.0;
            alphaKet = invB[0] * up;
          } else {
            double invu[3] = {0, 0, 0};
            for (int a = 0; a < d; ++a)
              for (int b = 0; b < d; ++b)
                invu[a] += invB[a * d + b] * uRot[b];
            double w[3] = {0, 0, 0};
            for (int a = 0; a < d; ++a)
              for (int b = 0; b < d; ++b)
                w[a] += F[a * d + b] * invu[b];
            double N[9] = {}, Ninv[9] = {};
            for (int a = 0; a < m; ++a)
              for (int b = 0; b < m; ++b)
                N[a * m + b] = CBra[a * m + b] + CKet[a * m + b];
            (void)invertSpdSmall(N, m, Ninv);
            double betaBra = 0.0, betaKet = 0.0;
            for (int a = 0; a < m; ++a)
              for (int b = 0; b < m; ++b) {
                betaBra += w[a] * Ninv[a * m + b] * bBra[b];
                betaKet += w[a] * Ninv[a * m + b] * bKet[b];
              }
            alphaBra = -betaBra;
            alphaKet = w[m] - betaKet;
          }
          const double aB2 = alphaBra * alphaBra;
          const double aK2 = alphaKet * alphaKet;
          const double cross = 2.0 * alphaBra * alphaKet;
          std::vector<double> skvals((size_t)lmaxTerm + 1);
          std::vector<Complex> sumBy(active.size() * 9, Complex(0.0, 0.0));
          for (int a = 0; a < np; ++a) {
            const double pa = table.p[a];
            for (int b = 0; b < np; ++b) {
              const double pb = table.p[b];
              const double wab = wd[a] * wd[b];
              bool any = false;
              for (const ActiveTerm &at : active) {
                if (at.term.strength * (*at.term.block)[(size_t)a * np + b] !=
                    0.0) {
                  any = true;
                  break;
                }
              }
              if (!any)
                continue;
              for (int L = 0; L <= lmaxTerm; ++L)
                skvals[(size_t)L] = spectralKernelValue(sk, L, pa, pb);
              const double pp2 = pa * pa, pp = pa * pb, p2 = pb * pb;
              for (size_t ti = 0; ti < active.size(); ++ti) {
                const ActiveTerm &at = active[ti];
                const double vb =
                    at.term.strength * (*at.term.block)[(size_t)a * np + b];
                if (vb == 0.0)
                  continue;
                const size_t sc = (size_t)at.spinCount * at.spinCount;
                for (size_t si = 0; si < sc; ++si) {
                  const GeneralCouplingCoeffs &cf = at.coeff[si];
                  Complex poly(0.0, 0.0);
                  for (int L = 0; L <= cf.lmaxL; ++L) {
                    poly +=
                        skvals[(size_t)L] * (aB2 * pp2 * cf.c[0][(size_t)L] +
                                             cross * pp * cf.c[1][(size_t)L] +
                                             aK2 * p2 * cf.c[2][(size_t)L]);
                  }
                  sumBy[ti * 9 + si] += wab * vb * poly;
                }
              }
            }
          }
          for (size_t ti = 0; ti < active.size(); ++ti) {
            const ActiveTerm &at = active[ti];
            const int sc = at.spinCount;
            for (int mp = 0; mp < sc; ++mp)
              for (int ms = 0; ms < sc; ++ms) {
                const int si = mp * sc + ms;
                // Keep the complex angular coefficient until the L=2
                // component phase is applied below (c=2,4 carry i).
                const Complex val = (wq * shapeScaleK[(size_t)j] * 2.0) *
                                    sumBy[ti * 9 + (size_t)si];
                if (val == Complex(0.0, 0.0))
                  continue;
                const std::vector<double> &blk =
                    spinBlocks[ti][(((size_t)si * nperm + q) * npair + k)];
                for (int a = 0; a < dimB; ++a)
                  for (int b = 0; b < dimK; ++b) {
                    const Complex v = val * blk[(size_t)a * dimK + b];
                    if (v != Complex(0.0, 0.0))
                      acc[(size_t)(dimB * i + a) * cols + (dimK * j + b)] += v;
                  }
              }
          }
        }
      }
    }
  }
  const Complex phase = (component == 2 || component == 4) ? Complex(0.0, 1.0)
                                                           : Complex(1.0, 0.0);
  for (size_t z = 0; z < out.size(); ++z)
    out[z] = std::real(phase * acc[z]);
  return out;
}

std::vector<double> explicitTensorPrimitive(const ExplicitTensorKernel &kernel,
                                            const Basis &braBasis,
                                            const SpinIsospinSpace &braSpace,
                                            const Basis &ketBasis,
                                            const SpinIsospinSpace &ketSpace,
                                            int component) {
  const int A = kernel.particles, d = A - 1;
  if (component < 0 || component > 4)
    throw std::invalid_argument(
        "explicitTensorPrimitive: component must be 0..4");
  if (braBasis.particles != A || ketBasis.particles != A || braBasis.dim != d ||
      ketBasis.dim != d || braBasis.shapes != kernel.braShapes ||
      ketBasis.shapes != kernel.ketShapes)
    throw std::invalid_argument(
        "explicitTensorPrimitive: basis does not match kernel");
  if (braBasis.widths != kernel.braWidths ||
      ketBasis.widths != kernel.ketWidths ||
      ketBasis.directions != kernel.ketDirections)
    throw std::invalid_argument(
        "explicitTensorPrimitive: basis data does not match kernel");
  if (braSpace.particles != A || ketSpace.particles != A ||
      braSpace.wordCount != ketSpace.wordCount)
    throw std::invalid_argument(
        "explicitTensorPrimitive: spin-isospin spaces do not match");
  const int dimB = braSpace.dim, dimK = ketSpace.dim;
  const int nB = kernel.braShapes, nK = kernel.ketShapes;
  const int nperm = kernel.nperm, npair = kernel.npair;
  const int rows = dimB * nB, cols = dimK * nK;
  const SpatialWeights sw = spatialWeights(A);
  if (nB < 1 || nK < 1 || nperm < 1 || npair < 1 ||
      (int)sw.labels.size() != nperm || npair != A * (A - 1) / 2)
    throw std::invalid_argument(
        "explicitTensorPrimitive: kernel geometry mismatch");
  if (kernel.orbital.size() != (size_t)2 * nperm * npair * nB * nK)
    throw std::invalid_argument(
        "explicitTensorPrimitive: kernel orbital array size mismatch");
  auto orbIndex = [&](int t, int q, int k, int i, int j) {
    return (size_t)((((t * nperm + q) * npair + k) * nB + i) * nK + j);
  };
  auto multiplyReal = [](const std::vector<double> &X,
                         const std::vector<double> &Y, int n) {
    std::vector<double> out((size_t)n * n, 0.0);
    for (int r = 0; r < n; ++r)
      for (int c = 0; c < n; ++c) {
        double s = 0.0;
        for (int m = 0; m < n; ++m)
          s += X[(size_t)r * n + m] * Y[(size_t)m * n + c];
        out[(size_t)r * n + c] = s;
      }
    return out;
  };
  std::vector<Complex> acc((size_t)rows * cols, Complex(0.0, 0.0));
  for (int q = 0; q < nperm; ++q) {
    const std::vector<double> U =
        ketSpace.permutationMatrix(sw.labels[q], true);
    for (int k = 0; k < npair; ++k) {
      // Cross block of S^c_{pair k} from ket to bra (dimB x dimK).
      const std::vector<Complex> SCross =
          spinIsospinPairTensor(braSpace, ketSpace, k, component);
      // For each isospin channel t, P^{s=1,t}_{pair k} * U_q in ket space.
      std::array<std::vector<Complex>, 2> blockByT;
      for (int t = 0; t < 2; ++t) {
        const std::vector<double> P = ketSpace.pairProjector(k, 1, t);
        const std::vector<double> PU = multiplyReal(P, U, dimK);
        std::vector<Complex> blk((size_t)dimB * dimK);
        for (int a = 0; a < dimB; ++a)
          for (int b = 0; b < dimK; ++b) {
            Complex s(0.0, 0.0);
            for (int c = 0; c < dimK; ++c)
              s += SCross[(size_t)a * dimK + c] *
                   Complex(PU[(size_t)c * dimK + b], 0.0);
            blk[(size_t)a * dimK + b] = s;
          }
        blockByT[(size_t)t] = std::move(blk);
      }
#pragma omp parallel for schedule(dynamic, 1)
      for (int i = 0; i < nB; ++i)
        for (int j = 0; j < nK; ++j) {
          const double g0 = kernel.orbital[orbIndex(0, q, k, i, j)];
          const double g1 = kernel.orbital[orbIndex(1, q, k, i, j)];
          if (g0 == 0.0 && g1 == 0.0)
            continue;
          for (int a = 0; a < dimB; ++a)
            for (int b = 0; b < dimK; ++b) {
              const size_t z = (size_t)a * dimK + b;
              const Complex v = g0 * blockByT[0][z] + g1 * blockByT[1][z];
              acc[(size_t)(dimB * i + a) * cols + (dimK * j + b)] += v;
            }
        }
    }
  }
  // Phase the L=2 components c = 2, 4 (yz, xy harmonics) by i so that the
  // real transition matrices are real.  H0 and overlap matrices of the L=2
  // sectors are unchanged by this component phase.
  const Complex phase = (component == 2 || component == 4) ? Complex(0.0, 1.0)
                                                           : Complex(1.0, 0.0);
  std::vector<double> out((size_t)rows * cols);
  for (size_t z = 0; z < out.size(); ++z)
    out[z] = std::real(phase * acc[z]);
  return out;
}

PrimitiveApply
explicitTensorApply(const ExplicitTensorKernel &kernel, const Basis &braBasis,
                    const SpinIsospinSpace &braSpace, const Basis &ketBasis,
                    const SpinIsospinSpace &ketSpace, int component) {
  const int rows = braSpace.dim * braBasis.shapes;
  const int cols = ketSpace.dim * ketBasis.shapes;
  std::vector<double> M = explicitTensorPrimitive(
      kernel, braBasis, braSpace, ketBasis, ketSpace, component);
  return [M = std::move(M), rows, cols](const std::vector<double> &c) {
    if ((int)c.size() != cols)
      throw std::invalid_argument(
          "explicitTensorApply: ket coefficient size mismatch (got " +
          std::to_string(c.size()) + ", expected " + std::to_string(cols) +
          ")");
    std::vector<double> out((size_t)rows, 0.0);
    for (int r = 0; r < rows; ++r) {
      double s = 0.0;
      for (int col = 0; col < cols; ++col)
        s += M[(size_t)r * cols + col] * c[(size_t)col];
      out[(size_t)r] = s;
    }
    return out;
  };
}

PrimitiveApply explicitTensorTransition(
    int particles, const Basis &braBasis, const SpinIsospinSpace &braSpace,
    const Basis &ketBasis, const SpinIsospinSpace &ketSpace,
    const NNTable &table, const std::vector<ExplicitTensorTerm> &terms,
    int component) {
  const ExplicitTensorKernel kernel =
      buildExplicitTensorKernel(particles, braBasis, ketBasis, table, terms);
  return explicitTensorApply(kernel, braBasis, braSpace, ketBasis, ketSpace,
                             component);
}

} // namespace gausscode
