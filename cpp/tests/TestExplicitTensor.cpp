// P5-3b L=0 <-> L=2 spin rank-2 tensor transitions (CG_FewBody
// [eq:tensor-transition], [eq:tensor-source]): A=2 reduction,
// rotational component diagnostics, position-space separable reference,
// two-sided permutation sum, Blocks adapter, selection rules and the
// second-order tensor energy of the triton and alpha.
#include "TestHarness.h"

#include <algorithm>
#include <array>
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

#include "gausscode/Angular.h"
#include "gausscode/Blocks.h"
#include "gausscode/DWave.h"
#include "gausscode/EftOperators.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/ExplicitTensor.h"
#include "gausscode/Geometry.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Momentum.h"
#include "gausscode/Orbital.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Sector.h"
#include "gausscode/Symmetry.h"

using namespace gausscode;

namespace {

using Complex = std::complex<double>;
constexpr double kPi = 3.14159265358979323846264338327950288;

double maxAbsD(const std::vector<double> &a) {
  double m = 0.0;
  for (double v : a)
    m = std::max(m, std::fabs(v));
  return m;
}

double relDiffD(const std::vector<double> &a, const std::vector<double> &b) {
  CHECK(a.size() == b.size());
  double d = 0.0;
  for (size_t k = 0; k < std::min(a.size(), b.size()); ++k)
    d = std::max(d, std::fabs(a[k] - b[k]));
  const double scale = std::max(maxAbsD(a), maxAbsD(b));
  return scale > 0.0 ? d / scale : d;
}

double determinantSmall(const double *B, int d) {
  if (d == 1)
    return B[0];
  if (d == 2)
    return B[0] * B[3] - B[1] * B[2];
  return B[0] * (B[4] * B[8] - B[5] * B[7]) -
         B[1] * (B[3] * B[8] - B[5] * B[6]) +
         B[2] * (B[3] * B[7] - B[4] * B[6]);
}

void invertSmall(const double *B, int d, double *inv) {
  if (d == 1) {
    inv[0] = 1.0 / B[0];
    return;
  }
  if (d == 2) {
    const double det = B[0] * B[3] - B[1] * B[2];
    inv[0] = B[3] / det;
    inv[1] = -B[1] / det;
    inv[2] = -B[2] / det;
    inv[3] = B[0] / det;
    return;
  }
  const double c00 = B[4] * B[8] - B[5] * B[7];
  const double c01 = B[5] * B[6] - B[3] * B[8];
  const double c02 = B[3] * B[7] - B[4] * B[6];
  const double c10 = B[2] * B[7] - B[1] * B[8];
  const double c11 = B[0] * B[8] - B[2] * B[6];
  const double c12 = B[1] * B[6] - B[0] * B[7];
  const double c20 = B[1] * B[5] - B[2] * B[4];
  const double c21 = B[2] * B[3] - B[0] * B[5];
  const double c22 = B[0] * B[4] - B[1] * B[3];
  const double det = B[0] * c00 + B[1] * c01 + B[2] * c02;
  inv[0] = c00 / det;
  inv[1] = c10 / det;
  inv[2] = c20 / det;
  inv[3] = c01 / det;
  inv[4] = c11 / det;
  inv[5] = c21 / det;
  inv[6] = c02 / det;
  inv[7] = c12 / det;
  inv[8] = c22 / det;
}

void rotateWidth(const double *O, const double *B, int d, double *R) {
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

void rotateVector(const double *O, const double *u, int d, double *v) {
  for (int a = 0; a < d; ++a) {
    double s = 0.0;
    for (int b = 0; b < d; ++b)
      s += O[a * d + b] * u[b];
    v[a] = s;
  }
}

void permutationRotation(const std::vector<double> &jac,
                         const std::vector<int> &lab, int A, int d, double *O) {
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b) {
      double s = 0.0;
      for (int j = 0; j < A; ++j)
        s += jac[(size_t)lab[j] * d + a] * jac[(size_t)j * d + b];
      O[a * d + b] = s;
    }
}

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

// ------------------------------------------------------- coordinate kernel
// Independent position-space evaluation of a manufactured separable
// 3S1-3D1 operator with equal Gaussian widths lam for its S and D pair
// states. The spin-angular trace against S^0 is evaluated explicitly from
// the pair spin-angular states; the Gaussian integral over the pair and
// spectator coordinates is a product Gauss-Hermite quadrature after
// diagonalizing the 3 x 3 role covariance (roles s', s, z).
struct SepConstants {
  double lam{1.3};
  double g{1.0};
  double a0{0.0}, a2{0.0}, y00{0.0}, c20{0.0};
  double opConst{0.0};
  SepConstants() {
    const double n0 = radialOrbitalNorm(lam, 0);
    const double n2 = radialOrbitalNorm(lam, 2);
    a0 = n0 * std::pow(lam * 0.5, 1.5);
    a2 = -n2 * std::pow(lam * 0.5, 3.5);
    y00 = 1.0 / std::sqrt(4.0 * kPi);
    c20 = std::sqrt(5.0 / (16.0 * kPi));
    const double tnorm = 15.0 / (32.0 * kPi);
    const double cspin = 3.0 * c20 / std::sqrt(10.0);
    opConst = (g / tnorm) * cspin * a0 * y00 * a2 * 2.0;
  }
};

// Shared Gauss-Hermite expectation nodes for 2 roles (A=2) or 3 roles
// (A=3): three physical components per role, 3-point GH exact for the
// degree-4 polynomial times the Gaussian.
struct GhNodes {
  int nr{0};
  std::vector<std::array<std::array<double, 3>, 4>> y;
  std::vector<double> w;
};

GhNodes makeGhNodes(int nr) {
  const double x[3] = {-std::sqrt(1.5), 0.0, std::sqrt(1.5)};
  const double gw[3] = {0.29540897515091935, 1.1816359006036774,
                        0.29540897515091935};
  const double ww[3] = {gw[0] / std::sqrt(kPi), gw[1] / std::sqrt(kPi),
                        gw[2] / std::sqrt(kPi)};
  GhNodes out;
  out.nr = nr;
  const int dims = 3 * nr;
  int total = 1;
  for (int k = 0; k < dims; ++k)
    total *= 3;
  out.y.resize((size_t)total);
  out.w.resize((size_t)total);
  for (int idx = 0; idx < total; ++idx) {
    int t = idx;
    double weight = 1.0;
    std::array<std::array<double, 3>, 4> y{};
    for (int role = 0; role < nr; ++role)
      for (int al = 0; al < 3; ++al) {
        const int nd = t % 3;
        t /= 3;
        y[(size_t)role][(size_t)al] = std::sqrt(2.0) * x[nd];
        weight *= ww[nd];
      }
    out.y[(size_t)idx] = y;
    out.w[(size_t)idx] = weight;
  }
  return out;
}

const GhNodes &ghNodes(int nr) {
  if (nr == 2) {
    static const GhNodes n = makeGhNodes(2);
    return n;
  }
  if (nr == 3) {
    static const GhNodes n = makeGhNodes(3);
    return n;
  }
  if (nr == 4) {
    static const GhNodes n = makeGhNodes(4);
    return n;
  }
  throw std::invalid_argument("ghNodes: unsupported role count");
}

// Spatial orbital coefficient (excluding the 1/A! permutation weight) of
// the separable SD+DS pair operator for widths Bbra, Bket, ket direction
// uket and pair index pair. Valid for A=2,3,4.
double sepOrbital(int A, const double *Bbra, const double *Bket,
                  const double *uket, int pair, const SepConstants &sc) {
  const int d = A - 1, m = d - 1, nr = m + 2;
  const Geometry geo(A);
  const auto &F = geo.frames();
  const double *Fk = &F[(size_t)pair * d * d];
  double Bpb[9] = {}, Bpk[9] = {}, up[5] = {};
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b) {
      double sb = 0.0, sk = 0.0;
      for (int c = 0; c < d; ++c)
        for (int e = 0; e < d; ++e) {
          sb += Fk[a * d + c] * Bbra[c * d + e] * Fk[b * d + e];
          sk += Fk[a * d + c] * Bket[c * d + e] * Fk[b * d + e];
        }
      Bpb[a * d + b] = sb;
      Bpk[a * d + b] = sk;
    }
  for (int a = 0; a < d; ++a) {
    double s = 0.0;
    for (int b = 0; b < d; ++b)
      s += Fk[a * d + b] * uket[b];
    up[a] = s;
  }
  double invB[9];
  invertSmall(Bpk, d, invB);
  double qshape = 0.0;
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b)
      qshape += 0.5 * up[a] * invB[a * d + b] * up[b];
  const double shapeScale = std::sqrt(4.0 * kPi / 15.0) / qshape;

  double M[16] = {};
  M[0 * nr + 0] = Bpb[m * d + m] + sc.lam;
  M[1 * nr + 1] = Bpk[m * d + m] + sc.lam;
  for (int a = 0; a < m; ++a)
    for (int b = 0; b < m; ++b)
      M[(2 + a) * nr + (2 + b)] = Bpb[a * d + b] + Bpk[a * d + b];
  for (int a = 0; a < m; ++a) {
    M[0 * nr + (2 + a)] = Bpb[m * d + a];
    M[(2 + a) * nr + 0] = M[0 * nr + (2 + a)];
    M[1 * nr + (2 + a)] = Bpk[m * d + a];
    M[(2 + a) * nr + 1] = M[1 * nr + (2 + a)];
  }
  double L[16] = {}, Linv[16] = {};
  for (int a = 0; a < nr; ++a)
    for (int b = 0; b <= a; ++b) {
      double s = M[a * nr + b];
      for (int c = 0; c < b; ++c)
        s -= L[a * nr + c] * L[b * nr + c];
      if (a == b) {
        if (!(s > 0.0))
          throw std::runtime_error("sepOrbital: non-SPD role covariance");
        L[a * nr + a] = std::sqrt(s);
      } else {
        L[a * nr + b] = s / L[b * nr + b];
      }
    }
  double detL = 1.0;
  for (int a = 0; a < nr; ++a) {
    detL *= L[a * nr + a];
    Linv[a * nr + a] = 1.0 / L[a * nr + a];
  }
  for (int a = 0; a < nr; ++a)
    for (int b = 0; b < a; ++b) {
      double s = 0.0;
      for (int c = b; c < a; ++c)
        s += L[a * nr + c] * Linv[c * nr + b];
      Linv[a * nr + b] = -s / L[a * nr + a];
    }
  // x = L^{-T} y (Bx[a][b] = Linv[b][a]).
  double Bx[16] = {};
  for (int a = 0; a < nr; ++a)
    for (int b = 0; b < nr; ++b)
      Bx[a * nr + b] = Linv[b * nr + a];

  const GhNodes &nodes = ghNodes(nr);
  double sum = 0.0;
  for (size_t in = 0; in < nodes.w.size(); ++in) {
    const auto &y = nodes.y[in];
    double x[4][3] = {};
    for (int role = 0; role < nr; ++role)
      for (int al = 0; al < 3; ++al) {
        double s = 0.0;
        for (int rr = 0; rr < nr; ++rr)
          s += Bx[role * nr + rr] * y[(size_t)rr][(size_t)al];
        x[role][al] = s;
      }
    const double *sp = x[0];
    const double *s = x[1];
    double vX[3] = {};
    for (int al = 0; al < 3; ++al) {
      double v = up[m] * s[al];
      for (int a = 0; a < m; ++a)
        v += up[a] * x[2 + a][al];
      vX[al] = v;
    }
    const double Q =
        sc.c20 * (2.0 * vX[2] * vX[2] - vX[0] * vX[0] - vX[1] * vX[1]);
    const double solidS =
        sc.c20 * (2.0 * s[2] * s[2] - s[0] * s[0] - s[1] * s[1]);
    const double solidSp =
        sc.c20 * (2.0 * sp[2] * sp[2] - sp[0] * sp[0] - sp[1] * sp[1]);
    sum += nodes.w[in] * Q * sc.opConst * (solidS + solidSp);
  }

  const double D = std::pow(2.0, 0.75) * std::pow(2.0 * kPi, 0.75 * d);
  const double pref =
      8.0 / (D * D) *
      std::pow(std::pow(2.0, d) * std::fabs(determinantSmall(Bpb, d)), 0.75) *
      std::pow(std::pow(2.0, d) * std::fabs(determinantSmall(Bpk, d)), 0.75) *
      shapeScale;
  const double qfac = std::pow(2.0 * kPi, 1.5 * nr) / (detL * detL * detL);
  return pref * qfac * sum;
}

// Independent single-sphere projection of the tensor angular coefficients
// for arbitrary channels/components. Used by the direct-reference test in
// section 4b (A=3, q=k=0).
Complex testSphericalHarmonic(int l, int m, const double *u) {
  if (l == 0)
    return Complex(1.0 / std::sqrt(4.0 * kPi), 0.0);
  const Complex up(u[0], u[1]), um(u[0], -u[1]);
  if (l == 1) {
    if (m == 0)
      return Complex(std::sqrt(3.0 / (4.0 * kPi)) * u[2], 0.0);
    if (m == 1)
      return -std::sqrt(3.0 / (8.0 * kPi)) * up;
    return std::sqrt(3.0 / (8.0 * kPi)) * um;
  }
  if (l == 2) {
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
  const double st = std::sqrt(std::max(0.0, 1.0 - z * z));
  const int am = std::abs(m);
  double pmm = 1.0;
  for (int k = 1; k <= am; ++k)
    pmm *= -(2.0 * k - 1.0) * st;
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

void testGaussLegendre(int n, std::vector<double> &x, std::vector<double> &w) {
  x.resize(n);
  w.resize(n);
  for (int i = 0; i < n; ++i) {
    double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
    for (int it = 0; it < 100; ++it) {
      double p1 = 1.0, p2 = 0.0;
      for (int j = 1; j <= n; ++j) {
        const double p3 = p2;
        p2 = p1;
        p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
      }
      const double dp = n * (z * p1 - p2) / (z * z - 1.0);
      const double zn = z - p1 / dp;
      if (std::fabs(zn - z) < 1e-15) {
        z = zn;
        break;
      }
      z = zn;
    }
    double p1 = 1.0, p2 = 0.0;
    for (int j = 1; j <= n; ++j) {
      const double p3 = p2;
      p2 = p1;
      p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
    }
    const double dp = n * (z * p1 - p2) / (z * z - 1.0);
    x[i] = z;
    w[i] = 2.0 / ((1.0 - z * z) * dp * dp);
  }
}

struct TestSphereProjection {
  static constexpr int lmax = 4;
  static constexpr int bigL = 6;
  static constexpr int lmWidth = 2 * lmax + 1;
  static constexpr int LmWidth = 2 * bigL + 1;
  std::vector<Complex> a0, av[3], az[5];

  size_t idx(int l, int m, int L, int M) const {
    return (((size_t)l * lmWidth + (m + lmax)) * (bigL + 1) + L) * LmWidth +
           (M + bigL);
  }

  TestSphereProjection() {
    const int nCos = 24, nPhi = 40;
    std::vector<double> x, w;
    testGaussLegendre(nCos, x, w);
    struct Node {
      double u[3];
      double w;
      double z[5];
    };
    std::vector<Node> nodes;
    for (int i = 0; i < nCos; ++i) {
      const double st = std::sqrt(std::max(0.0, 1.0 - x[i] * x[i]));
      for (int j = 0; j < nPhi; ++j) {
        const double phi = 2.0 * kPi * j / nPhi;
        Node nd;
        nd.u[0] = st * std::cos(phi);
        nd.u[1] = st * std::sin(phi);
        nd.u[2] = x[i];
        nd.w = w[i] * (2.0 * kPi / nPhi);
        for (int c = 0; c < 5; ++c) {
          const CartesianWeight wt = solidHarmonicWeight(c);
          double z = 0.0;
          for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
              z += wt[a * 3 + b] * nd.u[a] * nd.u[b];
          nd.z[c] = z;
        }
        nodes.push_back(nd);
      }
    }
    const size_t total = (size_t)(lmax + 1) * lmWidth * (bigL + 1) * LmWidth;
    a0.assign(total, Complex(0.0, 0.0));
    for (int a = 0; a < 3; ++a)
      av[a].assign(total, Complex(0.0, 0.0));
    for (int c = 0; c < 5; ++c)
      az[c].assign(total, Complex(0.0, 0.0));
    for (int l = 0; l <= lmax; ++l)
      for (int m = -l; m <= l; ++m)
        for (const Node &nd : nodes) {
          const Complex y1 = testSphericalHarmonic(l, m, nd.u);
          const int Lend = std::min(bigL, l + 2);
          for (int L = 0; L <= Lend; ++L)
            for (int M = -L; M <= L; ++M) {
              const Complex base =
                  nd.w * y1 * testSphericalHarmonic(L, M, nd.u);
              const size_t z = idx(l, m, L, M);
              a0[z] += base;
              for (int a = 0; a < 3; ++a)
                av[a][z] += base * nd.u[a];
              for (int c = 0; c < 5; ++c)
                az[c][z] += base * nd.z[c];
            }
        }
  }
};

const std::array<Complex, 9> &testSpinTensor3(int component) {
  static const std::array<std::array<Complex, 9>, 5> cache = [] {
    std::array<std::array<Complex, 9>, 5> out{};
    const int mv[3] = {1, 0, -1};
    for (int c = 0; c < 5; ++c)
      for (int ia = 0; ia < 3; ++ia)
        for (int ib = 0; ib < 3; ++ib) {
          const SpinIsospinSpace bra = spinIsospinSpace(2, 2, 0, 2 * mv[ia], 0);
          const SpinIsospinSpace ket = spinIsospinSpace(2, 2, 0, 2 * mv[ib], 0);
          out[c][ia * 3 + ib] = spinIsospinPairTensor(bra, ket, 0, c)[0];
        }
    return out;
  }();
  return cache[component];
}

std::array<std::vector<Complex>, 3>
directAngularCoeffs(const TestSphereProjection &proj, int lp, int l, int j,
                    int cSpin, int cKet) {
  const int lmaxL = std::max(lp, l) + 2;
  std::array<std::vector<Complex>, 3> out;
  for (int k = 0; k < 3; ++k)
    out[k].assign((size_t)lmaxL + 1, Complex(0.0, 0.0));
  const auto &S3 = testSpinTensor3(cSpin);
  const CartesianWeight wk = solidHarmonicWeight(cKet);
  const int mv[3] = {1, 0, -1};
  for (int ai = 0; ai < 3; ++ai)
    for (int bi = 0; bi < 3; ++bi) {
      const int ma = mv[ai], mb = mv[bi];
      const Complex sFactor = S3[(size_t)bi * 3 + ai];
      if (std::abs(sFactor) < 1e-16)
        continue;
      for (int mlp = -lp; mlp <= lp; ++mlp) {
        const int m = mlp + ma;
        if (std::abs(m) > j)
          continue;
        for (int ml = -l; ml <= l; ++ml) {
          if (ml + mb != m)
            continue;
          const double cg1 =
              clebschGordan(2 * lp, 2, 2 * mlp, 2 * ma, 2 * j, 2 * m);
          if (cg1 == 0.0)
            continue;
          const double cg2 =
              clebschGordan(2 * l, 2, 2 * ml, 2 * mb, 2 * j, 2 * m);
          if (cg2 == 0.0)
            continue;
          const Complex fac = sFactor * cg1 * cg2;
          for (int L = 0; L <= lmaxL; ++L)
            for (int M = -L; M <= L; ++M) {
              const size_t ib = proj.idx(lp, mlp, L, M);
              const size_t ik = proj.idx(l, ml, L, M);
              out[0][(size_t)L] +=
                  fac * proj.az[cKet][ib] * std::conj(proj.a0[ik]);
              Complex mix(0.0, 0.0);
              for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b)
                  if (wk[a * 3 + b] != 0.0)
                    mix += wk[a * 3 + b] * proj.av[a][ib] *
                           std::conj(proj.av[b][ik]);
              out[1][(size_t)L] += fac * mix;
              out[2][(size_t)L] +=
                  fac * proj.a0[ib] * std::conj(proj.az[cKet][ik]);
            }
        }
      }
    }
  return out;
}

double directOrbitalCoefficient(const Basis &bra, const Basis &ket,
                                const NNTable &table,
                                const std::vector<double> &block, int lp, int l,
                                int j, int t, int component,
                                const TestSphereProjection &proj) {
  const int d = 2;
  const Geometry geo(3);
  const SpatialWeights sw = spatialWeights(3);
  const double *F = &geo.frames()[0];
  double Bpbra[9] = {}, Bpket[9] = {}, up[5] = {};
  rotateWidth(F, bra.widths.data(), d, Bpbra);
  rotateWidth(F, ket.widths.data(), d, Bpket);
  rotateVector(F, ket.directions.data(), d, up);
  double invBpk[9];
  invertSmall(Bpket, d, invBpk);
  double qshape = 0.0;
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b)
      qshape += 0.5 * up[a] * invBpk[a * d + b] * up[b];
  const double shapeScale = std::sqrt(4.0 * kPi / 15.0) / qshape;

  double invBbra[9], invBket[9], qBra[9], qKet[9], w[5] = {};
  invertSmall(bra.widths.data(), d, invBbra);
  invertSmall(ket.widths.data(), d, invBket);
  rotateWidth(F, invBbra, d, qBra);
  rotateWidth(F, invBket, d, qKet);
  double invu[3] = {};
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b)
      invu[a] += invBket[a * d + b] * ket.directions[b];
  rotateVector(F, invu, d, w);
  const double N = qBra[0] + qKet[0];
  const double alphaBra = -w[0] * qBra[1] / N;
  const double alphaKet = w[1] - w[0] * qKet[1] / N;
  const SpectralKernel sk =
      pairSpectralKernel(bra.widths.data(), ket.widths.data(), d, F, true);
  const auto C = directAngularCoeffs(proj, lp, l, j, component, component);
  const double ab2 = alphaBra * alphaBra, ak2 = alphaKet * alphaKet;
  const double cross = 2.0 * alphaBra * alphaKet;
  Complex sum(0.0, 0.0);
  const int np = table.size();
  for (int ia = 0; ia < np; ++ia)
    for (int ib = 0; ib < np; ++ib) {
      const double pa = table.p[ia], pb = table.p[ib];
      const double wd = table.w[ia] * pa * pa * table.w[ib] * pb * pb;
      const double vb = block[(size_t)ia * np + ib];
      if (vb == 0.0)
        continue;
      for (int L = 0; L <= (int)C[0].size() - 1; ++L) {
        const Complex poly = ab2 * pa * pa * C[0][(size_t)L] +
                             cross * pa * pb * C[1][(size_t)L] +
                             ak2 * pb * pb * C[2][(size_t)L];
        sum += wd * vb * spectralKernelValue(sk, L, pa, pb) * poly;
      }
    }
  (void)t;
  return sw.weights[0] * shapeScale * (-2.0) * sum.real() /
         (15.0 / (32.0 * kPi));
}

// ------------------------------------------------------- physics helpers
struct EigenSystem {
  int rank{0};
  std::vector<double> values;
  std::vector<std::vector<double>> vectors; // column k = eigenvector k
  MetricMap map;
};

EigenSystem canonicalEigen(const std::vector<double> &overlap,
                           const std::vector<double> &h, double tol) {
  std::vector<std::vector<double>> ops = {h};
  const CanonicalResult can = canonicalize(overlap, ops, tol, 0.0);
  const int r = can.map.rank;
  std::vector<double> A((size_t)r * r);
  for (int c = 0; c < r; ++c)
    for (int row = 0; row < r; ++row)
      A[(size_t)c * r + row] = can.operators[0][(size_t)row * r + c];
  std::vector<double> vals((size_t)r);
  if (LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'V', 'L', r, A.data(), r, vals.data()) !=
      0)
    throw std::runtime_error("LAPACKE_dsyevd failed in TestExplicitTensor");
  EigenSystem out;
  out.rank = r;
  out.values = vals;
  out.vectors.assign((size_t)r, std::vector<double>((size_t)r));
  for (int k = 0; k < r; ++k)
    for (int i = 0; i < r; ++i)
      out.vectors[(size_t)k][(size_t)i] = A[(size_t)k * r + i];
  out.map = can.map;
  return out;
}

double lowestEigenvalue(const std::vector<double> &sym, int n) {
  std::vector<double> A((size_t)n * n);
  for (int c = 0; c < n; ++c)
    for (int r = 0; r < n; ++r)
      A[(size_t)c * n + r] = sym[(size_t)r * n + c];
  std::vector<double> vals((size_t)n);
  if (LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'N', 'L', n, A.data(), n, vals.data()) !=
      0)
    throw std::runtime_error("LAPACKE_dsyevd failed in lowestEigenvalue");
  return vals[0];
}

struct PhysicsResponseState {
  double energy{0.0};
  std::vector<double> coupling; // <ref_a | W | response_n>, a = 0..refRank-1
};

struct PhysicsResult {
  int refRank{0};
  std::vector<double> refValues;
  double e0{0.0};
  double e2{0.0};
  double e2Forbidden{0.0};
  std::vector<PhysicsResponseState> response;
};

PhysicsResult computePhysicsE2(int A, const Basis &braBasis,
                               const Basis &ketBasis, const NNTable &table,
                               const std::vector<ExplicitTensorTerm> &terms,
                               double trapH0Mev, double overlapTol) {
  const PhysConst pc;
  const int twoS = A == 3 ? 1 : 0;
  const int twoT = A == 3 ? 1 : 0;
  const ExplicitSectorMatrices m0 =
      buildExplicitSectorMatrices(A, braBasis, twoS, twoT, 0);
  const int N0 = m0.internalDim * m0.shapes;
  const double cTrap = trapH0Mev * trapH0Mev / (2.0 * pc.K());
  std::vector<double> h0((size_t)N0 * N0);
  for (size_t z = 0; z < h0.size(); ++z)
    h0[z] = pc.K() * m0.kinetic[z] + cTrap * m0.rho[z];
  const EigenSystem ref = canonicalEigen(m0.overlap, h0, overlapTol);
  const MetricMap map0 = ref.map;
  const SpinIsospinSpace braSpace = spinIsospinSpace(A, twoS, twoT);
  const ExplicitTensorKernel kernel =
      buildExplicitTensorKernel(A, braBasis, ketBasis, table, terms);
  PhysicsResult out;
  out.refRank = ref.rank;
  out.refValues = ref.values;
  out.e0 = ref.values[0];
  const std::vector<int> sPrimeList =
      A == 3 ? std::vector<int>{1, 3} : std::vector<int>{0, 4};
  for (int twoSp : sPrimeList) {
    const ExplicitSectorMatrices m2 =
        buildExplicitSectorMatrices(A, ketBasis, twoSp, twoT, 2);
    const int N2 = m2.internalDim * m2.shapes;
    std::vector<double> h2((size_t)N2 * N2);
    for (size_t z = 0; z < h2.size(); ++z)
      h2[z] = pc.K() * m2.kinetic[z] + cTrap * m2.rho[z];
    const EigenSystem resp = canonicalEigen(m2.overlap, h2, overlapTol);
    for (int twoMSp = -twoSp; twoMSp <= twoSp; twoMSp += 2) {
      const SpinIsospinSpace ketSpace =
          spinIsospinSpace(A, twoSp, twoT, twoMSp, twoT);
      for (int comp = 0; comp < 5; ++comp) {
        const PrimitiveApply apply = explicitTensorApply(
            kernel, braBasis, braSpace, ketBasis, ketSpace, comp);
        const BlockMatrix block = blockMatrix(map0, resp.map, apply);
        for (int n = 0; n < resp.rank; ++n) {
          PhysicsResponseState state;
          state.energy = resp.values[(size_t)n];
          state.coupling.assign((size_t)ref.rank, 0.0);
          for (int a = 0; a < ref.rank; ++a) {
            double s = 0.0;
            for (int r = 0; r < ref.rank; ++r)
              for (int c = 0; c < resp.rank; ++c)
                s += ref.vectors[(size_t)a][(size_t)r] * block.at(r, c) *
                     resp.vectors[(size_t)n][(size_t)c];
            state.coupling[(size_t)a] = s;
          }
          const double amp = state.coupling[0];
          const double contribution = amp * amp / (out.e0 - state.energy);
          out.e2 += contribution;
          const bool forbidden =
              (A == 3 && twoSp == 1) || (A == 4 && twoSp == 0);
          if (forbidden)
            out.e2Forbidden += contribution;
          out.response.push_back(std::move(state));
        }
      }
    }
  }
  return out;
}

// Direct diagonalization of the coupled L=0/L=2 off-diagonal block of
// H0 + lambda W_T. The L=2<->L=2 diagonal tensor block of W_T is not built
// by ExplicitTensor; it first contributes at O(lambda^3), so this checks
// the O(lambda^2) off-diagonal coupling.
double directLowest(const PhysicsResult &res, double lambda) {
  const int nr = res.refRank;
  const int nresp = (int)res.response.size();
  const int n = nr + nresp;
  std::vector<double> H((size_t)n * n, 0.0);
  for (int r = 0; r < nr; ++r)
    H[(size_t)r * n + r] = res.refValues[(size_t)r];
  for (int k = 0; k < nresp; ++k) {
    const int idx = nr + k;
    H[(size_t)idx * n + idx] = res.response[(size_t)k].energy;
    for (int r = 0; r < nr; ++r) {
      const double v = lambda * res.response[(size_t)k].coupling[(size_t)r];
      H[(size_t)r * n + idx] = v;
      H[(size_t)idx * n + r] = v;
    }
  }
  return lowestEigenvalue(H, n);
}

} // namespace

int main() {
  const RadialGrid g = glTailGrid(32, 16, 10.0);
  const int np = (int)g.p.size();

  // 1. Validation and empty/zero kernels.
  {
    Basis bra = makeBasis(3, {{1.0, 0.2, 0.2, 0.9}}, {0.0, 0.0});
    Basis ket = makeBasis(3, {{1.1, -0.1, -0.1, 0.8}}, {0.7, 0.2});
    NNTable table;
    table.p = g.p;
    table.w = g.w;
    const size_t nn = (size_t)np * np;
    table.sd.assign(nn, 1.0);
    table.ds.assign(nn, 1.0);
    table.s3s1.assign(nn, 1.0);
    const std::vector<ExplicitTensorTerm> terms = {
        {&table.sd, 0, 2, 1, 1, 0, 1.0, &table}};
    auto throws = [](auto fn) {
      bool threw = false;
      try {
        fn();
      } catch (const std::invalid_argument &) {
        threw = true;
      }
      return threw;
    };
    CHECK(throws(
        [&] { (void)buildExplicitTensorKernel(5, bra, ket, table, terms); }));
    {
      Basis bad = bra;
      bad.dim = 3;
      CHECK(throws(
          [&] { (void)buildExplicitTensorKernel(3, bad, ket, table, terms); }));
    }
    CHECK(throws([&] {
      (void)buildExplicitTensorKernel(3, bra, ket, table, terms, -1, 0);
    }));
    CHECK(throws([&] {
      (void)buildExplicitTensorKernel(3, bra, ket, table, terms, 0, 5);
    }));
    CHECK(throws([&] {
      (void)buildExplicitTensorKernel(3, bra, ket, table,
                                      {{nullptr, 0, 2, 1, 1, 0, 1.0, &table}});
    }));
    {
      std::vector<double> shortBlock(4, 1.0);
      CHECK(throws([&] {
        (void)buildExplicitTensorKernel(
            3, bra, ket, table, {{&shortBlock, 0, 2, 1, 1, 0, 1.0, &table}});
      }));
    }
    {
      std::vector<double> nanBlock = table.sd;
      nanBlock[3] = std::numeric_limits<double>::quiet_NaN();
      CHECK(throws([&] {
        (void)buildExplicitTensorKernel(
            3, bra, ket, table, {{&nanBlock, 0, 2, 1, 1, 0, 0.0, &table}});
      }));
    }
    CHECK(throws([&] {
      (void)buildExplicitTensorKernel(
          3, bra, ket, table, {{&table.sd, -1, 2, 1, 1, 0, 1.0, &table}});
    }));
    CHECK(throws([&] {
      (void)buildExplicitTensorKernel(
          3, bra, ket, table, {{&table.sd, 0, 2, 2, 1, 0, 1.0, &table}});
    }));
    CHECK(throws([&] {
      (void)buildExplicitTensorKernel(
          3, bra, ket, table, {{&table.sd, 0, 2, 1, 1, 2, 1.0, &table}});
    }));
    CHECK(throws([&] {
      (void)buildExplicitTensorKernel(
          3, bra, ket, table, {{&table.sd, 0, 2, 1, 0, 0, 1.0, &table}});
    }));
    CHECK(throws([&] {
      (void)buildExplicitTensorKernel(
          3, bra, ket, table,
          {{&table.sd, 0, 2, 1, 1, 0, std::numeric_limits<double>::quiet_NaN(),
            &table}});
    }));
    {
      NNTable bad = table;
      bad.p[0] = 0.0;
      CHECK(throws(
          [&] { (void)buildExplicitTensorKernel(3, bra, ket, bad, terms); }));
      NNTable badW = table;
      badW.w[2] = -1.0;
      CHECK(throws(
          [&] { (void)buildExplicitTensorKernel(3, bra, ket, badW, terms); }));
    }
    {
      Basis badKet = ket;
      badKet.directions = {0.0, 0.0};
      CHECK(throws([&] {
        (void)buildExplicitTensorKernel(3, bra, badKet, table, terms);
      }));
      Basis badWidth = bra;
      badWidth.widths[0] = -1.0;
      CHECK(throws([&] {
        (void)buildExplicitTensorKernel(3, badWidth, ket, table, terms);
      }));
    }
    const ExplicitTensorKernel empty =
        buildExplicitTensorKernel(3, bra, ket, table, {});
    CHECK(maxAbsD(empty.orbital) == 0.0);
    const SpinIsospinSpace braSpace = spinIsospinSpace(3, 1, 1);
    const SpinIsospinSpace ketSpace = spinIsospinSpace(3, 3, 1);
    const auto z =
        explicitTensorPrimitive(empty, bra, braSpace, ket, ketSpace, 0);
    CHECK(z.size() == (size_t)(braSpace.dim * bra.shapes) *
                          (size_t)(ketSpace.dim * ket.shapes));
    CHECK(maxAbsD(z) == 0.0);
    // Term block grid sources and kernel basis metadata are validated.
    CHECK(throws([&] {
      (void)buildExplicitTensorKernel(
          3, bra, ket, table, {{&table.sd, 0, 2, 1, 1, 0, 1.0, nullptr}});
    }));
    {
      NNTable other = table;
      other.p[0] += 0.25;
      CHECK(throws([&] {
        (void)buildExplicitTensorKernel(
            3, bra, ket, table, {{&other.sd, 0, 2, 1, 1, 0, 1.0, &other}});
      }));
    }
    {
      const ExplicitTensorKernel k =
          buildExplicitTensorKernel(3, bra, ket, table, terms);
      Basis alt = bra;
      alt.widths[0] += 0.1;
      CHECK(throws([&] {
        (void)explicitTensorPrimitive(k, alt, braSpace, ket, ketSpace, 0);
      }));
      Basis altK = ket;
      altK.directions[0] += 0.1;
      CHECK(throws([&] {
        (void)explicitTensorPrimitive(k, bra, braSpace, altK, ketSpace, 0);
      }));
      ExplicitTensorKernel badK = k;
      badK.orbital.pop_back();
      CHECK(throws([&] {
        (void)explicitTensorPrimitive(badK, bra, braSpace, ket, ketSpace, 0);
      }));
    }
    std::printf("  validation and zero kernels: ok\n");
  }

  // 2. A=2 reduction: separable/table SD block vs pairOrbitalOperators.
  {
    const size_t nn = (size_t)np * np;
    NNTable table;
    table.p = g.p;
    table.w = g.w;
    table.s1s0.assign(nn, 0.0);
    table.s3s1.assign(nn, 0.0);
    table.sd.assign(nn, 0.0);
    table.ds.assign(nn, 0.0);
    table.d3d1.assign(nn, 0.0);
    for (int a = 0; a < np; ++a)
      for (int b = 0; b < np; ++b) {
        const double pp = g.p[a], p = g.p[b];
        table.sd[(size_t)a * np + b] =
            std::exp(-0.2 * (pp * pp + p * p)) * (1.0 + 0.3 * pp * p);
      }
    Basis bra;
    bra.particles = 2;
    bra.dim = 1;
    bra.shapes = 2;
    bra.widths = {0.8, 1.5};
    bra.directions = {0.0, 0.0};
    Basis ket;
    ket.particles = 2;
    ket.dim = 1;
    ket.shapes = 2;
    ket.widths = {1.1, 0.7};
    ket.directions = {1.0, 1.0};
    const std::vector<ExplicitTensorTerm> terms = {
        {&table.sd, 0, 2, 1, 1, 0, 1.0, &table}};
    const ExplicitTensorKernel kernel =
        buildExplicitTensorKernel(2, bra, ket, table, terms);
    const SpinIsospinSpace sp = spinIsospinSpace(2, 2, 0);
    const std::vector<double> M =
        explicitTensorPrimitive(kernel, bra, sp, ket, sp, 0);
#ifdef _OPENMP
    {
      const int originalThreads = omp_get_max_threads();
      omp_set_num_threads(1);
      const auto serial = explicitTensorPrimitive(kernel, bra, sp, ket, sp, 0);
      omp_set_num_threads(4);
      const auto parallel =
          explicitTensorPrimitive(kernel, bra, sp, ket, sp, 0);
      omp_set_num_threads(originalThreads);
      CHECK(relDiffD(serial, parallel) < 1e-12);
    }
#endif
    std::vector<PairOrbitalState> states;
    for (double b : bra.widths)
      states.push_back({b, 0});
    for (double b : ket.widths)
      states.push_back({b, 2});
    const PairOrbitalOperators ops =
        pairOrbitalOperators(states, table, 2, 2, 0);
    const int n = (int)states.size();
    const int nB = bra.shapes, nK = ket.shapes;
    const double wantFactor = -1.0 / std::sqrt(10.0); // -CG(2 0 1 1|1 1)
    double err = 0.0, scale = 0.0;
    for (int i = 0; i < nB; ++i)
      for (int j = 0; j < nK; ++j) {
        const double want =
            wantFactor * ops.potential[(size_t)i * n + (nB + j)];
        const double got = M[(size_t)i * nK + j]; // dimB = dimK = 1
        scale = std::max(scale, std::fabs(want));
        err = std::max(err, std::fabs(got - want));
      }
    std::printf("  A=2 reduction (SD): rel %.3e (factor -1/sqrt(10))\n",
                err / std::max(scale, 1e-30));
    CHECK(err < 1e-10 * std::max(scale, 1e-30));
    // Other solid-harmonic components are zero for the stretched A=2 state.
    for (int c = 1; c < 5; ++c) {
      const auto Mc = explicitTensorPrimitive(kernel, bra, sp, ket, sp, c);
      CHECK(maxAbsD(Mc) < 1e-12 * std::max(scale, 1e-30));
    }
    // DS alone has no bra l=2 component in the A=2 scalar primitive.
    const std::vector<ExplicitTensorTerm> dsTerms = {
        {&table.ds, 2, 0, 1, 1, 0, 1.0, &table}};
    const ExplicitTensorKernel kds =
        buildExplicitTensorKernel(2, bra, ket, table, dsTerms);
    const auto Mds = explicitTensorPrimitive(kds, bra, sp, ket, sp, 0);
    CHECK(maxAbsD(Mds) < 1e-12);
    // Direct component diagnostic: diagonal kernels equal, off-diagonal zero.
    std::vector<double> diag;
    for (int c = 0; c < 5; ++c) {
      const ExplicitTensorKernel kc =
          buildExplicitTensorKernel(2, bra, ket, table, terms, c, c);
      if (c == 0)
        diag = kc.orbital;
      else
        CHECK(relDiffD(kc.orbital, diag) < 1e-12);
    }
    double off = 0.0;
    for (int a = 0; a < 5; ++a)
      for (int b = 0; b < 5; ++b)
        if (a != b) {
          const ExplicitTensorKernel kab =
              buildExplicitTensorKernel(2, bra, ket, table, terms, a, b);
          off = std::max(off, maxAbsD(kab.orbital));
        }
    std::printf("  component diagnostic: off-diagonal max %.3e\n", off);
    CHECK(off < 1e-12);
  }

  // 3. Rotational component diagnostics and all-M/all-M_T invariants for A=3.
  {
    const size_t nn = (size_t)np * np;
    NNTable table;
    table.p = g.p;
    table.w = g.w;
    table.sd.assign(nn, 0.0);
    table.ds.assign(nn, 0.0);
    for (int a = 0; a < np; ++a)
      for (int b = 0; b < np; ++b) {
        const double pp = g.p[a], p = g.p[b];
        const double v =
            std::exp(-0.18 * (pp * pp + p * p)) * (1.0 + 0.25 * pp * p);
        table.sd[(size_t)a * np + b] = v * (0.7 + 0.1 * pp);
        table.ds[(size_t)a * np + b] = v * (0.6 - 0.08 * p);
      }
    const Basis bra = makeBasis(3, {{1.1, 0.4, 0.4, 0.9}}, {0.0, 0.0});
    const Basis ket = makeBasis(3, {{0.9, 0.25, 0.25, 1.1}}, {0.8, -0.3});
    const std::vector<ExplicitTensorTerm> terms = {
        {&table.sd, 0, 2, 1, 1, 0, 1.0, &table},
        {&table.ds, 2, 0, 1, 1, 0, 1.0, &table}};
    std::vector<double> diag;
    for (int c = 0; c < 5; ++c) {
      const ExplicitTensorKernel kc =
          buildExplicitTensorKernel(3, bra, ket, table, terms, c, c);
      if (c == 0)
        diag = kc.orbital;
      else
        CHECK(relDiffD(diag, kc.orbital) < 1e-12);
    }
    double off = 0.0;
    for (int a = 0; a < 5; ++a)
      for (int b = 0; b < 5; ++b)
        if (a != b) {
          const ExplicitTensorKernel kab =
              buildExplicitTensorKernel(3, bra, ket, table, terms, a, b);
          off = std::max(off, maxAbsD(kab.orbital));
        }
    std::printf("  A=3 T_{cc'} diagnostics: off-diagonal max %.3e\n", off);
    CHECK(off < 1e-12);
    const ExplicitTensorKernel kernel =
        buildExplicitTensorKernel(3, bra, ket, table, terms);
    // All five real ket components contribute when summed over M_S'.
    double compNorm[5] = {};
    for (int c = 0; c < 5; ++c) {
      for (int twoMSp = -3; twoMSp <= 3; twoMSp += 2) {
        const SpinIsospinSpace braSpace = spinIsospinSpace(3, 1, 1);
        const SpinIsospinSpace ketSpace = spinIsospinSpace(3, 3, 1, twoMSp, 1);
        const auto M =
            explicitTensorPrimitive(kernel, bra, braSpace, ket, ketSpace, c);
        for (double v : M)
          compNorm[c] += v * v;
      }
    }
    double minNorm = compNorm[0];
    for (int c = 0; c < 5; ++c)
      minNorm = std::min(minNorm, compNorm[c]);
    std::printf("  A=3 component norms min %.3e max %.3e\n", minNorm,
                *std::max_element(compNorm, compNorm + 5));
    CHECK(minNorm > 1e-6);

    // Independence of M_T and M_S for the summed strength over M_S', c.
    auto strength = [&](int twoMS, int twoMT) {
      const SpinIsospinSpace braSpace = spinIsospinSpace(3, 1, 1, twoMS, twoMT);
      double total = 0.0;
      for (int c = 0; c < 5; ++c)
        for (int twoMSp = -3; twoMSp <= 3; twoMSp += 2) {
          const SpinIsospinSpace ketSpace =
              spinIsospinSpace(3, 3, 1, twoMSp, twoMT);
          const auto M =
              explicitTensorPrimitive(kernel, bra, braSpace, ket, ketSpace, c);
          for (double v : M)
            total += v * v;
        }
      return total;
    };
    const double s00 = strength(1, 1), s0m = strength(1, -1);
    const double sm0 = strength(-1, 1);
    std::printf("  A=3 strength: M_T rel %.2e, M_S rel %.2e\n",
                std::fabs(s00 - s0m) / s00, std::fabs(s00 - sm0) / s00);
    CHECK(std::fabs(s00 - s0m) < 1e-11 * s00);
    CHECK(std::fabs(s00 - sm0) < 1e-11 * s00);
  }

  // 4. Independent position-space separable 3S1-3D1 reference (A=2,3).
  {
    const RadialGrid gRef = glTailGrid(40, 24, 12.0);
    const int npRef = (int)gRef.p.size();
    const SepConstants sc;
    const double lam = sc.lam, gsep = sc.g;
    NNTable table;
    table.p = gRef.p;
    table.w = gRef.w;
    table.sd.assign((size_t)npRef * npRef, 0.0);
    table.ds.assign((size_t)npRef * npRef, 0.0);
    for (int a = 0; a < npRef; ++a)
      for (int b = 0; b < npRef; ++b) {
        table.sd[(size_t)a * npRef + b] =
            gsep * radialOrbitalValue(lam, 0, gRef.p[a]) *
            radialOrbitalValue(lam, 2, gRef.p[b]);
        table.ds[(size_t)a * npRef + b] =
            gsep * radialOrbitalValue(lam, 2, gRef.p[a]) *
            radialOrbitalValue(lam, 0, gRef.p[b]);
      }
    const std::vector<ExplicitTensorTerm> terms = {
        {&table.sd, 0, 2, 1, 1, 0, 1.0, &table},
        {&table.ds, 2, 0, 1, 1, 0, 1.0, &table}};
    for (int A : {2, 3}) {
      const int d = A - 1;
      Basis bra, ket;
      if (A == 2) {
        bra = makeBasis(2, {{0.8}}, {0.0});
        ket = makeBasis(2, {{1.3}}, {1.0});
      } else {
        bra = makeBasis(3, {{0.9, 0.25, 0.25, 1.1}}, {0.0, 0.0});
        ket = makeBasis(3, {{1.2, -0.15, -0.15, 0.7}}, {0.8, 0.4});
      }
      const ExplicitTensorKernel kernel =
          buildExplicitTensorKernel(A, bra, ket, table, terms);
      const Geometry geo(A);
      const SpatialWeights sw = spatialWeights(A);
      const auto &jac = geo.jacobiT();
      const int nperm = kernel.nperm, npair = kernel.npair;
      double worst = 0.0;
      for (int q = 0; q < nperm; ++q) {
        double O[9] = {};
        permutationRotation(jac, sw.labels[q], A, d, O);
        double Brot[9] = {}, urot[5] = {};
        rotateWidth(O, ket.widths.data(), d, Brot);
        rotateVector(O, ket.directions.data(), d, urot);
        for (int k = 0; k < npair; ++k) {
          const double ref = sw.weights[q] * sepOrbital(A, bra.widths.data(),
                                                        Brot, urot, k, sc);
          const size_t z =
              (((0 * nperm + q) * npair + k) * kernel.braShapes + 0) *
                  kernel.ketShapes +
              0;
          const double got = kernel.orbital[z];
          worst = std::max(worst, std::fabs(got - ref) /
                                      std::max(std::fabs(ref), 1e-30));
        }
      }
      std::printf("  A=%d position-space separable reference: worst rel %.3e\n",
                  A, worst);
      CHECK(worst < 1e-8);
    }
    // A=4 coordinate reference on selected permutation/pair combinations.
    {
      const Basis bra4 =
          makeBasis(4, {{0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8}},
                    {0.0, 0.0, 0.0});
      const Basis ket4 =
          makeBasis(4, {{0.7, -0.1, 0.05, -0.1, 1.2, 0.08, 0.05, 0.08, 0.9}},
                    {0.8, 0.4, 0.2});
      const ExplicitTensorKernel kernel =
          buildExplicitTensorKernel(4, bra4, ket4, table, terms);
      const Geometry geo(4);
      const SpatialWeights sw = spatialWeights(4);
      const auto &jac = geo.jacobiT();
      const int nperm = kernel.nperm, npair = kernel.npair;
      double worst = 0.0;
      for (const auto &qk : std::vector<std::pair<int, int>>{{0, 0}, {5, 3}}) {
        const int q = qk.first, k = qk.second;
        double O[9] = {};
        permutationRotation(jac, sw.labels[(size_t)q], 4, 3, O);
        double Brot[9] = {}, urot[5] = {};
        rotateWidth(O, ket4.widths.data(), 3, Brot);
        rotateVector(O, ket4.directions.data(), 3, urot);
        const double ref = sw.weights[(size_t)q] *
                           sepOrbital(4, bra4.widths.data(), Brot, urot, k, sc);
        const size_t z = (((0 * nperm + q) * npair + k) * 1 + 0) * 1 + 0;
        const double got = kernel.orbital[z];
        worst = std::max(worst, std::fabs(got - ref) /
                                    std::max(std::fabs(ref), 1e-30));
      }
      std::printf("  A=4 position-space separable reference: worst rel %.3e\n",
                  worst);
      CHECK(worst < 1e-8);
    }
  }

  // 4b. Independent single-sphere angular coefficient reference for generic
  //     channels/components (P/F/G, t=1, c=0..4), A=3 q=k=0.
  {
    static const TestSphereProjection proj;
    const RadialGrid gd = glTailGrid(4, 2, 1.0);
    const int npd = (int)gd.p.size();
    NNTable table;
    table.p = gd.p;
    table.w = gd.w;
    std::vector<double> block((size_t)npd * npd);
    for (int a = 0; a < npd; ++a)
      for (int b = 0; b < npd; ++b)
        block[(size_t)a * npd + b] =
            std::exp(-0.15 * (gd.p[a] * gd.p[a] + gd.p[b] * gd.p[b])) *
            (1.0 + 0.2 * gd.p[a] * gd.p[b]);
    const Basis bra = makeBasis(3, {{1.1, 0.35, 0.35, 0.85}}, {0.0, 0.0});
    const Basis ket = makeBasis(3, {{0.95, 0.2, 0.2, 1.15}}, {0.7, -0.2});
    struct Ch {
      int lp, l, j, t;
      const char *name;
    };
    const Ch chans[] = {{1, 1, 0, 1, "3P0"},
                        {1, 3, 2, 1, "3P2-3F2"},
                        {2, 4, 3, 0, "3D3-3G3"},
                        {3, 3, 2, 1, "3F2"}};
    double worst = 0.0;
    for (const Ch &ch : chans) {
      const std::vector<ExplicitTensorTerm> terms = {
          {&block, ch.lp, ch.l, 1, ch.j, ch.t, 1.0, &table}};
      double gotC[5] = {}, refC[5] = {}, scale = 0.0;
      for (int c = 0; c < 5; ++c) {
        const ExplicitTensorKernel kernel =
            buildExplicitTensorKernel(3, bra, ket, table, terms, c, c);
        const size_t z = (size_t)((ch.t * kernel.nperm + 0) * kernel.npair + 0);
        gotC[c] = kernel.orbital[z];
        refC[c] = directOrbitalCoefficient(bra, ket, table, block, ch.lp, ch.l,
                                           ch.j, ch.t, c, proj);
        scale = std::max(scale, std::fabs(refC[c]));
      }
      for (int c = 0; c < 5; ++c)
        worst = std::max(worst,
                         std::fabs(gotC[c] - refC[c]) / std::max(scale, 1e-30));
    }
    std::printf("  generic angular reference (P/F/G, t=1, c=0..4): worst rel "
                "%.3e\n",
                worst);
    CHECK(worst < 1e-9);
  }

  // 5. One-sided (pair-summed) assembly equals the explicit (A!)^2
  //    two-sided permutation sum for the separable operator at A=3.
  {
    const RadialGrid gRef = glTailGrid(40, 24, 12.0);
    const int npRef = (int)gRef.p.size();
    const SepConstants sc;
    const double lam = sc.lam, gsep = sc.g;
    NNTable table;
    table.p = gRef.p;
    table.w = gRef.w;
    table.sd.assign((size_t)npRef * npRef, 0.0);
    table.ds.assign((size_t)npRef * npRef, 0.0);
    for (int a = 0; a < npRef; ++a)
      for (int b = 0; b < npRef; ++b) {
        table.sd[(size_t)a * npRef + b] =
            gsep * radialOrbitalValue(lam, 0, gRef.p[a]) *
            radialOrbitalValue(lam, 2, gRef.p[b]);
        table.ds[(size_t)a * npRef + b] =
            gsep * radialOrbitalValue(lam, 2, gRef.p[a]) *
            radialOrbitalValue(lam, 0, gRef.p[b]);
      }
    const Basis bra = makeBasis(3, {{0.9, 0.25, 0.25, 1.1}}, {0.0, 0.0});
    const Basis ket = makeBasis(3, {{1.2, -0.15, -0.15, 0.7}}, {0.8, 0.4});
    const std::vector<ExplicitTensorTerm> terms = {
        {&table.sd, 0, 2, 1, 1, 0, 1.0, &table},
        {&table.ds, 2, 0, 1, 1, 0, 1.0, &table}};
    const ExplicitTensorKernel kernel =
        buildExplicitTensorKernel(3, bra, ket, table, terms);
    const SpinIsospinSpace braSpace = spinIsospinSpace(3, 1, 1);
    const SpinIsospinSpace ketSpace = spinIsospinSpace(3, 3, 1);
    const std::vector<double> one =
        explicitTensorPrimitive(kernel, bra, braSpace, ket, ketSpace, 0);
    const int dimB = braSpace.dim, dimK = ketSpace.dim;
    const int rows = dimB, cols = dimK;
    const Geometry geo(3);
    const SpatialWeights sw = spatialWeights(3);
    const auto &jac = geo.jacobiT();
    const int d = 2, nperm = kernel.nperm, npair = kernel.npair;
    std::vector<Complex> two((size_t)rows * cols, Complex(0.0, 0.0));
    std::vector<std::array<double, 9>> Oq(nperm);
    std::vector<std::array<double, 9>> BbraRot((size_t)nperm * bra.shapes);
    std::vector<std::array<double, 9>> BketRot((size_t)nperm * ket.shapes);
    std::vector<std::array<double, 5>> uRot((size_t)nperm * ket.shapes);
    for (int q = 0; q < nperm; ++q) {
      double O[9] = {};
      permutationRotation(jac, sw.labels[q], 3, d, O);
      for (int z = 0; z < 9; ++z)
        Oq[(size_t)q][(size_t)z] = O[z];
      for (int i = 0; i < bra.shapes; ++i) {
        double R[9] = {};
        rotateWidth(O, &bra.widths[(size_t)i * d * d], d, R);
        for (int z = 0; z < 9; ++z)
          BbraRot[(size_t)q * bra.shapes + i][(size_t)z] = R[z];
      }
      for (int j = 0; j < ket.shapes; ++j) {
        double R[9] = {}, ur[5] = {};
        rotateWidth(O, &ket.widths[(size_t)j * d * d], d, R);
        rotateVector(O, &ket.directions[(size_t)j * d], d, ur);
        for (int z = 0; z < 9; ++z)
          BketRot[(size_t)q * ket.shapes + j][(size_t)z] = R[z];
        for (int z = 0; z < 5; ++z)
          uRot[(size_t)q * ket.shapes + j][(size_t)z] = ur[z];
      }
    }
    // Pair spin-isospin operator S^0 P^{s=1,t=0} in the cross space.
    std::vector<std::vector<Complex>> SPair(npair);
    for (int k = 0; k < npair; ++k) {
      const auto Scross = spinIsospinPairTensor(braSpace, ketSpace, k, 0);
      const auto Pket = ketSpace.pairProjector(k, 1, 0);
      std::vector<Complex> op((size_t)dimB * dimK, Complex(0.0, 0.0));
      for (int a = 0; a < dimB; ++a)
        for (int b = 0; b < dimK; ++b) {
          Complex s(0.0, 0.0);
          for (int c = 0; c < dimK; ++c)
            s += Scross[(size_t)a * dimK + c] *
                 Complex(Pket[(size_t)c * dimK + b], 0.0);
          op[(size_t)a * dimK + b] = s;
        }
      SPair[(size_t)k] = std::move(op);
    }
    std::vector<std::vector<double>> Mb(nperm);
    std::vector<std::vector<double>> Mk(nperm);
    for (int q = 0; q < nperm; ++q) {
      Mb[(size_t)q] = braSpace.permutationMatrix(sw.labels[q], true);
      Mk[(size_t)q] = ketSpace.permutationMatrix(sw.labels[q], true);
    }
    const double factorial2 = (double)(nperm * nperm);
    for (int qa = 0; qa < nperm; ++qa)
      for (int qb = 0; qb < nperm; ++qb)
        for (int k = 0; k < npair; ++k) {
          const double spatial =
              sepOrbital(3, BbraRot[(size_t)qa * bra.shapes].data(),
                         BketRot[(size_t)qb * ket.shapes].data(),
                         uRot[(size_t)qb * ket.shapes].data(), k, sc) /
              factorial2;
          // Mqa^T * SPair * Mqb.
          for (int a = 0; a < dimB; ++a)
            for (int b = 0; b < dimK; ++b) {
              Complex sum(0.0, 0.0);
              for (int r = 0; r < dimB; ++r)
                for (int c = 0; c < dimK; ++c)
                  sum += Mb[(size_t)qa][(size_t)r * dimB + a] *
                         SPair[(size_t)k][(size_t)r * dimK + c] *
                         Complex(Mk[(size_t)qb][(size_t)c * dimK + b], 0.0);
              two[(size_t)a * cols + b] += spatial * sum;
            }
        }
    std::vector<double> twoReal(two.size());
    for (size_t z = 0; z < two.size(); ++z)
      twoReal[z] = two[z].real();
    const double err = relDiffD(one, twoReal);
    std::printf("  A=3 one-sided vs two-sided separable: rel %.3e\n", err);
    CHECK(err < 1e-8);
  }

  // 6. Blocks adapter: explicitTensorApply through blockMatrix equals
  //    C_B^T M C_K and the reverse adjoint matches transposeBlock.
  {
    const size_t nn = (size_t)np * np;
    NNTable table;
    table.p = g.p;
    table.w = g.w;
    table.sd.assign(nn, 0.0);
    table.ds.assign(nn, 0.0);
    for (int a = 0; a < np; ++a)
      for (int b = 0; b < np; ++b) {
        const double pp = g.p[a], p = g.p[b];
        table.sd[(size_t)a * np + b] =
            std::exp(-0.25 * (pp * pp + p * p)) * (1.0 + 0.2 * pp * p);
      }
    const Basis bra =
        makeBasis(3, {{1.1, 0.4, 0.4, 0.9}, {0.7, -0.25, -0.25, 1.3}},
                  {0.0, 0.0, 0.0, 0.0});
    const Basis ket =
        makeBasis(3, {{0.9, 0.25, 0.25, 1.1}, {1.2, -0.15, -0.15, 0.7}},
                  {1.0, 0.0, 0.6, 0.8});
    const std::vector<ExplicitTensorTerm> terms = {
        {&table.sd, 0, 2, 1, 1, 0, 1.0, &table}};
    const ExplicitTensorKernel kernel =
        buildExplicitTensorKernel(3, bra, ket, table, terms);
    const SpinIsospinSpace braSpace = spinIsospinSpace(3, 1, 1);
    const SpinIsospinSpace ketSpace = spinIsospinSpace(3, 3, 1, 1, 1);
    const MetricMap map0 = explicitSectorMap(3, bra, 1, 1, 1e-8, 0);
    const MetricMap map2 = explicitSectorMap(3, ket, 3, 1, 1e-8, 2);
    const int N0 = braSpace.dim * bra.shapes;
    const int N2 = ketSpace.dim * ket.shapes;
    for (int comp : {0, 2}) {
      const std::vector<double> M =
          explicitTensorPrimitive(kernel, bra, braSpace, ket, ketSpace, comp);
      CHECK((int)M.size() == N0 * N2);
      const PrimitiveApply apply =
          explicitTensorApply(kernel, bra, braSpace, ket, ketSpace, comp);
      const BlockMatrix block = blockMatrix(map0, map2, apply);
      CHECK(block.rows == map0.rank && block.cols == map2.rank);
      double err = 0.0, scale = 0.0;
      for (int r = 0; r < map0.rank; ++r)
        for (int c = 0; c < map2.rank; ++c) {
          double v = 0.0;
          for (int a = 0; a < N0; ++a)
            for (int b = 0; b < N2; ++b)
              v += map0.C[(size_t)a * map0.rank + r] * M[(size_t)a * N2 + b] *
                   map2.C[(size_t)b * map2.rank + c];
          scale = std::max(scale, std::fabs(v));
          err = std::max(err, std::fabs(block.at(r, c) - v));
        }
      CHECK(err <= 1e-9 * std::max(scale, 1e-30));
      PrimitiveApply applyT = [&](const std::vector<double> &c) {
        std::vector<double> out((size_t)N2, 0.0);
        for (int r = 0; r < N0; ++r)
          for (int col = 0; col < N2; ++col)
            out[(size_t)col] += M[(size_t)r * N2 + col] * c[(size_t)r];
        return out;
      };
      const BlockMatrix blockT = blockMatrix(map2, map0, applyT);
      const BlockMatrix adj = transposeBlock(block);
      CHECK(blockT.rows == adj.rows && blockT.cols == adj.cols);
      CHECK(relDiffD(blockT.data, adj.data) < 1e-10);
      if (comp == 0) {
        double bmax = 0.0;
        for (double v : block.data)
          bmax = std::max(bmax, std::fabs(v));
        std::printf("  Blocks: rank %d x %d, C^T M C err %.3e (scale %.3e), "
                    "transpose ok\n",
                    map0.rank, map2.rank, err, scale);
        CHECK(bmax > 1e-6);
      }
    }
  }

  // 7. Selection rules: s=0 and scalar l=l'=0 terms vanish; P-wave and
  //    high-l (3D3-3G3) tensor blocks are nonzero.
  {
    const size_t nn = (size_t)np * np;
    NNTable table;
    table.p = g.p;
    table.w = g.w;
    table.s1s0.assign(nn, 1.0);
    table.s3s1.assign(nn, 1.0);
    const std::vector<double> pwBlock(nn, 1.0);
    const Basis bra = makeBasis(3, {{0.9, 0.25, 0.25, 1.1}}, {0.0, 0.0});
    const Basis ket = makeBasis(3, {{1.2, -0.15, -0.15, 0.7}}, {0.8, 0.4});
    const ExplicitTensorKernel kS0 = buildExplicitTensorKernel(
        3, bra, ket, table, {{&table.s1s0, 0, 0, 0, 0, 1, 1.0, &table}});
    const ExplicitTensorKernel kSS = buildExplicitTensorKernel(
        3, bra, ket, table, {{&table.s3s1, 0, 0, 1, 1, 0, 1.0, &table}});
    const ExplicitTensorKernel kP1 = buildExplicitTensorKernel(
        3, bra, ket, table, {{&pwBlock, 1, 1, 1, 1, 1, 1.0, &table}});
    const ExplicitTensorKernel kP0 = buildExplicitTensorKernel(
        3, bra, ket, table, {{&pwBlock, 1, 1, 1, 0, 1, 1.0, &table}});
    const ExplicitTensorKernel kG3 = buildExplicitTensorKernel(
        3, bra, ket, table, {{&pwBlock, 2, 4, 1, 3, 0, 1.0, &table}});
    std::printf("  selection: |SS| %.2e |P0| %.2e |P1| %.2e |D3G3| %.2e\n",
                maxAbsD(kSS.orbital), maxAbsD(kP0.orbital),
                maxAbsD(kP1.orbital), maxAbsD(kG3.orbital));
    CHECK(maxAbsD(kS0.orbital) < 1e-14);
    CHECK(maxAbsD(kSS.orbital) < 1e-14);
    CHECK(maxAbsD(kP0.orbital) > 1e-6);
    CHECK(maxAbsD(kP1.orbital) > 1e-6);
    CHECK(maxAbsD(kG3.orbital) > 1e-6);
  }

  // 8. Physics exit: second-order tensor energy of the triton and alpha
  //    from the analytic P5 tensor OPE + S-D contact, MMWLY W2 smoke, and
  //    direct diagonalization at small coupling (lambda^2 scaling).
  {
    const double trap = 20.0, tol = 1e-8;
    const EftRegulator reg{600.0, 2, 197.3269804};
    const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
    const NNTable ope =
        eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Tensor, 12);
    EftContactCoefficients cc;
    cc.c2sdMevFm5 = 0.5;
    const NNTable contact = eftContactTable(grid, cc, reg);
    const std::vector<ExplicitTensorTerm> analyticTerms = {
        {&ope.sd, 0, 2, 1, 1, 0, 1.0, &ope},
        {&ope.ds, 2, 0, 1, 1, 0, 1.0, &ope},
        {&ope.d3d1, 2, 2, 1, 1, 0, 1.0, &ope},
        {&contact.sd, 0, 2, 1, 1, 0, 1.0, &contact},
        {&contact.ds, 2, 0, 1, 1, 0, 1.0, &contact}};
    const std::vector<std::vector<double>> W3 = {{1.1, 0.4, 0.4, 0.9},
                                                 {0.7, -0.25, -0.25, 1.3}};
    const std::vector<std::vector<double>> W4 = {
        {0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8},
        {0.6, -0.15, 0.05, -0.15, 1.3, 0.1, 0.05, 0.1, 1.0}};
    const Basis tri0 = makeBasis(3, W3, {0, 0, 0, 0});
    const Basis tri2 = makeBasis(3, W3, {1.0, 0.0, 0.6, 0.8});
    const Basis alp0 = makeBasis(4, W4, {0, 0, 0, 0, 0, 0});
    const Basis alp2 = makeBasis(4, W4, {1, 0, 0, 0, 1, 0});
    const PhysicsResult tri =
        computePhysicsE2(3, tri0, tri2, ope, analyticTerms, trap, tol);
    const PhysicsResult alp =
        computePhysicsE2(4, alp0, alp2, ope, analyticTerms, trap, tol);
    std::printf(
        "  analytic P5 tensor: triton E0 %.6f MeV, E2 %.6f MeV; alpha E0 "
        "%.6f MeV, E2 %.6f MeV\n",
        tri.e0, tri.e2, alp.e0, alp.e2);
    CHECK(std::isfinite(tri.e0) && std::isfinite(tri.e2));
    CHECK(std::isfinite(alp.e0) && std::isfinite(alp.e2));
    CHECK(tri.e2 < 0.0 && alp.e2 < 0.0);
    // S'=1/2 triton and S'=0 alpha channels are rank-2 forbidden.
    std::printf("  forbidden-channel E2: triton %.2e, alpha %.2e\n",
                tri.e2Forbidden, alp.e2Forbidden);
    CHECK(std::fabs(tri.e2Forbidden) < 1e-10);
    CHECK(std::fabs(alp.e2Forbidden) < 1e-10);
    // Direct diagonalization at lambda = 0.02 and 0.01.
    const double lam1 = 0.02, lam2 = 0.01;
    for (const PhysicsResult *res : {&tri, &alp}) {
      const double e1 = directLowest(*res, lam1);
      const double e2 = directLowest(*res, lam2);
      const double d1 = (e1 - res->e0) / (lam1 * lam1);
      const double d2 = (e2 - res->e0) / (lam2 * lam2);
      const double err1 = std::fabs(d1 - res->e2);
      const double err2 = std::fabs(d2 - res->e2);
      std::printf("  direct diag: E2 %.6f, lambda=0.02 -> %.6f (err %.2e), "
                  "lambda=0.01 -> %.6f (err %.2e)\n",
                  res->e2, d1, err1, d2, err2);
      CHECK(err2 < 5e-3 * std::fabs(res->e2) + 1e-8);
      CHECK(err2 < 0.5 * err1 + 1e-9);
    }
    // MMWLY W2 producer smoke.
    const std::string path = (std::filesystem::path(GAUSSCODE_SOURCE_DIR) /
                              "cpp/tests/fixtures/nn/mmwly_600_w2.txt")
                                 .string();
    const NNTable w2 = readNNTable(path);
    const std::vector<ExplicitTensorTerm> w2Terms = {
        {&w2.sd, 0, 2, 1, 1, 0, 1.0, &w2},
        {&w2.ds, 2, 0, 1, 1, 0, 1.0, &w2},
        {&w2.d3d1, 2, 2, 1, 1, 0, 1.0, &w2}};
    const PhysicsResult triN =
        computePhysicsE2(3, tri0, tri2, w2, w2Terms, trap, tol);
    const PhysicsResult alpN =
        computePhysicsE2(4, alp0, alp2, w2, w2Terms, trap, tol);
    std::printf("  MMWLY W2 producer: triton E2 %.6f MeV, alpha E2 %.6f MeV\n",
                triN.e2, alpN.e2);
    CHECK(std::isfinite(triN.e2) && std::isfinite(alpN.e2));
    CHECK(triN.e2 < 0.0 && alpN.e2 < 0.0);
  }
  return gausscode_test::finish("TestExplicitTensor");
}
