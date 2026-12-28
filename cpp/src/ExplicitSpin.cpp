// P4b-3: explicit A=3,4 spin-isospin sector matrices (L=0 scalar and L=2
// quadratic global-vector primitives), cross-sector spin-isospin blocks and
// the rectangular L=0 <-> L=2 orbital transition kernel. The spatial
// Gaussian factors use the same pair and permutation kernels as
// SpinLocal.cpp for L=0 and the Wick moments of Orbital.cpp for L=2; the
// internal algebra is taken from SpinIsospinSpace at arbitrary total S,T.
#include "gausscode/ExplicitSpin.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <tuple>

#include <lapacke.h>

#include "gausscode/ExplicitMomentum.h"
#include "gausscode/Geometry.h"
#include "gausscode/Internal.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Observables.h"
#include "gausscode/Orbital.h"
#include "gausscode/Projector.h"
#include "gausscode/Solver.h"
#include "gausscode/SpinLocal.h"

namespace gausscode {

namespace {

using MatrixD = std::vector<double>;

#ifdef _OPENMP
// Small explicit-sector bases are faster serially; use one universal shape
// threshold for the H0 separable-pair and many-body assembly loops.
constexpr int kParallelMinShapes = 16;
#endif

MatrixD identityMatrix(int n) {
  MatrixD out((size_t)n * n, 0.0);
  for (int i = 0; i < n; ++i)
    out[(size_t)i * n + i] = 1.0;
  return out;
}

MatrixD multiply(const MatrixD &a, const MatrixD &b, int n) {
  MatrixD out((size_t)n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int k = 0; k < n; ++k)
      for (int j = 0; j < n; ++j)
        out[(size_t)i * n + j] += a[(size_t)i * n + k] * b[(size_t)k * n + j];
  return out;
}

double dot(const std::vector<double> &a, const std::vector<double> &b) {
  double s = 0.0;
  for (size_t i = 0; i < a.size(); ++i)
    s += a[i] * b[i];
  return s;
}

int swapBits(int word, int i, int j) {
  const int bi = (word >> i) & 1;
  const int bj = (word >> j) & 1;
  if (bi == bj)
    return word;
  return word ^ (1 << i) ^ (1 << j);
}

// Apply the pair projector (spin s, isospin t) to a full spin x isospin
// vector of length wordCount^2.
std::vector<double> pairProjectorAction(const std::vector<double> &v,
                                        int wordCount, int i, int j, int s,
                                        int t) {
  const double signS = (s == 1) ? 1.0 : -1.0;
  const double signT = (t == 1) ? 1.0 : -1.0;
  std::vector<double> out(v.size(), 0.0);
  for (int sw = 0; sw < wordCount; ++sw)
    for (int iw = 0; iw < wordCount; ++iw) {
      const size_t idx = (size_t)sw * wordCount + iw;
      const double a = v[idx];
      if (a == 0.0)
        continue;
      const size_t sp = (size_t)swapBits(sw, i, j) * wordCount + iw;
      const size_t is = (size_t)sw * wordCount + swapBits(iw, i, j);
      const size_t both =
          (size_t)swapBits(sw, i, j) * wordCount + swapBits(iw, i, j);
      out[idx] += 0.25 * a;
      out[is] += 0.25 * signT * a;
      out[sp] += 0.25 * signS * a;
      out[both] += 0.25 * signS * signT * a;
    }
  return out;
}

std::vector<double> parityPermutationAction(const std::vector<double> &v,
                                            int wordCount, int particles,
                                            const std::vector<int> &p,
                                            bool signedAction) {
  int inversions = 0;
  for (int a = 0; a < particles; ++a)
    for (int b = a + 1; b < particles; ++b)
      if (p[a] > p[b])
        ++inversions;
  const double sign = (signedAction && (inversions % 2)) ? -1.0 : 1.0;
  std::vector<double> out(v.size(), 0.0);
  for (int sw = 0; sw < wordCount; ++sw)
    for (int iw = 0; iw < wordCount; ++iw) {
      int swNew = 0, iwNew = 0;
      for (int i = 0; i < particles; ++i) {
        swNew |= ((sw >> i) & 1) << p[i];
        iwNew |= ((iw >> i) & 1) << p[i];
      }
      out[(size_t)swNew * wordCount + iwNew] =
          sign * v[(size_t)sw * wordCount + iw];
    }
  return out;
}

template <typename Action>
std::vector<double> crossBlock(const SpinIsospinSpace &bra,
                               const SpinIsospinSpace &ket, Action action) {
  if (bra.particles != ket.particles)
    throw std::invalid_argument("spinIsospin block: particles do not match");
  if (bra.wordCount != ket.wordCount)
    throw std::invalid_argument("spinIsospin block: word count mismatch");
  std::vector<double> out((size_t)bra.dim * ket.dim, 0.0);
  for (int b = 0; b < ket.dim; ++b) {
    const std::vector<double> moved = action(ket.basis[b]);
    for (int a = 0; a < bra.dim; ++a)
      out[(size_t)a * ket.dim + b] = dot(bra.basis[a], moved);
  }
  return out;
}

// Spatial rotation O_q of permutation lab: O = J P J^T (CG_FewBody
// [eq:permutation-action]); the ket width is stored as O B O^T and the
// global vector as O u (consistent with the internal action of lab).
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

// Per-shape L=2 unit normalization F_k = det(2B_k)^{3/4} sqrt(4 pi/15)/q_k
// with q_k = u_k^T (2B_k)^{-1} u_k, since <Y_20(u)^2> = 15 q^2/(4 pi)
// (CG_FewBody [eq:primitive-norm], [eq:quadratic-ops]).
std::vector<double> l2ShapeNormalization(const Basis &basis, int d, int n) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  const double harmonicNorm = std::sqrt(4.0 * kPi / 15.0);
  std::vector<double> scale(n, 1.0);
  for (int k = 0; k < n; ++k) {
    const double *B = &basis.widths[(size_t)k * d * d];
    const double *u = &basis.directions[(size_t)k * d];
    // Validate a finite symmetric positive-definite width by Sylvester's
    // criterion (leading principal minors) before inverting it.
    double scaleB = 0.0;
    for (int idx = 0; idx < d * d; ++idx) {
      if (!std::isfinite(B[idx]))
        throw std::invalid_argument(
            "L=2 explicit sector requires finite widths");
      scaleB = std::max(scaleB, std::fabs(B[idx]));
    }
    for (int a = 0; a < d; ++a)
      for (int b = a + 1; b < d; ++b)
        if (std::fabs(B[a * d + b] - B[b * d + a]) > 1e-12 * scaleB)
          throw std::invalid_argument(
              "L=2 explicit sector requires symmetric widths");
    bool spd = B[0] > 0.0;
    if (d >= 2)
      spd = spd && (B[0] * B[d + 1] - B[1] * B[d]) > 0.0;
    if (d >= 3) {
      const double det3 = B[0] * (B[4] * B[8] - B[5] * B[7]) -
                          B[1] * (B[3] * B[8] - B[5] * B[6]) +
                          B[2] * (B[3] * B[7] - B[4] * B[6]);
      spd = spd && det3 > 0.0;
    }
    if (!spd)
      throw std::invalid_argument(
          "L=2 explicit sector requires positive-definite widths");
    for (int a = 0; a < d; ++a)
      if (!std::isfinite(u[a]))
        throw std::invalid_argument(
            "L=2 explicit sector requires finite directions");
    double invB[9];
    inverseDeterminant(B, d, invB);
    double q = 0.0;
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b)
        q += 0.5 * u[a] * invB[a * d + b] * u[b];
    if (!(std::isfinite(q) && q > 0.0))
      throw std::invalid_argument(
          "L=2 explicit sector requires nonzero global vectors (directions)");
    scale[k] = harmonicNorm / q;
  }
  return scale;
}

// Per-shape L=1 unit normalization sqrt(4 pi/3)/sqrt(q_k) with
// q_k = u_k^T (2B_k)^{-1} u_k, since <(u^T X)_a^2> = q_k/(4 pi/3).
std::vector<double> l1ShapeNormalization(const Basis &basis, int d, int n) {
  constexpr double kPi = 3.14159265358979323846264338327950288;
  const double harmonicNorm = std::sqrt(4.0 * kPi / 3.0);
  std::vector<double> scale(n, 1.0);
  for (int k = 0; k < n; ++k) {
    const double *B = &basis.widths[(size_t)k * d * d];
    const double *u = &basis.directions[(size_t)k * d];
    double scaleB = 0.0;
    for (int idx = 0; idx < d * d; ++idx) {
      if (!std::isfinite(B[idx]))
        throw std::invalid_argument(
            "L=1 explicit sector requires finite widths");
      scaleB = std::max(scaleB, std::fabs(B[idx]));
    }
    for (int a = 0; a < d; ++a)
      for (int b = a + 1; b < d; ++b)
        if (std::fabs(B[a * d + b] - B[b * d + a]) > 1e-12 * scaleB)
          throw std::invalid_argument(
              "L=1 explicit sector requires symmetric widths");
    bool spd = B[0] > 0.0;
    if (d >= 2)
      spd = spd && (B[0] * B[d + 1] - B[1] * B[d]) > 0.0;
    if (d >= 3) {
      const double det3 = B[0] * (B[4] * B[8] - B[5] * B[7]) -
                          B[1] * (B[3] * B[8] - B[5] * B[6]) +
                          B[2] * (B[3] * B[7] - B[4] * B[6]);
      spd = spd && det3 > 0.0;
    }
    if (!spd)
      throw std::invalid_argument(
          "L=1 explicit sector requires positive-definite widths");
    for (int a = 0; a < d; ++a)
      if (!std::isfinite(u[a]))
        throw std::invalid_argument(
            "L=1 explicit sector requires finite directions");
    double invB[9];
    inverseDeterminant(B, d, invB);
    double q = 0.0;
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b)
        q += 0.5 * u[a] * invB[a * d + b] * u[b];
    if (!(std::isfinite(q) && q > 0.0))
      throw std::invalid_argument(
          "L=1 explicit sector requires nonzero global vectors (directions)");
    scale[k] = harmonicNorm / std::sqrt(q);
  }
  return scale;
}

// P6c-2b: pair-frame blocks of a width matrix B (row-major d x d): a =
// (F B F^T)_{pair,pair}, b = spectator-pair column, C = spectator block;
// and pair-frame components of a direction vector u (uz spectators, us
// pair). F is the orthogonal Geometry pair frame (last row = pair
// direction).
void pairFrameBlocks(const double *B, const double *F, int d, double &a,
                     double *b, double *C) {
  const int dm = d - 1;
  double Bf[25] = {};
  for (int r = 0; r < d; ++r)
    for (int c = 0; c < d; ++c) {
      double sum = 0.0;
      for (int p = 0; p < d; ++p)
        for (int q = 0; q < d; ++q)
          sum += F[r * d + p] * B[p * d + q] * F[c * d + q];
      Bf[r * d + c] = sum;
    }
  a = Bf[(d - 1) * d + (d - 1)];
  for (int r = 0; r < dm; ++r)
    b[r] = Bf[r * d + (d - 1)];
  for (int r = 0; r < dm; ++r)
    for (int c = 0; c < dm; ++c)
      C[r * dm + c] = Bf[r * d + c];
}

void pairFrameDirection(const double *u, const double *F, int d, double *uz,
                        double &us) {
  double uf[5] = {};
  for (int r = 0; r < d; ++r) {
    double sum = 0.0;
    for (int p = 0; p < d; ++p)
      sum += F[r * d + p] * u[p];
    uf[r] = sum;
  }
  us = uf[d - 1];
  for (int r = 0; r < d - 1; ++r)
    uz[r] = uf[r];
}

// Spatial factor (without the primitive normalization pref and shape
// scale) of one normalized separable pair projector
// (kappa/pi)^{3/4} exp(-kappa (n.X)^2/2) between primitives (Ba, ua) and
// (Bb, ub) for pair k, orbitalL 0, 1 or 2 (L=2 traceless w = Y_20,
// w2 = tr(w^2)). Derived from the (U,L) block algebra of [eq:pair] in the
// pair frame: for L=0 it equals reducedElement (f_a f_b
// det(S_a+S_b)^(-3/2)); for L=1 the linear Wick bracket is
// E_Z = v_a^T N^-1 v_b; for L=2 the quadratic bracket is
// E_Z = 2 w2 (v_a^T N^-1 v_b)^2.
double separablePairSpatial(const double *Ba, const double *ua,
                            const double *Bb, const double *ub, const double *F,
                            int d, double kappa, int orbitalL, double w2,
                            double *s2Out = nullptr) {
  double a = 0.0, aa = 0.0;
  double b[5] = {}, bb[5] = {}, C[25] = {}, CC[25] = {};
  pairFrameBlocks(Ba, F, d, a, b, C);
  pairFrameBlocks(Bb, F, d, aa, bb, CC);
  double uza[5] = {}, uzb[5] = {};
  double usa = 0.0, usb = 0.0;
  pairFrameDirection(ua, F, d, uza, usa);
  pairFrameDirection(ub, F, d, uzb, usb);
  const int dm = d - 1;
  const double Qa = a + kappa;
  const double Qb = aa + kappa;
  double Cra[25] = {}, Crb[25] = {};
  double va[5] = {}, vb[5] = {};
  for (int r = 0; r < dm; ++r)
    for (int c = 0; c < dm; ++c) {
      Cra[r * dm + c] = C[r * dm + c] - b[r] * b[c] / Qa;
      Crb[r * dm + c] = CC[r * dm + c] - bb[r] * bb[c] / Qb;
    }
  for (int r = 0; r < dm; ++r) {
    va[r] = uza[r] - (usa / Qa) * b[r];
    vb[r] = uzb[r] - (usb / Qb) * bb[r];
  }
  double N[25] = {};
  for (int r = 0; r < dm; ++r)
    for (int c = 0; c < dm; ++c)
      N[r * dm + c] = Cra[r * dm + c] + Crb[r * dm + c];
  const double detN = dm > 0 ? symmetricDeterminant(N, dm) : 1.0;
  const double pref = std::pow(2.0 * kappa, 1.5) * std::pow(Qa, -1.5) *
                      std::pow(Qb, -1.5) * std::pow(detN, -1.5);
  if (orbitalL == 0) {
    if (s2Out != nullptr) {
      // CG_FewBody [eq:coord-ct-scalar-elements],
      // [eq:coord-ct-width-derivative] at L=0: tr(N^-1 dN) reduces to the
      // two rank-one contractions b^T N^-1 b / Q^2.
      double traceTerm = 0.0;
      if (dm > 0) {
        double xb[5] = {}, xbb[5] = {};
        solveSymmetric(N, dm, b, xb);
        solveSymmetric(N, dm, bb, xbb);
        double qb = 0.0, qbb = 0.0;
        for (int r = 0; r < dm; ++r) {
          qb += b[r] * xb[r];
          qbb += bb[r] * xbb[r];
        }
        traceTerm = qb / (Qa * Qa) + qbb / (Qb * Qb);
      }
      const double dlogPref =
          1.5 / kappa - 1.5 / Qa - 1.5 / Qb - 1.5 * traceTerm;
      *s2Out = pref * (kappa * kappa * dlogPref + 1.5 * kappa);
    }
    return pref;
  }
  if (orbitalL != 1 && orbitalL != 2)
    throw std::invalid_argument(
        "separablePairSpatial: orbitalL must be 0, 1 or 2");
  if (dm == 0) {
    if (s2Out != nullptr)
      *s2Out = 0.0;
    return 0.0;
  }
  double x[5] = {};
  solveSymmetric(N, dm, vb, x);
  double val = 0.0;
  for (int r = 0; r < dm; ++r)
    val += va[r] * x[r];
  // CG_FewBody [eq:coord-ct-a5p-derivative],
  // [eq:coord-ct-width-derivative]: differentiate the full linear or
  // quadratic Wick expression, including N^-1, v_a and v_b.
  double dlogPref = 0.0, dval = 0.0;
  if (s2Out != nullptr) {
    double dN[25] = {};
    for (int r = 0; r < dm; ++r)
      for (int c = 0; c < dm; ++c)
        dN[r * dm + c] = b[r] * b[c] / (Qa * Qa) + bb[r] * bb[c] / (Qb * Qb);
    double dva[5] = {}, dvb[5] = {};
    for (int r = 0; r < dm; ++r) {
      dva[r] = (usa / (Qa * Qa)) * b[r];
      dvb[r] = (usb / (Qb * Qb)) * bb[r];
    }
    double dNx[5] = {};
    for (int r = 0; r < dm; ++r)
      for (int c = 0; c < dm; ++c)
        dNx[r] += dN[r * dm + c] * x[c];
    double rhs[5] = {}, y[5] = {};
    for (int r = 0; r < dm; ++r)
      rhs[r] = dvb[r] - dNx[r];
    solveSymmetric(N, dm, rhs, y);
    for (int r = 0; r < dm; ++r)
      dval += dva[r] * x[r] + va[r] * y[r];
    double xb[5] = {}, xbb[5] = {};
    solveSymmetric(N, dm, b, xb);
    solveSymmetric(N, dm, bb, xbb);
    double qb = 0.0, qbb = 0.0;
    for (int r = 0; r < dm; ++r) {
      qb += b[r] * xb[r];
      qbb += bb[r] * xbb[r];
    }
    const double traceTerm = qb / (Qa * Qa) + qbb / (Qb * Qb);
    dlogPref = 1.5 / kappa - 1.5 / Qa - 1.5 / Qb - 1.5 * traceTerm;
  }
  if (orbitalL == 1) {
    // Match the 3/(4 pi) harmonic factor of Orbital.cpp [eq:linear] for
    // normalized linear primitives.
    constexpr double kPi = 3.14159265358979323846264338327950288;
    const double factor = 3.0 / (4.0 * kPi);
    const double s0 = factor * pref * val;
    if (s2Out != nullptr) {
      const double dSpatial = factor * pref * (dlogPref * val + dval);
      *s2Out = kappa * kappa * dSpatial + 1.5 * kappa * s0;
    }
    return s0;
  }
  const double factor = 2.0 * w2;
  const double s0 = factor * pref * val * val;
  if (s2Out != nullptr) {
    const double dSpatial =
        factor * pref * (dlogPref * val * val + 2.0 * val * dval);
    *s2Out = kappa * kappa * dSpatial + 1.5 * kappa * s0;
  }
  return s0;
}

// Spatial factor of a scalar separable b-body subset projector
// (internal frame U d x r, spectator frame L d x s) between two L=1
// linear or L=2 quadratic primitives with direction vectors ua, ub;
// normalized-primitive prefactor removed (spatial = element /
// (det(2B_a)det(2B_b))^(3/4) / shapeScale) [eq:quadratic-pair-element].
// L=1 returns the linear spectator Wick bracket; L=2 multiplies by
// 2 w2 val^2. Both vanish when s = 0 (b = A).
double separableSubsetSpatial(const double *Ba, const double *ua,
                              const double *Bb, const double *ub, int d, int r,
                              int s, const double *U, const double *L,
                              double kappa, int orbitalL, double w2) {
  if (s == 0)
    return 0.0;
  if (orbitalL != 1 && orbitalL != 2)
    throw std::invalid_argument(
        "separableSubsetSpatial: orbitalL must be 1 or 2");
  auto side = [&](const double *B, const double *u, double &detQ, double *Cr,
                  double *v) {
    double A[16] = {}, E[16] = {}, G[16] = {};
    for (int x = 0; x < r; ++x)
      for (int y = 0; y < r; ++y) {
        double sum = 0.0;
        for (int p = 0; p < d; ++p)
          for (int q = 0; q < d; ++q)
            sum += U[p * r + x] * B[p * d + q] * U[q * r + y];
        A[x * r + y] = sum;
      }
    for (int x = 0; x < r; ++x)
      for (int y = 0; y < s; ++y) {
        double sum = 0.0;
        for (int p = 0; p < d; ++p)
          for (int q = 0; q < d; ++q)
            sum += U[p * r + x] * B[p * d + q] * L[q * s + y];
        E[x * s + y] = sum;
      }
    for (int x = 0; x < s; ++x)
      for (int y = 0; y < s; ++y) {
        double sum = 0.0;
        for (int p = 0; p < d; ++p)
          for (int q = 0; q < d; ++q)
            sum += L[p * s + x] * B[p * d + q] * L[q * s + y];
        G[x * s + y] = sum;
      }
    double Q[16] = {};
    for (int x = 0; x < r; ++x)
      for (int y = 0; y < r; ++y)
        Q[x * r + y] = A[x * r + y] + (x == y ? kappa : 0.0);
    detQ = symmetricDeterminant(Q, r);
    double T[16] = {};
    for (int col = 0; col < s; ++col) {
      double e[4] = {}, t[4] = {};
      for (int x = 0; x < r; ++x)
        e[x] = E[x * s + col];
      solveSymmetric(Q, r, e, t);
      for (int x = 0; x < r; ++x)
        T[x * s + col] = t[x];
    }
    for (int x = 0; x < s; ++x)
      for (int y = 0; y < s; ++y) {
        double sum = G[x * s + y];
        for (int p = 0; p < r; ++p)
          sum -= E[p * s + x] * T[p * s + y];
        Cr[x * s + y] = sum;
      }
    double uY[4] = {}, uL[4] = {};
    for (int x = 0; x < r; ++x) {
      double sum = 0.0;
      for (int p = 0; p < d; ++p)
        sum += U[p * r + x] * u[p];
      uY[x] = sum;
    }
    for (int x = 0; x < s; ++x) {
      double sum = 0.0;
      for (int p = 0; p < d; ++p)
        sum += L[p * s + x] * u[p];
      uL[x] = sum;
    }
    for (int y = 0; y < s; ++y) {
      double sum = uL[y];
      for (int x = 0; x < r; ++x)
        sum -= T[x * s + y] * uY[x];
      v[y] = sum;
    }
  };
  double detQa = 0.0, detQb = 0.0;
  double Cra[16] = {}, Crb[16] = {}, va[4] = {}, vb[4] = {};
  side(Ba, ua, detQa, Cra, va);
  side(Bb, ub, detQb, Crb, vb);
  double N[16] = {};
  for (int x = 0; x < s; ++x)
    for (int y = 0; y < s; ++y)
      N[x * s + y] = Cra[x * s + y] + Crb[x * s + y];
  const double detN = symmetricDeterminant(N, s);
  double sol[4] = {};
  solveSymmetric(N, s, vb, sol);
  double val = 0.0;
  for (int a = 0; a < s; ++a)
    val += va[a] * sol[a];
  const double base = std::pow(2.0 * kappa, 1.5 * r) * std::pow(detQa, -1.5) *
                      std::pow(detQb, -1.5) * std::pow(detN, -1.5);
  if (orbitalL == 1) {
    // Match the 3/(4 pi) harmonic factor of Orbital.cpp [eq:linear] for
    // normalized linear primitives.
    constexpr double kPi = 3.14159265358979323846264338327950288;
    return base * val * (3.0 / (4.0 * kPi));
  }
  return base * 2.0 * w2 * val * val;
}

// Common geometry / permutation / rotation / prefactor setup for the
// P6c-2b separable operators. Returns the rotated ket widths/directions,
// permutation matrices and shape scales; all in the explicit-sector
// normalized-primitive convention of buildExplicitSectorMatrices.
struct SeparableSetup {
  int A{0}, d{0}, n{0}, dim{0}, N{0}, nperm{0}, npair{0};
  bool linear{false};
  bool quadratic{false};
  std::vector<double> dets, shapeScale;
  std::vector<double> rotated, rotatedU;
  std::vector<MatrixD> permBlocks;
  std::vector<std::vector<MatrixD>> pairBlocks; // [s*2+t][q][k]
};

std::shared_ptr<const SeparableSetup>
prepareSeparableSetup(int particles, const Basis &basis, int twoS, int twoT,
                      int orbitalL, bool withPairBlocks) {
  if (particles < 2 || particles > 4)
    throw std::invalid_argument("explicit sector matrices support A=2..4");
  if (particles == 2 && orbitalL != 0)
    throw std::invalid_argument(
        "A=2 explicit channel path supports L=0 only in the first cut");
  if (orbitalL != 0 && orbitalL != 1 && orbitalL != 2)
    throw std::invalid_argument(
        "explicit sector matrices support L=0, L=1 and L=2");
  const int A = particles, d = A - 1, n = basis.shapes;
  if (basis.particles != A || basis.dim != d ||
      (int)basis.widths.size() != n * d * d || n < 1)
    throw std::invalid_argument(
        "explicit sector matrices: basis arrays do not match shapes");
  if (orbitalL > 0 && (int)basis.directions.size() != n * d)
    throw std::invalid_argument(
        orbitalL == 2
            ? "L=2 explicit sector requires basis directions (global vectors)"
            : "L=1 explicit sector requires basis directions (global vectors)");
  // Shared setup cache: EngineAnalytic reuses the same basis/sector for H0
  // and every W1 pair source. The basis fingerprint keys exact contents; a
  // bounded cache avoids retaining many large test bases.
  using CacheKey = std::tuple<std::uint64_t, int, int, int, bool>;
  struct CacheEntry {
    Basis basis;
    std::shared_ptr<const SeparableSetup> setup;
  };
  const CacheKey cacheKey{basisFingerprint(basis), twoS, twoT, orbitalL,
                          withPairBlocks};
  static std::mutex cacheMutex;
  static std::map<CacheKey, CacheEntry> cache;
  {
    std::lock_guard<std::mutex> lock(cacheMutex);
    auto it = cache.find(cacheKey);
    if (it != cache.end() && sameBasis(it->second.basis, basis))
      return it->second.setup;
  }
  SeparableSetup out;
  out.A = A;
  out.d = d;
  out.n = n;
  out.linear = orbitalL == 1;
  out.quadratic = orbitalL == 2;
  const SpinIsospinSpace sp = spinIsospinSpace(A, twoS, twoT);
  out.dim = sp.dim;
  out.N = out.dim * n;
  const Geometry geo(A);
  const auto &jac = geo.jacobiT();
  const PermutationLabels perms = particlePermutationLabels(A);
  out.nperm = (int)perms.labels.size();
  out.npair = perms.pairs;
  out.dets.resize((size_t)n);
  for (int i = 0; i < n; ++i) {
    double inv[9];
    out.dets[(size_t)i] =
        inverseDeterminant(&basis.widths[(size_t)i * d * d], d, inv);
  }
  out.shapeScale = out.quadratic
                       ? l2ShapeNormalization(basis, d, n)
                       : (out.linear ? l1ShapeNormalization(basis, d, n)
                                     : std::vector<double>(n, 1.0));
  out.rotated.assign((size_t)out.nperm * n * d * d, 0.0);
  out.rotatedU.assign(
      (out.linear || out.quadratic) ? (size_t)out.nperm * n * d : 0, 0.0);
  for (int q = 0; q < out.nperm; ++q) {
    double O[9] = {};
    permutationRotation(jac, perms.labels[(size_t)q], A, d, O);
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
      double *dst = &out.rotated[((size_t)q * n + j) * d * d];
      std::copy_n(R, d * d, dst);
      if (out.linear || out.quadratic) {
        const double *u = &basis.directions[(size_t)j * d];
        double *ud = &out.rotatedU[((size_t)q * n + j) * d];
        for (int a = 0; a < d; ++a) {
          double sum = 0.0;
          for (int b = 0; b < d; ++b)
            sum += O[a * d + b] * u[b];
          ud[a] = sum;
        }
      }
    }
  }
  out.permBlocks.resize((size_t)out.nperm);
  for (int q = 0; q < out.nperm; ++q)
    out.permBlocks[(size_t)q] =
        sp.permutationMatrix(perms.labels[(size_t)q], true);
  // Pair spin-isospin projectors times the signed permutation action, for
  // the (0,1) singlet and (1,0) triplet channels and the scalar identity.
  if (withPairBlocks) {
    out.pairBlocks.resize(4);
    for (int st = 0; st < 4; ++st) {
      const int s = st / 2, t = st % 2;
      out.pairBlocks[(size_t)st].resize((size_t)out.nperm * out.npair);
      std::vector<MatrixD> proj((size_t)out.npair);
      for (int k = 0; k < out.npair; ++k)
        proj[(size_t)k] = sp.pairProjector(k, s, t);
      for (int q = 0; q < out.nperm; ++q)
        for (int k = 0; k < out.npair; ++k)
          out.pairBlocks[(size_t)st][((size_t)q * out.npair + k)] =
              multiply(proj[(size_t)k], out.permBlocks[(size_t)q], out.dim);
    }
  }
  auto shared = std::make_shared<const SeparableSetup>(std::move(out));
  std::lock_guard<std::mutex> lock(cacheMutex);
  auto existing = cache.find(cacheKey);
  if (existing != cache.end()) {
    if (sameBasis(existing->second.basis, basis))
      return existing->second.setup;
  } else if (cache.size() >= 8) {
    cache.erase(cache.begin());
  }
  cache[cacheKey] = CacheEntry{basis, shared};
  return shared;
}

std::vector<double>
separablePairPotentialImpl(const SeparableSetup &st, const Basis &basis,
                           double rangeScaleFm, int orbitalL,
                           const SeparablePairForce &separable) {
  const int A = st.A, d = st.d, n = st.n, dim = st.dim;
  const double r2 = rangeScaleFm * rangeScaleFm;
  const double kappaS =
      4.0 * (separable.singletRangeFm > 0.0
                 ? r2 / (separable.singletRangeFm * separable.singletRangeFm)
                 : 0.0);
  const double kappaT =
      4.0 * (separable.tripletRangeFm > 0.0
                 ? r2 / (separable.tripletRangeFm * separable.tripletRangeFm)
                 : 0.0);
  const CartesianWeight w20 = solidHarmonicWeight(0);
  double w2 = 0.0;
  for (int z = 0; z < 9; ++z)
    w2 += w20[(size_t)z] * w20[(size_t)z];
  const double factorial = A == 2 ? 2.0 : (A == 3 ? 6.0 : 24.0);
  const Geometry geo(A);
  const auto &frames = geo.frames();
  std::vector<double> zero5(5, 0.0);
  std::vector<double> out((size_t)st.N * st.N, 0.0);
  // Each matrix element is written by exactly one shape-row iteration (the
  // diagonal is written twice by the same iteration), so the rows are
  // independent; dynamic scheduling balances the triangular row work.
#pragma omp parallel for schedule(dynamic, 1) if (n >= kParallelMinShapes)
  for (int i = 0; i < n; ++i) {
    const double *Bi = &basis.widths[(size_t)i * d * d];
    const double *ui = (st.linear || st.quadratic)
                           ? &basis.directions[(size_t)i * d]
                           : zero5.data();
    for (int j = 0; j <= i; ++j) {
      const double pref =
          std::pow(std::pow(2.0, d) *
                       std::sqrt(st.dets[(size_t)i] * st.dets[(size_t)j]),
                   1.5) /
          factorial * st.shapeScale[(size_t)i] * st.shapeScale[(size_t)j];
      MatrixD block((size_t)dim * dim, 0.0);
      for (int q = 0; q < st.nperm; ++q) {
        const double *Rq = &st.rotated[((size_t)q * n + j) * d * d];
        const double *uq = (st.linear || st.quadratic)
                               ? &st.rotatedU[((size_t)q * n + j) * d]
                               : zero5.data();
        for (int k = 0; k < st.npair; ++k) {
          const double *F = &frames[(size_t)k * d * d];
          double spS = 0.0;
          if (separable.singletMev != 0.0)
            spS = separablePairSpatial(Bi, ui, Rq, uq, F, d, kappaS, orbitalL,
                                       w2);
          double spT = 0.0;
          if (separable.tripletMev != 0.0)
            spT = (separable.singletMev != 0.0 && kappaT == kappaS)
                      ? spS
                      : separablePairSpatial(Bi, ui, Rq, uq, F, d, kappaT,
                                             orbitalL, w2);
          if (spS != 0.0) {
            const double coeff = separable.singletMev * spS;
            const MatrixD &blk =
                st.pairBlocks[1][((size_t)q * st.npair + k)]; // (s=0,t=1)
            for (int z = 0; z < dim * dim; ++z)
              block[(size_t)z] += coeff * blk[(size_t)z];
          }
          if (spT != 0.0) {
            const double coeff = separable.tripletMev * spT;
            const MatrixD &blk =
                st.pairBlocks[2][((size_t)q * st.npair + k)]; // (s=1,t=0)
            for (int z = 0; z < dim * dim; ++z)
              block[(size_t)z] += coeff * blk[(size_t)z];
          }
        }
      }
      for (int a = 0; a < dim; ++a)
        for (int c = 0; c < dim; ++c) {
          out[(size_t)(dim * i + a) * st.N + (dim * j + c)] =
              pref * block[(size_t)a * dim + c];
          out[(size_t)(dim * j + a) * st.N + (dim * i + c)] =
              pref * block[(size_t)c * dim + a];
        }
    }
  }
#pragma omp parallel for schedule(dynamic, 1) if (n >= kParallelMinShapes)
  for (int r = 0; r < st.N; ++r)
    for (int c = r + 1; c < st.N; ++c) {
      const double v =
          0.5 * (out[(size_t)r * st.N + c] + out[(size_t)c * st.N + r]);
      out[(size_t)r * st.N + c] = v;
      out[(size_t)c * st.N + r] = v;
    }
  return out;
}

} // namespace

std::vector<double> explicitSeparablePairPotential(
    int particles, const Basis &basis, double rangeScaleFm, int twoS, int twoT,
    int orbitalL, const SeparablePairForce &separable) {
  if (!std::isfinite(rangeScaleFm) || !(rangeScaleFm > 0.0))
    throw std::invalid_argument("separable pair force: invalid basis range");
  if (!std::isfinite(separable.singletMev) ||
      !std::isfinite(separable.tripletMev) ||
      !std::isfinite(separable.singletRangeFm) ||
      !std::isfinite(separable.tripletRangeFm))
    throw std::invalid_argument("separable pair force: non-finite parameter");
  if (separable.singletMev != 0.0 && !(separable.singletRangeFm > 0.0))
    throw std::invalid_argument("separable pair force: invalid singlet range");
  if (separable.tripletMev != 0.0 && !(separable.tripletRangeFm > 0.0))
    throw std::invalid_argument("separable pair force: invalid triplet range");
  const auto stPtr =
      prepareSeparableSetup(particles, basis, twoS, twoT, orbitalL, true);
  return separablePairPotentialImpl(*stPtr, basis, rangeScaleFm, orbitalL,
                                    separable);
}

std::vector<double> explicitSectorDerivativePairPotential(
    int particles, const Basis &basis, double rangeScaleFm, int twoS, int twoT,
    int orbitalL, const DerivativePairForce &derivative) {
  validateDerivativePairForce(derivative);
  if (!std::isfinite(rangeScaleFm) || !(rangeScaleFm > 0.0))
    throw std::invalid_argument("derivative pair force: invalid basis range");
  if (orbitalL != 0 && orbitalL != 1 && orbitalL != 2)
    throw std::invalid_argument(
        "explicitSectorDerivativePairPotential supports orbitalL=0, 1 or 2");
  const auto stPtr =
      prepareSeparableSetup(particles, basis, twoS, twoT, orbitalL, true);
  const SeparableSetup &st = *stPtr;
  const int A = st.A, d = st.d, n = st.n, dim = st.dim;
  const double r2 = rangeScaleFm * rangeScaleFm;
  const double kappa = 4.0 * r2 / (derivative.rangeFm * derivative.rangeFm);
  const double factorial = A == 2 ? 2.0 : (A == 3 ? 6.0 : 24.0);
  const CartesianWeight w20 = solidHarmonicWeight(0);
  double w2 = 0.0;
  for (int z = 0; z < 9; ++z)
    w2 += w20[(size_t)z] * w20[(size_t)z];
  const Geometry geo(A);
  const auto &frames = geo.frames();
  std::vector<double> zero5(5, 0.0);
  std::vector<double> out((size_t)st.N * st.N, 0.0);
  // The derivative spatial factor is dimensionless in the X/R basis; the
  // physical S^(2) carries 1/R_ref^2 (CG_FewBody
  // [eq:coord-ct-a5p-derivative], implementation checklist item 3).
  const double invR2 = 1.0 / r2;
#pragma omp parallel for schedule(dynamic, 1) if (n >= kParallelMinShapes)
  for (int i = 0; i < n; ++i) {
    const double *Bi = &basis.widths[(size_t)i * d * d];
    const double *ui =
        orbitalL > 0 ? &basis.directions[(size_t)i * d] : zero5.data();
    for (int j = 0; j <= i; ++j) {
      double pref = std::pow(std::pow(2.0, d) * std::sqrt(st.dets[(size_t)i] *
                                                          st.dets[(size_t)j]),
                             1.5) /
                    factorial;
      if (orbitalL > 0)
        pref *= st.shapeScale[(size_t)i] * st.shapeScale[(size_t)j];
      MatrixD block((size_t)dim * dim, 0.0);
      for (int q = 0; q < st.nperm; ++q) {
        const double *Rq = &st.rotated[((size_t)q * n + j) * d * d];
        const double *uq =
            orbitalL > 0 ? &st.rotatedU[((size_t)q * n + j) * d] : zero5.data();
        for (int k = 0; k < st.npair; ++k) {
          const double *F = &frames[(size_t)k * d * d];
          double sp2 = 0.0;
          (void)separablePairSpatial(Bi, ui, Rq, uq, F, d, kappa, orbitalL, w2,
                                     &sp2);
          const double spatial = sp2 * invR2;
          if (spatial == 0.0)
            continue;
          if (derivative.singletC2MevFm2 != 0.0) {
            const double coeff = derivative.singletC2MevFm2 * spatial;
            const MatrixD &blk = st.pairBlocks[1][((size_t)q * st.npair + k)];
            for (int z = 0; z < dim * dim; ++z)
              block[(size_t)z] += coeff * blk[(size_t)z];
          }
          if (derivative.tripletC2MevFm2 != 0.0) {
            const double coeff = derivative.tripletC2MevFm2 * spatial;
            const MatrixD &blk = st.pairBlocks[2][((size_t)q * st.npair + k)];
            for (int z = 0; z < dim * dim; ++z)
              block[(size_t)z] += coeff * blk[(size_t)z];
          }
        }
      }
      for (int a = 0; a < dim; ++a)
        for (int c = 0; c < dim; ++c) {
          out[(size_t)(dim * i + a) * st.N + (dim * j + c)] =
              pref * block[(size_t)a * dim + c];
          out[(size_t)(dim * j + a) * st.N + (dim * i + c)] =
              pref * block[(size_t)c * dim + a];
        }
    }
  }
#pragma omp parallel for schedule(dynamic, 1) if (n >= kParallelMinShapes)
  for (int r = 0; r < st.N; ++r)
    for (int c = r + 1; c < st.N; ++c) {
      const double v =
          0.5 * (out[(size_t)r * st.N + c] + out[(size_t)c * st.N + r]);
      out[(size_t)r * st.N + c] = v;
      out[(size_t)c * st.N + r] = v;
    }
  return out;
}

// Internal primitive-matrix builder used by the energy-only two-runner path
// to skip unneeded central/spin/rho/proton operator slots; the public
// wrappers below request the full set.
ExplicitSectorMatrices
buildExplicitSectorMatricesImpl(int particles, const Basis &basis, int twoS,
                                int twoT, int orbitalL, int twoMS, int twoMT,
                                bool directProton, bool needCentral,
                                bool needSpin, bool needRho, bool needProton);

namespace {

std::vector<double> manyBodyMatrixImpl(const SeparableSetup &st,
                                       const Basis &basis,
                                       const std::vector<ForceTerm> &terms,
                                       double rangeScaleFm, int orbitalL) {
  if (!(rangeScaleFm > 0.0) || !std::isfinite(rangeScaleFm))
    throw std::invalid_argument(
        "explicitSectorManyBodyOperator: range scale must be positive");
  for (const ForceTerm &term : terms)
    validateForceTerm(term);
  const int A = st.A, d = st.d, n = st.n, dim = st.dim;
  const double r2 = rangeScaleFm * rangeScaleFm;
  const CartesianWeight w20 = solidHarmonicWeight(0);
  double w2 = 0.0;
  for (int z = 0; z < 9; ++z)
    w2 += w20[(size_t)z] * w20[(size_t)z];
  const double factorial = A == 2 ? 2.0 : (A == 3 ? 6.0 : 24.0);
  // Subset frames depend only on (A, bodyRank); build them once per term
  // instead of inside the shape-pair/permutation loops.
  struct TermData {
    SubsetFrames frames;
    double kappa;
    double strength;
  };
  std::vector<TermData> activeTerms;
  activeTerms.reserve(terms.size());
  for (const ForceTerm &term : terms) {
    if (term.bodyRank > A)
      continue;
    activeTerms.push_back(
        {subsetFrames(A, term.bodyRank), term.kappa * r2, term.strengthMev});
  }
  std::vector<double> zero5(5, 0.0);
  std::vector<double> out((size_t)st.N * st.N, 0.0);
  // Same element-ownership and dynamic row scheduling as
  // explicitSeparablePairPotential.
#pragma omp parallel for schedule(dynamic, 1) if (n >= kParallelMinShapes)
  for (int i = 0; i < n; ++i) {
    const double *Bi = &basis.widths[(size_t)i * d * d];
    const double *ui = (st.linear || st.quadratic)
                           ? &basis.directions[(size_t)i * d]
                           : zero5.data();
    for (int j = 0; j <= i; ++j) {
      const double pref =
          std::pow(std::pow(2.0, d) *
                       std::sqrt(st.dets[(size_t)i] * st.dets[(size_t)j]),
                   1.5) /
          factorial * st.shapeScale[(size_t)i] * st.shapeScale[(size_t)j];
      MatrixD block((size_t)dim * dim, 0.0);
      for (int q = 0; q < st.nperm; ++q) {
        const double *Rq = &st.rotated[((size_t)q * n + j) * d * d];
        const double *uq = (st.linear || st.quadratic)
                               ? &st.rotatedU[((size_t)q * n + j) * d]
                               : zero5.data();
        for (const TermData &term : activeTerms) {
          const SubsetFrames &frames = term.frames;
          const int r = frames.internal, s = d - r;
          const int ns = (int)frames.subsets.size();
          double spatial = 0.0;
          for (int subset = 0; subset < ns; ++subset) {
            if (orbitalL == 0) {
              const ReducedSubset ra = reducePrimitive(
                  Bi, zero5.data(), d, frames, subset, term.kappa);
              const ReducedSubset rb = reducePrimitive(
                  Rq, zero5.data(), d, frames, subset, term.kappa);
              spatial += reducedElement(ra, rb, s, false).scalar;
            } else {
              const double *U = &frames.U[((size_t)subset * d) * r];
              const double *L = &frames.L[((size_t)subset * d) * s];
              spatial += separableSubsetSpatial(Bi, ui, Rq, uq, d, r, s, U, L,
                                                term.kappa, orbitalL, w2);
            }
          }
          if (spatial != 0.0) {
            const double coeff = term.strength * spatial;
            const MatrixD &blk =
                st.permBlocks[(size_t)q]; // identity spin x U_q
            for (int z = 0; z < dim * dim; ++z)
              block[(size_t)z] += coeff * blk[(size_t)z];
          }
        }
      }
      for (int a = 0; a < dim; ++a)
        for (int c = 0; c < dim; ++c) {
          out[(size_t)(dim * i + a) * st.N + (dim * j + c)] =
              pref * block[(size_t)a * dim + c];
          out[(size_t)(dim * j + a) * st.N + (dim * i + c)] =
              pref * block[(size_t)c * dim + a];
        }
    }
  }
#pragma omp parallel for schedule(dynamic, 1) if (n >= kParallelMinShapes)
  for (int r = 0; r < st.N; ++r)
    for (int c = r + 1; c < st.N; ++c) {
      const double v =
          0.5 * (out[(size_t)r * st.N + c] + out[(size_t)c * st.N + r]);
      out[(size_t)r * st.N + c] = v;
      out[(size_t)c * st.N + r] = v;
    }
  return out;
}

std::vector<double> explicitSectorManyBodyMatrix(
    int particles, const Basis &basis, const std::vector<ForceTerm> &terms,
    double rangeScaleFm, int twoS, int twoT, int orbitalL) {
  const auto stPtr =
      prepareSeparableSetup(particles, basis, twoS, twoT, orbitalL, false);
  return manyBodyMatrixImpl(*stPtr, basis, terms, rangeScaleFm, orbitalL);
}

// Primitive spin-local H0 pieces of one explicit (S,T) sector in MeV; shared
// by solveExplicitSpinSector and explicitSectorStates so the retained map
// and H0 stay identical between the solver and the perturbation engine.
struct ExplicitSpinPrimitive {
  ExplicitSectorMatrices m;
  std::vector<double> h;
  std::vector<double> rhoPhys;
  std::vector<double> protonPhys; // empty unless A=3, T=1/2
};

ExplicitSpinPrimitive buildExplicitSpinPrimitive(
    int particles, const Basis &basis, const Interaction &force,
    const SeparablePairForce *separable, int twoS, int twoT, double h0Mev,
    const PhysConst &pc, int orbitalL, bool energyOnly = false) {
  if (!(std::isfinite(h0Mev) && h0Mev >= 0.0))
    throw std::invalid_argument("explicit sector: invalid trap");
  if (!std::isfinite(force.rangeFm) || !(force.rangeFm > 0.0) ||
      !std::isfinite(force.strengthMev) || !std::isfinite(force.spinMev))
    throw std::invalid_argument("explicit sector: invalid force");
  if (separable == nullptr && force.separablePair)
    separable = &*force.separablePair;
  if (separable != nullptr)
    validateSeparablePairForce(*separable);
  const bool needCentral = !energyOnly || force.strengthMev != 0.0;
  const bool needSpin = !energyOnly || force.spinMev != 0.0;
  const bool needRho = !energyOnly || h0Mev > 0.0;
  const bool needProton = !energyOnly;
  ExplicitSpinPrimitive out;
  out.m = buildExplicitSectorMatricesImpl(
      particles, basis, twoS, twoT, orbitalL, twoS, twoT, false, needCentral,
      needSpin, needRho, needProton);
  const ExplicitSectorMatrices &m = out.m;
  const int N = m.internalDim * m.shapes;
  const int shapes = m.shapes;
  const double r2 = force.rangeFm * force.rangeFm;
  const double cTrap = h0Mev * h0Mev / (2.0 * pc.K());
  out.h.assign((size_t)N * N, 0.0);
  if (needRho)
    out.rhoPhys.assign((size_t)N * N, 0.0);
  const long long blockSize = (long long)out.h.size();
#pragma omp parallel for schedule(static) if (shapes >= kParallelMinShapes)
  for (long long k = 0; k < blockSize; ++k) {
    const size_t idx = (size_t)k;
    if (needRho)
      out.rhoPhys[idx] = r2 * m.rho[idx];
    double value = pc.K() / r2 * m.kinetic[idx];
    if (needCentral)
      value += force.strengthMev * m.central[idx];
    if (needSpin)
      value += force.spinMev * m.spin[idx];
    if (needRho)
      value += cTrap * out.rhoPhys[idx];
    out.h[idx] = value;
  }
  const bool needSetup = separable != nullptr || !force.terms.empty();
  std::shared_ptr<const SeparableSetup> setup;
  if (needSetup)
    setup = prepareSeparableSetup(particles, basis, twoS, twoT, orbitalL,
                                  separable != nullptr);
  if (separable != nullptr) {
    const std::vector<double> v = separablePairPotentialImpl(
        *setup, basis, force.rangeFm, orbitalL, *separable);
#pragma omp parallel for schedule(static) if (shapes >= kParallelMinShapes)
    for (long long k = 0; k < blockSize; ++k)
      out.h[(size_t)k] += v[(size_t)k];
  }
  if (!force.terms.empty()) {
    const std::vector<double> v =
        manyBodyMatrixImpl(*setup, basis, force.terms, force.rangeFm, orbitalL);
#pragma omp parallel for schedule(static) if (shapes >= kParallelMinShapes)
    for (long long k = 0; k < blockSize; ++k)
      out.h[(size_t)k] += v[(size_t)k];
  }
  if (needProton && particles == 3 && twoT == 1) {
    if ((int)m.proton.size() != N * N)
      throw std::logic_error("explicit proton insertion size mismatch");
    out.protonPhys.assign((size_t)N * N, 0.0);
#pragma omp parallel for schedule(static) if (shapes >= kParallelMinShapes)
    for (long long k = 0; k < blockSize; ++k)
      out.protonPhys[(size_t)k] = r2 * m.proton[(size_t)k];
  }
  return out;
}

} // namespace

ExplicitSectorMatrices buildExplicitSectorMatrices(int particles,
                                                   const Basis &basis, int twoS,
                                                   int twoT, int orbitalL) {
  return buildExplicitSectorMatrices(particles, basis, twoS, twoT, orbitalL,
                                     twoS, twoT);
}

ExplicitSectorMatrices buildExplicitSectorMatrices(int particles,
                                                   const Basis &basis, int twoS,
                                                   int twoT, int orbitalL,
                                                   int twoMS, int twoMT,
                                                   bool directProton) {
  return buildExplicitSectorMatricesImpl(particles, basis, twoS, twoT, orbitalL,
                                         twoMS, twoMT, directProton, true, true,
                                         true, true);
}

ExplicitSectorMatrices
buildExplicitSectorMatricesImpl(int particles, const Basis &basis, int twoS,
                                int twoT, int orbitalL, int twoMS, int twoMT,
                                bool directProton, bool needCentral,
                                bool needSpin, bool needRho, bool needProton) {
  const int A = particles, d = A - 1, n = basis.shapes;
  if (A < 2 || A > 4)
    throw std::invalid_argument("explicit sector matrices support A=2..4");
  if (A == 2 && orbitalL != 0)
    throw std::invalid_argument(
        "A=2 explicit channel path supports L=0 only in the first cut");
  if (orbitalL != 0 && orbitalL != 1 && orbitalL != 2)
    throw std::invalid_argument(
        "explicit sector matrices support L=0, L=1 and L=2");
  if (basis.particles != A || basis.dim != d)
    throw std::invalid_argument("basis dimensions do not match particles");
  if (n < 1 || (int)basis.widths.size() != n * d * d)
    throw std::invalid_argument("basis arrays do not match shapes");
  const bool linear = orbitalL == 1;
  const bool quadratic = orbitalL == 2;
  if (orbitalL > 0 && (int)basis.directions.size() != n * d)
    throw std::invalid_argument(
        orbitalL == 2
            ? "L=2 explicit sector requires basis directions (global vectors)"
            : "L=1 explicit sector requires basis directions (global vectors)");
  const SpinIsospinSpace sp = spinIsospinSpace(A, twoS, twoT, twoMS, twoMT);
  const int dim = sp.dim;
  const Geometry geo(A);
  const auto &jac = geo.jacobiT();
  const PermutationLabels perms = particlePermutationLabels(A);
  const int npair = perms.pairs;
  const int nperm = (int)perms.labels.size();
  const CartesianWeight w20 = solidHarmonicWeight(0);

  std::vector<double> edges((size_t)npair * d * d);
  for (int p = 0; p < npair; ++p) {
    const double *nn = &geo.directions()[(size_t)p * d];
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b)
        edges[(size_t)p * d * d + a * d + b] = 2.0 * nn[a] * nn[b];
  }

  std::vector<double> dets(n), traces(n);
  std::vector<double> squares((size_t)n * d * d);
  for (int i = 0; i < n; ++i) {
    const double *B = &basis.widths[(size_t)i * d * d];
    double inv[9];
    dets[i] = inverseDeterminant(B, d, inv);
    double tr = 0.0;
    for (int a = 0; a < d; ++a)
      tr += B[a * d + a];
    traces[i] = tr;
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        double s = 0.0;
        for (int c = 0; c < d; ++c)
          s += B[a * d + c] * B[c * d + b];
        squares[(size_t)i * d * d + a * d + b] = s;
      }
  }
  const double factorial = A == 2 ? 2.0 : (A == 3 ? 6.0 : 24.0);
  const std::vector<double> shapeScale =
      quadratic ? l2ShapeNormalization(basis, d, n)
                : (linear ? l1ShapeNormalization(basis, d, n)
                          : std::vector<double>(n, 1.0));

  // Sigma_i . sigma_j = 4 P^{s=1}_{ij} - 3 I on spin x isospin, using
  // P^{s=1}_{ij} = P^{1,0}_{ij} + P^{1,1}_{ij}.
  const MatrixD I = identityMatrix(dim);
  std::vector<MatrixD> sigmaOps;
  if (needSpin) {
    sigmaOps.assign(npair, MatrixD((size_t)dim * dim, 0.0));
    for (int p = 0; p < npair; ++p) {
      const MatrixD p10 = sp.pairProjector(p, 1, 0);
      const MatrixD p11 = sp.pairProjector(p, 1, 1);
      for (int k = 0; k < dim * dim; ++k)
        sigmaOps[p][k] = 4.0 * (p10[k] + p11[k]) - 3.0 * I[k];
    }
  }

  // Physical triton point-proton insertion ([eq:point-proton]). The
  // highest-weight SpinIsospinSpace sector has M_T = T = +1/2, where the
  // product-basis convention (bit 0 = +1/2 = proton, bit 1 = neutron)
  // gives two protons and one neutron. Its neutron projector (bit 1) is
  // the charge-conjugate of the physical-triton proton projector
  // (M_T = -1/2, Z = 1), so the two insertions have equal matrix
  // elements. Only T = 1/2 (twoT == 1) carries the physical triton
  // isospin; other sectors have no proton radius.
  const bool haveProton = A == 3 && twoT == 1 && needProton;
  const bool haveProjectors = directProton;
  std::vector<MatrixD> protonOps(A, MatrixD((size_t)dim * dim, 0.0));
  std::vector<MatrixD> protonDirectOps(A, MatrixD((size_t)dim * dim, 0.0));
  std::vector<MatrixD> neutronDirectOps(A, MatrixD((size_t)dim * dim, 0.0));
  std::vector<double> protonWeights((size_t)A * d * d, 0.0);
  if (haveProton || haveProjectors) {
    const int wordCount = sp.wordCount;
    for (int e = 0; e < A; ++e) {
      for (int a = 0; a < dim; ++a)
        for (int b = 0; b < dim; ++b) {
          double legacySum = 0.0, protonSum = 0.0, neutronSum = 0.0;
          for (int sw = 0; sw < wordCount; ++sw)
            for (int iw = 0; iw < wordCount; ++iw) {
              const double v = sp.basis[a][(size_t)sw * wordCount + iw] *
                               sp.basis[b][(size_t)sw * wordCount + iw];
              const bool isNeutron = ((iw >> e) & 1) != 0;
              if (haveProton && isNeutron)
                legacySum += v;
              if (haveProjectors) {
                if (isNeutron)
                  neutronSum += v;
                else
                  protonSum += v;
              }
            }
          if (haveProton)
            protonOps[e][(size_t)a * dim + b] = legacySum;
          if (haveProjectors) {
            protonDirectOps[e][(size_t)a * dim + b] = protonSum;
            neutronDirectOps[e][(size_t)a * dim + b] = neutronSum;
          }
        }
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b)
          protonWeights[(size_t)e * d * d + a * d + b] =
              jac[(size_t)e * d + a] * jac[(size_t)e * d + b];
    }
  }

  std::vector<double> rotated((size_t)nperm * n * d * d);
  std::vector<double> rotatedU((linear || quadratic) ? (size_t)nperm * n * d
                                                     : 0);
  std::vector<MatrixD> permBlocks(nperm, MatrixD((size_t)dim * dim));
  std::vector<std::vector<MatrixD>> spinBlocks;
  if (needSpin)
    spinBlocks.assign(nperm,
                      std::vector<MatrixD>(npair, MatrixD((size_t)dim * dim)));
  std::vector<std::vector<MatrixD>> protonBlocks(
      nperm, std::vector<MatrixD>(A, MatrixD((size_t)dim * dim)));
  std::vector<std::vector<MatrixD>> protonDirectBlocks;
  std::vector<std::vector<MatrixD>> neutronDirectBlocks;
  if (haveProjectors) {
    protonDirectBlocks.assign(
        nperm, std::vector<MatrixD>(A, MatrixD((size_t)dim * dim)));
    neutronDirectBlocks.assign(
        nperm, std::vector<MatrixD>(A, MatrixD((size_t)dim * dim)));
  }
  for (int q = 0; q < nperm; ++q) {
    const auto &lab = perms.labels[q];
    double O[9] = {};
    permutationRotation(jac, lab, A, d, O);
    for (int k = 0; k < n; ++k) {
      const double *B = &basis.widths[(size_t)k * d * d];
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
      double *dst = &rotated[((size_t)q * n + k) * d * d];
      std::copy_n(R, d * d, dst);
      if (linear || quadratic) {
        const double *uk = &basis.directions[(size_t)k * d];
        double *ud = &rotatedU[((size_t)q * n + k) * d];
        for (int a = 0; a < d; ++a) {
          double sum = 0.0;
          for (int b = 0; b < d; ++b)
            sum += O[a * d + b] * uk[b];
          ud[a] = sum;
        }
      }
    }
    permBlocks[q] = sp.permutationMatrix(lab, true);
    if (needSpin)
      for (int p = 0; p < npair; ++p)
        spinBlocks[q][p] = multiply(sigmaOps[p], permBlocks[q], dim);
    if (haveProton)
      for (int e = 0; e < A; ++e)
        protonBlocks[q][e] = multiply(protonOps[e], permBlocks[q], dim);
    if (haveProjectors)
      for (int e = 0; e < A; ++e) {
        protonDirectBlocks[q][e] =
            multiply(protonDirectOps[e], permBlocks[q], dim);
        neutronDirectBlocks[q][e] =
            multiply(neutronDirectOps[e], permBlocks[q], dim);
      }
  }

  const int N = dim * n;
  const size_t size = (size_t)N * N;
  ExplicitSectorMatrices out;
  out.particles = A;
  out.orbitalL = orbitalL;
  out.shapes = n;
  out.internalDim = dim;
  out.overlap.assign(size, 0.0);
  out.kinetic.assign(size, 0.0);
  if (needRho)
    out.rho.assign(size, 0.0);
  if (needCentral)
    out.central.assign(size, 0.0);
  if (needSpin)
    out.spin.assign(size, 0.0);
  if (haveProton)
    out.proton.assign(size, 0.0);
  if (haveProjectors) {
    out.protonProjector.assign(size, 0.0);
    out.neutronProjector.assign(size, 0.0);
  }
  const int d2 = dim * dim;
#pragma omp parallel for schedule(dynamic, 1)
  for (int i = 0; i < n; ++i) {
    const double *Bi = &basis.widths[(size_t)i * d * d];
    const double *ui =
        (linear || quadratic) ? &basis.directions[(size_t)i * d] : nullptr;
    for (int j = 0; j <= i; ++j) {
      const double pref =
          std::pow(std::pow(2.0, d) * std::sqrt(dets[i] * dets[j]), 1.5) /
          factorial * shapeScale[i] * shapeScale[j];
      MatrixD bS(d2, 0.0), bT(d2, 0.0), bR(d2, 0.0), bC(d2, 0.0),
          bSpin(d2, 0.0), bP(d2, 0.0), bPP(d2, 0.0), bPN(d2, 0.0);
      for (int q = 0; q < nperm; ++q) {
        const double *rot = &rotated[((size_t)q * n + j) * d * d];
        const double *uq = (linear || quadratic)
                               ? &rotatedU[((size_t)q * n + j) * d]
                               : nullptr;
        double total[9], inv[9];
        for (int k = 0; k < d * d; ++k)
          total[k] = Bi[k] + rot[k];
        const double det = inverseDeterminant(total, d, inv);
        const double ov = pref / std::pow(det, 1.5);
        double ovS = ov, ovT = ov, ovR = ov;
        if (quadratic) {
          // Wick moments of the rotated quadratic prefactors
          // (CG_FewBody [eq:wick-moment], [eq:quadratic-ops]).
          const double *w = w20.data();
          ovS = ov * quadraticOverlap(ui, w, uq, w, inv, d);
          ovT = ov * quadraticKinetic(Bi, ui, w, rot, uq, w, inv, d);
          if (needRho)
            ovR = ov * quadraticRho(ui, w, uq, w, inv, d);
        } else if (linear) {
          ovS = ov * linearOverlap(ui, uq, inv, d);
          ovT = ov * linearKinetic(Bi, ui, rot, uq, inv, d);
          if (needRho)
            ovR = ov * linearRho(ui, uq, inv, d);
        } else {
          double trinv = 0.0;
          for (int a = 0; a < d; ++a)
            trinv += inv[a * d + a];
          double sqinv = 0.0;
          for (int a = 0; a < d; ++a)
            for (int b = 0; b < d; ++b)
              sqinv += squares[(size_t)i * d * d + a * d + b] * inv[b * d + a];
          const double mom = 1.5 * (traces[i] - sqinv);
          ovT = ov * mom;
          if (needRho)
            ovR = 3.0 * ov * trinv;
        }
        double f[6] = {}, sumF = 0.0;
        if (needCentral || needSpin) {
          for (int p = 0; p < npair; ++p) {
            if (quadratic) {
              // CG_FewBody [eq:local-pair]: kappa = 4 in X/R units.
              const double *nn = &geo.directions()[(size_t)p * d];
              double cPrime[9];
              const double ratio = shiftPairInverse(inv, nn, 4.0, d, cPrime);
              const double *w = w20.data();
              f[p] = ov * ratio * quadraticOverlap(ui, w, uq, w, cPrime, d);
            } else if (linear) {
              const double *nn = &geo.directions()[(size_t)p * d];
              double cPrime[9];
              const double ratio = shiftPairInverse(inv, nn, 4.0, d, cPrime);
              f[p] = ov * ratio * linearOverlap(ui, uq, cPrime, d);
            } else {
              const double *ed = &edges[(size_t)p * d * d];
              double dp = 0.0;
              for (int k = 0; k < d * d; ++k)
                dp += inv[k] * ed[k];
              f[p] = ov * std::pow(1.0 + 2.0 * dp, -1.5);
            }
            sumF += f[p];
          }
        }
        const MatrixD &Q = permBlocks[q];
        for (int k = 0; k < d2; ++k) {
          bS[k] += ovS * Q[k];
          bT[k] += ovT * Q[k];
          if (needRho)
            bR[k] += ovR * Q[k];
          if (needCentral)
            bC[k] += sumF * Q[k];
        }
        if (needSpin) {
          for (int p = 0; p < npair; ++p)
            for (int k = 0; k < d2; ++k)
              bSpin[k] += f[p] * spinBlocks[q][p][k];
        }
        if (haveProton || haveProjectors) {
          for (int e = 0; e < A; ++e) {
            double spatial = 0.0;
            if (quadratic) {
              const double *w = w20.data();
              spatial =
                  quadraticLineRho(ui, w, uq, w, &jac[(size_t)e * d], inv, d);
            } else if (linear) {
              spatial = linearLineRho(ui, uq, &jac[(size_t)e * d], inv, d);
            } else {
              const double *pw = &protonWeights[(size_t)e * d * d];
              double dp = 0.0;
              for (int k = 0; k < d * d; ++k)
                dp += inv[k] * pw[k];
              spatial = 3.0 * dp;
            }
            const double weight = ov * spatial;
            for (int k = 0; k < d2; ++k) {
              if (haveProton)
                bP[k] += weight * protonBlocks[q][e][k];
              if (haveProjectors) {
                bPP[k] += weight * protonDirectBlocks[q][e][k];
                bPN[k] += weight * neutronDirectBlocks[q][e][k];
              }
            }
          }
        }
      }
      auto store = [&](std::vector<double> &M, const MatrixD &b) {
        for (int a = 0; a < dim; ++a)
          for (int c = 0; c < dim; ++c) {
            M[(size_t)(dim * i + a) * N + (dim * j + c)] =
                b[(size_t)a * dim + c];
            M[(size_t)(dim * j + a) * N + (dim * i + c)] =
                b[(size_t)c * dim + a];
          }
      };
      store(out.overlap, bS);
      store(out.kinetic, bT);
      if (needRho)
        store(out.rho, bR);
      if (needCentral)
        store(out.central, bC);
      if (needSpin)
        store(out.spin, bSpin);
      if (haveProton)
        store(out.proton, bP);
      if (haveProjectors) {
        store(out.protonProjector, bPP);
        store(out.neutronProjector, bPN);
      }
    }
  }
  auto symmetrize = [&](std::vector<double> &M) {
    for (int r = 0; r < N; ++r)
      for (int c = r + 1; c < N; ++c) {
        const double s = 0.5 * (M[(size_t)r * N + c] + M[(size_t)c * N + r]);
        M[(size_t)r * N + c] = s;
        M[(size_t)c * N + r] = s;
      }
  };
  symmetrize(out.overlap);
  symmetrize(out.kinetic);
  if (needRho)
    symmetrize(out.rho);
  if (needCentral)
    symmetrize(out.central);
  if (needSpin)
    symmetrize(out.spin);
  if (haveProton)
    symmetrize(out.proton);
  if (haveProjectors) {
    symmetrize(out.protonProjector);
    symmetrize(out.neutronProjector);
  }
  return out;
}

MetricMap explicitSectorMap(int particles, const Basis &basis, int twoS,
                            int twoT, double overlapTolerance, int orbitalL,
                            double diagonalFloor) {
  if (!(overlapTolerance > 0.0 && overlapTolerance < 1.0))
    throw std::invalid_argument("explicitSectorMap: invalid tolerance");
  const ExplicitSectorMatrices m =
      buildExplicitSectorMatrices(particles, basis, twoS, twoT, orbitalL);
  MetricMap map =
      canonicalize(m.overlap, {}, overlapTolerance, diagonalFloor).map;
  map.basisHash = basisFingerprint(basis);
  return map;
}

namespace {

ExplicitSectorStates explicitSectorStatesImpl(
    int particles, const Basis &basis, const Interaction &force,
    const SeparablePairForce *separable, const TablePotentialSet *tables,
    int twoS, int twoT, double h0Mev, double overlapTolerance,
    const PhysConst &pc, int orbitalL, bool energyOnly, double diagonalFloor,
    const std::vector<double> *extraPotential = nullptr) {
  if (!(overlapTolerance > 0.0 && overlapTolerance < 1.0))
    throw std::invalid_argument("explicitSectorStates: invalid tolerance");
  if (!(std::isfinite(diagonalFloor) && diagonalFloor >= 0.0))
    throw std::invalid_argument("explicitSectorStates: invalid diagonal floor");
  if (separable == nullptr && force.separablePair)
    separable = &*force.separablePair;
  if (separable != nullptr)
    validateSeparablePairForce(*separable);
  ExplicitSpinPrimitive prim =
      buildExplicitSpinPrimitive(particles, basis, force, separable, twoS, twoT,
                                 h0Mev, pc, orbitalL, energyOnly);
  if (tables != nullptr) {
    // P6d-2: table-driven H0 adds the H0 S-wave pair operator in MeV on the
    // physical widths B/R^2 (the spin-local matrices prim.h use the same
    // normalized-primitive layout and the X/R kinetic scaling).
    if (!tables->table[0])
      throw std::invalid_argument(
          "explicitSectorStates: table H0 needs the H0 table");
    if (force.kind != "spin-local")
      throw std::invalid_argument(
          "explicitSectorStates: table H0 needs the spin-local convention "
          "force");
    const double r2 = force.rangeFm * force.rangeFm;
    if (!(r2 > 0.0) || !std::isfinite(r2))
      throw std::invalid_argument(
          "explicitSectorStates: table H0 needs a positive range scale");
    const NNTable &h0Table = *tables->table[0];
    Basis phys = basis;
    for (double &w : phys.widths)
      w /= r2;
    const SpinIsospinSpace space = spinIsospinSpace(particles, twoS, twoT);
    std::vector<ExplicitPairTerm> terms;
    if (!h0Table.s1s0.empty())
      terms.push_back({&h0Table.s1s0, 0, 0, 1, 1.0, &h0Table});
    if (!h0Table.s3s1.empty())
      terms.push_back({&h0Table.s3s1, 0, 1, 0, 1.0, &h0Table});
    if (terms.empty())
      throw std::invalid_argument(
          "explicitSectorStates: H0 table has no 1S0 or 3S1 block");
    std::vector<double> v;
    if (orbitalL == 0)
      v = momentumExplicitPairOperator(particles, phys, space, h0Table, terms);
    else if (orbitalL == 1)
      v = momentumExplicitLinearPairOperator(particles, phys, space, h0Table,
                                             terms);
    else
      v = momentumExplicitQuadraticPairOperator(particles, phys, space, h0Table,
                                                terms);
    if (v.size() != prim.h.size())
      throw std::logic_error(
          "explicitSectorStates: table operator size mismatch");
    for (size_t k = 0; k < v.size(); ++k)
      prim.h[k] += v[k];
  }
  if (extraPotential != nullptr) {
    if (extraPotential->size() != prim.h.size())
      throw std::logic_error(
          "explicitSectorStates: extra potential size mismatch");
    for (size_t k = 0; k < prim.h.size(); ++k)
      prim.h[k] += (*extraPotential)[k];
  }
  const CanonicalResult can =
      canonicalize(prim.m.overlap, {prim.h}, overlapTolerance, diagonalFloor);
  ExplicitSectorStates out;
  out.map = can.map;
  out.map.basisHash = basisFingerprint(basis);
  out.rank = can.map.rank;
  out.h0 = can.operators[0];
  // Column-major mirror for dsyevd (ascending eigenvalues, column k is the
  // eigenvector of values[k]), then stored row-major in vectors[k].
  const int rank = out.rank;
  std::vector<double> A((size_t)rank * rank);
  for (int c = 0; c < rank; ++c)
    for (int r = 0; r < rank; ++r)
      A[(size_t)c * rank + r] = out.h0[(size_t)r * rank + c];
  out.values.assign((size_t)rank, 0.0);
  if (LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'V', 'L', rank, A.data(), rank,
                     out.values.data()) != 0)
    throw std::runtime_error("LAPACKE_dsyevd failed in explicitSectorStates");
  out.vectors.assign((size_t)rank, std::vector<double>((size_t)rank, 0.0));
  for (int k = 0; k < rank; ++k)
    for (int i = 0; i < rank; ++i)
      out.vectors[(size_t)k][(size_t)i] = A[(size_t)k * rank + i];
  return out;
}

} // namespace

ExplicitSectorStates
explicitSectorStates(int particles, const Basis &basis,
                     const Interaction &force, int twoS, int twoT, double h0Mev,
                     double overlapTolerance, const PhysConst &pc, int orbitalL,
                     bool energyOnly, double diagonalFloor,
                     const std::vector<double> *extraPotential) {
  return explicitSectorStatesImpl(particles, basis, force, nullptr, nullptr,
                                  twoS, twoT, h0Mev, overlapTolerance, pc,
                                  orbitalL, energyOnly, diagonalFloor,
                                  extraPotential);
}

ExplicitSectorStates explicitSectorStates(
    int particles, const Basis &basis, const Interaction &force,
    const SeparablePairForce &separable, int twoS, int twoT, double h0Mev,
    double overlapTolerance, const PhysConst &pc, int orbitalL, bool energyOnly,
    double diagonalFloor, const std::vector<double> *extraPotential) {
  return explicitSectorStatesImpl(particles, basis, force, &separable, nullptr,
                                  twoS, twoT, h0Mev, overlapTolerance, pc,
                                  orbitalL, energyOnly, diagonalFloor,
                                  extraPotential);
}

ExplicitSectorStates explicitSectorStates(
    int particles, const Basis &basis, const Interaction &force,
    const TablePotentialSet &tables, int twoS, int twoT, double h0Mev,
    double overlapTolerance, const PhysConst &pc, int orbitalL, bool energyOnly,
    double diagonalFloor, const std::vector<double> *extraPotential) {
  return explicitSectorStatesImpl(particles, basis, force, nullptr, &tables,
                                  twoS, twoT, h0Mev, overlapTolerance, pc,
                                  orbitalL, energyOnly, diagonalFloor,
                                  extraPotential);
}

std::vector<double> explicitSectorHamiltonian(
    int particles, const Basis &basis, const Interaction &force,
    const SeparablePairForce *separable, int twoS, int twoT, double h0Mev,
    const PhysConst &pc, int orbitalL) {
  return buildExplicitSpinPrimitive(particles, basis, force, separable, twoS,
                                    twoT, h0Mev, pc, orbitalL)
      .h;
}

std::vector<double> explicitSectorManyBodyOperator(
    int particles, const Basis &basis, const std::vector<ForceTerm> &terms,
    double rangeScaleFm, int twoS, int twoT, int orbitalL) {
  return explicitSectorManyBodyMatrix(particles, basis, terms, rangeScaleFm,
                                      twoS, twoT, orbitalL);
}

std::vector<ExplicitLevel> solveExplicitSpinSector(
    int particles, const Basis &basis, const Interaction &force, int twoS,
    int twoT, double h0Mev, int levels, double overlapTolerance,
    const PhysConst &pc, int orbitalL, std::vector<RetainedState> *states,
    double diagonalFloor) {
  if (levels < 1 || !(overlapTolerance > 0.0 && overlapTolerance < 1.0) ||
      !(std::isfinite(diagonalFloor) && diagonalFloor >= 0.0))
    throw std::invalid_argument("solveExplicitSpinSector: invalid options");
  if (states)
    states->clear();
  const ExplicitSpinPrimitive prim = buildExplicitSpinPrimitive(
      particles, basis, force, nullptr, twoS, twoT, h0Mev, pc, orbitalL);
  const ExplicitSectorMatrices &m = prim.m;
  std::vector<std::vector<double>> operands = {prim.h, prim.rhoPhys};
  const bool haveProton = particles == 3 && twoT == 1;
  const bool protonFromMatter = particles == 4 && twoT == 0;
  if (haveProton)
    operands.push_back(prim.protonPhys);
  const CanonicalResult can =
      canonicalize(m.overlap, operands, overlapTolerance, diagonalFloor);
  const int rank = can.map.rank;
  if (levels > rank)
    throw std::invalid_argument(
        "solveExplicitSpinSector: levels exceed retained rank");
  std::vector<double> A((size_t)rank * rank);
  for (int c = 0; c < rank; ++c)
    for (int r = 0; r < rank; ++r)
      A[(size_t)c * rank + r] = can.operators[0][(size_t)r * rank + c];
  std::vector<double> values(rank);
  if (LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'V', 'L', rank, A.data(), rank,
                     values.data()) != 0)
    throw std::runtime_error(
        "LAPACKE_dsyevd failed in solveExplicitSpinSector");
  std::vector<ExplicitLevel> out;
  out.reserve(levels);
  const auto &rho = can.operators[1];
  for (int k = 0; k < levels; ++k) {
    const double *z = &A[(size_t)k * rank];
    double rho2 = 0.0;
    for (int i = 0; i < rank; ++i) {
      double s = 0.0;
      for (int j = 0; j < rank; ++j)
        s += rho[(size_t)i * rank + j] * z[j];
      rho2 += z[i] * s;
    }
    if (!(rho2 > 0.0) || !std::isfinite(rho2))
      throw std::invalid_argument(
          "solveExplicitSpinSector: Pauli-forbidden or zero-norm explicit "
          "sector (non-positive matter radius)");
    const double rM = std::sqrt(rho2 / (double)particles);
    std::optional<double> pp;
    if (haveProton) {
      const auto &pMat = can.operators[2];
      double p2 = 0.0;
      for (int i = 0; i < rank; ++i) {
        double s = 0.0;
        for (int j = 0; j < rank; ++j)
          s += pMat[(size_t)i * rank + j] * z[j];
        p2 += z[i] * s;
      }
      pp = std::sqrt(std::max(0.0, p2));
    } else if (protonFromMatter) {
      pp = rM;
    }
    out.push_back({values[k], rM, pp, rank});
    if (states) {
      RetainedState st;
      st.energyMev = values[k];
      st.h0Mev = h0Mev;
      st.index = k;
      st.map = can.map;
      st.map.basisHash = basisFingerprint(basis);
      st.z.assign(z, z + rank);
      st.c.assign((size_t)can.map.inputShapes, 0.0);
      for (int a = 0; a < can.map.inputShapes; ++a) {
        double sum = 0.0;
        for (int r = 0; r < rank; ++r)
          sum += can.map.C[(size_t)a * rank + r] * z[r];
        st.c[(size_t)a] = sum;
      }
      const std::vector<double> &h = can.operators[0];
      double res2 = 0.0;
      for (int i = 0; i < rank; ++i) {
        double sum = 0.0;
        for (int j = 0; j < rank; ++j)
          sum += h[(size_t)i * rank + j] * z[j];
        sum -= values[k] * z[i];
        res2 += sum * sum;
      }
      st.residual = std::sqrt(res2);
      st.retainedResidual = st.residual;
      st.discardedResidual = 0.0;
      states->push_back(std::move(st));
    }
  }
  return out;
}

SolveResult
solveExplicitSector(int particles, const Basis &basis, const Interaction &force,
                    const std::vector<double> &traps, int levels,
                    double overlapTolerance, const Sector &sector,
                    SolveTimings *timings, const PhysConst &physConst,
                    std::vector<RetainedState> *states, double diagonalFloor) {
  validateSector(sector);
  if (sector.particles != particles)
    throw std::invalid_argument(
        "solveExplicitSector: sector particles do not match");
  if (particles != 3 && particles != 4)
    throw std::invalid_argument(
        "solveExplicitSector supports A=3,4 (A=5,6 preserve SU(4))");
  if (sector.L != 0 && sector.L != 1 && sector.L != 2)
    throw std::invalid_argument(
        "solveExplicitSector supports explicit L=0, L=1 and L=2 A=3,4 "
        "sectors");
  if (force.kind != "spin-local")
    throw std::invalid_argument(
        "solveExplicitSector requires the spin-local force");
  if (traps.empty())
    throw std::invalid_argument("solveExplicitSector: empty trap list");
  SolveTimings local;
  SolveTimings &tm = timings ? *timings : local;
  const auto t0 = std::chrono::steady_clock::now();
  SolveResult result;
  if (states)
    states->clear();
  for (size_t t = 0; t < traps.size(); ++t) {
    std::vector<RetainedState> trapStates;
    const auto levelsOut = solveExplicitSpinSector(
        particles, basis, force, sector.twoS, sector.twoT, traps[t], levels,
        overlapTolerance, physConst, sector.L, states ? &trapStates : nullptr,
        diagonalFloor);
    for (int i = 0; i < (int)levelsOut.size(); ++i) {
      const ExplicitLevel &lv = levelsOut[i];
      LevelRow row;
      row.system = particles == 3 ? "triton" : "alpha";
      row.channel = sectorLabel(sector);
      row.h0Mev = traps[t];
      row.index = i;
      row.shapes = basis.shapes;
      row.rank = lv.rank;
      row.energyMev = lv.energyMev;
      row.matterRadiusFm = lv.matterRadiusFm;
      if (lv.pointProtonRadiusFm) {
        row.pointProtonRadiusFm = *lv.pointProtonRadiusFm;
        row.chargeRadiusFm =
            oneBodyChargeRadius(*lv.pointProtonRadiusFm, particles == 4 ? 2 : 1,
                                particles == 4 ? 2 : 2, physConst);
      }
      result.levels.push_back(row);
      result.rank = lv.rank;
    }
    if (states) {
      for (RetainedState &st : trapStates) {
        st.system = particles == 3 ? "triton" : "alpha";
        st.channel = sectorLabel(sector);
        st.h0Mev = traps[t];
        states->push_back(std::move(st));
      }
    }
  }
  tm.solveMs += std::chrono::duration<double, std::milli>(
                    std::chrono::steady_clock::now() - t0)
                    .count();
  return result;
}

std::vector<double> spinIsospinOverlap(const SpinIsospinSpace &bra,
                                       const SpinIsospinSpace &ket) {
  return crossBlock(bra, ket, [](const std::vector<double> &v) { return v; });
}

std::vector<double> spinIsospinPairProjector(const SpinIsospinSpace &bra,
                                             const SpinIsospinSpace &ket,
                                             int pair, int s, int t) {
  if (s < 0 || s > 1 || t < 0 || t > 1)
    throw std::invalid_argument("pair projectors require s,t in {0,1}");
  const int A = ket.particles;
  int i = -1, j = -1, index = 0;
  for (int a = 0; a < A && i < 0; ++a)
    for (int b = a + 1; b < A; ++b, ++index) {
      if (index == pair) {
        i = a;
        j = b;
        break;
      }
    }
  if (i < 0 || j < 0)
    throw std::invalid_argument("spinIsospinPairProjector: invalid pair");
  const int wordCount = ket.wordCount;
  return crossBlock(bra, ket, [&](const std::vector<double> &v) {
    return pairProjectorAction(v, wordCount, i, j, s, t);
  });
}

std::vector<double> spinIsospinPermutation(const SpinIsospinSpace &bra,
                                           const SpinIsospinSpace &ket,
                                           const std::vector<int> &permutation,
                                           bool signedAction) {
  const int A = ket.particles;
  if ((int)permutation.size() != A)
    throw std::invalid_argument("spinIsospinPermutation: wrong length");
  std::vector<int> sorted = permutation;
  std::sort(sorted.begin(), sorted.end());
  for (int i = 0; i < A; ++i)
    if (sorted[i] != i)
      throw std::invalid_argument("spinIsospinPermutation: not a bijection");
  const int wordCount = ket.wordCount;
  return crossBlock(bra, ket, [&](const std::vector<double> &v) {
    return parityPermutationAction(v, wordCount, A, permutation, signedAction);
  });
}

std::vector<double> explicitOrbitalTransition(
    int particles, const Basis &braBasis, const SpinIsospinSpace &braSpace,
    const Basis &ketBasis, const SpinIsospinSpace &ketSpace,
    const OrbitalQuadraticInsertion &insertion) {
  const int A = particles, d = A - 1;
  if (A != 3 && A != 4)
    throw std::invalid_argument("explicit orbital transition supports A=3,4");
  if (braBasis.particles != A || ketBasis.particles != A || braBasis.dim != d ||
      ketBasis.dim != d)
    throw std::invalid_argument("transition basis dimensions do not match");
  if (braSpace.particles != A || ketSpace.particles != A)
    throw std::invalid_argument(
        "transition spin-isospin spaces do not match particles");
  const int nB = braBasis.shapes, nK = ketBasis.shapes;
  if (nB < 1 || nK < 1 || (int)braBasis.widths.size() != nB * d * d ||
      (int)ketBasis.widths.size() != nK * d * d ||
      (int)ketBasis.directions.size() != nK * d)
    throw std::invalid_argument("transition basis arrays do not match shapes");
  if (insertion.first.alpha < 0 || insertion.first.alpha > 2 ||
      insertion.second.alpha < 0 || insertion.second.alpha > 2)
    throw std::invalid_argument("transition insertion has invalid component");
  if (!(insertion.kappa >= 0.0) || !std::isfinite(insertion.kappa))
    throw std::invalid_argument("transition insertion has invalid kappa");
  if (insertion.kappa > 0.0) {
    double norm2 = 0.0;
    for (int k = 0; k < d; ++k) {
      if (!std::isfinite(insertion.pairDirection[k]))
        throw std::invalid_argument(
            "transition insertion has non-finite pair direction");
      norm2 += insertion.pairDirection[k] * insertion.pairDirection[k];
    }
    if (!(norm2 > 0.0))
      throw std::invalid_argument(
          "transition insertion requires a nonzero pair direction when "
          "kappa > 0");
  }

  const Geometry geo(A);
  const auto &jac = geo.jacobiT();
  const InternalAlgebra alg = internalAlgebra(A);
  const int nperm = (int)alg.labels.size();
  const double factorial = A == 2 ? 2.0 : (A == 3 ? 6.0 : 24.0);
  const CartesianWeight wket = insertion.weight;
  const std::vector<double> shapeScaleK = l2ShapeNormalization(ketBasis, d, nK);
  std::vector<double> detsB(nB), detsK(nK);
  for (int a = 0; a < nB; ++a) {
    double inv[9];
    detsB[a] = inverseDeterminant(&braBasis.widths[(size_t)a * d * d], d, inv);
  }
  for (int b = 0; b < nK; ++b) {
    double inv[9];
    detsK[b] = inverseDeterminant(&ketBasis.widths[(size_t)b * d * d], d, inv);
  }

  const int dimB = braSpace.dim, dimK = ketSpace.dim;
  const int rows = dimB * nB, cols = dimK * nK;
  std::vector<double> out((size_t)rows * cols, 0.0);
  for (int q = 0; q < nperm; ++q) {
    const auto &lab = alg.labels[q];
    // Internal cross-space signed permutation block P_q (bra dim x ket dim).
    const std::vector<double> permBlock =
        spinIsospinPermutation(braSpace, ketSpace, lab, true);
    double O[9] = {};
    permutationRotation(jac, lab, A, d, O);
    for (int kb = 0; kb < nK; ++kb) {
      const double *BK = &ketBasis.widths[(size_t)kb * d * d];
      const double *uK = &ketBasis.directions[(size_t)kb * d];
      double OB[9] = {}, R[9] = {}, uRot[5] = {};
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += O[a * d + c] * BK[c * d + b];
          OB[a * d + b] = sum;
        }
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += OB[a * d + c] * O[b * d + c];
          R[a * d + b] = sum;
        }
      for (int a = 0; a < d; ++a) {
        double sum = 0.0;
        for (int b = 0; b < d; ++b)
          sum += O[a * d + b] * uK[b];
        uRot[a] = sum;
      }
      for (int ka = 0; ka < nB; ++ka) {
        const double *BA = &braBasis.widths[(size_t)ka * d * d];
        double total[9], inv[9], cPrime[9];
        for (int k = 0; k < d * d; ++k)
          total[k] = BA[k] + R[k];
        const double det = inverseDeterminant(total, d, inv);
        const double pref =
            std::pow(std::pow(2.0, d) * std::sqrt(detsB[ka] * detsK[kb]), 1.5) /
            factorial * shapeScaleK[kb];
        double ratio = 1.0;
        if (insertion.kappa > 0.0)
          ratio = shiftPairInverse(inv, insertion.pairDirection.data(),
                                   insertion.kappa, d, cPrime);
        else
          std::copy_n(inv, d * d, cPrime);
        const double spatial =
            pref / std::pow(det, 1.5) * ratio *
            scalarQuadraticTransition(insertion.first, insertion.second, uRot,
                                      wket.data(), cPrime, d);
        // CG_FewBody [eq:quadratic-cross], plan sec. 2 block convention.
        for (int a = 0; a < dimB; ++a)
          for (int b = 0; b < dimK; ++b)
            out[(size_t)(dimB * ka + a) * cols + (dimK * kb + b)] +=
                spatial * permBlock[(size_t)a * dimK + b];
      }
    }
  }
  return out;
}

std::vector<std::complex<double>>
spinIsospinPairTensor(const SpinIsospinSpace &bra, const SpinIsospinSpace &ket,
                      int pair, int component) {
  if (bra.particles != ket.particles)
    throw std::invalid_argument(
        "spinIsospinPairTensor: particles do not match");
  if (bra.wordCount != ket.wordCount)
    throw std::invalid_argument("spinIsospinPairTensor: word count mismatch");
  std::vector<std::complex<double>> out((size_t)bra.dim * ket.dim);
  for (int col = 0; col < ket.dim; ++col) {
    const std::vector<std::complex<double>> img =
        ket.applyPairTensor(ket.basis[(size_t)col], pair, component);
    for (int row = 0; row < bra.dim; ++row) {
      std::complex<double> sum(0.0, 0.0);
      for (size_t w = 0; w < img.size(); ++w)
        sum += bra.basis[(size_t)row][w] * img[w];
      out[(size_t)row * ket.dim + col] = sum;
    }
  }
  return out;
}

} // namespace gausscode
