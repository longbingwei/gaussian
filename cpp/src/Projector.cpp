// Gaussian many-body separable subset projectors (plan sec. 5 P3;
// CG_FewBody [eq:multi-project], [eq:multi-project-linear],
// [eq:multi-sep-force], [eq:multi-element]). Provides the small dense SPD
// algebra (LDL^T) and the reduced spectator-overlap form used by
// MultiForce.cpp; directElement builds the independent J_* reference form.
#include "gausscode/Projector.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

#include "gausscode/Geometry.h"

namespace gausscode {

namespace {

// LDL^T factorization of a small symmetric positive definite matrix:
// A = L D L^T with unit lower L; returns det(A) = prod D. A non-positive
// pivot means the projected width lost positive definiteness.
double ldlFactor(const double *A, int n, double *L, double *d) {
  for (int i = 0; i < n * n; ++i)
    L[i] = 0.0;
  double det = 1.0;
  for (int j = 0; j < n; ++j) {
    double sum = A[j * n + j];
    for (int k = 0; k < j; ++k)
      sum -= L[j * n + k] * L[j * n + k] * d[k];
    if (!(sum > 0.0))
      throw std::runtime_error("non-positive pivot in the projector algebra");
    d[j] = sum;
    det *= sum;
    L[j * n + j] = 1.0;
    for (int i = j + 1; i < n; ++i) {
      double s = A[i * n + j];
      for (int k = 0; k < j; ++k)
        s -= L[i * n + k] * L[j * n + k] * d[k];
      L[i * n + j] = s / sum;
    }
  }
  return det;
}

// Solve A x = b from the L D L^T factors: forward substitution y = L^-1 b,
// diagonal scaling y /= d, then backward substitution x = L^-T y.
void ldlSolve(const double *L, const double *d, int n, const double *b,
              double *x) {
  double y[16];
  for (int i = 0; i < n; ++i) {
    double s = b[i];
    for (int k = 0; k < i; ++k)
      s -= L[i * n + k] * y[k];
    y[i] = s;
  }
  for (int i = 0; i < n; ++i)
    y[i] /= d[i];
  for (int i = n - 1; i >= 0; --i) {
    double s = y[i];
    for (int k = i + 1; k < n; ++k)
      s -= L[k * n + i] * x[k];
    x[i] = s;
  }
}

// base^(3r/4) without the generic pow: (base^(3r))^(1/4). Used to turn the
// subset amplitude A_B into the reduced prefactor f in [eq:multi-element].
double quarterPow(double base, int r) {
  double v = 1.0;
  for (int i = 0; i < r; ++i)
    v *= base;
  v = v * v * v;
  return std::sqrt(std::sqrt(v));
}

// x^(3/2) = x sqrt(x), faster and more accurate than pow for scalar powers.
double threeHalves(double x) { return x * std::sqrt(x); }

// 1 / (det sqrt(det)) = det^(-3/2): the scalar overlap determinant factor
// of [eq:multi-element].
double inverseThreeHalves(double det) {
  const double inv = 1.0 / det;
  return inv * std::sqrt(inv);
}

// Full inverse and determinant of a small SPD matrix by LDL^T solving one
// unit column at a time; A is row-major symmetric and n <= 8.
void invertSpd(const double *A, int n, double *inverse, double &det) {
  double L[64], d[8];
  det = ldlFactor(A, n, L, d);
  double e[16], col[16];
  for (int c = 0; c < n; ++c) {
    for (int i = 0; i < n; ++i)
      e[i] = (i == c) ? 1.0 : 0.0;
    ldlSolve(L, d, n, e, col);
    for (int i = 0; i < n; ++i)
      inverse[i * n + c] = col[i];
  }
}

} // namespace

// Determinant of a small symmetric row-major matrix: explicit 1x1/2x2/3x3
// closed forms for the hot projector loop and LDL^T for s >= 4. s <= 0 is
// the empty-spectator convention det = 1.
double symmetricDeterminant(const double *A, int s) {
  if (s <= 0)
    return 1.0;
  if (s == 1)
    return A[0];
  if (s == 2)
    return A[0] * A[3] - A[1] * A[2];
  if (s == 3) {
    const double a = A[0], b = A[1], c = A[2];
    const double q = A[4], r = A[5], w = A[8];
    return a * (q * w - r * r) - b * (b * w - c * r) + c * (b * r - c * q);
  }
  double L[64] = {}, d[8] = {};
  return ldlFactor(A, s, L, d);
}

// Solve the symmetric positive definite system A x = b (row-major). Uses
// closed-form inverse entries for s <= 3 (multi-force hot path) and LDL^T
// for larger spectator spaces; s <= 0 has an empty solution.
void solveSymmetric(const double *A, int s, const double *b, double *x) {
  if (s <= 0)
    return;
  if (s <= 3) {
    // Closed forms on the symmetric matrix (fast path of the multi-force
    // kernel); s >= 4 falls back to LDL^T.
    const double det = symmetricDeterminant(A, s);
    if (s == 1) {
      x[0] = b[0] / A[0];
      return;
    }
    if (s == 2) {
      x[0] = (A[3] * b[0] - A[1] * b[1]) / det;
      x[1] = (-A[2] * b[0] + A[0] * b[1]) / det;
      return;
    }
    const double a = A[0], b0 = A[1], c = A[2];
    const double q = A[4], r = A[5], w = A[8];
    const double C00 = q * w - r * r;
    const double C01 = c * r - b0 * w;
    const double C02 = b0 * r - c * q;
    const double C11 = a * w - c * c;
    const double C12 = b0 * c - a * r;
    const double C22 = a * q - b0 * b0;
    x[0] = (C00 * b[0] + C01 * b[1] + C02 * b[2]) / det;
    x[1] = (C01 * b[0] + C11 * b[1] + C12 * b[2]) / det;
    x[2] = (C02 * b[0] + C12 * b[1] + C22 * b[2]) / det;
    return;
  }
  double L[64] = {}, d[8] = {};
  ldlFactor(A, s, L, d);
  ldlSolve(L, d, s, b, x);
}

// Enumerate all C(A,b) subsets in lexicographic order and build per-subset
// internal/spectator frames: r=b-1 Jacobi directions U spanning the subset
// motion (Helmert weights applied to J^T) and s=d-r orthonormal spectator
// directions L from a two-pass Gram-Schmidt complement.
SubsetFrames subsetFrames(int particles, int bodyRank) {
  if (particles < 2 || particles > 6)
    throw std::invalid_argument("subsetFrames supports A=2..6");
  if (bodyRank < 2 || bodyRank > std::min(4, particles))
    throw std::invalid_argument(
        "the subset body rank must satisfy 2 <= b <= min(4, A)");
  SubsetFrames out;
  out.particles = particles;
  out.bodyRank = bodyRank;
  const int d = particles - 1, r = bodyRank - 1, s = d - r;
  out.dim = d;
  out.internal = r;
  // Increasing subsets of {0..A-1} in lexicographic order (next_combination).
  std::vector<int> idx(bodyRank);
  std::iota(idx.begin(), idx.end(), 0);
  while (true) {
    out.subsets.push_back(idx);
    int p = bodyRank - 1;
    while (p >= 0 && idx[p] == particles - bodyRank + p)
      --p;
    if (p < 0)
      break;
    ++idx[p];
    for (int q = p + 1; q < bodyRank; ++q)
      idx[q] = idx[q - 1] + 1;
  }
  const int nsubset = (int)out.subsets.size();
  const Geometry geo(particles);
  const auto &jac = geo.jacobiT(); // A rows of d
  // Rows of helmert(bodyRank): Jacobi weights inside the subset. Row m has
  // 1/sqrt(m(m+2)) in columns 0..m and -(m+1)*scl in column m+1.
  std::vector<double> helmert((size_t)r * bodyRank, 0.0);
  for (int m = 0; m < r; ++m) {
    const double scl = 1.0 / std::sqrt((double)(m + 1) * (double)(m + 2));
    for (int p = 0; p <= m; ++p)
      helmert[(size_t)m * bodyRank + p] = scl;
    helmert[(size_t)m * bodyRank + (m + 1)] = -(m + 1.0) * scl;
  }
  out.U.assign((size_t)nsubset * d * r, 0.0);
  out.L.assign((size_t)nsubset * d * s, 0.0);
  for (int ss = 0; ss < nsubset; ++ss) {
    double *U = &out.U[(size_t)ss * d * r];
    for (int a = 0; a < d; ++a)
      for (int m = 0; m < r; ++m) {
        double sum = 0.0;
        for (int p = 0; p < bodyRank; ++p)
          sum += helmert[(size_t)m * bodyRank + p] *
                 jac[(size_t)out.subsets[ss][p] * d + a];
        U[a * r + m] = sum;
      }
    // Spectator frame L: two-pass Gram-Schmidt complement of U in R^d,
    // skipping coordinate directions already in the span (norm guard).
    double *L = &out.L[(size_t)ss * d * s];
    int col = 0;
    for (int e = 0; e < d && col < s; ++e) {
      double v[5] = {0, 0, 0, 0, 0};
      v[e] = 1.0;
      for (int pass = 0; pass < 2; ++pass) {
        for (int m = 0; m < r; ++m) {
          double dot = 0.0;
          for (int a = 0; a < d; ++a)
            dot += v[a] * U[a * r + m];
          for (int a = 0; a < d; ++a)
            v[a] -= dot * U[a * r + m];
        }
        for (int c = 0; c < col; ++c) {
          double dot = 0.0;
          for (int a = 0; a < d; ++a)
            dot += v[a] * L[a * s + c];
          for (int a = 0; a < d; ++a)
            v[a] -= dot * L[a * s + c];
        }
      }
      double norm = 0.0;
      for (int a = 0; a < d; ++a)
        norm += v[a] * v[a];
      if (norm > 1e-8) {
        const double inv = 1.0 / std::sqrt(norm);
        for (int a = 0; a < d; ++a)
          L[a * s + col] = v[a] * inv;
        ++col;
      }
    }
    if (col != s)
      throw std::runtime_error("Geometry frame construction failed");
  }
  return out;
}

// One-primitive Gaussian projection onto subset frame U (CG_FewBody
// [eq:multi-project]): with D = I - U U^T, M_B = kappa I_r + U^T B U and
// W_B = D B U,
//   B' = D B D + kappa U U^T - W_B M_B^-1 W_B^T,
//   v' = D v - W_B M_B^-1 U^T v,
//   A_B = ((2 kappa)^r / det M_B)^(3/2).
// L and s only describe the spectator split; the reduced data is computed in
// reduceSubset from B', v' and L.
ProjectedSubset projectSubset(const double *B, const double *v, int d,
                              const double *U, const double *L, int r,
                              double kappa) {
  if (r < 1 || r > 3)
    throw std::invalid_argument("projectSubset supports r=1..3 (b=2..4)");
  ProjectedSubset out;
  out.internal = r;
  const int s = d - r;
  // Cache BU = B U and UtBU = U^T B U; M_B = UtBU + kappa I.
  double BU[25], UtBU[9];
  for (int a = 0; a < d; ++a)
    for (int m = 0; m < r; ++m) {
      double sum = 0.0;
      for (int x = 0; x < d; ++x)
        sum += B[a * d + x] * U[x * r + m];
      BU[a * r + m] = sum;
    }
  for (int m = 0; m < r; ++m)
    for (int n = 0; n < r; ++n) {
      double sum = 0.0;
      for (int a = 0; a < d; ++a)
        sum += U[a * r + m] * BU[a * r + n];
      UtBU[m * r + n] = sum;
    }
  double M[9];
  for (int m = 0; m < r; ++m)
    for (int n = 0; n < r; ++n)
      M[m * r + n] = UtBU[m * r + n] + (m == n ? kappa : 0.0);
  double Minv[9];
  double detM = 1.0;
  invertSpd(M, r, Minv, detM);
  // Amplitude A_B = ((2 kappa)^r / det M_B)^(3/2).
  double twoKappaPower = 1.0;
  for (int i = 0; i < r; ++i)
    twoKappaPower *= 2.0 * kappa;
  out.amplitude = threeHalves(twoKappaPower / detM);
  // W = D B U = BU - U UtBU (d x r); D = I - U U^T.
  double W[25];
  for (int a = 0; a < d; ++a)
    for (int m = 0; m < r; ++m) {
      double sum = BU[a * r + m];
      for (int n = 0; n < r; ++n)
        sum -= U[a * r + n] * UtBU[n * r + m];
      W[a * r + m] = sum;
    }
  // DBD = D B D = B - U U^T B - W U^T (symmetrized product).
  double DBD[25];
  for (int a = 0; a < d; ++a)
    for (int x = 0; x < d; ++x) {
      double sum = B[a * d + x];
      for (int n = 0; n < r; ++n) {
        double UB = 0.0;
        for (int y = 0; y < d; ++y)
          UB += U[y * r + n] * B[y * d + x];
        sum -= U[a * r + n] * UB;
      }
      for (int m = 0; m < r; ++m)
        sum -= W[a * r + m] * U[x * r + m];
      DBD[a * d + x] = sum;
    }
  // B' = D B D + kappa U U^T - W M_B^-1 W^T.
  out.width.assign((size_t)d * d, 0.0);
  for (int a = 0; a < d; ++a)
    for (int x = 0; x < d; ++x) {
      double sum = DBD[a * d + x];
      for (int m = 0; m < r; ++m)
        sum += kappa * U[a * r + m] * U[x * r + m];
      for (int m = 0; m < r; ++m)
        for (int n = 0; n < r; ++n)
          sum -= W[a * r + m] * Minv[m * r + n] * W[x * r + n];
      out.width[(size_t)a * d + x] = sum;
    }
  // v' = D v - W M_B^-1 U^T v; the linear direction is projected by the
  // same inverse appearing in B'.
  out.direction.assign(d, 0.0);
  double Utv[3] = {}, MinvUtv[3] = {};
  for (int m = 0; m < r; ++m) {
    double sum = 0.0;
    for (int a = 0; a < d; ++a)
      sum += U[a * r + m] * v[a];
    Utv[m] = sum;
  }
  for (int m = 0; m < r; ++m) {
    double sum = 0.0;
    for (int n = 0; n < r; ++n)
      sum += Minv[m * r + n] * Utv[n];
    MinvUtv[m] = sum;
  }
  for (int a = 0; a < d; ++a) {
    double sum = v[a];
    for (int m = 0; m < r; ++m) {
      sum -= U[a * r + m] * Utv[m];
      sum -= W[a * r + m] * MinvUtv[m];
    }
    out.direction[a] = sum;
  }
  (void)s;
  (void)L;
  return out;
}

// Reduced overlap data of one projected subset in the convention of
// CG_FewBody [eq:multi-element]: S = L^T B' L, w = L^T v',
// f = A_B/(2 kappa)^(3r/4). The spectator dimension is s=d-r.
ReducedSubset reduceSubset(const ProjectedSubset &p, int d, const double *L,
                           int r, double kappa) {
  const int s = d - r;
  ReducedSubset out;
  out.S.assign((size_t)s * s, 0.0);
  out.w.assign(s, 0.0);
  out.f = p.amplitude / quarterPow(2.0 * kappa, r);
  // BL = B' L (d x s), then S = L^T (B' L); w = L^T v'.
  std::vector<double> BL((size_t)d * s, 0.0);
  for (int a = 0; a < d; ++a)
    for (int c = 0; c < s; ++c) {
      double sum = 0.0;
      for (int x = 0; x < d; ++x)
        sum += p.width[(size_t)a * d + x] * L[x * s + c];
      BL[(size_t)a * s + c] = sum;
    }
  for (int c = 0; c < s; ++c)
    for (int e = 0; e < s; ++e) {
      double sum = 0.0;
      for (int a = 0; a < d; ++a)
        sum += L[a * s + c] * BL[(size_t)a * s + e];
      out.S[(size_t)c * s + e] = sum;
    }
  for (int c = 0; c < s; ++c) {
    double sum = 0.0;
    for (int a = 0; a < d; ++a)
      sum += L[a * s + c] * p.direction[a];
    out.w[c] = sum;
  }
  return out;
}

// Scalar and linear elements of one subset between two reduced subsets:
// scalar = f_k f_l det(S_k+S_l)^(-3/2) and linear = scalar * w_k^T
// (S_k+S_l)^-1 w_l ([eq:multi-element], [eq:multi-project-linear]); both are
// zero-safeguarded for the empty spectator space s=0.
SubsetElement reducedElement(const ReducedSubset &k, const ReducedSubset &l,
                             int spectatorDim, bool withLinear) {
  SubsetElement out;
  const int s = spectatorDim;
  double sum[16];
  for (int i = 0; i < s * s; ++i)
    sum[i] = k.S[i] + l.S[i];
  const double det = s > 0 ? symmetricDeterminant(sum, s) : 1.0;
  out.scalar = k.f * l.f * (s > 0 ? inverseThreeHalves(det) : 1.0);
  if (withLinear && s > 0) {
    // CG_FewBody [eq:multi-project-linear]: spectator contraction
    // (L^T v'_k)^T (S_k + S_l)^-1 (L^T v'_l).
    double x[16] = {};
    solveSymmetric(sum, s, l.w.data(), x);
    double contraction = 0.0;
    for (int i = 0; i < s; ++i)
      contraction += k.w[i] * x[i];
    out.linear = out.scalar * contraction;
  }
  return out;
}

// Project and reduce one primitive for a given subset (convenience wrapper
// used by MultiForce.cpp and the element helpers below).
ReducedSubset reducePrimitive(const double *B, const double *v, int d,
                              const SubsetFrames &frames, int subset,
                              double kappa) {
  const int r = frames.internal;
  const double *U = &frames.U[((size_t)subset * d) * r];
  const double *L = &frames.L[((size_t)subset * d) * (d - r)];
  const ProjectedSubset p = projectSubset(B, v, d, U, L, r, kappa);
  return reduceSubset(p, d, L, r, kappa);
}

// Reduced-form element for one subset obtained by reducing both primitives
// and contracting their spectator data.
SubsetElement subsetElement(const double *Bk, const double *vk,
                            const double *Bl, const double *vl, int d,
                            const SubsetFrames &frames, int subset,
                            double kappa, bool withLinear) {
  const ReducedSubset k = reducePrimitive(Bk, vk, d, frames, subset, kappa);
  const ReducedSubset l = reducePrimitive(Bl, vl, d, frames, subset, kappa);
  return reducedElement(k, l, d - frames.internal, withLinear);
}

// Independent reference element for one subset: form the combined
// Gaussian integral in the orthogonal frame [U | L] directly as a single
// determinant (the J_* form), without the reduced overlap formulas. Used by
// TestProjector to validate reducedElement at finite spectator size.
SubsetElement directElement(const double *Bk, const double *vk,
                            const double *Bl, const double *vl, int d,
                            const SubsetFrames &frames, int subset,
                            double kappa, bool withLinear) {
  const int r = frames.internal, s = d - r;
  const double *U = &frames.U[((size_t)subset * d) * r];
  const double *L = &frames.L[((size_t)subset * d) * s];
  // Orthogonal frame W = [U | L] (d x d): frame widths have internal
  // blocks D_k, D_l, cross blocks F_k, F_l and spectator block G_k + G_l.
  double Wm[25] = {};
  for (int a = 0; a < d; ++a)
    for (int m = 0; m < r; ++m)
      Wm[a * d + m] = U[a * r + m];
  for (int a = 0; a < d; ++a)
    for (int c = 0; c < s; ++c)
      Wm[a * d + r + c] = L[a * s + c];
  auto frameWidth = [&](const double *B, double *D, double *F, double *G) {
    double Bh[25] = {};
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        double sum = 0.0;
        for (int x = 0; x < d; ++x)
          for (int y = 0; y < d; ++y)
            sum += Wm[x * d + a] * B[x * d + y] * Wm[y * d + b];
        Bh[a * d + b] = sum;
      }
    for (int i = 0; i < r; ++i)
      for (int j = 0; j < r; ++j)
        D[i * r + j] = Bh[i * d + j];
    for (int i = 0; i < r; ++i)
      for (int c = 0; c < s; ++c)
        F[i * s + c] = Bh[i * d + r + c];
    for (int c = 0; c < s; ++c)
      for (int e = 0; e < s; ++e)
        G[c * s + e] = Bh[(r + c) * d + r + e];
  };
  double Dk[9] = {}, Fk[16] = {}, Gk[16] = {};
  double Dl[9] = {}, Fl[16] = {}, Gl[16] = {};
  frameWidth(Bk, Dk, Fk, Gk);
  frameWidth(Bl, Dl, Fl, Gl);
  // Combined block matrix: (D_k+kappa I), (D_l+kappa I), F blocks and
  // G_k+G_l; its determinant gives the projected overlap.
  const int n = 2 * r + s;
  double J[64] = {};
  auto at = [&](int i, int j) -> double & { return J[i * n + j]; };
  for (int i = 0; i < r; ++i)
    for (int j = 0; j < r; ++j) {
      at(i, j) = Dk[i * r + j] + (i == j ? kappa : 0.0);
      at(r + i, r + j) = Dl[i * r + j] + (i == j ? kappa : 0.0);
    }
  for (int i = 0; i < r; ++i)
    for (int c = 0; c < s; ++c) {
      at(i, 2 * r + c) = Fk[i * s + c];
      at(2 * r + c, i) = Fk[i * s + c];
      at(r + i, 2 * r + c) = Fl[i * s + c];
      at(2 * r + c, r + i) = Fl[i * s + c];
    }
  for (int c = 0; c < s; ++c)
    for (int e = 0; e < s; ++e)
      at(2 * r + c, 2 * r + e) = Gk[c * s + e] + Gl[c * s + e];
  // Scalar part: ((2 kappa)^r / det J)^(3/2); linear part embeds both v's
  // in the 2r+s frame and contracts one solve of J.
  const double detJ = symmetricDeterminant(J, n);
  SubsetElement out;
  double twoKappaPower = 1.0;
  for (int i = 0; i < r; ++i)
    twoKappaPower *= 2.0 * kappa;
  out.scalar = threeHalves(twoKappaPower / detJ);
  if (withLinear && s > 0) {
    auto embed = [&](const double *v, int slot, double *a) {
      for (int i = 0; i < n; ++i)
        a[i] = 0.0;
      for (int i = 0; i < d; ++i) {
        double sum = 0.0;
        for (int x = 0; x < d; ++x)
          sum += Wm[x * d + i] * v[x];
        if (i < r)
          a[slot * r + i] = sum;
        else
          a[2 * r + (i - r)] = sum;
      }
    };
    double ak[16] = {}, al[16] = {}, x[16] = {};
    embed(vk, 0, ak);
    embed(vl, 1, al);
    solveSymmetric(J, n, al, x);
    double contraction = 0.0;
    for (int i = 0; i < n; ++i)
      contraction += ak[i] * x[i];
    out.linear = out.scalar * contraction;
  }
  return out;
}

// Sum the subset element over every b-particle subset (the full many-body
// projector element before the spatial projection weights are applied).
SubsetElement multiElement(int particles, int bodyRank, double kappa,
                           const double *Bk, const double *vk, const double *Bl,
                           const double *vl, int d, bool withLinear) {
  if (d != particles - 1)
    throw std::invalid_argument("multiElement: dim does not match particles");
  const SubsetFrames frames = subsetFrames(particles, bodyRank);
  SubsetElement total;
  for (int ss = 0; ss < (int)frames.subsets.size(); ++ss) {
    const SubsetElement e =
        subsetElement(Bk, vk, Bl, vl, d, frames, ss, kappa, withLinear);
    total.scalar += e.scalar;
    total.linear += e.linear;
  }
  return total;
}

} // namespace gausscode
