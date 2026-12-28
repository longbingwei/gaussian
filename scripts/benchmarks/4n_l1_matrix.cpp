// Intrinsic A=3,4 correlated Gaussian matrices. L=0 or natural-parity L=1.
// All physical widths are fm^-2. Common (2*pi)^(3*d/2) is omitted.
// P2/P3 are normalized cluster projectors. local2 = sum exp(-rij^2/Rloc^2).
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

template <int D> using Vec = std::array<double, D>;
template <int D> using Mat = std::array<Vec<D>, D>;
template <int D> double dot(const Vec<D> &x, const Vec<D> &y) {
  double s = 0;
  for (int i = 0; i < D; i++)
    s += x[i] * y[i];
  return s;
}
template <int D> Vec<D> mul(const Mat<D> &A, const Vec<D> &x) {
  Vec<D> y{};
  for (int i = 0; i < D; i++)
    y[i] = dot<D>(A[i], x);
  return y;
}
template <int D> double inv(const Mat<D> &A, Mat<D> &C) {
  if constexpr (D == 2) {
    double det = A[0][0] * A[1][1] - A[0][1] * A[0][1];
    C = {{{A[1][1] / det, -A[0][1] / det}, {-A[0][1] / det, A[0][0] / det}}};
    return det;
  } else {
    double a = A[0][0], b = A[0][1], c = A[0][2], d = A[1][1], e = A[1][2],
           f = A[2][2];
    double aa = d * f - e * e, bb = c * e - b * f, cc = b * e - c * d,
           dd = a * f - c * c, ee = b * c - a * e, ff = a * d - b * b;
    double det = a * aa + b * bb + c * cc;
    C = {{{aa / det, bb / det, cc / det},
          {bb / det, dd / det, ee / det},
          {cc / det, ee / det, ff / det}}};
    return det;
  }
}
template <int D, int I> struct Proj {
  static constexpr int S = D - I;
  Mat<S> a{};
  Vec<S> u{};
  double f{};
};
// Frame rows are spectator coordinates then cluster internal coordinates.
template <int D, int I>
Proj<D, I> project(const Mat<D> &A, const Vec<D> &u, const Mat<D> &frame,
                   double c) {
  constexpr int S = D - I;
  Mat<D> B{};
  Vec<D> v{};
  for (int i = 0; i < D; i++) {
    v[i] = dot<D>(frame[i], u);
    auto y = mul<D>(A, frame[i]);
    for (int j = 0; j <= i; j++)
      B[i][j] = B[j][i] = dot<D>(frame[j], y);
  }
  Mat<I> C{};
  double det;
  if constexpr (I == 1) {
    det = B[S][S] + c;
    C[0][0] = 1 / det;
  } else {
    Mat<I> P{};
    for (int i = 0; i < I; i++)
      for (int j = 0; j < I; j++)
        P[i][j] = B[S + i][S + j] + (i == j ? c : 0);
    det = inv<I>(P, C);
  }
  Proj<D, I> ret;
  double fac = std::pow(2 * c, 0.5 * I) / det;
  ret.f = fac * std::sqrt(fac);
  for (int i = 0; i < S; i++) {
    Vec<I> mixed{};
    for (int k = 0; k < I; k++)
      mixed[k] = B[i][S + k];
    auto w = mul<I>(C, mixed);
    ret.u[i] = v[i];
    for (int k = 0; k < I; k++)
      ret.u[i] -= w[k] * v[S + k];
    for (int j = 0; j < S; j++) {
      ret.a[i][j] = B[i][j];
      for (int k = 0; k < I; k++)
        ret.a[i][j] -= w[k] * B[j][S + k];
    }
  }
  return ret;
}
template <int D, int I, bool L1>
double pov(const Proj<D, I> &a, const Proj<D, I> &b) {
  constexpr int S = D - I;
  if constexpr (S == 0) {
    return L1 ? 0 : a.f * b.f;
  } else if constexpr (S == 1) {
    double v = a.a[0][0] + b.a[0][0], s = a.f * b.f / (v * std::sqrt(v));
    if constexpr (L1)
      return s * a.u[0] * b.u[0] / v;
    else
      return s;
  } else {
    double m = a.a[0][0] + b.a[0][0], n = a.a[1][1] + b.a[1][1],
           p = a.a[0][1] + b.a[0][1];
    double det = m * n - p * p, s = a.f * b.f / (det * std::sqrt(det));
    if constexpr (L1)
      return s *
             (a.u[0] * (n * b.u[0] - p * b.u[1]) +
              a.u[1] * (m * b.u[1] - p * b.u[0])) /
             det;
    else
      return s;
  }
}
template <int D, bool L1>
void calc(int N, int P, int W, const double *widths, const double *dirs,
          const double *weights, const double *pairframes,
          const double *tripleframes, double R, double Rloc, double *out) {
  constexpr int NP = (D + 1) * D / 2, NT = (D + 1) * D * (D - 1) / 6;
  const auto *B = reinterpret_cast<const Mat<D> *>(widths);
  const auto *V = reinterpret_cast<const Vec<D> *>(dirs);
  const auto *F2 = reinterpret_cast<const Mat<D> *>(pairframes);
  const auto *F3 = reinterpret_cast<const Mat<D> *>(tripleframes);
  const double c = 4 / (R * R), c_loc = 4 / (Rloc * Rloc);
  std::vector<std::array<Proj<D, 1>, NP>> p2(N * P);
  std::vector<std::array<Proj<D, 2>, NT>> p3(N * P);
#pragma omp parallel for
  for (int i = 0; i < N * P; i++) {
    for (int k = 0; k < NP; k++)
      p2[i][k] = project<D, 1>(B[i], V[i], F2[k], c);
    for (int k = 0; k < NT; k++)
      p3[i][k] = project<D, 2>(B[i], V[i], F3[k], c);
  }
#pragma omp parallel for schedule(dynamic, 2)
  for (int i = 0; i < N; i++)
    for (int j = 0; j <= i; j++) {
      const auto &a = B[i * P];
      const auto &u = V[i * P];
      double sum[2][6]{};
      for (int p = 0; p < P; p++) {
        int r = j * P + p;
        const auto &b = B[r];
        const auto &v = V[r];
        Mat<D> M{}, C{};
        for (int k = 0; k < D; k++)
          for (int l = 0; l < D; l++)
            M[k][l] = a[k][l] + b[k][l];
        double det = inv<D>(M, C), ov = 1 / (det * std::sqrt(det));
        double tr = 0, T = 0, inner = 1, extra = 0, rad = 0;
        for (int k = 0; k < D; k++) {
          tr += C[k][k];
          T += dot<D>(a[k], mul<D>(C, b[k]));
        }
        T *= 1.5;
        tr *= 3;
        auto cu = mul<D>(C, u), cv = mul<D>(C, v);
        if constexpr (L1) {
          inner = dot<D>(u, cv);
          extra = dot<D>(mul<D>(b, cu), mul<D>(a, cv));
          rad = 2 * dot<D>(cu, cv);
        }
        double terms[6] = {
            ov * inner, ov * (T * inner + extra), ov * (tr * inner + rad), 0, 0,
            0};
        for (int k = 0; k < NP; k++) {
          terms[3] += pov<D, 1, L1>(p2[i * P][k], p2[r][k]);
          const auto &n = F2[k][D - 1];
          double t = 1 / (1 + c_loc * dot<D>(n, mul<D>(C, n)));
          double vloc = inner;
          if constexpr (L1)
            vloc -= c_loc * t * dot<D>(cu, n) * dot<D>(cv, n);
          terms[5] += ov * t * std::sqrt(t) * vloc;
        }
        for (int k = 0; k < NT; k++)
          terms[4] += pov<D, 2, L1>(p3[i * P][k], p3[r][k]);
        for (int w = 0; w < W; w++)
          for (int k = 0; k < 6; k++)
            sum[w][k] += weights[w * P + p] * terms[k];
      }
      for (int w = 0; w < W; w++)
        for (int k = 0; k < 6; k++) {
          out[((w * 6 + k) * N + i) * N + j] =
              out[((w * 6 + k) * N + j) * N + i] = sum[w][k];
        }
    }
}
extern "C" void matrices(int d, int ell, int N, int P, int W, const double *b,
                         const double *u, const double *w, const double *pair,
                         const double *triple, double R, double Rloc,
                         double *out) {
  if (d == 2)
    calc<2, false>(N, P, W, b, u, w, pair, triple, R, Rloc, out);
  else if (d == 3 && ell == 0)
    calc<3, false>(N, P, W, b, u, w, pair, triple, R, Rloc, out);
  else if (d == 3 && ell == 1)
    calc<3, true>(N, P, W, b, u, w, pair, triple, R, Rloc, out);
}
