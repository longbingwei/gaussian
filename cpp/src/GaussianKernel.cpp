// SU(4) Gaussian matrix elements in orthonormal Jacobi coordinates.
// Formulas: docs/CG_FewBody.tex [eq:scalar], [eq:linear], [eq:pair],
// [eq:local-pair], [eq:valence-exchange] and [eq:two-body-kernels].
//
// Callers: gausscode::runKernel (cpp/src/Kernel.cpp) and the legacy
// Python reference (legacy/fewbody_cg/backend.py).
//
// Storage contract (row-major buffers from solver.spatial_matrices):
//   offsets[n+1]             ket j owns entries offsets[j]..offsets[j+1]-1;
//                            the first entry of every list is the identity
//                            (the unpermuted bra)
//   shapes[offsets[n]][d][d] ket widths O_p^T B O_p per stored entry
//   vectors[offsets[n]][d]   ket directions O_p^T v per stored entry
//   weights[offsets[n]]      weight per stored entry (already summed over
//                            identified permutations, [eq:valence-exchange])
//   pairFrames[npair][d][d]  row d-1 is n_ij^T; rows 0..d-2 span the
//                            spectators of [eq:pair]
// We sum one relative permutation because the operators commute with the
// spatial projector [eq:permutation-action]. The bra i is always the
// unpermuted primitive; only the ket (j, p) is rotated. The weights are
// invariant under p -> p^-1, so O_p and its transpose give the same sum.
// At A=6 shapes symmetric under the valence exchange tau=(5 6) store one
// representative of each pair {p, tau p} with the combined weight
// [eq:valence-exchange].
//
// Output out[n][n][8] holds eight symmetric (n, n) matrices, written in
// both triangles. Entry k of out[i][j] is
//   sum_p w_p <G_i | O_k | G_{j,p}>  with the common (2*pi)^(3d/2)
//   prefactor of [eq:scalar] dropped:
//   0: L=0 overlap N     1: L=0 T/K     2: L=0 V/g   3: L=0 rho^2
//   4: L=1 overlap N     5: L=1 T/K     6: L=1 V/g   7: L=1 rho^2
// The L=1 group is filled only at d=4 (A=5). Every slot includes the
// overlap N. T/K carries K = hbar^2/m_N; V/g has the pair strength g
// factored out (g = V_c for the local force); rho^2 is [eq:H].
//
// Index letters in this file: i = bra shape, j = ket shape, p = stored
// ket permutation entry, k = pair index (npair loops) or, locally, a
// matrix-element or slot index; projectPair's i, j are spectator rows.
// The note uses k, l for primitive (shape) indices and i, j for
// particles; its appendix maps the conventions.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

template <int d> using Vector = std::array<double, d>;
template <int d> using Matrix = std::array<Vector<d>, d>;

template <int d>
static Vector<d> multiply(const Matrix<d> &a, const Vector<d> &v) {
  Vector<d> y{};
  for (int i = 0; i < d; ++i)
    for (int j = 0; j < d; ++j)
      y[i] += a[i][j] * v[j];
  return y;
}

template <int d> static double dot(const Vector<d> &x, const Vector<d> &y) {
  double value = 0;
  for (int i = 0; i < d; ++i)
    value += x[i] * y[i];
  return value;
}

// LDL^T on a positive definite matrix. The product of diagonal pivots is det.
// CG_FewBody [eq:scalar]: C = (B_i+B_j)^-1 in inv and det(B_i+B_j) as return.
template <int d> static double invert(Matrix<d> m, Matrix<d> &inv) {
  Vector<d> reciprocal{};
  double det = 1;
  for (int k = 0; k < d; ++k) {
    det *= m[k][k];
    reciprocal[k] = 1 / m[k][k];
    for (int i = k + 1; i < d; ++i) {
      m[i][k] *= reciprocal[k];
      for (int j = k + 1; j < d; ++j)
        m[i][j] -= m[i][k] * m[k][j];
    }
  }
  for (int col = 0; col < d; ++col) {
    Vector<d> v{};
    v[col] = 1;
    for (int i = col + 1; i < d; ++i)
      for (int k = col; k < i; ++k)
        v[i] -= m[i][k] * v[k];
    for (int i = d - 1; i >= 0; --i) {
      v[i] *= reciprocal[i];
      for (int j = i + 1; j < d; ++j)
        v[i] -= m[j][i] * v[j];
      inv[i][col] = v[i];
    }
  }
  return det;
}

// Determinant of the (d-1)x(d-1) spectator width sum used by addPair at
// d=5 (A=6), where no closed cofactor form is kept.
template <int d> static double positiveDeterminant(Matrix<d> m) {
  double det = 1.;
  for (int k = 0; k < d; ++k) {
    const double pivot = m[k][k];
    det *= pivot;
    const double reciprocal = 1. / pivot;
    for (int i = k + 1; i < d; ++i) {
      const double scale = m[i][k] * reciprocal;
      for (int j = k + 1; j <= i; ++j)
        m[i][j] -= scale * m[j][k];
    }
  }
  return det;
}

// For a pair-adapted Gaussian, the normalized pair function has already
// been factored out. Only spectator coordinates enter the overlap.
template <int d> struct SpectatorGaussian {
  Matrix<d - 1> width{};
  Vector<d - 1> direction{};
  double prefactor{};
};

template <int d>
static SpectatorGaussian<d> projectPair(const Matrix<d> &a, const Vector<d> &u,
                                        const Matrix<d> &frame,
                                        double formWidth) {
  // CG_FewBody [eq:pair]: Schur complement after integrating the last
  // coordinate against the normalized pair form factor. Its conditional
  // mean shifts the linear factor. The returned spectator width and
  // direction are B' and v' of [eq:pair] in frame rows 0..d-2.
  // prefactor is the per-side reduced-overlap factor
  // A_B / (2 kappa)^(3/4) = (sqrt(2 kappa)/q)^(3/2); it absorbs the
  // internal-space determinant and the dropped (2*pi) factors. For a
  // general b-body projector with r = b-1 spectators the exponent of
  // (2 kappa) is 3r/4 (docs/archive/audit.md finding 3).
  const auto &normal = frame[d - 1];
  const auto an = multiply<d>(a, normal);
  const double q = dot<d>(normal, an) + formWidth;
  const double component = dot<d>(u, normal);
  // Per-side factor: scale = sqrt(2 kappa)/q, prefactor = scale^(3/2).
  const double scale = std::sqrt(2 * formWidth) / q;
  SpectatorGaussian<d> result;
  result.prefactor = scale * std::sqrt(scale);
  for (int i = 0; i < d - 1; ++i) {
    const auto &e = frame[i];
    const double mixed = dot<d>(e, an);
    result.direction[i] = dot<d>(e, u) - component * mixed / q;
    for (int j = 0; j <= i; ++j) {
      const double w = dot<d>(e, multiply<d>(a, frame[j])) -
                       mixed * dot<d>(frame[j], an) / q;
      result.width[i][j] = result.width[j][i] = w;
    }
  }
  return result;
}

// CG_FewBody [eq:pair]: because the separable operator is a projector, its
// matrix element is the overlap of the two pair-projected Gaussians,
//   weight * pref_a * pref_b / det(B'+C')^(3/2)
// over the d-1 spectator rows, with per-side reduced-overlap factors
// pref = A_B/(2 kappa)^(3/4) from projectPair. The pair factor integrates
// to unity. The
// P-wave term (entering scalar sums[6] only at d=4) contracts the two
// linear factors with the inverse spectator width as in [eq:linear],
// q = v'^T C' v''. Cofactors cover d=3,4, an LDL^T determinant d=5, and
// a 1x1 determinant d=2. At d=1 the spectator space is empty, the
// determinant is one, and the projection carries the whole overlap as in
// [eq:two-body-kernels].
template <int d>
static void addPair(const SpectatorGaussian<d> &a,
                    const SpectatorGaussian<d> &b, double weight,
                    double &scalar, double &linear) {
  // For d=1 the pair coordinate is the whole space and the normalized
  // pair projection already carries the full overlap.
  double determinant = 1.0;
  double numerator = 0.0;
  if constexpr (d > 1) {
    const double m00 = a.width[0][0] + b.width[0][0];
    determinant = m00;
    if constexpr (d == 3 || d == 4) {
      const double m11 = a.width[1][1] + b.width[1][1];
      const double m01 = a.width[0][1] + b.width[0][1];
      determinant = m00 * m11 - m01 * m01;
    }
    if constexpr (d == 4) {
      const double m11 = a.width[1][1] + b.width[1][1];
      const double m01 = a.width[0][1] + b.width[0][1];
      const double m02 = a.width[0][2] + b.width[0][2];
      const double m12 = a.width[1][2] + b.width[1][2];
      const double m22 = a.width[2][2] + b.width[2][2];
      const double cof00 = m11 * m22 - m12 * m12;
      const double cof01 = m02 * m12 - m01 * m22;
      const double cof02 = m01 * m12 - m02 * m11;
      const double cof11 = m00 * m22 - m02 * m02;
      const double cof12 = m01 * m02 - m00 * m12;
      const double cof22 = determinant;
      determinant = m00 * cof00 + m01 * cof01 + m02 * cof02;
      const auto &u = a.direction;
      const auto &v = b.direction;
      numerator = u[0] * (cof00 * v[0] + cof01 * v[1] + cof02 * v[2]) +
                  u[1] * (cof01 * v[0] + cof11 * v[1] + cof12 * v[2]) +
                  u[2] * (cof02 * v[0] + cof12 * v[1] + cof22 * v[2]);
    }
    if constexpr (d == 5) {
      Matrix<4> sum{};
      for (int i = 0; i < 4; ++i)
        for (int j = 0; j <= i; ++j)
          sum[i][j] = a.width[i][j] + b.width[i][j];
      determinant = positiveDeterminant<4>(sum);
    }
  }
  const double overlap = weight * a.prefactor * b.prefactor /
                         (determinant * std::sqrt(determinant));
  scalar += overlap;
  if constexpr (d == 4)
    linear += overlap * numerator / determinant;
}

template <int d>
static void compute(int count, const int *offsets, const double *shapes,
                    const double *global, const double *weights,
                    const double *pairFrames, double range, bool separable,
                    double *out) {
  constexpr int npair = d * (d + 1) / 2;
  const double formWidth = 4 / (range * range);
  const auto *widths = reinterpret_cast<const Matrix<d> *>(shapes);
  const auto *vectors = reinterpret_cast<const Vector<d> *>(global);
  const auto *frames = reinterpret_cast<const Matrix<d> *>(pairFrames);
  const int entries = offsets[count];
  std::vector<std::array<SpectatorGaussian<d>, npair>> projected;
  if (separable) {
    // Precompute a projected primitive for each stored width entry and pair.
    // The triangular bra-ket loop reuses these single-primitive results.
    projected.resize(entries);
#pragma omp parallel for
    for (int j = 0; j < entries; ++j)
      for (int k = 0; k < npair; ++k)
        projected[j][k] =
            projectPair<d>(widths[j], vectors[j], frames[k], formWidth);
  }

  // Sweep blocks of ket rows so the spectators of one block stay in cache
  // while every bra row i >= j0 visits them. The visit order of the (i, j)
  // pairs changes; each pair's arithmetic does not.
  const double perKet = (entries / static_cast<double>(count)) * npair *
                        static_cast<double>(sizeof(SpectatorGaussian<d>));
  const int blockRows = std::max(1, static_cast<int>(15e6 / perKet));
  for (int j0 = 0; j0 < count; j0 += blockRows) {
    const int j1 = std::min(count, j0 + blockRows);
    // Each worker owns a triangular row and mirrors its matrix elements.
#pragma omp parallel for schedule(dynamic, 1)
    for (int i = j0; i < count; ++i) {
      const auto &a = widths[offsets[i]];
      const auto &u = vectors[offsets[i]];
      for (int j = j0; j <= std::min(i, j1 - 1); ++j) {
        // sums[0..3] collect L=0 and sums[4..7] L=1 (d=4 only), as
        // (overlap, T/K, V/g, rho^2). The interaction slot sums all pairs,
        // with g denoting the scalar strength.
        // CG_FewBody [eq:scalar]: N = w_p / det(B_i+B_{j,p})^(3/2),
        // t = T/(K N) = 3/2 tr(B_i C B_{j,p}), s = rho^2/N = 3 tr(C).
        std::array<double, 8> sums{};
        for (int p = offsets[j]; p < offsets[j + 1]; ++p) {
          const double weight = weights[p];
          if (weight == 0.0)
            continue;
          const auto &b = widths[p];
          const auto &v = vectors[p];
          Matrix<d> sum, cov;
          for (int k = 0; k < d; ++k)
            for (int l = 0; l < d; ++l)
              sum[k][l] = a[k][l] + b[k][l];
          const double det = invert<d>(sum, cov);
          const double overlap = weight / (det * std::sqrt(det));
          double trace = 0, kinetic = 0;
          for (int k = 0; k < d; ++k) {
            trace += cov[k][k];
            kinetic += dot<d>(a[k], multiply<d>(cov, b[k]));
          }
          trace *= 3;
          kinetic *= 1.5;
          sums[0] += overlap;
          sums[1] += overlap * kinetic;
          sums[3] += overlap * trace;
          Vector<d> cu{}, cv{};
          double inner = 0.;
          if constexpr (d == 4) {
            // CG_FewBody [eq:linear]: Wick contractions of the L=1
            // factors u.T X_z and v.T X_z.
            cu = multiply<d>(cov, u);
            cv = multiply<d>(cov, v);
            inner = dot<d>(u, cv);
            sums[4] += overlap * inner;
            sums[5] += overlap * (kinetic * inner + dot<d>(multiply<d>(b, cu),
                                                           multiply<d>(a, cv)));
            sums[7] += overlap * (trace * inner + 2 * dot<d>(cu, cv));
          }
          for (int k = 0; k < npair; ++k) {
            if (separable) {
              addPair<d>(projected[offsets[i]][k], projected[p][k], weight,
                         sums[2], sums[6]);
            } else {
              // CG_FewBody [eq:local-pair]: the local Gaussian adds
              // formWidth*n*n.T to the sum width. The determinant lemma
              // gives the overlap ratio (1 + kappa n^T C n)^(-3/2), and
              // the rank-one inverse update gives the P contraction in
              // sums[6] (d=4 only).
              const auto &n = frames[k][d - 1];
              const double update =
                  formWidth / (1. + formWidth * dot<d>(n, multiply<d>(cov, n)));
              const double ratio = update / formWidth;
              const double norm = overlap * ratio * std::sqrt(ratio);
              sums[2] += norm;
              if constexpr (d == 4)
                sums[6] +=
                    norm * (inner - update * dot<d>(cu, n) * dot<d>(cv, n));
            }
          }
        }
        // Size_t indexing: (i*count + j)*8 overflows 32-bit int for
        // count >= 16385 (plan sec. 4 P2).
        const std::size_t ij = (static_cast<std::size_t>(i) * count + j) * 8;
        const std::size_t ji = (static_cast<std::size_t>(j) * count + i) * 8;
        for (int k = 0; k < 8; ++k) {
          out[ij + k] = sums[k];
          out[ji + k] = sums[k];
        }
      }
    }
  }
}

// ctypes interface; the buffer layout and slot map are documented at the
// top of this file. d = A-1 (1..5), count = n, range = R in fm, and
// separable selects the SU(4) rank-one projector force
// ([eq:separable-force]) over the local Gaussian ([eq:local-force]).
extern "C" void make_matrices(int d, int count, const int *offsets,
                              const double *widths, const double *vectors,
                              const double *weights, const double *pairFrames,
                              double range, int separable, double *out) {
  if (d == 1)
    compute<1>(count, offsets, widths, vectors, weights, pairFrames, range,
               separable, out);
  if (d == 2)
    compute<2>(count, offsets, widths, vectors, weights, pairFrames, range,
               separable, out);
  if (d == 3)
    compute<3>(count, offsets, widths, vectors, weights, pairFrames, range,
               separable, out);
  if (d == 4)
    compute<4>(count, offsets, widths, vectors, weights, pairFrames, range,
               separable, out);
  if (d == 5)
    compute<5>(count, offsets, widths, vectors, weights, pairFrames, range,
               separable, out);
}
