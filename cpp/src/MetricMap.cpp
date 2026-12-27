// Canonical orthogonalization and operator congruence for the retained space
// (CG_FewBody [eq:canonical-transform], [eq:ritz]).
#include "gausscode/MetricMap.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <stdexcept>

#include <cblas.h>
#include <lapacke.h>

namespace gausscode {

std::uint64_t basisFingerprint(const Basis &basis) {
  std::uint64_t h = 1469598103934665603ULL;
  auto mix = [&](std::uint64_t v) {
    for (int k = 0; k < 8; ++k) {
      h ^= (v >> (8 * k)) & 0xffULL;
      h *= 1099511628211ULL;
    }
  };
  mix((std::uint64_t)basis.particles);
  mix((std::uint64_t)basis.dim);
  mix((std::uint64_t)basis.shapes);
  auto mixValues = [&](const std::vector<double> &v) {
    mix((std::uint64_t)v.size());
    for (double x : v) {
      std::uint64_t bits = 0;
      std::memcpy(&bits, &x, sizeof(bits));
      mix(bits);
    }
  };
  mixValues(basis.widths);
  mixValues(basis.directions);
  return h;
}

bool sameBasis(const Basis &a, const Basis &b) {
  if (a.particles != b.particles || a.dim != b.dim || a.shapes != b.shapes ||
      a.widths.size() != b.widths.size() ||
      a.directions.size() != b.directions.size())
    return false;
  auto equalValues = [](const std::vector<double> &x,
                        const std::vector<double> &y) {
    return x.empty() ||
           std::memcmp(x.data(), y.data(), x.size() * sizeof(double)) == 0;
  };
  return equalValues(a.widths, b.widths) &&
         equalValues(a.directions, b.directions);
}

CanonicalResult canonicalize(const std::vector<double> &normIn,
                             const std::vector<std::vector<double>> &operandsIn,
                             double overlapTolerance, double diagonalFloor,
                             const std::vector<double> *primitiveScale) {
  // Input matrices are row-major n x n; infer n from the square size.
  const int n = (int)std::lround(std::sqrt((double)normIn.size()));
  if (n < 1 || (size_t)n * n != normIn.size())
    throw std::invalid_argument("norm must be a square matrix");
  for (const auto &m : operandsIn)
    if (m.size() != normIn.size())
      throw std::invalid_argument("operand size does not match norm");
  if (!(overlapTolerance > 0 && overlapTolerance < 1))
    throw std::invalid_argument(
        "overlap tolerance must be between zero and one");
  if (!(std::isfinite(diagonalFloor) && diagonalFloor >= 0.0))
    throw std::invalid_argument(
        "diagonal floor must be finite and nonnegative");

  // Optional primitive scaling F (e.g. det(2B)^(3/4) at A=6): replace every
  // overlap/operator block by F M F before the diagonal floor and eigensolve.
  std::vector<double> norm = normIn;
  std::vector<std::vector<double>> operands = operandsIn;
  if (primitiveScale) {
    if ((int)primitiveScale->size() != n)
      throw std::invalid_argument("primitiveScale size does not match norm");
    const auto &F = *primitiveScale;
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        norm[(size_t)i * n + j] *= F[i] * F[j];
    for (auto &m : operands)
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          m[(size_t)i * n + j] *= F[i] * F[j];
  }

  // Drop near-null projected norms: keep diagonal entries strictly above
  // max(diagonalFloor, 1e-15 * max diagonal). This is the linear-dependence
  // guard distinct from the physical overlap_tolerance.
  double maxDiag = 0.0;
  for (int i = 0; i < n; ++i)
    maxDiag = std::max(maxDiag, norm[(size_t)i * n + i]);
  const double threshold = std::max(diagonalFloor, maxDiag * 1e-15);
  std::vector<int> ids;
  for (int i = 0; i < n; ++i)
    if (norm[(size_t)i * n + i] > threshold)
      ids.push_back(i);
  if (ids.empty())
    throw std::runtime_error("The projected basis is empty");
  const int m = (int)ids.size();

  // Scale the selected block to unit diagonal: scale[a] = 1/sqrt(N_aa).
  std::vector<double> scale(m);
  for (int a = 0; a < m; ++a)
    scale[a] = 1.0 / std::sqrt(norm[(size_t)ids[a] * n + ids[a]]);
  // Normalized overlap A_ab = scale[a] N_{id[a],id[b]} scale[b], stored
  // column-major because LAPACKE_dsyevd reads the lower triangle. dsyevd
  // returns eigenvalues w in ascending order.
  std::vector<double> A((size_t)m * m);
  for (int b = 0; b < m; ++b)
    for (int a = 0; a < m; ++a)
      A[(size_t)b * m + a] =
          scale[a] * norm[(size_t)ids[a] * n + ids[b]] * scale[b];
  std::vector<double> w(m);
  const lapack_int info =
      LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'V', 'L', m, A.data(), m, w.data());
  if (info != 0)
    throw std::runtime_error("LAPACKE_dsyevd failed in canonicalize");

  // Keep relative eigenvalues above overlapTolerance * w_max (w_max is the
  // last, largest eigenvalue). Dropping them removes redundant trial states.
  std::vector<int> keep;
  for (int k = 0; k < m; ++k)
    if (w[k] > w[m - 1] * overlapTolerance)
      keep.push_back(k);
  const int rank = (int)keep.size();
  if (rank == 0)
    throw std::runtime_error("The projected basis is empty");

  MetricMap map;
  map.inputShapes = n;
  map.selected = m;
  map.rank = rank;
  map.ids = ids;
  map.scale = scale;
  map.spectrum = w;
  map.overlapTolerance = overlapTolerance;
  map.diagonalFloor = diagonalFloor;
  map.C.assign((size_t)n * rank, 0.0);
  // Map T (m x rank, row-major): T[a][t] = scale[a]*U[a,keep[t]]/sqrt(w),
  // so T^T A T = I_rank. C applies T and restores the optional primitive
  // normalization F; c = C z maps orthonormal z to physical coefficients.
  std::vector<double> T((size_t)m * rank);
  for (int t = 0; t < rank; ++t) {
    const int k = keep[t];
    const double f = 1.0 / std::sqrt(w[k]);
    for (int a = 0; a < m; ++a) {
      const double tval = scale[a] * A[(size_t)k * m + a] * f;
      T[(size_t)a * rank + t] = tval;
      map.C[(size_t)ids[a] * rank + t] =
          (primitiveScale ? (*primitiveScale)[ids[a]] : 1.0) * tval;
    }
  }

  // Transform every operand by congruence: O_ret = T^T O T (restricted to the
  // retained diagonal-positive block), then symmetrize rounding asymmetry.
  CanonicalResult result;
  result.map = std::move(map);
  for (const auto &full : operands) {
    std::vector<double> Ms((size_t)m * m);
    for (int a = 0; a < m; ++a)
      for (int b = 0; b < m; ++b)
        Ms[(size_t)a * m + b] = full[(size_t)ids[a] * n + ids[b]];
    std::vector<double> B((size_t)m * rank, 0.0);
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, m, rank, m, 1.0,
                Ms.data(), m, T.data(), rank, 0.0, B.data(), rank);
    std::vector<double> out((size_t)rank * rank, 0.0);
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, rank, rank, m, 1.0,
                T.data(), rank, B.data(), rank, 0.0, out.data(), rank);
    for (int a = 0; a < rank; ++a)
      for (int b = a + 1; b < rank; ++b) {
        const double s =
            0.5 * (out[(size_t)a * rank + b] + out[(size_t)b * rank + a]);
        out[(size_t)a * rank + b] = out[(size_t)b * rank + a] = s;
      }
    result.operators.push_back(std::move(out));
  }
  return result;
}

} // namespace gausscode
