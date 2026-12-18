#include "gausscode/MetricMap.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <cblas.h>
#include <lapacke.h>

namespace gausscode {

CanonicalResult canonicalize(const std::vector<double> &normIn,
                             const std::vector<std::vector<double>> &operandsIn,
                             double overlapTolerance, double diagonalFloor,
                             const std::vector<double> *primitiveScale) {
  const int n = (int)std::lround(std::sqrt((double)normIn.size()));
  if (n < 1 || (size_t)n * n != normIn.size())
    throw std::invalid_argument("norm must be a square matrix");
  for (const auto &m : operandsIn)
    if (m.size() != normIn.size())
      throw std::invalid_argument("operand size does not match norm");
  if (!(overlapTolerance > 0 && overlapTolerance < 1))
    throw std::invalid_argument(
        "overlap tolerance must be between zero and one");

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

  std::vector<double> scale(m);
  for (int a = 0; a < m; ++a)
    scale[a] = 1.0 / std::sqrt(norm[(size_t)ids[a] * n + ids[a]]);
  // Normalized overlap, column-major (m x m); dsyevd reads the lower triangle.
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
  // T (m x rank, row-major): T[a][t] = scale[a] * U[a, keep[t]] / sqrt(w).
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
