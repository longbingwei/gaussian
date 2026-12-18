// Rectangular retained-space block API for P4b (plan sec. 2). Maps primitive
// matrix elements between arbitrary bra and ket bases through their
// canonical metric maps C_B and C_K: block = C_B^T M C_K.
#include "gausscode/Blocks.h"

#include <stdexcept>
#include <string>

namespace gausscode {

namespace {

void validateMap(const MetricMap &map, const char *what) {
  if (map.inputShapes < 1 || map.rank < 1 || map.rank > map.inputShapes ||
      (int)map.C.size() != map.inputShapes * map.rank)
    throw std::invalid_argument(std::string("block: invalid ") + what +
                                " metric map");
}

} // namespace

std::vector<double> applyBlock(const MetricMap &bra, const MetricMap &ket,
                               const PrimitiveApply &op,
                               const std::vector<double> &cKet) {
  validateMap(bra, "bra");
  validateMap(ket, "ket");
  if (!op)
    throw std::invalid_argument("block: missing primitive operator");
  if ((int)cKet.size() != ket.rank)
    throw std::invalid_argument("block: ket coefficient size mismatch");
  // Physical ket coefficients c = C_K z or arbitrary retained coefficients.
  std::vector<double> cPrim((size_t)ket.inputShapes, 0.0);
  for (int a = 0; a < ket.inputShapes; ++a)
    for (int k = 0; k < ket.rank; ++k)
      cPrim[a] += ket.C[(size_t)a * ket.rank + k] * cKet[k];
  const std::vector<double> outc = op(cPrim);
  if ((int)outc.size() != bra.inputShapes)
    throw std::invalid_argument("block: primitive output size mismatch");
  // Dual vector on the bra space: C_B^T outc.
  std::vector<double> out((size_t)bra.rank, 0.0);
  for (int a = 0; a < bra.inputShapes; ++a)
    for (int k = 0; k < bra.rank; ++k)
      out[k] += bra.C[(size_t)a * bra.rank + k] * outc[a];
  return out;
}

BlockMatrix blockMatrix(const MetricMap &bra, const MetricMap &ket,
                        const PrimitiveApply &op) {
  validateMap(bra, "bra");
  validateMap(ket, "ket");
  if (!op)
    throw std::invalid_argument("block: missing primitive operator");
  BlockMatrix out;
  out.rows = bra.rank;
  out.cols = ket.rank;
  out.data.assign((size_t)out.rows * out.cols, 0.0);
  for (int c = 0; c < ket.rank; ++c) {
    std::vector<double> unit((size_t)ket.rank, 0.0);
    unit[c] = 1.0;
    const std::vector<double> col = applyBlock(bra, ket, op, unit);
    for (int r = 0; r < bra.rank; ++r)
      out.at(r, c) = col[r];
  }
  return out;
}

std::vector<double> applyBlockMatrix(const BlockMatrix &block,
                                     const std::vector<double> &c) {
  if (block.rows < 0 || block.cols < 0 ||
      (int)block.data.size() != block.rows * block.cols)
    throw std::invalid_argument("block: malformed matrix");
  if ((int)c.size() != block.cols)
    throw std::invalid_argument("block: coefficient size mismatch");
  std::vector<double> out((size_t)block.rows, 0.0);
  for (int r = 0; r < block.rows; ++r) {
    double s = 0.0;
    for (int col = 0; col < block.cols; ++col)
      s += block.at(r, col) * c[col];
    out[r] = s;
  }
  return out;
}

PrimitiveApply transposedPrimitiveApply(const PrimitiveApply &op, int rows,
                                        int cols) {
  if (!op)
    throw std::invalid_argument("block: missing primitive operator");
  if (rows < 1 || cols < 1)
    throw std::invalid_argument("block: invalid primitive dimensions");
  // M(row, col) = op(e_col)[row]; the returned action maps a vector of
  // length rows to the dual vector of length cols (M^T c).
  std::vector<double> M((size_t)rows * cols, 0.0);
  for (int c = 0; c < cols; ++c) {
    std::vector<double> unit((size_t)cols, 0.0);
    unit[(size_t)c] = 1.0;
    const std::vector<double> colv = op(unit);
    if ((int)colv.size() != rows)
      throw std::invalid_argument("block: primitive output size mismatch");
    for (int r = 0; r < rows; ++r)
      M[(size_t)r * cols + c] = colv[(size_t)r];
  }
  return [M = std::move(M), rows, cols](const std::vector<double> &c) {
    if ((int)c.size() != rows)
      throw std::invalid_argument(
          "block: transposed primitive coefficient size mismatch");
    std::vector<double> out((size_t)cols, 0.0);
    for (int r = 0; r < rows; ++r) {
      const double cr = c[(size_t)r];
      if (cr == 0.0)
        continue;
      for (int col = 0; col < cols; ++col)
        out[(size_t)col] += M[(size_t)r * cols + col] * cr;
    }
    return out;
  };
}

BlockMatrix transposeBlock(const BlockMatrix &block) {
  if (block.rows < 0 || block.cols < 0 ||
      (int)block.data.size() != block.rows * block.cols)
    throw std::invalid_argument("block: malformed matrix");
  BlockMatrix out;
  out.rows = block.cols;
  out.cols = block.rows;
  out.data.resize(block.data.size());
  for (int r = 0; r < block.rows; ++r)
    for (int c = 0; c < block.cols; ++c)
      out.at(c, r) = block.at(r, c);
  return out;
}

} // namespace gausscode
