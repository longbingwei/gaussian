#ifndef GAUSSCODE_BLOCKS_H
#define GAUSSCODE_BLOCKS_H

#include <functional>
#include <vector>

#include "MetricMap.h"

namespace gausscode {

// Rectangular matrix of a retained-space transition block, row-major.
struct BlockMatrix {
  int rows{0};
  int cols{0};
  std::vector<double> data;

  double &at(int r, int c) { return data[(size_t)r * cols + c]; }
  double at(int r, int c) const { return data[(size_t)r * cols + c]; }
  bool empty() const { return rows == 0 || cols == 0; }
};

// Primitive-space action of an operator O: given a ket vector of length
// ket.inputShapes, return a bra vector of length bra.inputShapes. The
// callback owns any kernel assembly and may omit unselected primitive rows;
// the block layer applies the canonical maps C_B and C_K.
using PrimitiveApply =
    std::function<std::vector<double>(const std::vector<double> &)>;

// Plan sec. 2 operator convention:
//   block(B,K,O) = C_B^T M C_K,  apply(B,K,O,c) = block(B,K,O) c.
// The output is a dual vector on B; it becomes an orthonormal source only
// after the adjoint of the bra metric map is applied. Dimensions may be
// rectangular (rank_B != rank_K, inputShapes_B != inputShapes_K), and the
// implementation never allocates a square primitive matrix.
BlockMatrix blockMatrix(const MetricMap &bra, const MetricMap &ket,
                        const PrimitiveApply &op);

std::vector<double> applyBlock(const MetricMap &bra, const MetricMap &ket,
                               const PrimitiveApply &op,
                               const std::vector<double> &cKet);

// Multiply an already normalized rectangular block by a coefficient vector.
std::vector<double> applyBlockMatrix(const BlockMatrix &block,
                                     const std::vector<double> &c);

// Reverse adjoint in the real convention: (block(B,K,O))^T is the block
// with bra and ket spaces exchanged and the transposed primitive action.
BlockMatrix transposeBlock(const BlockMatrix &block);

// Transposed primitive action: op maps ket primitive coefficients (length
// cols) to bra matrix elements (length rows). Returns the action of the
// transposed primitive matrix (bra coefficients of length rows to ket
// dual vectors of length cols), formed by applying op to the cols unit
// vectors. Used to feed the source builder's ket -> bra convention with a
// transition operator stored in the opposite orientation.
PrimitiveApply transposedPrimitiveApply(const PrimitiveApply &op, int rows,
                                        int cols);

} // namespace gausscode

#endif
