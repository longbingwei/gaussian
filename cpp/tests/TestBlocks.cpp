// P4b-1 rectangular block API checks: C_B^T M C_K normalization, apply,
// transpose adjoint and rectangular/selected spaces.
#include "TestHarness.h"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "gausscode/Blocks.h"

using namespace gausscode;

namespace {

MetricMap makeMap(int inputShapes, int rank, std::vector<double> c) {
  MetricMap map;
  map.inputShapes = inputShapes;
  map.selected = inputShapes;
  map.rank = rank;
  map.C = std::move(c);
  return map;
}

} // namespace

int main() {
  // Primitive bra 3 x ket 4 matrix M, with nontrivial canonical maps
  // C_B: 3 x 2 and C_K: 4 x 3 (so both primitive and retained spaces are
  // rectangular).
  const int nBra = 3, nKet = 4;
  std::vector<double> M((size_t)nBra * nKet);
  for (int i = 0; i < nBra; ++i)
    for (int j = 0; j < nKet; ++j)
      M[(size_t)i * nKet + j] = 0.5 + 0.7 * i - 0.3 * j + 0.11 * i * j;
  const MetricMap bra = makeMap(nBra, 2, {1.0, 0.2, -0.4, 0.3, 1.1, 0.5});
  const MetricMap ket = makeMap(
      nKet, 3, {1.0, 0.0, 0.2, 0.1, 1.0, -0.3, -0.2, 0.4, 1.0, 0.3, -0.1, 0.8});
  const PrimitiveApply op = [&](const std::vector<double> &w) {
    if ((int)w.size() != nKet)
      throw std::invalid_argument("op: wrong ket size");
    std::vector<double> out((size_t)nBra, 0.0);
    for (int i = 0; i < nBra; ++i)
      for (int j = 0; j < nKet; ++j)
        out[i] += M[(size_t)i * nKet + j] * w[j];
    return out;
  };
  // Reference C_B^T M C_K.
  std::vector<double> expected((size_t)bra.rank * ket.rank, 0.0);
  for (int r = 0; r < bra.rank; ++r)
    for (int c = 0; c < ket.rank; ++c) {
      double s = 0.0;
      for (int i = 0; i < nBra; ++i)
        for (int j = 0; j < nKet; ++j)
          s += bra.C[(size_t)i * bra.rank + r] * M[(size_t)i * nKet + j] *
               ket.C[(size_t)j * ket.rank + c];
      expected[(size_t)r * ket.rank + c] = s;
    }
  const BlockMatrix block = blockMatrix(bra, ket, op);
  CHECK(block.rows == bra.rank);
  CHECK(block.cols == ket.rank);
  double maxErr = 0.0;
  for (int r = 0; r < bra.rank; ++r)
    for (int c = 0; c < ket.rank; ++c)
      maxErr = std::max(maxErr, std::fabs(block.at(r, c) -
                                          expected[(size_t)r * ket.rank + c]));
  CHECK(maxErr < 1e-14);

  const std::vector<double> coeff = {0.4, -1.2, 0.7};
  const std::vector<double> applied = applyBlock(bra, ket, op, coeff);
  const std::vector<double> appliedMatrix = applyBlockMatrix(block, coeff);
  for (int r = 0; r < bra.rank; ++r) {
    double want = 0.0;
    for (int c = 0; c < ket.rank; ++c)
      want += expected[(size_t)r * ket.rank + c] * coeff[c];
    CHECK_CLOSE(applied[r], want, 1e-14);
    CHECK_CLOSE(appliedMatrix[r], want, 1e-14);
  }

  // Reverse adjoint: block(K,B,M^T) = block(B,K,M)^T.
  const PrimitiveApply opT = [&](const std::vector<double> &w) {
    if ((int)w.size() != nBra)
      throw std::invalid_argument("opT: wrong ket size");
    std::vector<double> out((size_t)nKet, 0.0);
    for (int j = 0; j < nKet; ++j)
      for (int i = 0; i < nBra; ++i)
        out[j] += M[(size_t)i * nKet + j] * w[i];
    return out;
  };
  const BlockMatrix blockT = transposeBlock(block);
  const BlockMatrix reverse = blockMatrix(ket, bra, opT);
  CHECK(blockT.rows == ket.rank);
  CHECK(blockT.cols == bra.rank);
  for (int r = 0; r < ket.rank; ++r)
    for (int c = 0; c < bra.rank; ++c)
      CHECK_CLOSE(blockT.at(r, c), reverse.at(r, c), 1e-14);
  for (int r = 0; r < bra.rank; ++r)
    for (int c = 0; c < ket.rank; ++c)
      CHECK_CLOSE(block.at(r, c), reverse.at(c, r), 1e-14);

  // Validation errors.
  bool threw = false;
  try {
    (void)applyBlock(bra, ket, op, {1.0, 2.0});
  } catch (const std::invalid_argument &) {
    threw = true;
  }
  CHECK(threw);
  threw = false;
  try {
    (void)blockMatrix(bra, ket, [&](const std::vector<double> &) {
      return std::vector<double>{1.0};
    });
  } catch (const std::invalid_argument &) {
    threw = true;
  }
  CHECK(threw);
  std::printf("  rectangular block %dx%d, max error %.3e\n", block.rows,
              block.cols, maxErr);
  return gausscode_test::finish("TestBlocks");
}
