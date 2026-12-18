#ifndef GAUSSCODE_METRICMAP_H
#define GAUSSCODE_METRICMAP_H

#include <vector>

namespace gausscode {

// Canonical orthogonalization map of CG_FewBody [eq:canonical-transform],
// [eq:ritz]: C with C^T N C = I mapping orthonormal coefficients z to
// physical coefficients c (c = C z) for the retained states.
struct MetricMap {
  int inputShapes{0};
  int selected{0};           // |S|
  int rank{0};               // retained states
  std::vector<int> ids;      // S: original indices of the selected rows
  std::vector<double> scale; // D_ii = 1/sqrt(N_ii) over the selected rows
  // Normalized overlap eigenvalues of the selected block, ascending; the
  // retained states are the last rank entries. The discarded eigenvalues
  // next to spectrum[selected - rank] and the ratio
  // spectrum.back()*overlapTolerance report the tolerance neighborhood.
  std::vector<double> spectrum;
  double overlapTolerance{
      0.0};                  // relative tolerance of [eq:canonical-transform]
  double diagonalFloor{0.0}; // absolute diagonal floor
  std::vector<double> C;     // inputShapes x rank, row-major
};

struct CanonicalResult {
  MetricMap map;
  std::vector<std::vector<double>>
      operators; // rank x rank row-major, symmetric
};

// Drop diagonals <= max(diagonalFloor, 1e-15*max(diag)); keep relative
// eigenvalues > overlapTolerance*max; optional primitiveScale is F (e.g.
// det(2B)^(3/4) for A=6): the input norm and operands are replaced by
// F N F and F M F first. Throws std::runtime_error when nothing survives.
CanonicalResult
canonicalize(const std::vector<double> &norm,
             const std::vector<std::vector<double>> &operands,
             double overlapTolerance, double diagonalFloor = 0.0,
             const std::vector<double> *primitiveScale = nullptr);

} // namespace gausscode

#endif
