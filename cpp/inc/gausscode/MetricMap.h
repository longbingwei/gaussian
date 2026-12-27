#ifndef GAUSSCODE_METRICMAP_H
#define GAUSSCODE_METRICMAP_H

#include <cstdint>
#include <vector>

#include "Basis.h"

namespace gausscode {

// Canonical orthogonalization map of CG_FewBody [eq:canonical-transform],
// [eq:ritz]: C with C^T N C = I mapping orthonormal coefficients z to
// physical coefficients c (c = C z) for the retained states.
//
// The map is built in two stages: select rows with positive diagonal, factor
// out D = diag(1/sqrt(N_ii)), diagonalize the normalized overlap, and retain
// eigenvectors above the relative tolerance. C combines D^-1, the retained
// eigenvectors and any primitive normalization F, so c = C z lives in the
// original fixture normalization while z is orthonormal (z^T z = c^T N c).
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
  std::vector<double> C;     // inputShapes x rank, row-major (c = C z)
  // FNV-1a fingerprint of the Basis the map was built from (explicit
  // sectors; 0 when the map has no registered basis). Paired with
  // SourceTerm basis hashes so a primitive operator cannot be silently
  // combined with a map of a different basis.
  std::uint64_t basisHash{0};
};

// FNV-1a fingerprint of a Basis (particles, dim, shapes, widths and
// directions); scale sensitive, so uniformly rescaled widths give a
// different fingerprint.
std::uint64_t basisFingerprint(const Basis &basis);
// Exact bitwise equality of basis contents (including the sign of zero),
// used to verify cache-key fingerprints before reusing cached setup.
bool sameBasis(const Basis &a, const Basis &b);

struct CanonicalResult {
  MetricMap map;
  std::vector<std::vector<double>>
      operators; // rank x rank row-major, symmetric
};

// Drop diagonals <= max(diagonalFloor, 1e-15*max(diag)); keep relative
// eigenvalues > overlapTolerance*max; optional primitiveScale is F (e.g.
// det(2B)^(3/4) for A=6): the input norm and operands are replaced by
// F N F and F M F first. Throws std::runtime_error when nothing survives.
//
// Operands are transformed by the same congruence T^T M T and symmetrized, so
// the returned rank x rank matrices act on the orthonormal coefficients z.
CanonicalResult
canonicalize(const std::vector<double> &norm,
             const std::vector<std::vector<double>> &operands,
             double overlapTolerance, double diagonalFloor = 0.0,
             const std::vector<double> *primitiveScale = nullptr);

} // namespace gausscode

#endif
