// Generic basis concatenation used by the basis service and extended
// selection drivers. Kept in core so basis assembly does not depend on the
// extended SVM backend.
#include "gausscode/Basis.h"

#include <stdexcept>

namespace gausscode {

Basis concatBasis(const Basis &a, const Basis &b) {
  if (a.particles != b.particles && a.particles != 0 && b.particles != 0)
    throw std::invalid_argument("concatBasis: particles differ");
  if (a.dim != b.dim && a.dim != 0 && b.dim != 0)
    throw std::invalid_argument("concatBasis: dim differs");
  Basis out;
  out.particles = a.particles ? a.particles : b.particles;
  out.dim = a.dim ? a.dim : b.dim;
  out.shapes = a.shapes + b.shapes;
  out.widths = a.widths;
  out.widths.insert(out.widths.end(), b.widths.begin(), b.widths.end());
  out.directions = a.directions;
  out.directions.insert(out.directions.end(), b.directions.begin(),
                        b.directions.end());
  return out;
}

} // namespace gausscode
