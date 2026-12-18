#ifndef GAUSSCODE_BASIS_H
#define GAUSSCODE_BASIS_H

#include <string>
#include <vector>

namespace gausscode {

// Unprojected SU(4) trial Gaussians (CG_FewBody [eq:primitive]):
// widths B in fm^-2 (shapes x d x d, row-major) and L=1 directions v
// (shapes x d, row-major).
struct Basis {
  int particles{0};
  int dim{0};
  int shapes{0};
  std::vector<double> widths;
  std::vector<double> directions;
};

} // namespace gausscode

#endif
