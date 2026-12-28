#ifndef GAUSSCODE_BASIS_H
#define GAUSSCODE_BASIS_H

#include <string>
#include <vector>

namespace gausscode {

// Unprojected SU(4) trial Gaussians (CG_FewBody [eq:primitive]):
// widths B in fm^-2 (shapes x d x d, row-major) and L=1 directions v
// (shapes x d, row-major).
//
// Invariants: dim = particles - 1, shapes >= 1, widths.size() == shapes*dim*dim
// and every B is symmetric positive definite; directions.size() == shapes*dim
// (the L=0 kernels ignore v, but fixtures still carry it). B acts on X in
// exp(-tr(X^T B X)/2); v supplies the linear factor v^T X_z for A=5 L=1.
struct Basis {
  // Number of particles A and intrinsic Jacobi dimension d = A-1.
  int particles{0};
  int dim{0};
  int shapes{0};
  std::vector<double> widths;
  std::vector<double> directions;
};

// Concatenate two bases of the same particle number and dimension. Empty
// metadata on either side is filled from the other side; mismatches throw.
Basis concatBasis(const Basis &a, const Basis &b);

} // namespace gausscode

#endif
