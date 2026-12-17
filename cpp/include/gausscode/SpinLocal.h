#ifndef GAUSSCODE_SPINLOCAL_H
#define GAUSSCODE_SPINLOCAL_H

#include <vector>

#include "Basis.h"

namespace gausscode {

// Local spin-dependent matrices (spin_local.build_matrices) for A=3,4.
// Widths are dimensionless X/R matrices (CG_FewBody [eq:spin-units]);
// each (4n x 4n) matrix is row-major with index 4*shape + internal
// component, the component ordering the INTERNAL columns of
// [eq:internal-basis].
struct SpinMatrices {
  int particles{0};
  int shapes{0};
  std::vector<double> overlap; // normalized primitives times antisymmetrizer
  std::vector<double> kinetic; // T/K in X/R units [eq:scalar]
  std::vector<double> rho;     // rho^2
  std::vector<double>
      central; // sum over pairs of exp(-r_ij^2/R^2) [eq:local-pair]
  std::vector<double>
      spin; // same factor times sigma_i.sigma_j [eq:local-force]
  std::vector<double> proton; // A=3 only: proton insertion [eq:point-proton]
};

SpinMatrices buildSpinMatrices(int particles, const Basis &basis);

// Closed-form inverse and determinant of a d x d matrix (d = 2, 3;
// spin_local.inverse_determinant). The matrix and inverse are row-major.
double inverseDeterminant(const double *matrix, int d, double *inverse);

} // namespace gausscode

#endif
