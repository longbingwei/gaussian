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

struct NNTable;

// Momentum-space NN potential in the spin-local basis (P4a): the pair
// S-wave blocks only,
//   V_ij = V_1S0(p',p) P^{s=0}_{ij} P^{t=1}_{ij}
//        + V_3S1(p',p) P^{s=1}_{ij} P^{t=0}_{ij},
// with the widths of the spin-local basis (X/R units) scaled by rangeFm.
// Returns the (4n x 4n) matrix in MeV (row-major, index 4*shape + internal
// component) for the table's s1s0 and s3s1 blocks (l = 0 pair channel).
std::vector<double> momentumSpinLocalPotential(int particles,
                                               const Basis &basis,
                                               const NNTable &table,
                                               double rangeFm);

// Closed-form inverse and determinant of a d x d matrix (d = 2, 3;
// spin_local.inverse_determinant). The matrix and inverse are row-major.
double inverseDeterminant(const double *matrix, int d, double *inverse);

} // namespace gausscode

#endif
