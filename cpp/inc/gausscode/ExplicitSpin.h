#ifndef GAUSSCODE_EXPLICITSPIN_H
#define GAUSSCODE_EXPLICITSPIN_H

#include <vector>

#include "Basis.h"
#include "Interaction.h"
#include "PhysConst.h"
#include "Sector.h"

namespace gausscode {

// Explicit A=3,4 L=0 spin-isospin sector matrices in the highest-weight
// SpinIsospinSpace basis (P4b-3). Widths are dimensionless X/R matrices
// (the spin-local convention); each (dim*shapes) x (dim*shapes) matrix is
// row-major with index dim*shape + internal component. Slots follow
// SpinMatrices: overlap, T/K, rho^2, central sum and spin sum in X/R units.
struct ExplicitSectorMatrices {
  int particles{0};
  int shapes{0};
  int internalDim{0};
  std::vector<double> overlap, kinetic, rho, central, spin;
  std::vector<double> proton; // A=3 point-proton insertion
};

ExplicitSectorMatrices buildExplicitSectorMatrices(int particles,
                                                   const Basis &basis, int twoS,
                                                   int twoT);

struct ExplicitLevel {
  double energyMev{0.0};
  double matterRadiusFm{0.0};
  double pointProtonRadiusFm{0.0};
  int rank{0};
};

// Solve the explicit L=0 sector with a spin-local force: physical units
// T = K/R^2 * T/K, rho^2 = R^2 * rho^2_dimless and V = V_c*central +
// V_sigma*spin, plus the trap h0^2/(2K) rho^2. The generalized problem is
// canonicalized with overlapTolerance.
std::vector<ExplicitLevel>
solveExplicitSpinSector(int particles, const Basis &basis,
                        const Interaction &force, int twoS, int twoT,
                        double h0Mev, int levels, double overlapTolerance,
                        const PhysConst &pc = PhysConst{});

// Cross-basis spin-isospin blocks between two explicit sector bases of the
// same A (plan sec. 2 rectangular block convention):
//   <bra_i | T | ket_j>
// for the identity, a pair spin-isospin projector P^{s}_{pair}P^{t}_{pair},
// or a signed particle permutation action.
std::vector<double> spinIsospinOverlap(const SpinIsospinSpace &bra,
                                       const SpinIsospinSpace &ket);
std::vector<double> spinIsospinPairProjector(const SpinIsospinSpace &bra,
                                             const SpinIsospinSpace &ket,
                                             int pair, int s, int t);
std::vector<double> spinIsospinPermutation(const SpinIsospinSpace &bra,
                                           const SpinIsospinSpace &ket,
                                           const std::vector<int> &permutation,
                                           bool signedAction);

} // namespace gausscode

#endif
