#ifndef GAUSSCODE_EXTENDED_EXPLICITSPINTABLE_H
#define GAUSSCODE_EXTENDED_EXPLICITSPINTABLE_H

// Extended table-driven H0 overload of core explicitSectorStates (moved out
// of ExplicitSpin.h in R297). Adds the designated H0 table's S-wave pair
// operator on physical widths B/R^2 (R = force.rangeFm) to the spin-local
// explicit-sector H0: orbitalL = 0 uses momentumExplicitPairOperator with the
// 1S0 (s=0,t=1) and 3S1 (s=1,t=0) blocks; orbitalL = 1 uses
// momentumExplicitLinearPairOperator on linear primitives; orbitalL = 2 uses
// momentumExplicitQuadraticPairOperator on quadratic primitives. `tables`
// supplies the designated table set (its w1/w2 pieces are not used here).
// force must be the spin-local zero-strength basis force; force.terms and the
// trap are handled as in the other overloads.

#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Interaction.h"
#include "gausscode/PhysConst.h"
#include "gausscode/TablePotential.h"

namespace gausscode {

ExplicitSectorStates
explicitSectorStates(int particles, const Basis &basis,
                     const Interaction &force, const TablePotentialSet &tables,
                     int twoS, int twoT, double h0Mev, double overlapTolerance,
                     const PhysConst &pc = PhysConst{}, int orbitalL = 0,
                     bool energyOnly = false, double diagonalFloor = 0.0,
                     const std::vector<double> *extraPotential = nullptr);

} // namespace gausscode

#endif
