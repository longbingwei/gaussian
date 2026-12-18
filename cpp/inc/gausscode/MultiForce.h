#ifndef GAUSSCODE_MULTIFORCE_H
#define GAUSSCODE_MULTIFORCE_H

#include <vector>

#include "Basis.h"
#include "Interaction.h"

namespace gausscode {

// Many-body Gaussian separable projector slots of the SU(4) path (plan
// sec. 5 P3, CG_FewBody [eq:multi-sep-force]): for each term of
// force.terms the n x n matrix of sum_I |phi_I><phi_I| in the legacy
// reduced overlap convention ([eq:multi-element]), summed over the stored
// ket permutations exactly as the pair kernel. slots[term][ell] is
// row-major, ell = 0 (L=0 block) or 1 (L=1 block, d=4 only). Terms with
// bodyRank > particles contribute zero.
struct MultiForceSlots {
  int shapes{0};
  // matrices[term][ell] is row-major shapes x shapes. ell=0 is the L=0
  // block; ell=1 is the L=1 block and only exists at d=4 (A=5). Terms with
  // bodyRank > particles are present but zero.
  std::vector<std::vector<std::vector<double>>> matrices; // [term][ell]
};

MultiForceSlots multiForceMatrices(int particles, const Basis &basis,
                                   const Interaction &force,
                                   bool reducePermutations = true);

} // namespace gausscode

#endif
