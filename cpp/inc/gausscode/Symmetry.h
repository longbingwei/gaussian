#ifndef GAUSSCODE_SYMMETRY_H
#define GAUSSCODE_SYMMETRY_H

#include <vector>

#include "Geometry.h"

namespace gausscode {

// Spatial permutation projector (symmetry.spatial_permutations): the
// lexicographic permutations of A particles and their weights in the
// group-algebra projector. A=2..4 use the uniform 1/A! symmetrizer
// ([eq:alpha-basis-function]); A=5 the core-symmetric line of [41]
// ([eq:projector-41]); A=6 the S4 x S2 invariant line of [42]
// ([eq:projector-42], [eq:pair-incidence]).
struct SpatialWeights {
  std::vector<std::vector<int>> labels; // label[p][i] = image of particle i
  std::vector<double> weights;          // one weight per permutation
};

SpatialWeights spatialWeights(int particles);

// Row-major nperm x d x d permutation rotations
// transforms[p] = J^T P_p J (CG_FewBody [eq:permutation-action]).
std::vector<double>
permutationTransforms(const Geometry &geo,
                      const std::vector<std::vector<int>> &labels);

// Number of stored ket entries of ketLists without materialising the
// lists (used by the memory estimate); an optional weights override is
// treated like ketLists (a non-tau-invariant override keeps every
// permutation).
int ketEntryCount(int particles, int shapes, const std::vector<double> &widths,
                  const std::vector<double> *weights = nullptr);

// Ket permutation lists of the kernel (solver.permutation_lists):
// offsets[j]..offsets[j+1]-1 are the stored entries of ket shape j;
// entries[t] = j*nperm + p indexes the full (shape, permutation) arrays;
// weights[t] is the stored weight.
struct KetLists {
  std::vector<int> offsets; // shapes + 1 entries
  std::vector<int> entries;
  std::vector<double> weights;
};

// For A=2..5 every shape keeps every
// permutation (identity first). At A=6 shapes invariant under the
// valence exchange tau=(5 6) keep one representative of each pair
// {p, tau p} with the combined weight (CG_FewBody [eq:valence-exchange]).
// An optional weights override replaces the projector weights of
// spatialWeights(A) (same length and lexicographic order); the A=6
// reduction stays valid only when the override is tau-invariant, else
// every permutation is kept.
KetLists ketLists(int particles, int shapes, const std::vector<double> &widths,
                  const std::vector<double> *weights = nullptr);

} // namespace gausscode

#endif
