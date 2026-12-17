#ifndef GAUSSCODE_SYMMETRY_H
#define GAUSSCODE_SYMMETRY_H

#include <vector>

namespace gausscode {

// Spatial permutation projector (symmetry.spatial_permutations): the
// lexicographic permutations of A particles and their weights. P1a
// implements the uniform 1/A! symmetrizer for A = 2..4.
struct SpatialWeights {
  std::vector<std::vector<int>> labels; // label[p][i] = image of particle i
  std::vector<double> weights;          // one weight per permutation
};

SpatialWeights spatialWeights(int particles);

// Ket permutation lists of the kernel (solver.permutation_lists):
// offsets[j]..offsets[j+1]-1 are the stored entries of ket shape j;
// entries[t] = j*nperm + p indexes the full (shape, permutation) arrays;
// weights[t] is the stored weight. For A = 2..4 every shape keeps every
// permutation (identity first).
struct KetLists {
  std::vector<int> offsets; // shapes + 1 entries
  std::vector<int> entries;
  std::vector<double> weights;
};

KetLists ketLists(int particles, int shapes);

} // namespace gausscode

#endif
