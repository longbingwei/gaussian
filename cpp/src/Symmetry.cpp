#include "gausscode/Symmetry.h"

#include <algorithm>
#include <numeric>
#include <stdexcept>

namespace gausscode {

SpatialWeights spatialWeights(int particles) {
  if (particles < 2 || particles > 4)
    throw std::invalid_argument(
        "spatialWeights supports A=2..4 (A=5,6 [41]/[42] projectors are P1b)");
  std::vector<int> perm(particles);
  std::iota(perm.begin(), perm.end(), 0);
  SpatialWeights out;
  do {
    out.labels.push_back(perm);
  } while (std::next_permutation(perm.begin(), perm.end()));
  out.weights.assign(out.labels.size(), 1.0 / (double)out.labels.size());
  return out;
}

KetLists ketLists(int particles, int shapes) {
  const SpatialWeights sw = spatialWeights(particles);
  const int np = (int)sw.labels.size();
  KetLists k;
  k.offsets.resize((size_t)shapes + 1);
  for (int j = 0; j <= shapes; ++j)
    k.offsets[j] = j * np;
  k.entries.resize((size_t)shapes * np);
  std::iota(k.entries.begin(), k.entries.end(), 0);
  k.weights.resize((size_t)shapes * np);
  for (int j = 0; j < shapes; ++j)
    for (int p = 0; p < np; ++p)
      k.weights[(size_t)j * np + p] = sw.weights[p];
  return k;
}

} // namespace gausscode
