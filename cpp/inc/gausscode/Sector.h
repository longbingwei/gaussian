#ifndef GAUSSCODE_SECTOR_H
#define GAUSSCODE_SECTOR_H

#include <string>
#include <vector>

namespace gausscode {

// Total intrinsic sector (A, L, S, J, T, parity) for the explicit
// orbital/spin/isospin path of P4b. Spin, isospin and J are stored doubled
// (twoS = 2S, etc.); parity is +1 or -1 and equals (-1)^L.
struct Sector {
  int particles{0};
  int L{0};
  int twoS{0};
  int twoJ{0};
  int twoT{0};
  int parity{1};
};

bool validSector(const Sector &sector);
void validateSector(const Sector &sector);
std::string sectorLabel(const Sector &sector);

// Explicit spin-isospin basis for fixed total S and T, represented at the
// highest-weight magnetic labels M_S = S and M_T = T. Bit 0 of a particle
// word is m = +1/2 (spin up or proton) and bit 1 is m = -1/2 (spin down or
// neutron). The product basis is ordered |spin> x |isospin> with the spin
// word as the outer index. A=2..4 is supported in P4b.
//
// Pair projectors are built from the pair exchange operator and therefore
// automatically include the correct pair antisymmetry/symmetry for s,t in
// {0,1}; permutation matrices use the full signed action when requested.
struct SpinIsospinSpace {
  int particles{0};
  int twoS{0};
  int twoT{0};
  int dim{0};
  int wordCount{0};
  std::vector<std::vector<double>> basis;

  // Pair index in Geometry's lexicographic i<j order. Returns a dim x dim
  // row-major projector P^{s}_{ij} P^{t}_{ij}.
  std::vector<double> pairProjector(int pair, int s, int t) const;

  // Row-major dim x dim action of permutation p (old i -> new p[i]), with
  // the permutation parity sign applied when signedAction is true.
  std::vector<double> permutationMatrix(const std::vector<int> &p,
                                        bool signedAction) const;
};

SpinIsospinSpace spinIsospinSpace(int particles, int twoS, int twoT);

} // namespace gausscode

#endif
