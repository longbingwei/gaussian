#ifndef GAUSSCODE_INTERNAL_H
#define GAUSSCODE_INTERNAL_H

#include <array>
#include <vector>

namespace gausscode {

// Particle permutation labels in lexicographic order and the pair count
// for algorithms that only need antisymmetrizer metadata, including the
// A=2 channel paths that use SpinIsospinSpace for their spin/isospin
// projectors and never the coupled internal algebra.
struct PermutationLabels {
  int particles{0};
  int pairs{0};
  std::vector<std::vector<int>> labels;
};

PermutationLabels particlePermutationLabels(int particles);

// Coupled spin/isospin algebra of internal.py for the local L=0 triton
// and alpha (A=3,4; CG_FewBody [eq:internal-basis],
// [eq:antisymmetrizer]): the basis columns are the pair-12 singlet and
// triplet coupled to S=1/2 (A=3) or S=0 (A=4); the same table serves as
// the isospin basis.
struct InternalAlgebra {
  int particles{0};
  int pairs{0};
  // Orthogonal change from the product basis (rows 2*spin + isospin,
  // spin and isospin columns [singlet, triplet]) to the four internal
  // components; column 0 is (|st> - |ts>)/sqrt(2). Row-major 4x4.
  std::array<double, 16> internal{};
  // Spin bit words (product order, 1 = spin up) and the coupled 2-column
  // basis of [eq:internal-basis].
  std::vector<std::vector<int>> words;
  std::vector<std::array<double, 2>> coupled;
  // sigma_i . sigma_j = 2 P_ij - I in the coupled basis, per pair.
  std::vector<std::array<double, 4>> sigmaPairs;
  // All A! permutations in lexicographic order, their action U_p in the
  // coupled basis (2x2 row-major), the signed 4x4 internal action
  // sgn(p) kron(U_p, U_p), and the parity sign.
  std::vector<std::vector<int>> labels;
  std::vector<std::array<double, 4>> permutationActions;
  std::vector<std::array<double, 16>> signedActions;
  std::vector<double> signs;
};

InternalAlgebra internalAlgebra(int particles); // A=3,4

} // namespace gausscode

#endif
