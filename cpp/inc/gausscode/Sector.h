#ifndef GAUSSCODE_SECTOR_H
#define GAUSSCODE_SECTOR_H

#include <complex>
#include <string>
#include <vector>

namespace gausscode {

// Total intrinsic sector (A, L, S, J, T, parity) for the explicit
// orbital/spin/isospin path of P4b. Spin, isospin and J are stored doubled
// (twoS = 2S, etc.); parity is +1 or -1 and equals (-1)^L.
// Limitation: `Sector` is kinematic only and carries no M_S/M_T field. The
// explicit-sector basis defaults to the highest weights (M_S=S, M_T=T);
// the perturbative A=3/4 `twoMT` projection is an observable/run option
// (`PerturbativeSectorSpec::twoMT`, `--two-mt`), not a sector label. For
// A=5/6 the dense/SVM cluster sector line is SU(4)-partner metadata.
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
// Canonical named input form `L=0, S=1/2, J=1/2, T=1/2, parity=+`.
std::string sectorNamedText(const Sector &sector);

// Explicit spin-isospin basis for fixed total S and T at arbitrary magnetic
// labels M_S = twoMS/2 and M_T = twoMT/2 (default: the highest weights
// M_S = S, M_T = T). Bit 0 of a particle word is m = +1/2 (spin up or
// proton) and bit 1 is m = -1/2 (spin down or neutron). The product basis
// is ordered |spin> x |isospin> with the spin word as the outer index.
// A=2..4 is supported in P4b.
//
// Isospin convention (canonical):
// CG_FewBody [eq:point-proton]: tau_z = +1 for a proton, so a single
// nucleon has T = 1/2, M_T = +1/2 for a proton and M_T = -1/2 for a
// neutron (opposite sign to the older T_z = (N - Z)/2 convention), i.e.
// M_T = (Z - N)/2 = Z - A/2, twoMT = 2 M_T and Z = (A + twoMT)/2. For
// A=3, T = 1/2: twoMT = +1 is 3He (Z = 2) and twoMT = -1 is 3H (Z = 1).
// Cluster.h and PerturbativeSector.h use this same convention.
//
// Pair projectors are built from the pair exchange operator and therefore
// automatically include the correct pair antisymmetry/symmetry for s,t in
// {0,1}; permutation matrices use the full signed action when requested.
// Pair spin rank-2 tensors (P5-3a, CG_FewBody [eq:pair-tensor]) use the
// spin-1/2 operators s_i^a (a = 0,1,2 for x,y,z), the symmetric Cartesian
// tensor T^{ab}_{ij} = (s_i^a s_j^b + s_i^b s_j^a)/2 and the five real
// solid-harmonic combinations S^c_{ij} = sum_ab w^c_{ab} T^{ab}_{ij}
// with w^c = solidHarmonicWeight(c):
//   sum_c S^{c2} = (25/(32 pi)) P^{s=1}_{ij}  on the pair (zero on s=0),
//   sum_c Z_c(n) S^c = (5/(8 pi)) (3 s_i.n s_j.n - s_i.s_j),
//   s_i.s_j = sum_a T^{aa}_{ij} = (1/4) sigma_i.sigma_j.
struct SpinIsospinSpace {
  int particles{0};
  int twoS{0};
  int twoT{0};
  int twoMS{0};
  int twoMT{0};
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

  // Pair spin transition |s ms'><s ms| P^t_{ij} (s,t in {0,1}; ms indices
  // 0,1,2 for s=1 corresponding to m_s = +1,0,-1, and 0 only for s=0),
  // returned as a real dim x dim matrix in this fixed-M_S basis.
  std::vector<double> pairSpinTransition(int pair, int s, int t, int msPrime,
                                         int ms) const;

  // Pair spin tensor actions on a product-basis word vector (length
  // wordCount^2, spin word outer): symmetric Cartesian T^{ab} (a,b in
  // {0,1,2}), solid-harmonic S^{c} (component 0..4) and scalar s_i.s_j.
  // The matrices are complex Hermitian in the real product basis.
  std::vector<std::complex<double>>
  applyPairSpinTensor(const std::vector<double> &v, int pair, int a,
                      int b) const;
  std::vector<std::complex<double>>
  applyPairTensor(const std::vector<double> &v, int pair, int component) const;
  std::vector<std::complex<double>>
  applyPairScalar(const std::vector<double> &v, int pair) const;

  // Same-space dim x dim matrices (row-major) of T^{ab}, S^{c} and s_i.s_j.
  std::vector<std::complex<double>> pairSpinTensor(int pair, int a,
                                                   int b) const;
  std::vector<std::complex<double>> pairTensor(int pair, int component) const;
  std::vector<std::complex<double>> pairScalar(int pair) const;
};

SpinIsospinSpace spinIsospinSpace(int particles, int twoS, int twoT);
SpinIsospinSpace spinIsospinSpace(int particles, int twoS, int twoT, int twoMS,
                                  int twoMT);

// Cross-space pair spin transition |s ms'><s ms| P^t_{ij}: rows = bra.dim,
// cols = ket.dim, applying the transition to ket basis vectors and
// projecting onto the bra basis.
std::vector<double> spinIsospinPairSpinTransition(const SpinIsospinSpace &bra,
                                                  const SpinIsospinSpace &ket,
                                                  int pair, int s, int t,
                                                  int msPrime, int ms);

} // namespace gausscode

#endif
