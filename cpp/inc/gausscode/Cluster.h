#ifndef GAUSSCODE_CLUSTER_H
#define GAUSSCODE_CLUSTER_H

#include <memory>
#include <vector>

#include "Sector.h"

namespace gausscode {

// Explicit spin-isospin states of the alpha-core cluster sectors of P4b-4
// (CG_FewBody [eq:cluster-internal]): an SU(4)-singlet alpha core on
// particles 0..3 times a valence nucleon (A=5, internal [2111] = SU(4) 4,
// (S,T) = (1/2,1/2), four components) or an antisymmetric valence pair
// (A=6, internal [2211] = SU(4) 6-plet, (S,T) = (1,0) and (0,1), six
// components). Single-nucleon states are labeled q = 2*spinBit + isoBit
// with bit 0 = +1/2 (up/proton, canonical isospin convention in Sector.h)
// and bit 1 = -1/2 (down/neutron); the
// product basis is index spinWord * 2^A + isospinWord as in
// SpinIsospinSpace.
struct ClusterInternalState {
  int particles{0};
  int twoS{0}, twoMS{0}, twoT{0}, twoMT{0};
  std::vector<double> amplitudes; // 4^A entries
};

// The four (A=5) or six (A=6) SU(4) components of the cluster internal
// space, orthonormal and ordered by (S,T) and magnetic components. There is
// no separate M_T field: A=5 components 0..3 are up-proton, up-neutron,
// down-proton, down-neutron; A=6 components 0..2 are (S,T)=(1,0) with
// M_S=+1,0,-1 and 3..5 are (0,1) with M_T=+1,0,-1. Selected-component
// drivers read one `clusterComponent` index (all-component A=6 is O45).
std::vector<ClusterInternalState> clusterInternalStates(int particles);

// <bra| U_p |ket> for the permutation p (old i -> new p[i]) acting on both
// spin and isospin labels.
double clusterPermutationOverlap(const ClusterInternalState &bra,
                                 const ClusterInternalState &ket,
                                 const std::vector<int> &p);

// Explicit antisymmetrizer weights w_p = sgn(p) <chi|U_p|chi>/A! over the
// lexicographic permutation labels of spatialWeights(A) for one SU(4)
// component (CG_FewBody [eq:cluster-weights], [eq:cluster-internal]). All
// components give the
// same weights; they equal the [41] weights divided by 4 (A=5) and the
// [42] weights divided by 9 (A=6).
std::vector<double> explicitClusterWeights(int particles, int component = 0);

// Pair spin-isospin operators in the explicit cluster internal basis
// (O30 foundation): I, sigma_i.sigma_j, and the pair spin-isospin
// projectors P^{s=0}P^{t=1} (1S0) and P^{s=1}P^{t=0} (3S1) for the
// lexicographic pairs of particles. The table stores
//   (1/A!) <chi_a | O_pair * sgn(q) U_q | chi_b>
// for every permutation q (spatialWeights(A) order), pair p and component
// pair (a,b), row-major index (((q * pairs + p) * components + a) *
// components + b). All components of an SU(4) cluster irrep give the same
// permutation overlap; O30 extends these blocks to spin-dependent A=5,6
// forces.
enum class ClusterPairOperator { Identity, SpinSpin, Project1S0, Project3S1 };

struct ClusterPairBlocks {
  int particles{0};
  int components{0};
  int pairs{0};
  int permutations{0};
  ClusterPairOperator op{ClusterPairOperator::Identity};
  std::vector<double> data;
  double at(int q, int p, int a, int b) const {
    const size_t idx =
        (((size_t)q * pairs + p) * components + a) * components + b;
    return data[idx];
  }
};

ClusterPairBlocks clusterPairBlocks(int particles, ClusterPairOperator op);
// Thread-safe cached variant for repeated cluster assembly calls; returns a
// shared read-only block table keyed by (particles, operator).
std::shared_ptr<const ClusterPairBlocks>
clusterPairBlocksCached(int particles, ClusterPairOperator op);
// Pair-index map aligning the rotated spatial pair kernel with the spin
// pair blocks: for lexicographic permutation q of spatialWeights(particles)
// and spatial pair k=(i,j), returns the pair index of the sorted image
// (labels[q][i], labels[q][j]). Layout is q * pairs + k, matching the
// clusterPairBlocks permutation/pair order.
std::vector<int> clusterPairPermutationMap(int particles);

// General pair spin-isospin transition |s ms'><s ms| P^t_{ij} in the
// explicit cluster internal basis (N) for the same permutation/pair
// ordering as ClusterPairBlocks:
//   (1/A!) <chi_a | |s ms'><s ms| P^t_{pair} * sgn(q) U_q | chi_b>.
// s,t in {0,1}; ms indices 0..2 for s=1 (m_s = +1,0,-1) and 0 for s=0.
struct ClusterPairTransitionBlocks {
  int particles{0};
  int components{0};
  int pairs{0};
  int permutations{0};
  std::vector<double> data;
  double at(int q, int p, int a, int b) const {
    const size_t idx =
        (((size_t)q * pairs + p) * components + a) * components + b;
    return data[idx];
  }
};
ClusterPairTransitionBlocks
clusterPairTransitionBlocks(int particles, int s, int t, int msPrime, int ms);
// Process-local cached read-only transition blocks for the repeated
// quadratic cluster pair-wave kernels (O30 R92); the returned shared
// pointer stays valid for the process lifetime.
std::shared_ptr<const ClusterPairTransitionBlocks>
clusterPairTransitionBlocksCached(int particles, int s, int t, int msPrime,
                                  int ms);

// Allowed (S,T,J) partners of the SU(4) cluster sectors (plan P4b table):
// A=5 [41]: (S,T) = (1/2,1/2) with J = |L-1/2|..L+1/2 for L=0,1;
// A=6 [42]: L=0 with (S,T,J) = (1,0,1) and (0,1,0). Returns no sectors
// for other (particles, L).
std::vector<Sector> clusterSectorPartners(int particles, int L);
bool isClusterSector(const Sector &sector);

} // namespace gausscode

#endif
