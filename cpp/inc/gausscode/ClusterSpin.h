#ifndef GAUSSCODE_CLUSTERSPIN_H
#define GAUSSCODE_CLUSTERSPIN_H

#include <memory>
#include <vector>

#include "Basis.h"
#include "Interaction.h"
#include "PhysConst.h"

namespace gausscode {

// Spin-dependent A=5,6 cluster matrices (O30 phase 1/2). Physical widths
// are fm^-2 (the SU(4) cluster convention); matrices are row-major with
// index component * shapes + shape, where the components are the explicit
// clusterInternalStates(A) (4 for A=5, 6 for A=6). The central and spin
// blocks are dimensionless V/g factors in the same unnormalized Gaussian
// convention as spatialMatrices; callers multiply by force.strengthMev and
// force.spinMev respectively.
struct ClusterSpinMatrices {
  int particles{0};
  int components{0};
  int shapes{0};
  std::vector<double> overlap;
  std::vector<double> kinetic;
  std::vector<double> rho;
  std::vector<double> central;
  std::vector<double> spin;
};

// ell = 0 (L=0 scalar), 1 (A=5 L=1 linear global-vector) or 2 (A=5,6
// L=2 quadratic global-vector, solid harmonic Y_20 component). L=1/L=2
// require basis directions; the L=2 primitive uses the unnormalized
// Q_{u,w}(X) G_B(X) convention with physical fm^-2 widths. If component >= 0
// only that selected cluster component is built: the returned n x n
// overlap/kinetic/rho blocks have components = 1 and central/spin are empty
// (ell=0,1 only).
ClusterSpinMatrices
buildClusterSpinMatrices(int particles, const Basis &basis, double rangeFm,
                         const PhysConst &physConst = PhysConst{}, int ell = 0,
                         int component = -1);

struct SeparablePairForce;
struct KetBuffers;

// Internal rotated-ket buffer cache shared by the cluster analytic assembly
// and the extended table kernels (bounded by entry count and bytes).
std::shared_ptr<const KetBuffers> clusterKetBuffersCached(int particles,
                                                          const Basis &basis);

// O30 R95: PPI-inspired separable singlet/triplet Gaussian pair projector
// in the A=5,6 explicit cluster basis (unnormalized physical fm^-2 widths,
// orbitalL 0, 2 or A=5 1): returns the (components*shapes)^2 matrix in MeV.
// Separate singlet (P^{0,1}) and triplet (P^{1,0}) strengths/ranges match
// SeparablePairForce; positions are evaluated analytically in pair frames.
std::vector<double>
buildClusterSeparablePairPotential(int particles, const Basis &basis,
                                   const SeparablePairForce &separable,
                                   int ell = 0, int component = -1);

// R269: analytic W1 S-wave derivative pair projector in the A=5,6 explicit
// cluster basis (ell=0, or ell=1 at A=5). The spatial kernel is S^(2) from
// CG_FewBody [eq:coord-ct-width-derivative], [eq:coord-ct-a5p-s2],
// with the permutation assembly of [eq:coord-ct-permutation]; singlet/triplet
// c2 strengths are in
// MeV fm^2 with a common range in fm. Returns the (components*shapes)^2
// matrix in MeV.
std::vector<double>
buildClusterDerivativePairPotential(int particles, const Basis &basis,
                                    const DerivativePairForce &derivative,
                                    int ell = 0, int component = -1);

// Scalar separable many-body projector terms (body rank 2..4) in the same
// A=5,6 cluster convention (ell=0, or ell=1 for A=5), divided by the
// cluster irrep factor as in clusterSpinProblem. Returns the
// (components*shapes)^2 primitive matrix in MeV; force.terms supplies the
// kappa/strength values (force.rangeFm is not used: basis widths are
// physical fm^-2). Used by the A=5,6 perturbative W1/W2 driver.
std::vector<double> buildClusterManyBodyPotential(int particles,
                                                  const Basis &basis,
                                                  const Interaction &force,
                                                  int ell = 0,
                                                  int component = -1);

} // namespace gausscode

#endif
