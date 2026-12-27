#ifndef GAUSSCODE_CLUSTERSPIN_H
#define GAUSSCODE_CLUSTERSPIN_H

#include <vector>

#include "Basis.h"
#include "ExplicitTensor.h"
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

struct NNTable;
struct SeparablePairForce;

// Momentum-space S-wave NN-table operator in the A=5,6 explicit cluster
// basis (O30 phase 3): contracts the table's 1S0 (s=0,t=1) and 3S1
// (s=1,t=0) L=0 blocks with the pair spin-isospin projectors in the same
// unnormalized spatial convention as buildClusterSpinMatrices. Returns the
// (components * shapes)^2 matrix in MeV (row-major, index component*shapes
// + shape); blocks may be absent (treated as zero) but at least one must
// exist and match the grid.
std::vector<double> buildClusterPairWavePotential(int particles,
                                                  const Basis &basis,
                                                  const NNTable &table);

// A=5 L=1 (P-channel) linear-primitive counterpart for the L=0
// 1S0/3S1 table blocks (and, via the generic overload, higher partial-wave
// lp,l,s,j,t blocks such as 3P0/pw): returns the (components*shapes)^2
// matrix in the unnormalized physical cluster convention (directions
// required). The 3-argument form consumes all nonempty named/pw blocks of
// the table; the explicit-term overload evaluates the supplied terms.
std::vector<double> buildClusterLinearPairWavePotential(int particles,
                                                        const Basis &basis,
                                                        const NNTable &table);
std::vector<double> buildClusterLinearPairWavePotential(
    int particles, const Basis &basis, const NNTable &table,
    const std::vector<ExplicitTensorTerm> &terms, int component = 0);

// A=5,6 scalar (L=0) to quadratic (L=2) cluster pair-wave transition for
// an explicit L=2 solid-harmonic component (0..4), in the phased real
// L=2 basis (components 2,4 carry i). Rows = bra components*bra shapes,
// cols = ket components*ket shapes (layout component*shapes + shape).
std::vector<double> buildClusterScalarQuadraticPairWavePotential(
    int particles, const Basis &braBasis, const Basis &ketBasis,
    const NNTable &table, const std::vector<ExplicitTensorTerm> &terms,
    int component);

// A=5,6 quadratic (L=2) to quadratic (L=2) cluster pair-wave transition for
// arbitrary complex symmetric Cartesian quadratic weights (solid harmonic
// component weights or combinations). Rows = bra components*bra shapes,
// cols = ket components*ket shapes (layout component*shapes + shape); the
// output is complex in the raw solid-harmonic weight basis.
std::vector<std::complex<double>>
buildClusterQuadraticQuadraticPairWavePotential(
    int particles, const Basis &braBasis,
    const std::array<std::complex<double>, 9> &braWeight, const Basis &ketBasis,
    const std::array<std::complex<double>, 9> &ketWeight, const NNTable &table,
    const std::vector<ExplicitTensorTerm> &terms);

// Collect all nonempty named/pw/scalar partial-wave blocks of an NNTable
// as explicit cluster pair-wave terms (table pointer attached).
std::vector<ExplicitTensorTerm> clusterNNTableTerms(const NNTable &table);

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
