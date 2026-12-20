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

ClusterSpinMatrices
buildClusterSpinMatrices(int particles, const Basis &basis, double rangeFm,
                         const PhysConst &physConst = PhysConst{}, int ell = 0);

struct NNTable;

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

// Scalar separable many-body projector terms (body rank 2..4) in the same
// A=5,6 cluster convention (ell=0, or ell=1 for A=5), divided by the
// cluster irrep factor as in clusterSpinProblem. Returns the
// (components*shapes)^2 primitive matrix in MeV; force.terms supplies the
// kappa/strength values (force.rangeFm is not used: basis widths are
// physical fm^-2). Used by the A=5,6 perturbative W1/W2 driver.
std::vector<double> buildClusterManyBodyPotential(int particles,
                                                  const Basis &basis,
                                                  const Interaction &force,
                                                  int ell = 0);

} // namespace gausscode

#endif
