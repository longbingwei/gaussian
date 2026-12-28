#ifndef GAUSSCODE_EXTENDED_TABLEKERNELS_H
#define GAUSSCODE_EXTENDED_TABLEKERNELS_H

// Extended table kernel declarations extracted from the core analytic
// headers (R297): spin-local and cluster momentum-space NNTable contractions.
// Core headers no longer forward-declare NNTable or expose these kernels.

#include <array>
#include <complex>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/ExplicitTensor.h"
#include "gausscode/Momentum.h"

namespace gausscode {

// P4a momentum-space NN potential in the spin-local basis (A=3,4): the pair
// S-wave blocks only,
//   V_ij = V_1S0(p',p) P^{s=0}_{ij} P^{t=1}_{ij}
//        + V_3S1(p',p) P^{s=1}_{ij} P^{t=0}_{ij},
// with the widths of the spin-local basis (X/R units) scaled by rangeFm.
// Returns the (4n x 4n) matrix in MeV (row-major, index 4*shape + internal
// component) for the table's s1s0 and s3s1 blocks (l = 0 pair channel).
std::vector<double> momentumSpinLocalPotential(int particles,
                                               const Basis &basis,
                                               const NNTable &table,
                                               double rangeFm);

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

} // namespace gausscode

#endif
