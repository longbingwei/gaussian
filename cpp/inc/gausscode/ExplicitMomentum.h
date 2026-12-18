#ifndef GAUSSCODE_EXPLICITMOMENTUM_H
#define GAUSSCODE_EXPLICITMOMENTUM_H

#include <vector>

#include "Blocks.h"
#include "Momentum.h"
#include "Sector.h"

namespace gausscode {

// P5-2 many-body L=0 matrix elements of momentum-space pair operators in the
// explicit (S,T) sectors of A=2..4 (CG_FewBody [eq:sector-momentum],
// [eq:singlet-pair-weights]).
//
// One term of the pair-operator sum
//   V = sum_terms sum_{pairs k} [(2l+1) 4 pi i_l(c p'_k p_k) V_block]
//       * P^s_k P^t_k,
// where V_block is a Y-projected diagonal pair partial-wave block (np x np
// on the table's radial grid, p in fm^-1, MeV fm^3; `l` is its pair orbital
// angular momentum) and P^s_k P^t_k is the pair spin-isospin projector.
// l = 0 is the P5-2 S-wave sector (blocks S1S0 and S3S1): the derivative
// contacts, OPE central and any radial S-wave kernel. The 3P0 contact
// (rank 1) and the tensor/S-D blocks (rank 2) have zero diagonal in the
// total L=0 space by rank selection and need the J-coupled L=1/L=2 spaces
// (P5-3). For l > 0 the term is the spin-independent diagonal block sum
// (2l+1) K^{(l)} V_l, valid for central kernels combined over the complete
// projector set; spin-dependent l > 0 operators need the spin-angular
// coupling and are outside P5-2.
struct ExplicitPairTerm {
  const std::vector<double> *block{nullptr}; // np x np block on table grid
  int l{0}; // pair orbital angular momentum of the block
  int s{0}; // pair spin s in {0,1}
  int t{0}; // pair isospin t in {0,1}
  double strength{1.0};
  // Grid source of block; must match the table grid passed to the operator
  // (guards against mixing blocks from different meshes).
  const NNTable *table{nullptr};
};

// Primitive matrix (dim*shapes)^2, row-major with index
// dim*shape + internal component (the buildExplicitSectorMatrices layout),
// normalized-primitive convention (det(2B)^(3/4) per side), MeV:
//   sum_q (1/A!) sum_k K^{(l)}(B_i, O_q B_j O_q^T; pair k) *
//         sum_terms strength * (P^s_k sgn(q) U_q)_{alpha beta}.
// The basis widths are the physical fm^-2 widths (the full table kernel, not
// the dimensionless X/R scaling). The output is symmetric (Hermitian pair
// operator). A = 2,3,4.
std::vector<double> momentumExplicitPairOperator(
    int particles, const Basis &basis, const SpinIsospinSpace &space,
    const NNTable &table, const std::vector<ExplicitPairTerm> &terms);

// Plan sec. 2 operator adapter: primitive action c -> M c for
// blockMatrix/applyBlock with explicitSectorMap maps.
PrimitiveApply explicitPairApply(int particles, const Basis &basis,
                                 const SpinIsospinSpace &space,
                                 const NNTable &table,
                                 const std::vector<ExplicitPairTerm> &terms);

} // namespace gausscode

#endif
