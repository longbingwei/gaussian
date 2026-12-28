#ifndef GAUSSCODE_EXPLICITMOMENTUM_H
#define GAUSSCODE_EXPLICITMOMENTUM_H

#include <array>
#include <complex>
#include <vector>

#include "gausscode/Blocks.h"
#include "gausscode/Momentum.h"
#include "gausscode/Sector.h"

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

// P6c-2b / P6d-2 (R60): L=2 diagonal many-body matrix elements of table
// pair blocks in the explicit (S,T) L=2 quadratic global-vector sectors
// (CG_FewBody [eq:quadratic-primitive], [eq:sector-momentum],
// [eq:quadratic-pair-element], [eq:quadratic-d3d1-spin],
// [eq:quadratic-d3d1-kernel], [eq:quadratic-d3d1-bessel]): the Y-projected
// kernel of the quadratic primitives is the double angular average of the
// quadratic Wick-moment kernel, reduced to modified-spherical-Bessel
// combinations (including the w^2 Wick cross term).
//
// l = 0 terms are the S-wave pair blocks (s,t in {0,1}, e.g.
// separableTable s1s0/s3s1, OPE central, derivative contacts) contracted
// with the pair spin-isospin projectors P^s_k P^t_k. l = 2 terms are the
// diagonal D3D1 channel (s = 1, j = 1, t = 0): the full pair spin-angular
// kernel
//   sum CG(2 m_l' 1 m_s'|1 m) CG(2 m_l 1 m_s|1 m)
//       Y_{2 m_l'}(p') Y*_{2 m_l}(p) |s,m_s'><s,m_s| P^{t=0}
// is contracted with the quadratic Wick polynomial and integrated by the
// Gaunt projection / modified-spherical-Bessel reduction; l = 2 requires
// (s,t) = (1,0), and l other than 0/2 is rejected.
//
// The basis widths are physical fm^-2 widths and directions are the global
// vectors u of the quadratic primitives (layout and normalized-primitive
// convention as buildExplicitSectorMatrices with orbitalL = 2 and
// momentumExplicitPairOperator). component in {0..4} selects the real
// solid-harmonic weight w^c = solidHarmonicWeight(c) of the quadratic
// primitive; c = 0 (Y_20) is axisymmetric about z so only diagonal pair
// spin m_s transitions contribute to D3D1, and the result is independent
// of the overall scaling/sign of each global direction. A = 2..4. At A=2
// the l = 0 L=2 diagonal vanishes by rotational orthogonality; the l = 2
// D3D1 product-state diagonal is CG(2 0 1 m_s|1 m_s)^2 times the radial
// DWave block (1/10 for |m_s|=1, 4/10 for m_s=0), and the spin trace over
// the three pair-spin states is (2j+1)/(2l+1) = 3/5 of the radial block
// for every component c.
std::vector<double> momentumExplicitQuadraticPairOperator(
    int particles, const Basis &basis, const SpinIsospinSpace &space,
    const NNTable &table, const std::vector<ExplicitPairTerm> &terms,
    int component = 0);

// Stage C (O40): L=1 diagonal many-body matrix elements of table pair
// blocks in the explicit linear global-vector primitive sectors (R64c
// convention, orbitalL = 1). Basis widths are physical fm^-2 widths and
// directions are the global vectors u of the linear primitives (normalized
// primitive layout as buildExplicitSectorMatrices with orbitalL = 1).
// Currently l = 0 S-wave pair terms (1S0, 3S1) are supported; l other
// than 0 is rejected. The result is the symmetric pair-summed operator in
// MeV; it is independent of the Cartesian component.
std::vector<double> momentumExplicitLinearPairOperator(
    int particles, const Basis &basis, const SpinIsospinSpace &space,
    const NNTable &table, const std::vector<ExplicitPairTerm> &terms,
    int component = 0);

// P6d-3 (R61a): cross-channel diagonal D3D1 primitive matrix between
// different quadratic-solid-harmonic components and cross spin-isospin
// spaces. Rows = braSpace.dim * braBasis.shapes, cols = ketSpace.dim *
// ketBasis.shapes (layout dim*shape + internal, normalized-primitive
// convention, physical fm^-2 widths). All terms must be l=2 D3D1
// (s=1, t=0); strengths are summed linearly. The bra/ket quadratic weights
// are w_bra = solidHarmonicWeight(braComponent) and
// w_ket = solidHarmonicWeight(ketComponent); the Wick cross term uses the
// bilinear generalization V_i^T w_bra w_ket V_j. Used to assemble the
// J-coupled L=2 reference space of Stage B.
std::vector<std::complex<double>> momentumExplicitQuadraticD3D1Primitive(
    int particles, const Basis &braBasis, const SpinIsospinSpace &braSpace,
    int braComponent, const Basis &ketBasis, const SpinIsospinSpace &ketSpace,
    int ketComponent, const NNTable &table,
    const std::vector<ExplicitPairTerm> &terms);

// P6d-3 (R61b): cross-channel D3D1 primitive with general complex
// symmetric 3x3 quadratic weights. The Wick polynomial is bilinear in the
// bra/ket weights, so any complex linear combination of the five real
// solid-harmonic weights w_c = solidHarmonicWeight(c) can be contracted in
// one kernel call; used to evaluate the J-coupled max-spin partner-sector
// D3D1 matrices. All terms must be l=2 D3D1 (s=1, t=0).
std::vector<std::complex<double>>
momentumExplicitQuadraticD3D1WeightedPrimitive(
    int particles, const Basis &braBasis, const SpinIsospinSpace &braSpace,
    const std::array<std::complex<double>, 9> &braWeight, const Basis &ketBasis,
    const SpinIsospinSpace &ketSpace,
    const std::array<std::complex<double>, 9> &ketWeight, const NNTable &table,
    const std::vector<ExplicitPairTerm> &terms);

} // namespace gausscode

#endif
