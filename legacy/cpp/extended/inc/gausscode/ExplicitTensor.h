#ifndef GAUSSCODE_EXPLICITTENSOR_H
#define GAUSSCODE_EXPLICITTENSOR_H

#include <array>
#include <complex>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/Blocks.h"
#include "gausscode/Momentum.h"
#include "gausscode/Sector.h"

namespace gausscode {

// P5-3b: spin rank-2 tensor / S-D pair transitions between the explicit
// total-L=0 scalar-Gaussian sectors (bra) and the explicit total-L=2
// quadratic-global-vector sectors (ket), CG_FewBody [eq:tensor-transition].
//
// A pair term is one Y-projected pair partial-wave block V^{sjt}_{lp,l}
// (bra pair l `lp`, ket pair l `l`) with pair spin s, total pair j and
// pair isospin t, contracted with S^c_{pair k} P^t_{pair k} (the real
// Cartesian rank-2 spin tensor of [eq:pair-tensor] and the pair isospin
// projector). s = 0 and scalar (lp=l=0) terms vanish between total L=0 and
// L=2 by spin/orbital rank selection. For s = 1, lp = l does not vanish:
// the rank-2 spin-orbital coupling connects e.g. the 2S_1/2 and 4D_1/2
// sectors through P-wave pair times P-wave spectator components (the same
// (L,S) change as the tensor force by another route). Every s = 1 channel
// with |lp-l| <= 2 and the angular triangle rules contributes.
struct ExplicitTensorTerm {
  const std::vector<double> *block{nullptr}; // np x np block on table grid
  int lp{0}; // bra pair orbital angular momentum
  int l{0};  // ket pair orbital angular momentum
  int s{1};  // pair spin; only s = 1 contributes to the tensor transition
  int j{1};  // pair total angular momentum
  int t{0};  // pair isospin; selects the pair isospin projector P^t
  double strength{1.0};
  // Grid source of block; must match the table grid passed to the builder
  // (guards against mixing blocks from different meshes).
  const NNTable *table{nullptr};
};

// Precomputed orbital transition factors of the pair/permutation sum,
// independent of the total spin S' and magnetic labels M_S, M_T and of the
// L=2 solid-harmonic component. The table grid is p in fm^-1 and basis
// widths/directions are physical fm^-2 / Jacobi-space vectors.
//
// The physical spin-orbital scalar operator is
//   W_T = sum_c O_c^{(L)} S^c    (S^c = solid-harmonic spin tensor),
// and after summing pairs and permutations the orbital part is
// proportional to delta_{c c'} on the five real solid harmonics; one
// scalar factor per (isospin t, permutation q, pair k, bra shape i, ket
// shape j) is stored. spinComponent/ketComponent default to 0,0 (the
// physical contraction); unequal components are a rotational diagnostic
// and vanish identically.
struct ExplicitTensorKernel {
  int particles{0};
  int braShapes{0};
  int ketShapes{0};
  int nperm{0};
  int npair{0};
  // Basis data used to build the kernel; explicitTensorPrimitive validates
  // that the caller passes the same bra widths and ket widths/directions.
  std::vector<double> braWidths, ketWidths, ketDirections;
  // (2 * nperm * npair * braShapes * ketShapes), row-major with index
  // ((((t * nperm + q) * npair + k) * braShapes + i) * ketShapes + j).
  std::vector<double> orbital;
};

ExplicitTensorKernel
buildExplicitTensorKernel(int particles, const Basis &braBasis,
                          const Basis &ketBasis, const NNTable &table,
                          const std::vector<ExplicitTensorTerm> &terms,
                          int spinComponent = 0, int ketComponent = 0);

// Real primitive transition matrix (rows = braSpace.dim * braBasis.shapes,
// cols = ketSpace.dim * ketBasis.shapes; index dim*shape + internal), in
// the phased real L=2 basis: the L=2 solid-harmonic components c = 2 and 4
// (the yz and xy real harmonics) carry a factor i relative to the real
// solid harmonics so that every transition matrix element is real. The
// metric maps and H0 matrices of the L=2 sectors are unchanged by this
// phase. component selects the ket solid-harmonic component (0..4).
std::vector<double> explicitTensorPrimitive(const ExplicitTensorKernel &kernel,
                                            const Basis &braBasis,
                                            const SpinIsospinSpace &braSpace,
                                            const Basis &ketBasis,
                                            const SpinIsospinSpace &ketSpace,
                                            int component);

// Plan sec. 2 PrimitiveApply adapter for blockMatrix/applyBlock with
// explicitSectorMap maps (L=0 bra, L=2 ket): input length
// ketSpace.dim * ketBasis.shapes, output length braSpace.dim *
// braBasis.shapes. The surface operator is per component; the five
// components share the L=2 metric map and are summed in second-order
// energies.
PrimitiveApply
explicitTensorApply(const ExplicitTensorKernel &kernel, const Basis &braBasis,
                    const SpinIsospinSpace &braSpace, const Basis &ketBasis,
                    const SpinIsospinSpace &ketSpace, int component);

// Convenience wrapper: build the orbital kernel and return its PrimitiveApply.
PrimitiveApply explicitTensorTransition(
    int particles, const Basis &braBasis, const SpinIsospinSpace &braSpace,
    const Basis &ketBasis, const SpinIsospinSpace &ketSpace,
    const NNTable &table, const std::vector<ExplicitTensorTerm> &terms,
    int component);

// Stage C (O40) general pair partial-wave transition from a scalar L=0
// basis to the quadratic L=2 basis for a single real solid-harmonic
// component: rows = braSpace.dim * braBasis.shapes, cols = ketSpace.dim *
// ketBasis.shapes. Unlike explicitTensorPrimitive (the rank-2 tensor/S-D
// contraction with S^c), every term is a general Y-projected pair block
// V^{sjt}_{l'l} translated through the pair spin transition
// |s ms'><s ms| P^t_{ij} (s = 0 or 1, ms indices as in Sector.h), with
// CG factors <l' m_l' s m_s'|j m> <l m_l s m_s|j m>. The quadratic ket
// source is the same pair-frame scalar Gaussian polynomial used by
// explicitTensorPrimitive; the output is real (with the L=2 component
// phases c=2,4 carried by i).
std::vector<double> explicitPairWavePrimitiveQuadratic(
    int particles, const Basis &braBasis, const SpinIsospinSpace &braSpace,
    const Basis &ketBasis, const SpinIsospinSpace &ketSpace,
    const NNTable &table, const std::vector<ExplicitTensorTerm> &terms,
    int component);

// Stage C (O40) general pair partial-wave transition between two L=1
// linear global-vector bases, for one real Cartesian component 0..2.
// Rows = braSpace.dim * braBasis.shapes, cols = ketSpace.dim *
// ketBasis.shapes, layout dim*shape + internal. Both bases require
// directions; the same pair-channel CG/spin-transition convention as
// explicitPairWavePrimitiveQuadratic applies.
std::vector<double> explicitPairWavePrimitiveLinearLinear(
    int particles, const Basis &braBasis, const SpinIsospinSpace &braSpace,
    const Basis &ketBasis, const SpinIsospinSpace &ketSpace,
    const NNTable &table, const std::vector<ExplicitTensorTerm> &terms,
    int component);

// Stage B/O43 general quadratic-quadratic pair-wave transition between two
// L=2 quadratic global-vector bases for arbitrary pair partial-wave terms
// (lp,l,s,j,t) and complex Cartesian quadratic weights. Rows =
// braSpace.dim * braBasis.shapes, cols = ketSpace.dim * ketBasis.shapes.
std::vector<std::complex<double>> explicitPairWavePrimitiveQuadraticQuadratic(
    int particles, const Basis &braBasis, const SpinIsospinSpace &braSpace,
    const std::array<std::complex<double>, 9> &braWeight, const Basis &ketBasis,
    const SpinIsospinSpace &ketSpace,
    const std::array<std::complex<double>, 9> &ketWeight, const NNTable &table,
    const std::vector<ExplicitTensorTerm> &terms);

} // namespace gausscode

#endif
