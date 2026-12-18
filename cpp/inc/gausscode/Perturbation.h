#ifndef GAUSSCODE_PERTURBATION_H
#define GAUSSCODE_PERTURBATION_H

#include <optional>
#include <string>
#include <vector>

#include "MetricMap.h"

namespace gausscode {

// P6a perturbation-theory core (plan sec. 8, CG_FewBody
// [eq:cg-perturbation], [eq:pt-expansion], [eq:pt-spectral],
// [eq:response-reduction], [eq:response-solve], [eq:pt-hylleraas],
// [eq:pt-finite-difference]).
//
// Finite problem: H(lambda) = H0 + lambda W1 + lambda^2 W2 on a retained
// orthonormal space with an isolated, normalized ground state |0> of H0.
// Intermediate normalization through second order (the recursion of
// [eq:pt-expansion] stops at k <= 2 here; psi2 and E3 are not formed):
//   E1 = <0|W1|0>,
//   Q (H0 - E0) Q |psi1> = -Q W1 |0>,  <0|psi1> = 0,
//   E2 = <0|W2|0> + <0|W1|psi1>.
// A response space collects trial kets R; the reduction of plan sec. 8 P6a
// (d, w, r, N_Q, A_Q, s; [eq:response-reduction], [eq:response-solve])
// removes the reference direction, drops dependent N_Q directions and
// solves the projected equation in the whitened retained coordinates
// C_Q^T N_Q C_Q = I, which minimizes the Hylleraas functional
// [eq:pt-hylleraas]. Response columns are normalized internally, so the
// result does not depend on their scaling; directions within
// sqrt(overlapTolerance) of the reference are treated as dependent. All
// retained vectors are real and live in orthonormal coordinates
// (C^T N C = I per retained block). The reference is assumed isolated and
// nondegenerate within its symmetry block; degeneracy would need a
// reference subspace and effective Hamiltonian and is not treated here.

// One retained orthonormal sector block: the primitive-to-retained map C
// and the retained H0 (rank x rank row-major, MeV). The map's rank must
// match the H0 size; the direct sum of blocks is the retained space of the
// first benchmark (reference sector plus all allowed response sectors).
struct RetainedBlock {
  std::string label;
  MetricMap map;
  std::vector<double> h0;
};

// Direct sum of retained blocks: contiguous block-local retained
// coordinates and a block-diagonal H0. maps[k] is the canonical map of
// block k, used with the Blocks API to build sources
// applyBlock(maps[bra], maps[ref], apply, refCoefficients).
struct RetainedSpace {
  int dim{0};
  int blockCount{0};
  std::vector<int> offsets;        // blockCount + 1, offsets[0] = 0
  std::vector<std::string> labels; // blockCount
  std::vector<MetricMap> maps;     // blockCount
  std::vector<double> h0;          // dim x dim row-major (MeV)

  // Embed block-local retained coefficients into the enlarged space.
  std::vector<double> embed(int block, const std::vector<double> &z) const;
};

RetainedSpace directSumRetained(const std::vector<RetainedBlock> &blocks);

// Dense retained eigen-decomposition of a symmetric orthonormal matrix
// (ascending eigenvalues; vectors[k] is the normalized eigenvector of
// values[k], length dim). values are in MeV for a retained H0.
struct RetainedEigenSystem {
  int dim{0};
  std::vector<double> values;
  std::vector<std::vector<double>> vectors;
};

RetainedEigenSystem retainedEigenSystem(const std::vector<double> &h, int dim);

// Lowest generalized eigenvalue (MeV) of H c = E N c after canonicalizing
// (N, H) with overlapTolerance: the lowest eigenvalue of the retained H.
// Used for +/-lambda diagonalizations on orthonormal or nonorthogonal toy
// spaces.
double generalizedLowestEigenvalue(const std::vector<double> &overlap,
                                   const std::vector<double> &h,
                                   double overlapTolerance);

// One named additive piece of W1: the retained dual vector W_k |0>
// (length dim in the enlarged orthonormal retained coordinates). Splitting
// W1 into named sources reports the cross-term matrix T_ab = s_a^T x_b
// (plan sec. 8 P6b: tensor OPE and S-D interference).
struct PerturbationSource {
  std::string name;
  std::vector<double> values;
};

struct PerturbationOptions {
  double overlapTolerance{1e-8};      // dependent N_Q directions
  double stationarityTolerance{1e-8}; // relative reference residual
  double zeroTolerance{1e-10};  // source norm zero scale (relative to max(1,
                                // ||W1|0>||)) and relative curvature scale
  bool requireStationary{true}; // throw on a nonstationary reference
};

// Second-order result. E0, E1, the direct W2 term and the iterated W1 term
// are reported separately together with the cumulative energies; hasW2 is
// false when W2 was not supplied (the result is then the iteration of W1
// only). psi1 = Q R x = R x - |0> d^T x; coefficients holds x in the input
// response columns and referenceSubtraction is d^T x.
struct PerturbationResult {
  double e0{0.0};
  double e1{0.0};
  double e2Direct{0.0};
  double e2Iter{0.0};
  double e2{0.0};
  double e0PlusE1{0.0};
  double cumulative{0.0};
  bool hasW2{false};

  double referenceResidual{0.0}; // ||(H0 - E0) |0>|| in the retained space
  bool stationary{true};

  int responseKets{0};              // input response columns m
  int responseDimension{0};         // retained N_Q directions after dropping
  std::vector<double> coefficients; // x (length m)
  std::vector<double> psi1;         // dim: Q R x
  double referenceSubtraction{0.0}; // d^T x

  double solveResidual{0.0};     // whitened residual relative to ||C_Q^T s||
  double minGap{0.0};            // smallest eigenvalue of C_Q^T A_Q C_Q (MeV)
  double sourceNorm2{0.0};       // ||Q W1 |0>||^2
  double capturedNorm2{0.0};     // ||C_Q^T s||^2 (source weight in span(QR))
  double missedNorm2{0.0};       // sourceNorm2 - capturedNorm2 (>= 0)
  bool symmetryZero{false};      // Q W1 |0> vanishes in the retained space
  bool insufficientBasis{false}; // source weight, but no retained response
                                 // direction captures it

  std::vector<std::string> sourceNames;
  std::vector<double> e1Split;     // <0|W_k|0>, length sources
  std::vector<double> sourceSplit; // nsrc x nsrc, T_ab = s_a^T x_b
};

// Second-order solve in the orthonormal retained coordinates of the
// enlarged space: h0 (dim x dim symmetric, row-major, MeV), unit reference
// vector, named source vectors of length dim, response kets (dim x m
// row-major, column j = response ket j) and the optional direct W2
// expectation <0|W2|0>. Response columns are normalized internally and x
// is returned in the input columns. Throws std::invalid_argument on
// malformed input and std::runtime_error when the reference is not
// stationary (requireStationary) or the reduced response operator is not
// positive definite (negative or near-zero curvature).
PerturbationResult
perturbSecondOrder(const std::vector<double> &h0, int dim,
                   const std::vector<double> &reference,
                   const std::vector<PerturbationSource> &sources,
                   const std::vector<double> &response, int responseKets,
                   std::optional<double> directW2,
                   const PerturbationOptions &options = PerturbationOptions{});

// Generalized (nonorthogonal) entry point: overlap N, H0 and W1 (and
// optional W2) in primitive coordinates, with the reference and response
// kets as primitive coefficient columns. Canonicalizes by the congruence
// C^T N C = I with options.overlapTolerance and applies the orthonormal
// core; the reference must stay normalized in the retained metric.
PerturbationResult perturbSecondOrderGeneralized(
    const std::vector<double> &overlap, const std::vector<double> &h0,
    const std::vector<double> &w1, const std::vector<double> *w2,
    const std::vector<double> &reference,
    const std::vector<std::vector<double>> &response,
    const PerturbationOptions &options = PerturbationOptions{});

// Lowest eigenvalue (MeV) of the retained model Hamiltonian built from a
// stationary reference and the first-order couplings (plan sec. 8 P6a
// "full diagonalizations at +/-lambda"):
//   H(lambda) = H0 + lambda (|0><v| + |v><0| - E1 |0><0|)
//               + lambda^2 E2d |0><0|,
// where v = sum_k W_k|0> holds the coupled source vectors. Every W1
// matrix element that does not couple the reference (response-response
// and excited-reference-response blocks) enters the retained energy only
// at O(lambda^3) or higher. The model is meaningful only for a stationary
// reference; with requireStationary=false a nonstationary |0> is accepted
// without flagging. The optional eigenvector receives the lowest
// eigenstate, for tracking its overlap with |0> as lambda varies.
double lowestPerturbedEnergy(
    const std::vector<double> &h0, int dim,
    const std::vector<double> &reference,
    const std::vector<PerturbationSource> &sources,
    std::optional<double> directW2, double lambda,
    const PerturbationOptions &options = PerturbationOptions{},
    std::vector<double> *eigenvector = nullptr);

} // namespace gausscode

#endif
