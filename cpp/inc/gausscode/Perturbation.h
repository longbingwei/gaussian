#ifndef GAUSSCODE_PERTURBATION_H
#define GAUSSCODE_PERTURBATION_H

#include <complex>
#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "Blocks.h"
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

// One operator piece for the source builder (plan sec. 8 P6b): op maps
// ket-block primitive coefficients to bra-block primitive matrix elements
// (the Blocks convention; use transposedPrimitiveApply for the reverse
// orientation). The source on the bra block is C_bra^T op(C_ket z_ket).
// Pieces with the same name are summed across blocks and operators, so a
// source can collect all channels of a total operator.
struct SourceTerm {
  std::string name;
  int braBlock{0};
  int ketBlock{0};
  PrimitiveApply op;
  // Identity of the operator including all parameters that change it
  // (strength, regulator, table, basis convention); required non-empty
  // when a cache is supplied so a changed operator cannot reuse a stale
  // entry. Cache keys combine the registry key, name and the per-term
  // (operatorId, braBlock, ketBlock) signature.
  std::string operatorId;
  // Basis fingerprints (MetricMap::basisHash / basisFingerprint) of the
  // primitive basis the operator was built on. When the corresponding
  // block map carries a nonzero basisHash the term hash must match it;
  // zeros are accepted only for blocks without a registered basis.
  std::uint64_t braBasisHash{0};
  std::uint64_t ketBasisHash{0};
};

// In-memory cache of built sources for fixed states and parameters.
// Keys combine the caller's registry string (basis, state, regulator and
// quadrature IDs), the source name and the operator/block signature of
// the terms in that source; every entry stores a fingerprint of the state
// vector and space layout, and reusing a key for a different state
// throws std::invalid_argument. The cache is single-threaded and
// unbounded (callers clear it when changing parameter sets).
class SourceCache {
 public:
  // Returns the cached vector or nullptr when the key is absent; throws
  // when the key exists but the state fingerprint differs.
  const std::vector<double> *find(const std::string &key,
                                  std::uint64_t stateHash) const;
  void store(const std::string &key, std::uint64_t stateHash,
             std::vector<double> values);
  void clear();
  int size() const;

 private:
  struct Entry {
    std::uint64_t stateHash{0};
    std::vector<double> values;
  };
  std::map<std::string, Entry> entries_;
};

// Result of buildSources: one embedded source vector per distinct term
// name (in order of first appearance), the number of PrimitiveApply calls
// performed (zero for fully cached builds) and the number of cache hits.
struct SourceSet {
  std::vector<PerturbationSource> sources;
  long long evaluations{0};
  int cacheHits{0};
};

// Build the retained source vectors W_k |state> in the enlarged space for
// every source term: state is an embedded vector in the RetainedSpace
// coordinates; each term contributes C_bra^T op(C_ket z_ket) embedded on
// its bra block, and terms sharing a name are summed. A term whose ket
// slice vanishes is skipped without calling op. Term basis hashes are
// validated against the block maps (mismatch throws std::invalid_argument),
// and a cache requires a non-empty operatorId on every term. cacheKey
// identifies the basis, state, regulator and quadrature settings in the
// caller's registry; with a cache, complete names are returned from it
// without provider calls. state may be the reference (E1, direct W2
// expectation) or a corrected state such as psi1.
SourceSet buildSources(const RetainedSpace &space,
                       const std::vector<double> &state,
                       const std::vector<SourceTerm> &terms,
                       const std::string &cacheKey = {},
                       SourceCache *cache = nullptr);

// P6d-3 (R61b): dense retained-space source path. Each term carries a full
// dim x dim row-major matrix in the enlarged retained coordinates (for
// coupled reference groups and cross-channel L=2 operators whose action is
// not block-local); terms sharing a name are summed and applied to state.
struct DenseSourceTerm {
  std::string name;
  std::vector<double> matrix; // dim x dim row-major retained coordinates
  std::string operatorId;
};
SourceSet buildSources(const RetainedSpace &space,
                       const std::vector<double> &state,
                       const std::vector<DenseSourceTerm> &terms);

// Block whose retained coordinates carry the largest weight of a state
// vector (for tracking the state as lambda varies; ties resolve to the
// lowest block index). Returns the block index; blockWeight optionally
// receives that block's squared norm.
int trackedBlock(const RetainedSpace &space, const std::vector<double> &state,
                 double *blockWeight = nullptr);

// Reduced response solve: the dense reference diagonalizes the whitened
// operator C_Q^T A_Q C_Q; conjugate gradients applies it through R, H0
// and C_Q without forming A_Q or A' (the final Krylov tridiagonal yields
// the smallest Ritz value reported as minGap, an upper estimate of the
// true gap, and non-positive curvature met in the Krylov subspace is
// rejected).
enum class PerturbationSolver { Dense, ConjugateGradient };

struct PerturbationOptions {
  double overlapTolerance{1e-8};      // dependent N_Q directions
  double stationarityTolerance{1e-8}; // relative reference residual
  double zeroTolerance{1e-10};  // source norm zero scale (relative to max(1,
                                // ||W1|0>||)) and relative curvature scale
  bool requireStationary{true}; // throw on a nonstationary reference
  PerturbationSolver solver{PerturbationSolver::Dense};
  double cgTolerance{1e-12}; // relative whitened residual target
  int cgMaxIterations{0};    // 0 = automatic (4 * response dimension + 32)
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

  double solveResidual{0.0};      // whitened residual relative to ||C_Q^T s||
  double minGap{0.0};             // smallest eigenvalue of C_Q^T A_Q C_Q (MeV);
                                  // for CG the smallest Ritz value (estimate)
  int iterations{0};              // CG iterations (0 for the dense solve)
  double certifiedGap{0.0};       // block-certificate lower bound on the
                                  // gap (CG via the RetainedSpace overload,
                                  // 0 when uncertified)
  double solutionErrorBound{0.0}; // eta / gap: rigorous with the dense
                                  // minGap or certifiedGap, an estimate with
                                  // an uncertified CG Ritz gap
  double sourceNorm2{0.0};        // ||Q W1 |0>||^2
  double capturedNorm2{0.0};      // ||C_Q^T s||^2 (source weight in span(QR))
  double missedNorm2{0.0};        // sourceNorm2 - capturedNorm2 (>= 0)
  bool symmetryZero{false};       // Q W1 |0> vanishes in the retained space
  bool insufficientBasis{false};  // source weight, but no retained response
                                  // direction captures it

  std::vector<std::string> sourceNames;
  std::vector<double> e1Split;     // <0|W_k|0>, length sources
  std::vector<double> sourceSplit; // nsrc x nsrc, T_ab = s_a^T x_b
};

// Group-level source split: groups[k] is the group label of source k
// (length result.sourceNames). values holds the sums
// T_group(A,B) = sum_{a in A, b in B} T_ab over the unique groups in
// order of first appearance, row-major; the off-diagonal pair appears in
// both (A,B) and (B,A). total is the sum of all entries (= E2,iter).
struct GroupedSplit {
  std::vector<std::string> groups;
  std::vector<double> values;
  double total{0.0};
};

GroupedSplit aggregateSourceSplit(const PerturbationResult &result,
                                  const std::vector<std::string> &groups);

// Radius value r = sqrt(r2) and its first-order change
// delta r = delta r2 / (2 r) for a positive mean-square radius (plan
// sec. 8 P6c).
struct RadiusValue {
  double r{0.0};
  double delta{0.0};
};

RadiusValue radiusCorrection(double meanSquare, double deltaMeanSquare);

// First-order change of an observable O = O0 + lambda O1 for the corrected
// state |0> + lambda |psi1> ([eq:pt-expansion]):
//   delta O = <0|O1|0> + 2 Re <0|O0|psi1>,
// where o0Sources are the retained vectors O0|0> built through the source
// builder from the same reference (general insertion path: matter/proton
// radii or pair densities on any block) and o1Expectation is <0|O1|0>.
// reference must be the unit reference state and psi1 the first-order
// state in the enlarged retained coordinates.
double firstOrderObservable(const RetainedSpace &space,
                            const std::vector<double> &reference,
                            const std::vector<double> &psi1,
                            const std::vector<PerturbationSource> &o0Sources,
                            double o1Expectation = 0.0);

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

// Block-wise ground-state certificate for a block-diagonal RetainedSpace:
// the reference must lie in one block and be its lowest, nondegenerate
// eigenstate, and every other distinct block's lowest eigenvalue must lie
// above E0. Returns the smallest gap (minimum H0 - E0 over the orthogonal
// complement of the reference), a lower bound on the smallest eigenvalue
// of the whitened response operator; throws std::runtime_error otherwise.
// Cheap: only the distinct blocks are diagonalized (O(sum rank^3)).
double certifyGroundState(const RetainedSpace &space,
                          const std::vector<double> &reference);

// P6d-3 (R61b): dense ground-state certificate for a coupled reference
// group whose H0 has off-block entries (not block-diagonal). The reference
// must be a normalized eigenstate of the full space.h0, its Rayleigh
// energy must be the lowest eigenvalue, and the first excited eigenvalue
// must be nondegenerate; returns the gap values[1] - values[0]. Throws
// std::runtime_error otherwise.
double certifyDenseGroundState(const RetainedSpace &space,
                               const std::vector<double> &reference);

// Retained-space entry point: for conjugate gradients it first runs
// certifyGroundState (independent of the Krylov subspace, closing the
// solver-dependent positivity check) and reports the certified gap;
// solutionErrorBound then uses that lower bound. The dense solve is
// unchanged (its full reduced eigen-decomposition is the exact check).
PerturbationResult
perturbSecondOrder(const RetainedSpace &space,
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

// Complex retained model Hamiltonian sample for the numerical Taylor
// expansion (NTE) gates, CG_FewBody [eq:taylor-projection]:
//   H(x) = H0 + x (|0><v| + |v><0| - E1 |0><0|) + x^2 E2d |0><0|,
// the model of lowestPerturbedEnergy continued to complex x. Returns the
// eigenvalue on the branch continuous with E0 and the right eigenvector
// normalized by <0|psi(x)> = 1 (intermediate normalization); the state is
// complex in general and reduces to the real intermediate-normalized
// vector for real x. The branch is selected by the largest |<0|psi>|, which
// is the analytic continuation near x = 0. Throws std::invalid_argument on
// malformed input and std::runtime_error when the reference is not
// stationary (requireStationary) or the branch is lost.
struct RetainedSample {
  std::complex<double> energy;
  std::vector<std::complex<double>> psi; // length dim, <ref|psi> = 1
};

RetainedSample
retainedModelSample(const std::vector<double> &h0, int dim,
                    const std::vector<double> &reference,
                    const std::vector<PerturbationSource> &sources,
                    std::optional<double> directW2, std::complex<double> x,
                    const PerturbationOptions &options = PerturbationOptions{});

// Direct complex-lambda sample of a full retained Hamiltonian
//   H(x) = H0 + x W1 + x^2 W2
// with dense symmetric retained matrices W1 and W2 (row-major dim x dim,
// e.g. assembled many-body 3NF/4NF operators). It uses the same branch
// selection and intermediate normalization as retainedModelSample and is
// the exact-operator counterpart used by O33 Taylor/Cauchy-circle and
// finite-difference verification (the model sample only keeps W1|<0>| and
// <0|W2|0>). When continuation is non-null (a previous sample's psi), the
// eigenpair is selected by largest overlap with that continued eigenvector
// instead of the fixed H0 reference; this follows one analytic sheet around
// a Cauchy circle and lets callers detect branch switching or monodromy.
RetainedSample retainedHamiltonianSample(
    const std::vector<double> &h0, int dim, const std::vector<double> &w1,
    const std::vector<double> &w2, const std::vector<double> &reference,
    std::complex<double> x,
    const PerturbationOptions &options = PerturbationOptions{},
    const std::vector<std::complex<double>> *continuation = nullptr);

} // namespace gausscode

#endif
