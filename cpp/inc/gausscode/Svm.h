#ifndef GAUSSCODE_SVM_H
#define GAUSSCODE_SVM_H
#include <cstdint>
#include <functional>
#include <string>
#include <vector>
#include "gausscode/Basis.h"
#include "gausscode/Interaction.h"
#include "gausscode/MetricMap.h"
#include "gausscode/PhysConst.h"
#include "gausscode/PerturbativeSector.h"
namespace gausscode {
// P8a-2 reference-state stochastic variational selection. The selector
// scores candidate SU(4) shapes by the exact extended generalized
// eigenproblem in the retained orthonormal space (CG_FewBody
// [eq:svm-candidate]), rejects dependent candidates by residual norm,
// accepts only full-objective energy improvements (a relative-overlap
// cutoff that rotates the retained span is counted in spanChanges), and
// records checkpoint/restart provenance (v2: options hash, counters,
// accepted history, code commit).
enum class SvmStatus { Converged, Stagnated, BudgetExhausted };
std::string svmStatusName(SvmStatus status);
struct SvmOptions {
  // Caps the retained basis: L=0 for the spatial/spin-local paths, and
  // both the L=0 and L=2 bases for Stage B coupled reference runs.
  int maxShapes{64};
  int batchSize{8};  // CLI/candidate batch hint (generator controls layout)
  int maxBatches{0}; // 0: until maxShapes or stagnation
  int stagnationWindow{1};
  double energyTolerance{1e-8};
  double residualTolerance{1e-8};
  double overlapTolerance{1e-8};
  double diagonalFloor{0.0};
  double trapMev{0.0};
  int ell{0}; // A=5 channel: 0 = S (L=0), 1 = P (L=1); must be 0 otherwise
  // O30 R94: A=5,6 cluster quadratic L=2 / coupled SD reference SVM.
  // clusterChannel = "" (legacy), "D" (L=2 only) or "SD" (L=0+L=2).
  // l2Basis is the initial quadratic basis (widths + nonzero directions);
  // if empty, the initial basis is reused as the L=2 basis. For "SD" the
  // initial basis is the L=0 basis and candidates are appended to both.
  std::string clusterChannel;
  Basis l2Basis;
  // Explicit spin-local reference orbital angular momentum: 0 = scalar
  // primitive (default), 1 = linear global-vector L=1 reference (v6
  // fixture l1Basis / odd-parity sector). Must be 0 for spatial paths.
  int referenceOrbitalL{0};
  // Observable convergence check for the spatial path (A=2..6): matter
  // radius change of the last accepted step must be within this absolute
  // fm tolerance; 0 disables the check. Unsupported (throws) on the
  // explicit spin-local path.
  double observableTolerance{0.0};
  // Excited-state subspace objective: select on the sum of the lowest
  // targetLevel+1 retained eigenvalues (variational, no root tracking);
  // initialEnergy/finalEnergy report the targetLevel-th eigenvalue.
  // 0 is the ground-state energy (default).
  int targetLevel{0};
  uint64_t seed{2026};
  std::string checkpointPath;
  bool resumeCheckpoint{false};
  PhysConst physConst{};
};
struct SvmResult {
  SvmStatus status{SvmStatus::Stagnated};
  bool checkpointResumed{false};
  Basis basis;
  MetricMap map;
  std::vector<double> h0;
  double initialEnergy{0.0};
  double finalEnergy{0.0};
  int accepted{0};
  int rejected{0};
  int batches{0};
  int spanChanges{0}; // accepted updates where relative-cutoff re-selection
                      // changed the prior retained subspace (diagnostic)
  std::vector<std::string> acceptedLabels;
  std::vector<double> acceptedEnergies;
  double initialMatterRadius{0.0};
  double finalMatterRadius{0.0};
  std::vector<double> acceptedRadii;
  bool observableConverged{true};
  int targetLevel{0};
  double initialObjective{0.0};
  double finalObjective{0.0};
  std::vector<double> acceptedObjectives;
  // P6d-3 (R62) Stage B coupled reference SVM results (empty/0/1 in Stage A).
  Basis l2Basis; // final L=2 basis (widths + global directions)
  int l2Rank{0};
  int referenceOrbitalL{0};
  double initialDWaveProbability{0.0};
  double finalDWaveProbability{0.0};
  int referenceBlocks{1};
};
struct SpatialCandidateRows {
  int acceptedShapes{0};
  int candidateShapes{0};
  std::vector<double> overlap;     // nC x nA row-major
  std::vector<double> overlapSelf; // nC
  std::vector<double> hamiltonian; // nC x nA
  std::vector<double> hamiltonianSelf;
};
Basis concatBasis(const Basis &a, const Basis &b);
// Spatial candidate rows for A=2..6 (SU(4) path): A=5 supports the S (ell=0)
// and P (ell=1) channels, A=6 the [42] L=0 channel with the primitive
// normalization scale; trapped A=5,6 require trapMev > 0. An optional NN
// table in force.nn/force.nnTable adds the SU(4) 3S1 S-S block in the L=0
// (ell=0) channel (R63).
SpatialCandidateRows
spatialCandidateRows(int particles, const Basis &accepted,
                     const Basis &candidates, const Interaction &force,
                     double trapMev, const PhysConst &physConst = PhysConst{},
                     int ell = 0);
// Candidate generator: batch index and seed -> one candidate batch. An empty
// Basis terminates the run (Converged). Generators should be deterministic
// and independent of prior acceptance for reproducible checkpoints.
using SvmBasisGenerator = std::function<Basis(int batch, uint64_t seed)>;
SvmResult referenceSvm(int particles, const Interaction &force,
                       const Basis &initial, const SvmBasisGenerator &generator,
                       const SvmOptions &options);
// Deterministic native trial-stream generator shared by the runner analytic
// engine and the legacy SVM CLI. Each batch appends batchSize trialShapes
// after the initial basis, up to maxShapes.
SvmBasisGenerator trialSvmGenerator(int particles, const Interaction &force,
                                    const Basis &initial,
                                    const PhysConst &physConst, int batchSize,
                                    int maxShapes, uint64_t seed);
// P8a-3: spin-local A=3,4 explicit-sector reference SVM (X/R widths, L=0
// reference sector by default; options.referenceOrbitalL=1 selects the
// linear L=1 reference basis). Each candidate shape is a block update
// evaluated in the full accepted basis; only strictly lowering accepted
// candidates are kept.
SvmResult explicitReferenceSvm(int particles, const Interaction &force,
                               const Basis &initial,
                               const SvmBasisGenerator &generator, int twoS,
                               int twoT, const SvmOptions &options,
                               const SvmBasisGenerator &l2Generator = {});
// P6d-2 (R59): explicit-sector reference SVM against a spec-provided H0
// (table-driven Stage A: H0 table L=0 reference). Each candidate is a
// full reference-space rebuild and diagonalization; acceptance, statuses,
// targetLevel objective and checkpoint/restart match the explicit path, and
// the checkpoint options hash includes the table content fingerprints.
// SvmOptions.trapMev, overlapTolerance and physConst control the reference
// build on the spec overloads as on the non-table path (the spec supplies
// the tables/bases/sector; options override the run settings).
// P6d-3 (R62): when spec.iterateTensor is true (Stage B table-driven
// coupled reference group), each candidate shape is appended to both the
// L=0 basis and the L=2 basis (using its direction when present, otherwise
// a deterministic nonzero fallback direction) and scored by the coupled
// reference-group objective; the result carries the final l2Basis, D-wave
// weight and reference block count and the checkpoint stores the L=2
// basis. A candidate whose trial coupled reference group fails the dense
// certificate is rejected rather than aborting the run.
SvmResult explicitReferenceSvm(const PerturbativeSectorSpec &spec,
                               const Basis &initial,
                               const SvmBasisGenerator &generator,
                               const SvmOptions &options);
// Stage B variant with an optional separate L=2 candidate generator: batches
// must match the L=0 generator in shape count when non-empty; empty batches
// fall back to deriving L=2 candidates from the L=0 batch (R62b).
SvmResult explicitReferenceSvm(const PerturbativeSectorSpec &spec,
                               const Basis &initial,
                               const SvmBasisGenerator &generator,
                               const SvmOptions &options,
                               const SvmBasisGenerator &l2Generator);
} // namespace gausscode
#endif
