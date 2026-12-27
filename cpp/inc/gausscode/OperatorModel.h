#ifndef GAUSSCODE_OPERATOR_MODEL_H
#define GAUSSCODE_OPERATOR_MODEL_H

// R252: kernel-independent input model for the two-runner structure.
// OperatorTerm/OperatorSet describe the operator content; RunRequest and
// RunResult are the service/runner boundary. Core execution specs remain
// inside engine implementations and never leak into runner APIs.

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/Csv.h"
#include "gausscode/PhysConst.h"

namespace gausscode {

enum class OperatorPlacement { H0, W1, W2 };
enum class OperatorFamily { PairSeparable, DerivativePair, ManyBodyScalar };
enum class RunStop { H0, W1, W2 };

struct PairSeparableOperator {
  double singletMev{0.0};
  double tripletMev{0.0};
  double singletRangeFm{0.0};
  double tripletRangeFm{0.0};
};

// R269: normalized S-wave two-derivative pair contact c2 (MeV fm^2) for
// the singlet/triplet channels with a common range (fm).
struct DerivativePairOperator {
  double singletC2MevFm2{0.0};
  double tripletC2MevFm2{0.0};
  double rangeFm{0.0};
};

struct ManyBodyOperator {
  int bodyRank{3};
  double kappaFm2{0.0};
  double strengthMev{0.0};
};

struct OperatorTerm {
  OperatorFamily family{OperatorFamily::PairSeparable};
  OperatorPlacement placement{OperatorPlacement::H0};
  std::string label;
  std::optional<PairSeparableOperator> pairSeparable;
  std::optional<DerivativePairOperator> derivativePair;
  std::optional<ManyBodyOperator> manyBody;
};

struct OperatorSet {
  std::vector<OperatorTerm> terms;
};

struct RunCase {
  int twoS{0};
  int twoT{0};
  std::optional<int> twoMT;
  std::string channel;
  // A=3,4 explicit reference orbital angular momentum (0, 1 or 2). A=2
  // and A=5/6 cluster cases leave this zero. twoJ is optional metadata for
  // sector validation/provenance; current scalar force models are
  // J-independent.
  int orbitalL{0};
  std::optional<int> twoJ{std::nullopt};
};

struct ReferenceSvmRunOptions {
  bool enabled{false};
  int maxShapes{0}; // 0: initial shapes + 4*batchSize
  int batchSize{4};
  int maxBatches{0}; // 0: until maxShapes or stagnation
  double tolerance{1e-8};
  std::optional<uint64_t> seed;
  std::string checkpointPath;
  bool resume{false};
};

struct ResponseSvmRunOptions {
  bool enabled{false};
  int maxKets{0}; // 0: select until gainTolerance
  double gainTolerance{1e-10};
  double pivotTolerance{1e-12};
  std::string candidatesPath;
};

struct ReferenceSvmDiagnostic {
  std::string channel;
  std::string status;
  int accepted{0};
  int rejected{0};
  int batches{0};
  int spanChanges{0};
  double initialEnergy{0.0};
  double finalEnergy{0.0};
  int initialShapes{0};
  int finalShapes{0};
  uint64_t seed{0};
  std::string checkpointPath;
  bool resumed{false};
};

struct RunRequest {
  int particles{0};
  std::string system;
  Basis basis0;
  std::vector<RunCase> cases;
  // R263: A=5/6 cluster context. clusterComponent selects the internal
  // cluster component (A=5 0..3, A=6 0..5). clusterChannel is "P" (A=5
  // default, Pauli blocking favors it) or "S" for A=5 and empty for A=6
  // L=0; SD is deferred to O65.
  int clusterComponent{0};
  std::string clusterChannel;
  double h0Mev{0.0};
  double overlapTolerance{1e-8};
  // Absolute projected-norm diagonal floor forwarded to canonicalize (the
  // fixture `diagonal_floor`, 0 by default; nonzero drops near-null
  // projected primitive rows before overlapping/canonicalizing).
  double diagonalFloor{0.0};
  // X/R basis-scale range (fixture spin-local force range; zero strength).
  double basisRangeFm{2.0};
  PhysConst physConst{};
  OperatorSet operators;
  RunStop stop{RunStop::W2};
  ReferenceSvmRunOptions referenceSvm;
  ResponseSvmRunOptions responseSvm;
  std::string parameterSet;
  std::string forceSet{"0"};
  std::string h0Model{"su4-common"};
  // Service-layer warn-only tokens (e.g. derivative_w1, w1_h0) for W1
  // DerivativePair range consistency; empty for contact-free runs.
  std::vector<std::string> rangeWarnings;
};

struct RunResult {
  std::vector<PerturbativeRow> rows;
  bool radiiComputed{false};
  std::vector<ReferenceSvmDiagnostic> referenceSvm;
};

} // namespace gausscode

#endif
