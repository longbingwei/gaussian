#ifndef GAUSSCODE_OPERATOR_MODEL_H
#define GAUSSCODE_OPERATOR_MODEL_H

// R252: kernel-independent input model for the two-runner structure.
// OperatorTerm/OperatorSet describe the operator content; RunRequest and
// RunResult are the service/runner boundary. Core execution specs remain
// inside engine implementations and never leak into runner APIs.

#include <optional>
#include <string>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/Csv.h"
#include "gausscode/PhysConst.h"

namespace gausscode {

enum class OperatorPlacement { H0, W1, W2 };
enum class OperatorFamily { PairSeparable, ManyBodyScalar };
enum class RunStop { H0, W1, W2 };

struct PairSeparableOperator {
  double singletMev{0.0};
  double tripletMev{0.0};
  double singletRangeFm{0.0};
  double tripletRangeFm{0.0};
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
};

struct RunRequest {
  int particles{0};
  std::string system;
  Basis basis0;
  std::vector<RunCase> cases;
  double h0Mev{0.0};
  double overlapTolerance{1e-8};
  // X/R basis-scale range (fixture spin-local force range; zero strength).
  double basisRangeFm{2.0};
  PhysConst physConst{};
  OperatorSet operators;
  RunStop stop{RunStop::W2};
  std::string parameterSet;
  std::string forceSet{"0"};
  std::string h0Model{"su4-common"};
};

struct RunResult {
  std::vector<PerturbativeRow> rows;
  bool radiiComputed{false};
};

} // namespace gausscode

#endif
