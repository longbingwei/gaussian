#ifndef GAUSSCODE_ENGINE_SUPPORT_H
#define GAUSSCODE_ENGINE_SUPPORT_H

// R264: shared helpers for the two-runner analytic engines. Operator
// validation, retained-space congruence and row/metadata construction live
// here so EngineAnalytic (A=2..4) and EngineCluster (A=5/6) consume the
// same OperatorModel semantics without duplicated logic.

#include <string>
#include <vector>

#include "gausscode/Csv.h"
#include "gausscode/Interaction.h"
#include "gausscode/MetricMap.h"
#include "gausscode/OperatorModel.h"
#include "gausscode/Perturbation.h"

namespace gausscode {
namespace engine {

struct ValidatedCoreTerms {
  PairSeparableOperator h0Pair;
  const PairSeparableOperator *w1Pair{nullptr};
  std::string w1PairLabel;
  const DerivativePairOperator *w1Derivative{nullptr};
  std::string w1DerivativeLabel;
  std::vector<ForceTerm> h0ManyBody;
  std::vector<ForceTerm> w1ManyBody;
};

ForceTerm toForceTerm(const ManyBodyOperator &body, const std::string &where);
ValidatedCoreTerms validateCoreOperators(const OperatorSet &operators,
                                         int particles,
                                         const std::string &where);
std::string pairRecord(const PairSeparableOperator &pair);
std::vector<double> retainedCongruence(const MetricMap &map,
                                       const std::vector<double> &prim);

PerturbativeRow makeCoreRow(const RunRequest &request, const RunCase &runCase,
                            int referenceRank, int totalRank, double e0NoPt,
                            const PerturbationResult *pt,
                            const ValidatedCoreTerms &terms, bool w1Stop,
                            int basisShapes,
                            const std::string &responseSvmStatus,
                            int responseSvmKets);

} // namespace engine
} // namespace gausscode

#endif
