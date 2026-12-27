// R264: shared two-runner analytic engine helpers (OperatorModel core
// validation, retained congruence and PerturbativeRow construction).
#include "EngineSupport.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include <cblas.h>

#include "gausscode/Csv.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Perturbation.h"
#include "gausscode/Interaction.h"

namespace gausscode {
namespace engine {

ForceTerm toForceTerm(const ManyBodyOperator &body, const std::string &where) {
  if (body.bodyRank < 3 || body.bodyRank > 4)
    throw std::invalid_argument(where + ": bodyRank must be 3 or 4");
  if (!(std::isfinite(body.kappaFm2) && body.kappaFm2 > 0.0))
    throw std::invalid_argument(where + ": kappa must be positive and finite");
  if (!std::isfinite(body.strengthMev))
    throw std::invalid_argument(where + ": strength must be finite");
  return ForceTerm{body.bodyRank, body.kappaFm2, body.strengthMev};
}

ValidatedCoreTerms validateCoreOperators(const OperatorSet &operators,
                                         int particles,
                                         const std::string &where) {
  ValidatedCoreTerms out;
  bool haveH0Pair = false;
  std::vector<std::string> labels;
  for (const OperatorTerm &term : operators.terms) {
    if (term.label.empty())
      throw std::invalid_argument(where + ": operator label is empty");
    if (std::find(labels.begin(), labels.end(), term.label) != labels.end())
      throw std::invalid_argument(where + ": duplicate operator label '" +
                                  term.label + "'");
    labels.push_back(term.label);
    if (term.placement == OperatorPlacement::W2)
      throw std::invalid_argument(
          where + ": W2 terms are not supported in the first slice");
    if (term.placement != OperatorPlacement::H0 &&
        term.placement != OperatorPlacement::W1)
      throw std::invalid_argument(where + ": invalid placement");
    if (term.family == OperatorFamily::PairSeparable) {
      if (!term.pairSeparable)
        throw std::invalid_argument(where + ": PairSeparable term '" +
                                    term.label + "' lacks parameters");
      SeparablePairForce sep;
      sep.singletMev = term.pairSeparable->singletMev;
      sep.tripletMev = term.pairSeparable->tripletMev;
      sep.singletRangeFm = term.pairSeparable->singletRangeFm;
      sep.tripletRangeFm = term.pairSeparable->tripletRangeFm;
      validateSeparablePairForce(sep);
      if (term.placement == OperatorPlacement::H0) {
        if (haveH0Pair)
          throw std::invalid_argument(where +
                                      ": only one H0 PairSeparable term is "
                                      "supported");
        out.h0Pair = *term.pairSeparable;
        haveH0Pair = true;
      } else {
        if (out.w1Pair)
          throw std::invalid_argument(where +
                                      ": only one W1 PairSeparable term is "
                                      "supported");
        out.w1Pair = &*term.pairSeparable;
        out.w1PairLabel = term.label;
      }
    } else if (term.family == OperatorFamily::DerivativePair) {
      if (!term.derivativePair)
        throw std::invalid_argument(where + ": DerivativePair term '" +
                                    term.label + "' lacks parameters");
      if (term.placement != OperatorPlacement::W1)
        throw std::invalid_argument(where + ": DerivativePair term '" +
                                    term.label + "' must be placed in W1");
      DerivativePairForce dp;
      dp.singletC2MevFm2 = term.derivativePair->singletC2MevFm2;
      dp.tripletC2MevFm2 = term.derivativePair->tripletC2MevFm2;
      dp.rangeFm = term.derivativePair->rangeFm;
      validateDerivativePairForce(dp);
      if (out.w1Derivative)
        throw std::invalid_argument(
            where + ": only one W1 DerivativePair term is supported");
      out.w1Derivative = &*term.derivativePair;
      out.w1DerivativeLabel = term.label;
    } else if (term.family == OperatorFamily::ManyBodyScalar) {
      if (!term.manyBody)
        throw std::invalid_argument(where + ": ManyBodyScalar term '" +
                                    term.label + "' lacks parameters");
      if (particles == 2)
        throw std::invalid_argument(where + ": A=2 has no 3NF/4NF terms");
      ForceTerm ft =
          toForceTerm(*term.manyBody, where + " term '" + term.label + "'");
      if (term.placement == OperatorPlacement::H0)
        out.h0ManyBody.push_back(ft);
      else
        out.w1ManyBody.push_back(ft);
    } else {
      throw std::invalid_argument(where + ": unsupported operator family");
    }
  }
  if (!haveH0Pair)
    throw std::invalid_argument(where +
                                ": one H0 PairSeparable term is required");
  return out;
}

std::string pairRecord(const PairSeparableOperator &pair) {
  if (pair.singletMev == pair.tripletMev &&
      pair.singletRangeFm == pair.tripletRangeFm)
    return "common:" + formatDouble(pair.singletMev) +
           ",range:" + formatDouble(pair.singletRangeFm);
  return "singlet:" + formatDouble(pair.singletMev) +
         ",triplet:" + formatDouble(pair.tripletMev) +
         ",range:" + formatDouble(pair.singletRangeFm);
}

std::vector<double> retainedCongruence(const MetricMap &map,
                                       const std::vector<double> &prim) {
  const int n = map.inputShapes;
  const int rank = map.rank;
  if (n < 1 || rank < 1 || (int)prim.size() != n * n ||
      (int)map.C.size() != n * rank)
    throw std::invalid_argument("retainedCongruence: malformed map/matrix");
  // T = prim * C (n x rank), then out = C^T * T (rank x rank); use the
  // linked BLAS (OpenBLAS) so large selected cluster/explicit maps benefit
  // from threaded kernels controlled by OPENBLAS_NUM_THREADS.
  std::vector<double> temp((size_t)n * rank, 0.0);
  cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, rank, n, 1.0,
              prim.data(), n, map.C.data(), rank, 0.0, temp.data(), rank);
  std::vector<double> out((size_t)rank * rank, 0.0);
  cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, rank, rank, n, 1.0,
              map.C.data(), rank, temp.data(), rank, 0.0, out.data(), rank);
  for (int r = 0; r < rank; ++r)
    for (int c = r + 1; c < rank; ++c) {
      const double v =
          0.5 * (out[(size_t)r * rank + c] + out[(size_t)c * rank + r]);
      out[(size_t)r * rank + c] = v;
      out[(size_t)c * rank + r] = v;
    }
  return out;
}

PerturbativeRow makeCoreRow(const RunRequest &request, const RunCase &runCase,
                            int referenceRank, int totalRank, double e0NoPt,
                            const PerturbationResult *pt,
                            const ValidatedCoreTerms &terms, bool w1Stop,
                            int basisShapes,
                            const std::string &responseSvmStatus,
                            int responseSvmKets) {
  PerturbativeRow row;
  row.system = request.system;
  row.channel = runCase.channel;
  row.h0Mev = request.h0Mev;
  row.index = 0;
  row.shapes = basisShapes;
  row.referenceRank = referenceRank;
  row.totalRank = totalRank;
  row.forceSet = request.forceSet;
  row.h0Model = request.h0Model;
  row.parameterSet = request.parameterSet;
  row.pairH0 = pairRecord(terms.h0Pair);
  row.pairW1 = terms.w1Pair ? pairRecord(*terms.w1Pair) : "none";
  row.radiiComputed = false;
  row.responseSvm = responseSvmStatus;
  row.responseSvmKets = responseSvmStatus == "off" ? 0 : responseSvmKets;
  row.tensorMode = "none";
  row.referenceBlocks = 1;
  row.iteration = "W1-only";
  row.prescription.clear();
  row.fourNf.clear();
  row.threeNf.clear();
  for (const OperatorTerm &term : request.operators.terms) {
    if (term.family != OperatorFamily::ManyBodyScalar || !term.manyBody)
      continue;
    const std::string placement =
        term.placement == OperatorPlacement::H0 ? "H0" : "W1";
    std::string &slot = term.manyBody->bodyRank == 3 ? row.threeNf : row.fourNf;
    if (slot.empty())
      slot = placement;
    else if (slot.find(placement) == std::string::npos)
      slot += "," + placement;
  }
  if (row.threeNf.empty())
    row.threeNf = "none";
  if (row.fourNf.empty())
    row.fourNf = "none";
  if (!pt) {
    row.e0Mev = e0NoPt;
    row.e1Mev = 0.0;
    row.e2DirectMev = 0.0;
    row.e2IterMev = 0.0;
    row.e2Mev = 0.0;
    row.cumulativeMev = row.e0Mev;
    row.eH0Mev = row.e0Mev;
    row.eW1Mev = row.e0Mev;
    row.eW2Mev = row.e0Mev;
    row.deltaW1Mev = 0.0;
    row.deltaW2Mev = 0.0;
    row.hasW2 = false;
    row.responseDimension = 0;
    return row;
  }
  row.e0Mev = pt->e0;
  row.e1Mev = pt->e1;
  row.e2DirectMev = w1Stop ? 0.0 : pt->e2Direct;
  row.e2IterMev = w1Stop ? 0.0 : pt->e2Iter;
  row.e2Mev = w1Stop ? 0.0 : pt->e2;
  row.cumulativeMev = w1Stop ? pt->e0PlusE1 : pt->cumulative;
  row.eH0Mev = pt->e0;
  row.eW1Mev = pt->e0PlusE1;
  row.eW2Mev = row.cumulativeMev;
  row.deltaW1Mev = pt->e1;
  row.deltaW2Mev = w1Stop ? 0.0 : pt->e2;
  row.hasW2 = w1Stop ? false : pt->hasW2;
  row.w2DeferredTerms = 0;
  row.responseDimension = pt->responseDimension;
  row.sourceNames = pt->sourceNames;
  row.sourceSplit = w1Stop ? std::vector<double>(pt->sourceSplit.size(), 0.0)
                           : pt->sourceSplit;
  return row;
}

} // namespace engine
} // namespace gausscode
