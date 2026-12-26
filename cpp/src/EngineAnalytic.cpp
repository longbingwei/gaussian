// R252: initial analytic engine for the two-runner structure. It consumes
// OperatorModel only (PairSeparable + ManyBodyScalar, H0/W1, L=0 reference
// block) and uses existing analytic core primitives without the legacy
// PerturbativeSector driver/table paths. Radii are deferred to O64.
#include "gausscode/Engine.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/ExplicitSpin.h"
#include "gausscode/Interaction.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Perturbation.h"
#include "gausscode/ResponseSvm.h"
#include "gausscode/Svm.h"

namespace gausscode {
namespace {

std::vector<double> retainedCongruence(const MetricMap &map,
                                       const std::vector<double> &prim) {
  const int n = map.inputShapes;
  const int rank = map.rank;
  if (n < 1 || rank < 1 || (int)prim.size() != n * n ||
      (int)map.C.size() != n * rank)
    throw std::invalid_argument("retainedCongruence: malformed map/matrix");
  std::vector<double> temp((size_t)n * rank, 0.0);
  for (int a = 0; a < n; ++a)
    for (int b = 0; b < n; ++b) {
      const double v = prim[(size_t)a * n + b];
      if (v == 0.0)
        continue;
      for (int r = 0; r < rank; ++r)
        temp[(size_t)a * rank + r] += v * map.C[(size_t)b * rank + r];
    }
  std::vector<double> out((size_t)rank * rank, 0.0);
  for (int r = 0; r < rank; ++r)
    for (int c = 0; c < rank; ++c) {
      double sum = 0.0;
      for (int a = 0; a < n; ++a)
        sum += map.C[(size_t)a * rank + r] * temp[(size_t)a * rank + c];
      out[(size_t)r * rank + c] = sum;
    }
  for (int r = 0; r < rank; ++r)
    for (int c = r + 1; c < rank; ++c) {
      const double v =
          0.5 * (out[(size_t)r * rank + c] + out[(size_t)c * rank + r]);
      out[(size_t)r * rank + c] = v;
      out[(size_t)c * rank + r] = v;
    }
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

ForceTerm toForceTerm(const ManyBodyOperator &body, const std::string &where) {
  if (body.bodyRank < 3 || body.bodyRank > 4)
    throw std::invalid_argument(where + ": bodyRank must be 3 or 4");
  if (!(std::isfinite(body.kappaFm2) && body.kappaFm2 > 0.0))
    throw std::invalid_argument(where + ": kappa must be positive and finite");
  if (!std::isfinite(body.strengthMev))
    throw std::invalid_argument(where + ": strength must be finite");
  return ForceTerm{body.bodyRank, body.kappaFm2, body.strengthMev};
}

struct ValidatedTerms {
  PairSeparableOperator h0Pair;
  const PairSeparableOperator *w1Pair{nullptr};
  std::string w1PairLabel;
  std::vector<ForceTerm> h0ManyBody;
  std::vector<ForceTerm> w1ManyBody;
};

ValidatedTerms validateOperators(const OperatorSet &operators, int particles) {
  ValidatedTerms out;
  bool haveH0Pair = false;
  std::vector<std::string> labels;
  for (const OperatorTerm &term : operators.terms) {
    if (term.label.empty())
      throw std::invalid_argument("analytic engine: operator label is empty");
    if (std::find(labels.begin(), labels.end(), term.label) != labels.end())
      throw std::invalid_argument(
          "analytic engine: duplicate operator label '" + term.label + "'");
    labels.push_back(term.label);
    if (term.placement == OperatorPlacement::W2)
      throw std::invalid_argument(
          "analytic engine: W2 terms are not supported in the first slice");
    if (term.placement != OperatorPlacement::H0 &&
        term.placement != OperatorPlacement::W1)
      throw std::invalid_argument("analytic engine: invalid placement");
    if (term.family == OperatorFamily::PairSeparable) {
      if (!term.pairSeparable)
        throw std::invalid_argument("analytic engine: PairSeparable term '" +
                                    term.label + "' lacks parameters");
      SeparablePairForce sep;
      sep.singletMev = term.pairSeparable->singletMev;
      sep.tripletMev = term.pairSeparable->tripletMev;
      sep.singletRangeFm = term.pairSeparable->singletRangeFm;
      sep.tripletRangeFm = term.pairSeparable->tripletRangeFm;
      validateSeparablePairForce(sep);
      if (term.placement == OperatorPlacement::H0) {
        if (haveH0Pair)
          throw std::invalid_argument(
              "analytic engine: only one H0 PairSeparable term is supported");
        out.h0Pair = *term.pairSeparable;
        haveH0Pair = true;
      } else {
        if (out.w1Pair)
          throw std::invalid_argument(
              "analytic engine: only one W1 PairSeparable term is supported");
        out.w1Pair = &*term.pairSeparable;
        out.w1PairLabel = term.label;
      }
    } else if (term.family == OperatorFamily::ManyBodyScalar) {
      if (!term.manyBody)
        throw std::invalid_argument("analytic engine: ManyBodyScalar term '" +
                                    term.label + "' lacks parameters");
      if (particles == 2)
        throw std::invalid_argument(
            "analytic engine: A=2 has no 3NF/4NF terms");
      ForceTerm ft = toForceTerm(*term.manyBody,
                                 "analytic engine term '" + term.label + "'");
      if (term.placement == OperatorPlacement::H0)
        out.h0ManyBody.push_back(ft);
      else
        out.w1ManyBody.push_back(ft);
    } else {
      throw std::invalid_argument(
          "analytic engine: unsupported operator family");
    }
  }
  if (!haveH0Pair)
    throw std::invalid_argument(
        "analytic engine: one H0 PairSeparable term is required");
  return out;
}

ValidatedTerms validateTerms(const RunRequest &request) {
  if (request.particles == 5 || request.particles == 6)
    throw std::invalid_argument(
        "analytic engine: A=5/6 Set-0 cluster engine is not implemented in "
        "this slice (analytic engine supports A=2..4)");
  if (request.particles < 2 || request.particles > 4)
    throw std::invalid_argument("analytic engine supports A=2..4");
  if (request.clusterComponent != 0 || !request.clusterChannel.empty())
    throw std::invalid_argument(
        "analytic engine: cluster component/channel are only valid for "
        "A=5/6");
  if (!(std::isfinite(request.basisRangeFm) && request.basisRangeFm > 0.0))
    throw std::invalid_argument("analytic engine: invalid basis range");
  if (!(std::isfinite(request.h0Mev) && request.h0Mev >= 0.0))
    throw std::invalid_argument("analytic engine: invalid trap");
  if (!(request.overlapTolerance > 0.0 && request.overlapTolerance < 1.0))
    throw std::invalid_argument("analytic engine: invalid overlap tolerance");
  if (request.system.empty())
    throw std::invalid_argument("analytic engine: system is required");
  if (request.cases.empty())
    throw std::invalid_argument("analytic engine: at least one case required");
  const Basis &basis = request.basis0;
  const int d = request.particles - 1;
  if (basis.particles != request.particles || basis.dim != d ||
      basis.shapes < 1 || (int)basis.widths.size() != basis.shapes * d * d)
    throw std::invalid_argument("analytic engine: basis does not match system");
  if (!request.responseSvm.candidatesPath.empty())
    throw std::invalid_argument(
        "analytic engine: response candidate-shape SVM is not implemented in "
        "this slice");
  if (request.responseSvm.enabled) {
    if (request.particles != 3 && request.particles != 4)
      throw std::invalid_argument(
          "analytic engine: response SVM supports A=3/4");
    if (request.stop != RunStop::W2)
      throw std::invalid_argument(
          "analytic engine: response SVM requires stop_at W2");
    if (request.responseSvm.maxKets < 0)
      throw std::invalid_argument(
          "analytic engine: response SVM max kets must be nonnegative");
    if (!(request.responseSvm.gainTolerance > 0.0 &&
          std::isfinite(request.responseSvm.gainTolerance)))
      throw std::invalid_argument(
          "analytic engine: response SVM gain tolerance must be positive");
    if (!(request.responseSvm.pivotTolerance > 0.0 &&
          std::isfinite(request.responseSvm.pivotTolerance)))
      throw std::invalid_argument(
          "analytic engine: response SVM pivot tolerance must be positive");
  }
  if (request.referenceSvm.enabled) {
    if (request.particles != 3 && request.particles != 4)
      throw std::invalid_argument(
          "analytic engine: reference SVM supports A=3/4");
    if (request.referenceSvm.batchSize < 1)
      throw std::invalid_argument(
          "analytic engine: reference SVM batch size must be positive");
    if (request.referenceSvm.maxBatches < 0)
      throw std::invalid_argument(
          "analytic engine: reference SVM max batches must be nonnegative");
    if (!(request.referenceSvm.tolerance > 0.0 &&
          std::isfinite(request.referenceSvm.tolerance)))
      throw std::invalid_argument(
          "analytic engine: reference SVM tolerance must be positive");
    if (request.referenceSvm.maxShapes < 0 ||
        (request.referenceSvm.maxShapes != 0 &&
         request.referenceSvm.maxShapes < basis.shapes))
      throw std::invalid_argument(
          "analytic engine: reference SVM max shapes must be at least the "
          "initial basis size");
    if (request.referenceSvm.resume &&
        request.referenceSvm.checkpointPath.empty())
      throw std::invalid_argument(
          "analytic engine: reference SVM resume requires a checkpoint path");
  } else if (request.referenceSvm.resume ||
             !request.referenceSvm.checkpointPath.empty()) {
    throw std::invalid_argument(
        "analytic engine: SVM checkpoint options require reference SVM");
  }
  return validateOperators(request.operators, request.particles);
}

PerturbativeRow makeRow(const RunRequest &request, const RunCase &runCase,
                        const ExplicitSectorStates &states,
                        const RetainedSpace &space,
                        const PerturbationResult *pt,
                        const ValidatedTerms &terms, bool w1Stop,
                        int basisShapes, const std::string &responseSvmStatus,
                        int responseSvmKets) {
  PerturbativeRow row;
  row.system = request.system;
  row.channel = runCase.channel;
  row.h0Mev = request.h0Mev;
  row.index = 0;
  row.shapes = basisShapes;
  row.referenceRank = states.rank;
  row.totalRank = space.dim;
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
    row.e0Mev = states.values.empty() ? 0.0 : states.values[0];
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

class AnalyticEngine final : public Engine {
 public:
  std::string name() const override { return "analytic-set0-core"; }
  EngineCapabilities capabilities() const override {
    EngineCapabilities c;
    c.pairSeparable = true;
    c.manyBodyScalar = true;
    c.minManyBodyRank = 3;
    c.maxManyBodyRank = 4;
    c.maxParticles = 4;
    c.tables = false;
    c.radii = false;
    c.referenceSvm = true;
    c.referenceSvmMinParticles = 3;
    c.referenceSvmMaxParticles = 4;
    c.responseSvm = true;
    c.responseSvmMinParticles = 3;
    c.responseSvmMaxParticles = 4;
    c.responseShapeSvm = false;
    c.cluster = false;
    c.clusterMinParticles = 5;
    c.clusterMaxParticles = 6;
    return c;
  }

  void validateSupport(int particles,
                       const OperatorSet &operators) const override {
    // R263 recognizes A=5/6 as a derivative-free Set-0 capability context
    // (operators are validated), while solve() still rejects it until the
    // cluster engine lands. capabilities reports cluster unsupported.
    if (particles != 0 && (particles < 2 || particles > 6))
      throw std::invalid_argument(
          "analytic engine supports particle contexts A=2..6");
    (void)validateOperators(operators, particles);
  }

  void validate(const RunRequest &request) const override {
    (void)validateTerms(request);
  }

  RunResult solve(const RunRequest &request) const override {
    const ValidatedTerms terms = validateTerms(request);
    Interaction force;
    force.kind = "spin-local";
    force.rangeFm = request.basisRangeFm;
    force.strengthMev = 0.0;
    force.spinMev = 0.0;
    force.terms = terms.h0ManyBody;
    SeparablePairForce h0;
    h0.singletMev = terms.h0Pair.singletMev;
    h0.tripletMev = terms.h0Pair.tripletMev;
    h0.singletRangeFm = terms.h0Pair.singletRangeFm;
    h0.tripletRangeFm = terms.h0Pair.tripletRangeFm;
    validateSeparablePairForce(h0);

    Interaction svmForce = force;
    svmForce.separablePair = h0;
    RunResult result;
    result.radiiComputed = false;
    for (const RunCase &runCase : request.cases) {
      Basis activeBasis = request.basis0;
      if (request.referenceSvm.enabled) {
        const int batch = request.referenceSvm.batchSize;
        const int maxShapes = request.referenceSvm.maxShapes != 0
                                  ? request.referenceSvm.maxShapes
                                  : (int)request.basis0.shapes + 4 * batch;
        const uint64_t seed = request.referenceSvm.seed.has_value()
                                  ? *request.referenceSvm.seed
                                  : (request.particles == 3 ? 513u : 817u);
        SvmOptions svmOptions;
        svmOptions.maxShapes = maxShapes;
        svmOptions.batchSize = batch;
        svmOptions.maxBatches = request.referenceSvm.maxBatches;
        svmOptions.energyTolerance = request.referenceSvm.tolerance;
        svmOptions.overlapTolerance = request.overlapTolerance;
        svmOptions.trapMev = request.h0Mev;
        svmOptions.seed = seed;
        svmOptions.checkpointPath = request.referenceSvm.checkpointPath;
        svmOptions.resumeCheckpoint = request.referenceSvm.resume;
        svmOptions.physConst = request.physConst;
        const SvmBasisGenerator generator =
            trialSvmGenerator(request.particles, svmForce, request.basis0,
                              request.physConst, batch, maxShapes, seed);
        const SvmResult svm = explicitReferenceSvm(
            request.particles, svmForce, request.basis0, generator,
            runCase.twoS, runCase.twoT, svmOptions);
        activeBasis = svm.basis;
        ReferenceSvmDiagnostic diagnostic;
        diagnostic.channel = runCase.channel;
        diagnostic.status = svmStatusName(svm.status);
        diagnostic.accepted = svm.accepted;
        diagnostic.rejected = svm.rejected;
        diagnostic.batches = svm.batches;
        diagnostic.spanChanges = svm.spanChanges;
        diagnostic.initialEnergy = svm.initialEnergy;
        diagnostic.finalEnergy = svm.finalEnergy;
        diagnostic.initialShapes = request.basis0.shapes;
        diagnostic.finalShapes = svm.basis.shapes;
        diagnostic.seed = seed;
        diagnostic.checkpointPath = request.referenceSvm.checkpointPath;
        diagnostic.resumed = svm.checkpointResumed;
        result.referenceSvm.push_back(diagnostic);
      }
      const ExplicitSectorStates states = explicitSectorStates(
          request.particles, activeBasis, force, h0, runCase.twoS, runCase.twoT,
          request.h0Mev, request.overlapTolerance, request.physConst, 0);
      if (states.rank < 1)
        throw std::runtime_error("analytic engine: empty reference space");
      RetainedBlock block;
      block.label = "L=0";
      block.map = states.map;
      block.h0 = states.h0;
      const RetainedSpace space = directSumRetained({block});
      const int dim = space.dim;
      const std::vector<double> reference = space.embed(0, states.vectors[0]);
      if (request.stop == RunStop::H0) {
        result.rows.push_back(makeRow(request, runCase, states, space, nullptr,
                                      terms, false, activeBasis.shapes, "off",
                                      0));
        continue;
      }
      std::vector<double> response(
          (size_t)dim * (size_t)(dim > 0 ? dim - 1 : 0), 0.0);
      const int responseKets = dim > 0 ? dim - 1 : 0;
      for (int k = 1; k < dim; ++k)
        for (int i = 0; i < dim; ++i)
          response[(size_t)i * responseKets + (size_t)(k - 1)] =
              states.vectors[(size_t)k][(size_t)i];

      std::vector<DenseSourceTerm> denseTerms;
      auto addDense = [&](const std::string &label,
                          const std::vector<double> &primitive,
                          const std::string &operatorId) {
        const std::vector<double> retained =
            retainedCongruence(states.map, primitive);
        if ((int)retained.size() != dim * dim)
          throw std::logic_error("analytic engine: source size mismatch");
        denseTerms.push_back({label, retained, operatorId});
      };
      if (terms.w1Pair) {
        SeparablePairForce w1;
        w1.singletMev = terms.w1Pair->singletMev;
        w1.tripletMev = terms.w1Pair->tripletMev;
        w1.singletRangeFm = terms.w1Pair->singletRangeFm;
        w1.tripletRangeFm = terms.w1Pair->tripletRangeFm;
        validateSeparablePairForce(w1);
        addDense(terms.w1PairLabel,
                 explicitSeparablePairPotential(
                     request.particles, activeBasis, request.basisRangeFm,
                     runCase.twoS, runCase.twoT, 0, w1),
                 "pair.separable:w1");
      }
      int mbIndex = 0;
      for (const OperatorTerm &term : request.operators.terms) {
        if (term.family != OperatorFamily::ManyBodyScalar ||
            term.placement != OperatorPlacement::W1 || !term.manyBody)
          continue;
        const ForceTerm ft =
            toForceTerm(*term.manyBody, "analytic engine W1 term");
        addDense(term.label,
                 explicitSectorManyBodyOperator(request.particles, activeBasis,
                                                {ft}, request.basisRangeFm,
                                                runCase.twoS, runCase.twoT, 0),
                 "manybody.scalar:" + std::to_string(++mbIndex));
      }
      const SourceSet sources = buildSources(space, reference, denseTerms);
      std::vector<double> selectedResponse = response;
      int selectedResponseKets = responseKets;
      std::string responseSvmStatus = "off";
      if (request.responseSvm.enabled) {
        if (sources.sources.empty()) {
          selectedResponse.clear();
          selectedResponseKets = 0;
          responseSvmStatus = svmStatusName(SvmStatus::Converged);
        } else {
          const ResponseSvmView view{&space, &reference, &sources.sources,
                                     responseKets, request.overlapTolerance};
          ResponseSvmOptions responseOptions;
          responseOptions.maxKets = request.responseSvm.maxKets;
          responseOptions.gainTolerance = request.responseSvm.gainTolerance;
          responseOptions.pivotTolerance = request.responseSvm.pivotTolerance;
          const ResponseSvmResult selection =
              selectResponseSvm(view, responseOptions);
          selectedResponse = selection.response;
          selectedResponseKets = selection.responseKets;
          responseSvmStatus = svmStatusName(selection.status);
        }
      }
      PerturbationOptions options;
      options.overlapTolerance = request.overlapTolerance;
      const PerturbationResult pt = perturbSecondOrder(
          space, reference, sources.sources, selectedResponse,
          selectedResponseKets, std::nullopt, options);
      if (request.responseSvm.enabled && selectedResponseKets == 0 &&
          pt.insufficientBasis)
        throw std::runtime_error(
            "analytic engine: response SVM selected no response kets while "
            "the source is not symmetry zero");
      const bool w1Stop = request.stop == RunStop::W1;
      result.rows.push_back(makeRow(request, runCase, states, space, &pt, terms,
                                    w1Stop, activeBasis.shapes,
                                    responseSvmStatus, selectedResponseKets));
    }
    return result;
  }
};

} // namespace

std::unique_ptr<Engine> makeAnalyticEngine() {
  return std::make_unique<AnalyticEngine>();
}

} // namespace gausscode
