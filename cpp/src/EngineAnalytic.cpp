// R252: analytic engine for the two-runner structure (A=2..4). It consumes
// OperatorModel only (PairSeparable + ManyBodyScalar, H0/W1, L=0 reference
// block) and uses existing analytic core primitives without the legacy
// PerturbativeSector driver/table paths. Radii are deferred to O64.
#include "gausscode/Engine.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "EngineSupport.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Interaction.h"
#include "gausscode/Perturbation.h"
#include "gausscode/ResponseSvm.h"
#include "gausscode/Svm.h"

namespace gausscode {
namespace {

void validateExplicitRunCase(const RunRequest &request,
                             const RunCase &runCase) {
  const int particles = request.particles;
  const Basis &basis = request.basis0;
  if (particles == 2 && runCase.orbitalL != 0)
    throw std::invalid_argument(
        "analytic engine: A=2 supports orbitalL=0 only");
  if (particles != 3 && particles != 4)
    return;
  if (runCase.orbitalL < 0 || runCase.orbitalL > 2)
    throw std::invalid_argument(
        "analytic engine: A=3,4 explicit orbitalL must be 0, 1 or 2");
  if (runCase.twoS < 0 || runCase.twoT < 0 || runCase.twoS > particles ||
      runCase.twoT > particles || ((runCase.twoS - particles) % 2) != 0 ||
      ((runCase.twoT - particles) % 2) != 0)
    throw std::invalid_argument("analytic engine: invalid S/T sector");
  if (runCase.twoJ) {
    const int twoL = 2 * runCase.orbitalL;
    if (*runCase.twoJ < 0 || *runCase.twoJ < std::abs(twoL - runCase.twoS) ||
        *runCase.twoJ > twoL + runCase.twoS ||
        ((*runCase.twoJ - twoL - runCase.twoS) % 2) != 0)
      throw std::invalid_argument("analytic engine: invalid J/parity sector");
  }
  if (runCase.twoMT && (std::abs(*runCase.twoMT) > runCase.twoT ||
                        ((runCase.twoT - *runCase.twoMT) % 2) != 0))
    throw std::invalid_argument("analytic engine: invalid twoMT for T sector");
  if (runCase.orbitalL > 0) {
    const int d = particles - 1;
    if ((int)basis.directions.size() != basis.shapes * d)
      throw std::invalid_argument(
          "analytic engine: L>0 requires direction-bearing basis");
    for (int i = 0; i < basis.shapes; ++i) {
      double norm2 = 0.0;
      for (int k = 0; k < d; ++k) {
        const double v = basis.directions[(size_t)i * d + k];
        if (!std::isfinite(v))
          throw std::invalid_argument(
              "analytic engine: L>0 basis directions must be finite");
        norm2 += v * v;
      }
      if (!(std::isfinite(norm2) && norm2 > 0.0))
        throw std::invalid_argument(
            "analytic engine: L>0 basis directions must be nonzero");
    }
  }
}

engine::ValidatedCoreTerms validateTerms(const RunRequest &request) {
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
  if (!(std::isfinite(request.diagonalFloor) && request.diagonalFloor >= 0.0))
    throw std::invalid_argument("analytic engine: invalid diagonal floor");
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
  for (size_t i = 0; i < request.cases.size(); ++i) {
    validateExplicitRunCase(request, request.cases[i]);
    if (request.particles == 3 || request.particles == 4) {
      if (request.cases[i].orbitalL != request.cases.front().orbitalL)
        throw std::invalid_argument(
            "analytic engine: mixed orbital L within one RunRequest is not "
            "supported");
      if (request.referenceSvm.enabled && request.cases[i].orbitalL > 1)
        throw std::invalid_argument(
            "analytic engine: reference SVM supports explicit L=0/1 only");
    }
  }
  engine::ValidatedCoreTerms terms = engine::validateCoreOperators(
      request.operators, request.particles, "analytic engine");
  if (terms.w1Derivative) {
    for (const RunCase &runCase : request.cases)
      if (runCase.orbitalL > 2)
        throw std::invalid_argument(
            "analytic engine: DerivativePair supports L=0, 1 or 2 only");
  }
  return terms;
}

class AnalyticEngine final : public Engine {
 public:
  std::string name() const override { return "analytic-set0-core"; }
  EngineCapabilities capabilities() const override {
    EngineCapabilities c;
    c.pairSeparable = true;
    c.derivativePair = true;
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
    if (particles != 0 && (particles < 2 || particles > 4))
      throw std::invalid_argument("analytic engine supports A=2..4");
    (void)engine::validateCoreOperators(operators, particles,
                                        "analytic engine");
  }

  void validate(const RunRequest &request) const override {
    (void)validateTerms(request);
  }

  RunResult solve(const RunRequest &request) const override {
    const engine::ValidatedCoreTerms terms = validateTerms(request);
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
        svmOptions.diagonalFloor = request.diagonalFloor;
        svmOptions.trapMev = request.h0Mev;
        svmOptions.seed = seed;
        svmOptions.checkpointPath = request.referenceSvm.checkpointPath;
        svmOptions.resumeCheckpoint = request.referenceSvm.resume;
        svmOptions.physConst = request.physConst;
        svmOptions.referenceOrbitalL = runCase.orbitalL;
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
      const int orbitalL = runCase.orbitalL;
      const ExplicitSectorStates states = explicitSectorStates(
          request.particles, activeBasis, force, h0, runCase.twoS, runCase.twoT,
          request.h0Mev, request.overlapTolerance, request.physConst, orbitalL,
          true, request.diagonalFloor);
      if (states.rank < 1)
        throw std::runtime_error("analytic engine: empty reference space");
      RetainedBlock block;
      block.label = "L=" + std::to_string(orbitalL);
      block.map = states.map;
      block.h0 = states.h0;
      const RetainedSpace space = directSumRetained({block});
      const int dim = space.dim;
      const std::vector<double> reference = space.embed(0, states.vectors[0]);
      if (request.stop == RunStop::H0) {
        result.rows.push_back(engine::makeCoreRow(
            request, runCase, states.rank, dim,
            states.values.empty() ? 0.0 : states.values[0], nullptr, terms,
            false, activeBasis.shapes, "off", 0));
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
            engine::retainedCongruence(states.map, primitive);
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
                     runCase.twoS, runCase.twoT, orbitalL, w1),
                 "pair.separable:w1");
      }
      if (terms.w1Derivative) {
        DerivativePairForce dp;
        dp.singletC2MevFm2 = terms.w1Derivative->singletC2MevFm2;
        dp.tripletC2MevFm2 = terms.w1Derivative->tripletC2MevFm2;
        dp.rangeFm = terms.w1Derivative->rangeFm;
        addDense(terms.w1DerivativeLabel,
                 explicitSectorDerivativePairPotential(
                     request.particles, activeBasis, request.basisRangeFm,
                     runCase.twoS, runCase.twoT, orbitalL, dp),
                 "pair.derivative:w1");
      }
      int mbIndex = 0;
      for (const OperatorTerm &term : request.operators.terms) {
        if (term.family != OperatorFamily::ManyBodyScalar ||
            term.placement != OperatorPlacement::W1 || !term.manyBody)
          continue;
        const ForceTerm ft =
            engine::toForceTerm(*term.manyBody, "analytic engine W1 term");
        addDense(term.label,
                 explicitSectorManyBodyOperator(
                     request.particles, activeBasis, {ft}, request.basisRangeFm,
                     runCase.twoS, runCase.twoT, orbitalL),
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
      result.rows.push_back(engine::makeCoreRow(
          request, runCase, states.rank, dim,
          states.values.empty() ? 0.0 : states.values[0], &pt, terms, w1Stop,
          activeBasis.shapes, responseSvmStatus, selectedResponseKets));
    }
    return result;
  }
};

} // namespace

std::unique_ptr<Engine> makeAnalyticEngine() {
  return std::make_unique<AnalyticEngine>();
}

} // namespace gausscode
