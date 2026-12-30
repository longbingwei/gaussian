// R252: analytic engine for the two-runner structure (A=2..4). It consumes
// OperatorModel only (PairSeparable + ManyBodyScalar, H0/W1, L=0 reference
// block) and uses existing analytic core primitives without the legacy
// PerturbativeSector driver/table paths. Radii are deferred to O64.
#include "gausscode/Engine.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "EngineSupport.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Interaction.h"
#include "gausscode/Perturbation.h"
#include "gausscode/Taylor.h"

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
  if (request.levels < 1)
    throw std::invalid_argument("analytic engine: levels must be at least 1");
  if (request.referenceLevel < 0 || request.referenceLevel >= request.levels)
    throw std::invalid_argument(
        "analytic engine: reference_level must satisfy 0 <= reference_level "
        "< levels");
  const Basis &basis = request.basis0;
  const int d = request.particles - 1;
  if (basis.particles != request.particles || basis.dim != d ||
      basis.shapes < 1 || (int)basis.widths.size() != basis.shapes * d * d)
    throw std::invalid_argument("analytic engine: basis does not match system");
  for (size_t i = 0; i < request.cases.size(); ++i) {
    validateExplicitRunCase(request, request.cases[i]);
    if (request.particles == 3 || request.particles == 4) {
      if (request.cases[i].orbitalL != request.cases.front().orbitalL)
        throw std::invalid_argument(
            "analytic engine: mixed orbital L within one RunRequest is not "
            "supported");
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

std::vector<DenseSourceTerm>
buildW1DenseTerms(const RunRequest &request, const RunCase &runCase,
                  const ExplicitSectorStates &states,
                  const engine::ValidatedCoreTerms &terms, int dim,
                  int orbitalL) {
  const Basis &activeBasis = request.basis0;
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
  return denseTerms;
}

std::vector<double>
sumDenseMatrices(const std::vector<DenseSourceTerm> &denseTerms, int dim) {
  std::vector<double> sum((size_t)dim * dim, 0.0);
  for (const DenseSourceTerm &dense : denseTerms) {
    if ((int)dense.matrix.size() != dim * dim)
      throw std::logic_error("analytic engine: W1 matrix size mismatch");
    for (int z = 0; z < dim * dim; ++z)
      sum[(size_t)z] += dense.matrix[(size_t)z];
  }
  return sum;
}

// Excited-state second-order perturbation via the generic NTE sampler. The
// full retained H0 + x W1 + x^2 W2 spectrum is projected on Cauchy circles;
// the reference branch is selected by overlap with the chosen H0 root and
// returns E1/E2 (and psi1 in intermediate normalization). The current
// analytic Set-0 engine has no W2 matrix, so the sampled W2 is zero.
PerturbationResult
excitedNtePerturbation(const RunRequest &request,
                       const ExplicitSectorStates &states,
                       const RetainedSpace &space, int referenceLevel,
                       const std::vector<double> &w1,
                       const std::vector<double> &values, bool w1Stop) {
  const int dim = space.dim;
  const int ref = referenceLevel;
  const double e0 = values[(size_t)ref];
  double minGap = std::numeric_limits<double>::infinity();
  for (int n = 0; n < (int)values.size(); ++n) {
    if (n == ref)
      continue;
    minGap = std::min(minGap, std::fabs(values[(size_t)n] - e0));
  }
  const double gapScale = 1e-10 * std::max(1.0, std::fabs(e0));
  if (!(minGap > gapScale))
    throw std::runtime_error(
        "analytic engine: excited H0 reference level " +
        std::to_string(ref) +
        " is degenerate or near-degenerate (gap " + std::to_string(minGap) +
        " MeV); the NTE branch is ambiguous");

  const std::vector<double> reference = space.embed(0, states.vectors[ref]);
  std::vector<double> w1Ref((size_t)dim, 0.0);
  for (int i = 0; i < dim; ++i)
    for (int j = 0; j < dim; ++j)
      w1Ref[(size_t)i] += w1[(size_t)i * dim + j] * reference[(size_t)j];
  // Scale the Cauchy radius from the direct reference couplings: a pair
  // with gap Delta and off-diagonal W1 coupling c has branch points at
  // |x| ~ Delta/(2|c|). Only reference couplings are used so high-energy
  // matrix elements far from the reference do not force an overly tiny
  // circle; the radius scan still rejects a circle that crosses a closer
  // multilevel branch point.
  double branchScale = std::numeric_limits<double>::infinity();
  for (int n = 0; n < (int)values.size(); ++n) {
    if (n == ref)
      continue;
    double coupling = 0.0;
    for (int i = 0; i < dim; ++i)
      coupling += states.vectors[(size_t)n][(size_t)i] * w1Ref[(size_t)i];
    if (std::fabs(coupling) > 1e-12) {
      const double estimate =
          std::fabs(values[(size_t)n] - e0) / (2.0 * std::fabs(coupling));
      branchScale = std::min(branchScale, estimate);
    }
  }
  const double radius =
      std::isfinite(branchScale)
          ? std::min(0.25, 0.25 * branchScale)
          : 0.25;
  const std::vector<double> w2((size_t)dim * dim, 0.0);
  PerturbationOptions options;
  options.overlapTolerance = request.overlapTolerance;
  const double kTwoPi = 2.0 * std::acos(-1.0);
  struct BranchContinuity {
    bool active{false};
    double radius{0.0};
    double angle{0.0};
    std::vector<std::complex<double>> previousPsi;
  } continuity;
  auto sample = [&](std::complex<double> x) {
    const double sampleRadius = std::abs(x);
    double angle = 0.0;
    if (sampleRadius > 0.0) {
      angle = std::atan2(x.imag(), x.real());
      if (angle < 0.0)
        angle += kTwoPi;
    }
    const bool sameCircle =
        continuity.active && sampleRadius > 0.0 &&
        std::fabs(sampleRadius - continuity.radius) <=
            1e-12 * std::max(sampleRadius, continuity.radius);
    const bool newRung =
        sameCircle && angle + 1e-12 < continuity.angle;
    RetainedSample retained;
    if (sameCircle && newRung) {
      // Closing one Cauchy-circle sample set: the branch continued from
      // the previous sample must agree with the fresh branch selected by
      // the original H0 reference at the same point. A mismatch means a
      // branch point lies inside the circle and the selected sheet is not
      // single-valued.
      const RetainedSample fresh = retainedHamiltonianSample(
          space.h0, dim, w1, w2, reference, x, options, nullptr);
      const RetainedSample continued = retainedHamiltonianSample(
          space.h0, dim, w1, w2, reference, x, options,
          &continuity.previousPsi);
      double diff2 = 0.0, norm2 = 0.0;
      for (int i = 0; i < dim; ++i) {
        const std::complex<double> d =
            fresh.psi[(size_t)i] - continued.psi[(size_t)i];
        diff2 += std::norm(d);
        norm2 += std::norm(fresh.psi[(size_t)i]);
      }
      const double energyScale = std::max(1.0, std::abs(fresh.energy));
      const double psiScale = std::max(1.0, std::sqrt(norm2));
      if (std::abs(fresh.energy - continued.energy) >
              1e-7 * energyScale ||
          std::sqrt(diff2) > 1e-6 * psiScale)
        throw std::runtime_error(
            "analytic engine: NTE eigenvalue branch is discontinuous "
            "across the Cauchy circle");
      retained = fresh;
    } else if (sameCircle) {
      retained = retainedHamiltonianSample(
          space.h0, dim, w1, w2, reference, x, options,
          &continuity.previousPsi);
    } else {
      retained = retainedHamiltonianSample(
          space.h0, dim, w1, w2, reference, x, options, nullptr);
    }
    if (sampleRadius > 0.0) {
      continuity.active = true;
      continuity.radius = sampleRadius;
      continuity.angle = angle;
      continuity.previousPsi = retained.psi;
    } else {
      continuity.active = false;
      continuity.previousPsi.clear();
    }
    std::vector<std::complex<double>> out;
    out.reserve((size_t)dim + 1);
    out.push_back(retained.energy);
    out.insert(out.end(), retained.psi.begin(), retained.psi.end());
    return out;
  };
  TaylorScanOptions scan;
  scan.order = w1Stop ? 1 : 2;
  scan.radii = {radius, radius * 0.5, radius * 0.25, radius * 0.125};
  const TaylorProjection projection = taylorScan(sample, scan);
  if (projection.components != dim + 1 ||
      (int)projection.coefficients.size() <= scan.order)
    throw std::logic_error("analytic engine: NTE projection size mismatch");
  // The retained Hamiltonian is real symmetric at real x, so every Taylor
  // coefficient must be real. Reject a consistently wrong or switched
  // branch instead of silently discarding its imaginary part.
  for (int k = 0; k <= scan.order; ++k) {
    for (int c = 0; c < projection.components; ++c) {
      const std::complex<double> &z =
          projection.coefficients[(size_t)k][(size_t)c];
      const double imag = std::abs(z.imag());
      const double allowed =
          std::max(10.0 * projection.error[(size_t)k][(size_t)c],
                   100.0 * scan.tolerance *
                       std::max(1.0, std::abs(z.real())));
      if (imag > allowed)
        throw std::runtime_error(
            "analytic engine: NTE excited branch produced complex "
            "coefficients (order " +
            std::to_string(k) + ", component " + std::to_string(c) +
            ", |imag| " + std::to_string(imag) + " > " +
            std::to_string(allowed) + "); branch switching or a non-real "
            "analytic branch");
    }
  }

  PerturbationResult pt;
  pt.e0 = e0;
  pt.e1 = projection.coefficients[1][0].real();
  pt.e2Direct = 0.0;
  pt.e2Iter = w1Stop ? 0.0 : projection.coefficients[2][0].real();
  pt.e2 = pt.e2Direct + pt.e2Iter;
  pt.e0PlusE1 = pt.e0 + pt.e1;
  pt.cumulative = pt.e0PlusE1 + pt.e2;
  pt.hasW2 = false;
  pt.stationary = true;
  pt.responseKets = dim > 0 ? dim - 1 : 0;
  pt.responseDimension = pt.responseKets;
  pt.minGap = minGap;
  pt.psi1.resize((size_t)dim, 0.0);
  for (int i = 0; i < dim; ++i)
    pt.psi1[(size_t)i] = projection.coefficients[1][(size_t)(1 + i)].real();
  return pt;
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

    RunResult result;
    result.radiiComputed = false;
    for (const RunCase &runCase : request.cases) {
      const Basis &activeBasis = request.basis0;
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
      if (states.rank < request.levels)
        throw std::runtime_error(
            "analytic engine: requested levels=" +
            std::to_string(request.levels) +
            " exceed retained H0 rank=" + std::to_string(states.rank));
      if (request.stop == RunStop::H0) {
        for (int level = 0; level < request.levels; ++level)
          result.rows.push_back(engine::makeCoreRow(
              request, runCase, level, states.rank, dim,
              states.values[(size_t)level], nullptr, terms, false,
              activeBasis.shapes));
        continue;
      }

      const bool w1Stop = request.stop == RunStop::W1;
      const int referenceLevel = request.referenceLevel;
      if (referenceLevel > 0) {
        const std::vector<DenseSourceTerm> denseTerms =
            buildW1DenseTerms(request, runCase, states, terms, dim, orbitalL);
        const std::vector<double> w1 = sumDenseMatrices(denseTerms, dim);
        const PerturbationResult pt = excitedNtePerturbation(
            request, states, space, referenceLevel, w1, states.values,
            w1Stop);
        for (int level = 0; level < request.levels; ++level) {
          if (level == referenceLevel) {
            result.rows.push_back(engine::makeCoreRow(
                request, runCase, level, states.rank, dim,
                states.values[(size_t)level], &pt, terms, w1Stop,
                activeBasis.shapes));
          } else {
            result.rows.push_back(engine::makeCoreRow(
                request, runCase, level, states.rank, dim,
                states.values[(size_t)level], nullptr, terms, false,
                activeBasis.shapes));
          }
        }
        continue;
      }

      const std::vector<double> reference = space.embed(0, states.vectors[0]);
      std::vector<double> response(
          (size_t)dim * (size_t)(dim > 0 ? dim - 1 : 0), 0.0);
      const int responseKets = dim > 0 ? dim - 1 : 0;
      for (int k = 1; k < dim; ++k)
        for (int i = 0; i < dim; ++i)
          response[(size_t)i * responseKets + (size_t)(k - 1)] =
              states.vectors[(size_t)k][(size_t)i];
      const std::vector<DenseSourceTerm> denseTerms =
          buildW1DenseTerms(request, runCase, states, terms, dim, orbitalL);
      const SourceSet sources = buildSources(space, reference, denseTerms);
      PerturbationOptions options;
      options.overlapTolerance = request.overlapTolerance;
      const PerturbationResult pt =
          perturbSecondOrder(space, reference, sources.sources, response,
                             responseKets, std::nullopt, options);
      for (int level = 0; level < request.levels; ++level) {
        if (level == 0) {
          result.rows.push_back(engine::makeCoreRow(
              request, runCase, level, states.rank, dim,
              states.values[(size_t)level], &pt, terms, w1Stop,
              activeBasis.shapes));
        } else {
          result.rows.push_back(engine::makeCoreRow(
              request, runCase, level, states.rank, dim,
              states.values[(size_t)level], nullptr, terms, false,
              activeBasis.shapes));
        }
      }
    }
    return result;
  }
};

} // namespace

std::unique_ptr<Engine> makeAnalyticEngine() {
  return std::make_unique<AnalyticEngine>();
}

} // namespace gausscode
