// R264: derivative-free Set-0 cluster engine for A=5 (S/P, P default) and
// A=6 (L=0). It consumes OperatorModel only and uses the analytic cluster
// primitives (ClusterSpin/Cluster) without the legacy PerturbativeSector
// driver. Energy-only: radii remain deferred to O64.
#include "gausscode/Engine.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "EngineSupport.h"
#include "gausscode/Cluster.h"
#include "gausscode/ClusterSpin.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Interaction.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Perturbation.h"
#include "gausscode/Solver.h"

namespace gausscode {
namespace {

std::vector<double> sliceClusterComponent(const std::vector<double> &full,
                                          int components, int shapes,
                                          int component, const char *what) {
  const int Nfull = components * shapes;
  if ((int)full.size() != Nfull * Nfull)
    throw std::logic_error(
        "cluster engine: cluster primitive matrix size mismatch");
  double scale = 0.0;
  for (double v : full)
    scale = std::max(scale, std::fabs(v));
  for (int a = 0; a < components; ++a)
    for (int b = 0; b < components; ++b) {
      if (a == b)
        continue;
      for (int i = 0; i < shapes; ++i)
        for (int j = 0; j < shapes; ++j)
          if (std::fabs(full[(size_t)(a * shapes + i) * Nfull +
                             (size_t)(b * shapes + j)]) >
              1e-9 * std::max(1.0, scale))
            throw std::invalid_argument(
                std::string("cluster engine: ") + what +
                " mixes internal cluster components; select a diagonal "
                "component channel");
    }
  std::vector<double> out((size_t)shapes * shapes, 0.0);
  for (int i = 0; i < shapes; ++i)
    for (int j = 0; j < shapes; ++j)
      out[(size_t)i * shapes + j] =
          full[(size_t)(component * shapes + i) * Nfull +
               (size_t)(component * shapes + j)];
  return out;
}

struct ClusterRunInfo {
  int orbitalL{0};
  std::string channel;
  int components{0};
  engine::ValidatedCoreTerms terms;
};

ClusterRunInfo validateClusterRun(const RunRequest &request) {
  const int A = request.particles;
  if (A != 5 && A != 6)
    throw std::invalid_argument("cluster engine supports A=5..6");
  if (!(std::isfinite(request.basisRangeFm) && request.basisRangeFm > 0.0))
    throw std::invalid_argument("cluster engine: invalid basis range");
  if (!(std::isfinite(request.h0Mev) && request.h0Mev > 0.0))
    throw std::invalid_argument(
        "cluster engine: A=5/6 requires a positive trap");
  if (!(std::isfinite(request.physConst.K()) && request.physConst.K() > 0.0))
    throw std::invalid_argument("cluster engine: invalid physical constants");
  if (!(request.overlapTolerance > 0.0 && request.overlapTolerance < 1.0))
    throw std::invalid_argument("cluster engine: invalid overlap tolerance");
  if (request.system.empty())
    throw std::invalid_argument("cluster engine: system is required");
  if (request.cases.empty())
    throw std::invalid_argument("cluster engine: at least one case required");
  if (request.referenceSvm.enabled || request.referenceSvm.resume ||
      !request.referenceSvm.checkpointPath.empty())
    throw std::invalid_argument(
        "cluster engine: reference SVM is not supported for A=5/6");
  if (!request.responseSvm.candidatesPath.empty())
    throw std::invalid_argument(
        "cluster engine: response candidate-shape SVM is not implemented in "
        "this slice");
  if (request.responseSvm.enabled)
    throw std::invalid_argument(
        "cluster engine: response SVM is not supported for A=5/6");

  ClusterRunInfo info;
  if (A == 5) {
    if (!request.clusterChannel.empty() && request.clusterChannel != "P" &&
        request.clusterChannel != "S")
      throw std::invalid_argument(
          "cluster engine: A=5 cluster channel expects P (default) or S");
    info.channel = request.clusterChannel == "S" ? "S" : "P";
    info.orbitalL = info.channel == "P" ? 1 : 0;
  } else {
    if (!request.clusterChannel.empty())
      throw std::invalid_argument(
          "cluster engine: A=6 uses L=0 and does not take a channel");
    info.channel.clear();
    info.orbitalL = 0;
  }
  const auto states = clusterInternalStates(A);
  info.components = (int)states.size();
  if (request.clusterComponent < 0 ||
      request.clusterComponent >= info.components)
    throw std::invalid_argument("cluster engine: invalid A=5/6 cluster "
                                "component");

  const Basis &basis = request.basis0;
  const int d = A - 1;
  if (basis.particles != A || basis.dim != d || basis.shapes < 1 ||
      (int)basis.widths.size() != basis.shapes * d * d)
    throw std::invalid_argument("cluster engine: basis does not match system");
  info.terms =
      engine::validateCoreOperators(request.operators, A, "cluster engine");
  const bool needDirections = info.orbitalL > 0 ||
                              !info.terms.h0ManyBody.empty() ||
                              !info.terms.w1ManyBody.empty();
  if ((needDirections || !basis.directions.empty()) &&
      (int)basis.directions.size() != basis.shapes * d)
    throw std::invalid_argument(
        "cluster engine: cluster basis directions do not match shapes");
  if (info.orbitalL == 1) {
    for (int i = 0; i < basis.shapes; ++i) {
      double n2 = 0.0;
      for (int k = 0; k < d; ++k) {
        const double v = basis.directions[(size_t)i * d + k];
        if (!std::isfinite(v))
          throw std::invalid_argument(
              "cluster engine: A=5 P basis directions must be finite");
        n2 += v * v;
      }
      if (!(std::isfinite(n2) && n2 > 0.0))
        throw std::invalid_argument(
            "cluster engine: A=5 P basis requires nonzero directions");
    }
  }
  return info;
}

class ClusterEngine final : public Engine {
 public:
  std::string name() const override { return "analytic-set0-cluster"; }
  EngineCapabilities capabilities() const override {
    EngineCapabilities c;
    c.pairSeparable = true;
    c.derivativePair = true;
    c.manyBodyScalar = true;
    c.minManyBodyRank = 3;
    c.maxManyBodyRank = 4;
    c.maxParticles = 6;
    c.tables = false;
    c.radii = false;
    c.referenceSvm = false;
    c.responseSvm = false;
    c.responseShapeSvm = false;
    c.cluster = true;
    c.clusterMinParticles = 5;
    c.clusterMaxParticles = 6;
    return c;
  }

  void validateSupport(int particles,
                       const OperatorSet &operators) const override {
    if (particles != 0 && particles != 5 && particles != 6)
      throw std::invalid_argument("cluster engine supports A=5..6");
    (void)engine::validateCoreOperators(operators, particles, "cluster engine");
  }

  void validate(const RunRequest &request) const override {
    (void)validateClusterRun(request);
  }

  RunResult solve(const RunRequest &request) const override {
    const ClusterRunInfo info = validateClusterRun(request);
    const engine::ValidatedCoreTerms &terms = info.terms;
    const int A = request.particles;
    const int d = A - 1;
    const int comp = request.clusterComponent;
    const int n = request.basis0.shapes;
    const int nint = info.components;
    const int Nfull = nint * n;
    const double cTrap =
        request.h0Mev * request.h0Mev / (2.0 * request.physConst.K());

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

    const ClusterSpinMatrices m =
        buildClusterSpinMatrices(A, request.basis0, request.basisRangeFm,
                                 request.physConst, info.orbitalL);
    if (m.components != nint || m.shapes != n)
      throw std::logic_error("cluster engine: cluster matrix size mismatch");
    std::vector<double> primH((size_t)Nfull * Nfull, 0.0);
    for (size_t z = 0; z < primH.size(); ++z)
      primH[z] = m.kinetic[z] + cTrap * m.rho[z];
    if (!terms.h0ManyBody.empty()) {
      const std::vector<double> mb = buildClusterManyBodyPotential(
          A, request.basis0, force, info.orbitalL);
      for (size_t z = 0; z < primH.size(); ++z)
        primH[z] += mb[z];
    }
    {
      const std::vector<double> pv = buildClusterSeparablePairPotential(
          A, request.basis0, h0, info.orbitalL);
      for (size_t z = 0; z < primH.size(); ++z)
        primH[z] += pv[z];
    }
    const std::vector<double> ov =
        sliceClusterComponent(m.overlap, nint, n, comp, "overlap");
    const std::vector<double> hPrim =
        sliceClusterComponent(primH, nint, n, comp, "H0 potential/kinetic");
    std::vector<double> scale;
    if (A == 6) {
      scale.resize((size_t)n);
      for (int j = 0; j < n; ++j)
        scale[(size_t)j] = primitiveNormalization(
            &request.basis0.widths[(size_t)j * d * d], d);
    }
    const CanonicalResult can =
        canonicalize(ov, {hPrim}, request.overlapTolerance, A == 6 ? 1e-8 : 0.0,
                     A == 6 ? &scale : nullptr);
    ExplicitSectorStates states;
    states.map = can.map;
    states.map.basisHash = basisFingerprint(request.basis0);
    states.rank = can.map.rank;
    if (states.rank < 1)
      throw std::runtime_error("cluster engine: empty reference space");
    states.h0 = can.operators[0];
    const RetainedEigenSystem eig = retainedEigenSystem(states.h0, states.rank);
    states.values = eig.values;
    states.vectors = eig.vectors;
    if (states.rank >= 2 &&
        !(states.values[1] - states.values[0] >
          1e-10 * std::max(1.0, std::fabs(states.values[0]))))
      throw std::runtime_error(
          "cluster engine: cluster reference is degenerate within the "
          "selected internal channel");

    RunResult result;
    result.radiiComputed = false;
    for (const RunCase &runCase : request.cases) {
      RetainedBlock block;
      block.label = "A=" + std::to_string(A) + " cluster " + info.channel +
                    " c=" + std::to_string(comp);
      block.map = states.map;
      block.h0 = states.h0;
      const RetainedSpace space = directSumRetained({block});
      const int dim = space.dim;
      const std::vector<double> reference = space.embed(0, states.vectors[0]);
      if (request.stop == RunStop::H0) {
        result.rows.push_back(engine::makeCoreRow(
            request, runCase, states.rank, dim,
            states.values.empty() ? 0.0 : states.values[0], nullptr, terms,
            false, request.basis0.shapes, "off", 0));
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
          throw std::logic_error("cluster engine: source size mismatch");
        denseTerms.push_back({label, retained, operatorId});
      };
      if (terms.w1Pair) {
        SeparablePairForce w1;
        w1.singletMev = terms.w1Pair->singletMev;
        w1.tripletMev = terms.w1Pair->tripletMev;
        w1.singletRangeFm = terms.w1Pair->singletRangeFm;
        w1.tripletRangeFm = terms.w1Pair->tripletRangeFm;
        validateSeparablePairForce(w1);
        const std::vector<double> full = buildClusterSeparablePairPotential(
            A, request.basis0, w1, info.orbitalL);
        const std::vector<double> selected =
            sliceClusterComponent(full, nint, n, comp, "W1 separable pair");
        addDense(terms.w1PairLabel, selected, "pair.separable:w1");
      }
      if (terms.w1Derivative) {
        DerivativePairForce dp;
        dp.singletC2MevFm2 = terms.w1Derivative->singletC2MevFm2;
        dp.tripletC2MevFm2 = terms.w1Derivative->tripletC2MevFm2;
        dp.rangeFm = terms.w1Derivative->rangeFm;
        const std::vector<double> full = buildClusterDerivativePairPotential(
            A, request.basis0, dp, info.orbitalL);
        const std::vector<double> selected =
            sliceClusterComponent(full, nint, n, comp, "W1 derivative pair");
        addDense(terms.w1DerivativeLabel, selected, "pair.derivative:w1");
      }
      int mbIndex = 0;
      for (const OperatorTerm &term : request.operators.terms) {
        if (term.family != OperatorFamily::ManyBodyScalar ||
            term.placement != OperatorPlacement::W1 || !term.manyBody)
          continue;
        const ForceTerm ft =
            engine::toForceTerm(*term.manyBody, "cluster engine W1 term");
        Interaction mf = force;
        mf.terms = {ft};
        const std::vector<double> full =
            buildClusterManyBodyPotential(A, request.basis0, mf, info.orbitalL);
        const std::vector<double> selected =
            sliceClusterComponent(full, nint, n, comp, "W1 many-body source");
        addDense(term.label, selected,
                 "manybody.scalar:" + std::to_string(++mbIndex));
      }
      const SourceSet sources = buildSources(space, reference, denseTerms);
      PerturbationOptions options;
      options.overlapTolerance = request.overlapTolerance;
      const PerturbationResult pt =
          perturbSecondOrder(space, reference, sources.sources, response,
                             responseKets, std::nullopt, options);
      const bool w1Stop = request.stop == RunStop::W1;
      result.rows.push_back(engine::makeCoreRow(
          request, runCase, states.rank, dim,
          states.values.empty() ? 0.0 : states.values[0], &pt, terms, w1Stop,
          request.basis0.shapes, "off", 0));
    }
    return result;
  }
};

} // namespace

std::unique_ptr<Engine> makeClusterEngine() {
  return std::make_unique<ClusterEngine>();
}

} // namespace gausscode
