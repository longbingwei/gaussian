// R252: initial analytic engine parity against the existing Stage-A
// perturbation driver for the Set-0 core operator set (PairSeparable +
// scalar 3NF/4NF, H0/W1, L=0 reference block). Radii are intentionally
// deferred (O64) and checked as not computed.
#include "gausscode/Engine.h"
#include "gausscode/Fixture.h"
#include "gausscode/OperatorModel.h"
#include "gausscode/PerturbativeSector.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using namespace gausscode;

namespace {

int failures = 0;

void check(bool cond, const char *expr, int line) {
  if (!cond) {
    std::printf("FAIL %s:%d: %s\n", __FILE__, line, expr);
    ++failures;
  }
}

void checkClose(double got, double want, double tol, const char *expr,
                int line) {
  if (!(std::fabs(got - want) <= tol * std::max(1.0, std::fabs(want)))) {
    std::printf("FAIL %s:%d: %s: got %.12g want %.12g\n", __FILE__, line, expr,
                got, want);
    ++failures;
  }
}

#define CHECK(expr) check((expr), #expr, __LINE__)
#define CHECK_CLOSE(got, want, tol)                                            \
  checkClose((got), (want), (tol), #got, __LINE__)

OperatorTerm pairTerm(OperatorPlacement placement, const std::string &label,
                      double gs, double gt, double rangeFm) {
  OperatorTerm t;
  t.family = OperatorFamily::PairSeparable;
  t.placement = placement;
  t.label = label;
  PairSeparableOperator p;
  p.singletMev = gs;
  p.tripletMev = gt;
  p.singletRangeFm = rangeFm;
  p.tripletRangeFm = rangeFm;
  t.pairSeparable = p;
  return t;
}

OperatorTerm manyBodyTerm(OperatorPlacement placement, const std::string &label,
                          int bodyRank, double kappaFm2, double strengthMev) {
  OperatorTerm t;
  t.family = OperatorFamily::ManyBodyScalar;
  t.placement = placement;
  t.label = label;
  t.manyBody = ManyBodyOperator{bodyRank, kappaFm2, strengthMev};
  return t;
}

void addSet0CoreTerms(OperatorSet &set, int particles) {
  set.terms.push_back(
      pairTerm(OperatorPlacement::H0, "nn-h0", -17.0, -17.0, 2.0));
  set.terms.push_back(
      pairTerm(OperatorPlacement::W1, "pair-w1", -12.0, -6.0, 1.7));
  if (particles >= 3) {
    set.terms.push_back(manyBodyTerm(OperatorPlacement::H0, "3nf-h0", 3, 1.0,
                                     12.1012896718457));
    set.terms.push_back(
        manyBodyTerm(OperatorPlacement::W1, "3nf-w1", 3, 2.0, -4.0));
    // A=3 4NF is zero; keep it to verify the per-A behavior.
    set.terms.push_back(
        manyBodyTerm(OperatorPlacement::W1, "4nf-w1", 4, 1.2, 1.5));
  }
}

RunRequest makeRequest(const std::string &fixturePath, int particles,
                       const std::vector<RunCase> &cases) {
  const Fixture fx = readFixture(fixturePath);
  RunRequest req;
  req.particles = particles;
  req.system = fx.system;
  req.basis0 = fx.basis;
  req.cases = cases;
  req.h0Mev = fx.traps.empty() ? 0.0 : fx.traps.front();
  req.overlapTolerance = fx.overlapTolerance;
  req.basisRangeFm = fx.kernelForce.rangeFm;
  req.physConst = fx.physConst;
  req.parameterSet = "example-set0-core";
  req.forceSet = "0";
  req.h0Model = "su4-common";
  addSet0CoreTerms(req.operators, particles);
  return req;
}

PerturbativeSectorSpec makeLegacySpec(const RunRequest &req,
                                      const RunCase &runCase) {
  PerturbativeSectorSpec spec;
  spec.particles = req.particles;
  spec.basis0 = req.basis0;
  spec.basis2 = req.basis0;
  spec.force.kind = "spin-local";
  spec.force.rangeFm = req.basisRangeFm;
  spec.force.strengthMev = 0.0;
  spec.force.spinMev = 0.0;
  spec.h0Mev = req.h0Mev;
  spec.twoS = runCase.twoS;
  spec.twoT = runCase.twoT;
  spec.overlapTolerance = req.overlapTolerance;
  spec.physConst = req.physConst;
  spec.stop = PerturbationStop::W2;

  for (const OperatorTerm &term : req.operators.terms) {
    if (term.family == OperatorFamily::PairSeparable) {
      const PairSeparableOperator &p = *term.pairSeparable;
      SeparablePairForce sep{p.singletMev, p.singletRangeFm, p.tripletMev,
                             p.tripletRangeFm};
      if (term.placement == OperatorPlacement::H0) {
        spec.separableH0 = sep;
      } else {
        SectorOperatorGroup group;
        group.name = term.label;
        group.operatorId = "legacy:pair-w1";
        group.separablePair = sep;
        spec.w1.push_back(std::move(group));
      }
    } else if (term.family == OperatorFamily::ManyBodyScalar) {
      const ManyBodyOperator &b = *term.manyBody;
      ForceTerm ft{b.bodyRank, b.kappaFm2, b.strengthMev};
      if (term.placement == OperatorPlacement::H0) {
        spec.force.terms.push_back(ft);
      } else {
        SectorOperatorGroup group;
        group.name = term.label;
        group.operatorId = "legacy:" + term.label;
        group.manyBodyTerms.push_back(ft);
        spec.w1.push_back(std::move(group));
      }
    }
  }
  return spec;
}

void compareOne(const RunRequest &req, const RunCase &runCase,
                const PerturbativeRow &row) {
  const PerturbativeSectorSpec spec = makeLegacySpec(req, runCase);
  const PerturbativeSystem system = buildPerturbativeSystem(spec);
  const PerturbativeLevel lv = solvePerturbativeSystem(system);
  CHECK(row.system == req.system);
  CHECK(row.channel == runCase.channel);
  CHECK(row.referenceRank == system.referenceStates.rank);
  CHECK(row.totalRank == system.space.dim);
  CHECK(row.responseDimension == lv.responseDimension);
  CHECK_CLOSE(row.e0Mev, lv.e0, 1e-10);
  CHECK_CLOSE(row.e1Mev, lv.e1, 1e-10);
  CHECK_CLOSE(row.e2Mev, lv.e2, 1e-10);
  CHECK_CLOSE(row.e2IterMev, lv.e2Iter, 1e-10);
  CHECK_CLOSE(row.cumulativeMev, lv.cumulative, 1e-10);
  CHECK_CLOSE(row.eH0Mev, lv.e0, 1e-10);
  CHECK_CLOSE(row.eW1Mev, lv.e0 + lv.e1, 1e-10);
  CHECK_CLOSE(row.eW2Mev, lv.cumulative, 1e-10);
  CHECK(row.hasW2 == lv.hasW2);
  CHECK(row.sourceNames == lv.sourceNames);
  CHECK(row.sourceSplit.size() == lv.sourceSplit.size());
  for (size_t i = 0;
       i < std::min(row.sourceSplit.size(), lv.sourceSplit.size()); ++i)
    CHECK_CLOSE(row.sourceSplit[i], lv.sourceSplit[i], 1e-9);
  CHECK(!row.radiiComputed);
  CHECK(row.matterRadiusFm == 0.0);
  CHECK(row.deltaMatterRadiusFm == 0.0);
}

} // namespace

int main() {
  const std::string root = GAUSSCODE_SOURCE_DIR;
  const std::string toy = root + "/examples/force-sets/toy-bases/";
  std::unique_ptr<Engine> engine = makeAnalyticEngine();
  CHECK(engine != nullptr);
  CHECK(engine->name() == "analytic-set0-core");
  const EngineCapabilities caps = engine->capabilities();
  CHECK(caps.pairSeparable && caps.manyBodyScalar);
  CHECK(!caps.tables && !caps.radii);
  CHECK(caps.minManyBodyRank == 3);
  CHECK(caps.maxManyBodyRank == 4 && caps.maxParticles == 4);
  CHECK(caps.referenceSvm);
  CHECK(caps.referenceSvmMinParticles == 3 &&
        caps.referenceSvmMaxParticles == 4);
  CHECK(caps.responseSvm);
  CHECK(caps.responseSvmMinParticles == 3 && caps.responseSvmMaxParticles == 4);
  CHECK(!caps.responseShapeSvm);
  CHECK(!caps.cluster);
  CHECK(caps.clusterMinParticles == 5 && caps.clusterMaxParticles == 6);

  // A=2 deuteron: two channel cases, no many-body terms.
  {
    const std::vector<RunCase> cases = {RunCase{0, 2, std::nullopt, "1S0"},
                                        RunCase{2, 0, std::nullopt, "3S1"}};
    const RunRequest req = makeRequest(toy + "deuteron.txt", 2, cases);
    const RunResult res = engine->solve(req);
    CHECK(!res.radiiComputed);
    CHECK(res.rows.size() == 2);
    if (res.rows.size() == 2) {
      for (size_t i = 0; i < cases.size(); ++i)
        compareOne(req, cases[i], res.rows[i]);
    }
  }

  // A=3 triton: 3NF active, 4NF zero/absent behavior.
  {
    const std::vector<RunCase> cases = {RunCase{1, 1, std::nullopt, "A=3 L=0"}};
    const RunRequest req = makeRequest(toy + "triton.txt", 3, cases);
    const RunResult res = engine->solve(req);
    CHECK(res.rows.size() == 1);
    if (!res.rows.empty()) {
      compareOne(req, cases[0], res.rows[0]);
      CHECK_CLOSE(res.rows[0].e0Mev, res.rows[0].eH0Mev, 1e-12);
    }
  }

  // A=4 alpha: 3NF and 4NF both active.
  {
    const std::vector<RunCase> cases = {RunCase{0, 0, std::nullopt, "A=4 L=0"}};
    const RunRequest req = makeRequest(toy + "alpha.txt", 4, cases);
    const RunResult res = engine->solve(req);
    CHECK(res.rows.size() == 1);
    if (!res.rows.empty())
      compareOne(req, cases[0], res.rows[0]);
  }

  // Stop-level behavior: H0 leaves E1/E2 zero; W1 leaves E2 zero.
  {
    const std::vector<RunCase> cases = {RunCase{0, 0, std::nullopt, "A=4 L=0"}};
    RunRequest req = makeRequest(toy + "alpha.txt", 4, cases);
    req.stop = RunStop::H0;
    const RunResult h0 = engine->solve(req);
    CHECK(h0.rows.size() == 1);
    if (!h0.rows.empty()) {
      CHECK(h0.rows[0].e1Mev == 0.0);
      CHECK(h0.rows[0].e2Mev == 0.0);
      CHECK(h0.rows[0].responseDimension == 0);
      CHECK(h0.rows[0].cumulativeMev == h0.rows[0].e0Mev);
    }
    req.stop = RunStop::W1;
    const RunResult w1 = engine->solve(req);
    CHECK(w1.rows.size() == 1);
    if (!w1.rows.empty()) {
      CHECK(w1.rows[0].e2Mev == 0.0);
      CHECK(w1.rows[0].cumulativeMev == w1.rows[0].e0Mev + w1.rows[0].e1Mev);
      CHECK(!w1.rows[0].hasW2);
    }
  }

  // Unsupported W2 placement is rejected.
  {
    const std::vector<RunCase> cases = {RunCase{1, 1, std::nullopt, "A=3 L=0"}};
    RunRequest req = makeRequest(toy + "triton.txt", 3, cases);
    OperatorTerm w2 =
        manyBodyTerm(OperatorPlacement::W2, "3nf-w2", 3, 1.0, 0.5);
    req.operators.terms.push_back(w2);
    bool threw = false;
    try {
      (void)engine->solve(req);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
  }

  // R254/R263: support/request validation covers body-rank scope and
  // particle count without requiring a basis/sector; A=5/6 is a recognized
  // cluster capability context but solve() rejects it until the cluster
  // engine lands.
  {
    const std::vector<RunCase> cases = {RunCase{1, 1, std::nullopt, "A=3 L=0"}};
    RunRequest req = makeRequest(toy + "triton.txt", 3, cases);
    bool threw = false;
    try {
      engine->validateSupport(5, req.operators);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(!threw);
    threw = false;
    try {
      engine->validateSupport(7, req.operators);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    RunRequest cluster = makeRequest(
        toy + "nalpha.txt", 5, {RunCase{0, 0, std::nullopt, "A=5 cluster P"}});
    cluster.clusterComponent = 1;
    cluster.clusterChannel = "P";
    threw = false;
    try {
      engine->validate(cluster);
    } catch (const std::exception &error) {
      threw =
          std::string(error.what()).find("cluster engine is not implemented") !=
          std::string::npos;
    }
    CHECK(threw);
    RunRequest badCluster = makeRequest(
        toy + "alpha.txt", 4, {RunCase{0, 0, std::nullopt, "A=4 L=0"}});
    badCluster.clusterChannel = "P";
    threw = false;
    try {
      engine->validate(badCluster);
    } catch (const std::exception &error) {
      threw = std::string(error.what()).find("cluster component/channel") !=
              std::string::npos;
    }
    CHECK(threw);
    OperatorTerm rank2 =
        manyBodyTerm(OperatorPlacement::H0, "rank2", 2, 1.0, 1.0);
    req.operators.terms.push_back(rank2);
    threw = false;
    try {
      engine->validate(req);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      engine->validateSupport(3, req.operators);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    RunRequest a2 = makeRequest(toy + "deuteron.txt", 2,
                                {RunCase{0, 2, std::nullopt, "1S0"}});
    OperatorTerm mb =
        manyBodyTerm(OperatorPlacement::W1, "3nf-w1", 3, 1.0, -4.0);
    a2.operators.terms.push_back(mb);
    threw = false;
    try {
      engine->validateSupport(2, a2.operators);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
  }

  // R257 reference-SVM support and response-SVM boundary.
  {
    const std::vector<RunCase> cases = {RunCase{1, 1, std::nullopt, "A=3 L=0"}};
    RunRequest req = makeRequest(toy + "triton.txt", 3, cases);
    const RunResult base = engine->solve(req);
    CHECK(base.referenceSvm.empty());
    CHECK(base.rows.size() == 1);
    if (!base.rows.empty()) {
      CHECK(base.rows[0].responseSvm == "off");
      CHECK(base.rows[0].responseSvmKets == 0);
    }
    bool threw = false;
    RunRequest a2 = makeRequest(toy + "deuteron.txt", 2,
                                {RunCase{0, 2, std::nullopt, "1S0"}});
    a2.referenceSvm.enabled = true;
    try {
      engine->validate(a2);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    req.responseSvm.enabled = true;
    req.responseSvm.candidatesPath = "candidates.fixture";
    threw = false;
    try {
      engine->validate(req);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    req.responseSvm.candidatesPath.clear();
    req.stop = RunStop::W1;
    threw = false;
    try {
      engine->validate(req);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    req.stop = RunStop::W2;
    req.responseSvm.enabled = false;
    a2.responseSvm.enabled = true;
    threw = false;
    try {
      engine->validate(a2);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    req.referenceSvm.enabled = true;
    req.referenceSvm.maxShapes = 4;
    req.referenceSvm.batchSize = 1;
    req.referenceSvm.maxBatches = 1;
    req.referenceSvm.tolerance = 1e-8;
    req.referenceSvm.seed = uint64_t{123};
    const RunResult withSvm = engine->solve(req);
    CHECK(withSvm.referenceSvm.size() == 1);
    if (!withSvm.referenceSvm.empty()) {
      const ReferenceSvmDiagnostic &diag = withSvm.referenceSvm[0];
      CHECK(!diag.status.empty());
      CHECK(diag.seed == 123);
      CHECK(diag.initialShapes == base.rows[0].shapes);
      CHECK(diag.finalShapes >= diag.initialShapes && diag.finalShapes <= 4);
      CHECK(diag.finalEnergy <= diag.initialEnergy + 1e-8);
      CHECK(withSvm.rows.size() == 1);
      if (!withSvm.rows.empty())
        CHECK(withSvm.rows[0].shapes == diag.finalShapes);
    }
    if (!withSvm.rows.empty() && !base.rows.empty())
      CHECK(withSvm.rows[0].e0Mev <= base.rows[0].e0Mev + 1e-8);

    // R259 retained response-ket SVM.
    RunRequest responseReq = makeRequest(toy + "triton.txt", 3, cases);
    responseReq.responseSvm.enabled = true;
    responseReq.responseSvm.maxKets = 3;
    const RunResult responseRes = engine->solve(responseReq);
    CHECK(responseRes.rows.size() == 1);
    if (!responseRes.rows.empty()) {
      const PerturbativeRow &row = responseRes.rows[0];
      CHECK(row.responseSvm != "off" && !row.responseSvm.empty());
      CHECK(row.responseSvmKets >= 0 && row.responseSvmKets <= 3);
      CHECK(row.responseDimension == row.responseSvmKets);
      CHECK(std::isfinite(row.e2Mev));
    }
    // Default maxKets=0 selects the response span needed for full E2.
    RunRequest responseFull = makeRequest(toy + "triton.txt", 3, cases);
    responseFull.responseSvm.enabled = true;
    const RunResult fullRes = engine->solve(responseFull);
    CHECK(fullRes.rows.size() == 1);
    if (!fullRes.rows.empty() && !base.rows.empty()) {
      CHECK(fullRes.rows[0].responseSvmKets <= base.rows[0].responseDimension);
      CHECK_CLOSE(fullRes.rows[0].e2Mev, base.rows[0].e2Mev, 1e-9);
    }
    // No W1 sources: response SVM converges with zero selected kets.
    RunRequest noSource = makeRequest(toy + "triton.txt", 3, cases);
    noSource.operators.terms.erase(
        std::remove_if(noSource.operators.terms.begin(),
                       noSource.operators.terms.end(),
                       [](const OperatorTerm &term) {
                         return term.placement == OperatorPlacement::W1;
                       }),
        noSource.operators.terms.end());
    noSource.responseSvm.enabled = true;
    noSource.responseSvm.maxKets = 3;
    const RunResult noSourceRes = engine->solve(noSource);
    CHECK(noSourceRes.rows.size() == 1);
    if (!noSourceRes.rows.empty()) {
      CHECK(noSourceRes.rows[0].responseSvm == "converged");
      CHECK(noSourceRes.rows[0].responseSvmKets == 0);
      CHECK_CLOSE(noSourceRes.rows[0].e1Mev, 0.0, 1e-12);
      CHECK_CLOSE(noSourceRes.rows[0].e2Mev, 0.0, 1e-12);
    }
    // Invalid response-SVM controls are rejected before solving.
    RunRequest bad = makeRequest(toy + "triton.txt", 3, cases);
    bad.responseSvm.enabled = true;
    bad.responseSvm.maxKets = -1;
    threw = false;
    try {
      engine->validate(bad);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    bad.responseSvm.maxKets = 0;
    bad.responseSvm.gainTolerance = 0.0;
    threw = false;
    try {
      engine->validate(bad);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    bad.responseSvm.gainTolerance = 1e-10;
    bad.responseSvm.pivotTolerance = 0.0;
    threw = false;
    try {
      engine->validate(bad);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
  }

  if (failures == 0)
    std::printf("TestTwoRunnerEngine: ok (0 failures)\n");
  else
    std::printf("TestTwoRunnerEngine: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
