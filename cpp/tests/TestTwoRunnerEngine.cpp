// R252: initial analytic engine parity against the existing Stage-A
// perturbation driver for the Set-0 core operator set (PairSeparable +
// scalar 3NF/4NF, H0/W1, L=0 reference block). Radii are intentionally
// deferred (O64) and checked as not computed.
#include "gausscode/Cluster.h"
#include "gausscode/ClusterSpin.h"
#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
#include "gausscode/EftOperators.h"
#endif
#include "gausscode/Engine.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Fixture.h"
#include "gausscode/MetricMap.h"
#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
#include "gausscode/Momentum.h"
#endif
#include "gausscode/OperatorModel.h"
#include "gausscode/Perturbation.h"
#ifdef GAUSSCODE_BUILD_LEGACY_CLI
#include "gausscode/PerturbativeSector.h"
#endif
#include "gausscode/Solver.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
#include "gausscode/extended/TableKernels.h"
#endif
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

OperatorTerm derivativeTerm(const std::string &label, double singletC2,
                            double tripletC2, double rangeFm) {
  OperatorTerm t;
  t.family = OperatorFamily::DerivativePair;
  t.placement = OperatorPlacement::W1;
  t.label = label;
  t.derivativePair = DerivativePairOperator{singletC2, tripletC2, rangeFm};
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

void addClusterCoreTerms(OperatorSet &set) {
  set.terms.push_back(
      pairTerm(OperatorPlacement::H0, "nn-h0", -17.0, -17.0, 2.0));
  set.terms.push_back(
      pairTerm(OperatorPlacement::W1, "pair-w1", -12.0, -6.0, 1.7));
  set.terms.push_back(
      manyBodyTerm(OperatorPlacement::W1, "3nf-w1", 3, 2.0, -4.0));
  set.terms.push_back(
      manyBodyTerm(OperatorPlacement::W1, "4nf-w1", 4, 1.2, 1.5));
}

RunRequest makeRequest(const std::string &fixturePath, int particles,
                       const std::vector<RunCase> &cases) {
  const Fixture fx = readFixture(fixturePath);
  RunRequest req;
  req.particles = particles;
  req.system = particles == 5 ? "a5" : fx.system;
  req.basis0 = fx.basis;
  req.cases = cases;
  req.h0Mev = fx.traps.empty() ? 0.0 : fx.traps.front();
  req.overlapTolerance = fx.overlapTolerance;
  req.basisRangeFm = fx.kernelForce.rangeFm;
  req.physConst = fx.physConst;
  req.parameterSet =
      particles == 5 || particles == 6
          ? (particles == 5 ? "example-set0-core-a5" : "example-set0-core-a6")
          : "example-set0-core";
  req.forceSet = "0";
  req.h0Model = "su4-common";
  if (particles == 5 || particles == 6)
    addClusterCoreTerms(req.operators);
  else
    addSet0CoreTerms(req.operators, particles);
  return req;
}

#ifdef GAUSSCODE_BUILD_LEGACY_CLI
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
  spec.twoMT = runCase.twoMT;
  spec.overlapTolerance = req.overlapTolerance;
  spec.physConst = req.physConst;
  spec.stop = req.stop == RunStop::H0
                  ? PerturbationStop::H0
                  : (req.stop == RunStop::W1 ? PerturbationStop::W1
                                             : PerturbationStop::W2);
  if (req.particles == 5 || req.particles == 6) {
    spec.clusterComponent = req.clusterComponent;
    spec.clusterChannel.clear();
    spec.orbitalL =
        req.particles == 5 ? (req.clusterChannel == "S" ? 0 : 1) : 0;
  } else if (req.particles == 3 || req.particles == 4) {
    spec.orbitalL = runCase.orbitalL;
  }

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
#endif

void compareOne(const RunRequest &req, const RunCase &runCase,
                const PerturbativeRow &row) {
  CHECK(row.system == req.system);
  CHECK(row.channel == runCase.channel);
  CHECK(!row.radiiComputed);
  CHECK(row.matterRadiusFm == 0.0);
  CHECK(row.deltaMatterRadiusFm == 0.0);
  CHECK(std::isfinite(row.e0Mev));
  CHECK(std::isfinite(row.e1Mev));
  CHECK(std::isfinite(row.e2Mev));
  CHECK(std::isfinite(row.cumulativeMev));
#ifdef GAUSSCODE_BUILD_LEGACY_CLI
  const PerturbativeSectorSpec spec = makeLegacySpec(req, runCase);
  const PerturbativeSystem system = buildPerturbativeSystem(spec);
  const PerturbativeLevel lv = solvePerturbativeSystem(system);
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
#endif
}

struct ClusterGoldenRow {
  std::string system;
  std::string channel;
  int referenceRank{0};
  int totalRank{0};
  int responseDimension{0};
  double e0{0.0};
  double e1{0.0};
  double e2{0.0};
  double cumulative{0.0};
};

std::vector<ClusterGoldenRow> readClusterGolden(const std::string &path) {
  std::vector<ClusterGoldenRow> rows;
  std::ifstream in(path);
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    std::istringstream ss(line);
    std::vector<std::string> tokens;
    std::string token;
    while (ss >> token)
      tokens.push_back(token);
    if (tokens.size() < 9)
      continue;
    const size_t base = tokens.size() - 7;
    ClusterGoldenRow row;
    row.system = tokens[0];
    for (size_t i = 1; i < base; ++i) {
      if (!row.channel.empty())
        row.channel += " ";
      row.channel += tokens[i];
    }
    row.referenceRank = std::stoi(tokens[base + 0]);
    row.totalRank = std::stoi(tokens[base + 1]);
    row.responseDimension = std::stoi(tokens[base + 2]);
    row.e0 = std::stod(tokens[base + 3]);
    row.e1 = std::stod(tokens[base + 4]);
    row.e2 = std::stod(tokens[base + 5]);
    row.cumulative = std::stod(tokens[base + 6]);
    rows.push_back(row);
  }
  return rows;
}

// Manual R274 timing harness (env GAUSSCODE_TWO_RUNNER_BENCHMARK=1). It
// prints microbenchmarks only; no production timing/record output changes.
template <typename Fn> double benchMs(Fn &&fn) {
  const auto start = std::chrono::steady_clock::now();
  fn();
  const auto stop = std::chrono::steady_clock::now();
  return std::chrono::duration<double, std::milli>(stop - start).count();
}

Basis syntheticClusterBasis(int particles, int shapes) {
  const int d = particles - 1;
  Basis basis;
  basis.particles = particles;
  basis.dim = d;
  basis.shapes = shapes;
  basis.widths.assign((size_t)shapes * d * d, 0.0);
  basis.directions.assign((size_t)shapes * d, 0.0);
  for (int k = 0; k < shapes; ++k) {
    for (int a = 0; a < d; ++a) {
      basis.widths[((size_t)k * d + a) * d + a] =
          0.8 + 0.13 * ((k + 2 * a) % 7);
      basis.directions[(size_t)k * d + a] = 0.2 + 0.05 * ((a + k) % 5);
    }
  }
  return basis;
}

Basis syntheticExplicitBasis(int particles, int shapes) {
  const int d = particles - 1;
  Basis basis;
  basis.particles = particles;
  basis.dim = d;
  basis.shapes = shapes;
  basis.widths.assign((size_t)shapes * d * d, 0.0);
  basis.directions.assign((size_t)shapes * d, 0.0);
  for (int k = 0; k < shapes; ++k) {
    for (int a = 0; a < d; ++a) {
      basis.widths[((size_t)k * d + a) * d + a] =
          0.8 + 0.13 * ((k + 2 * a) % 7);
      double v = (double)((k + 2 * a) % 5) - 2.0;
      if (v == 0.0)
        v = 0.5;
      basis.directions[(size_t)k * d + a] = v;
    }
  }
  return basis;
}

void runTwoRunnerBenchmark(const std::string &root) {
  std::printf("BENCH two-runner (times in ms; OMP threads from environment)\n");
  const struct {
    const char *label;
    const char *path;
    int particles;
    int twoS;
    int twoT;
  } explicitCases[] = {
      {"A=3 320", "/examples/force-sets/bases/triton.txt", 3, 1, 1},
      {"A=4 320", "/examples/force-sets/bases/alpha_320.txt", 4, 0, 0},
  };
  for (const auto &c : explicitCases) {
    const Fixture fx = readFixture(root + c.path);
    Interaction force;
    force.kind = "spin-local";
    force.rangeFm = fx.kernelForce.rangeFm;
    force.strengthMev = 0.0;
    force.spinMev = 0.0;
    force.terms = {{3, 1.0, 12.1012896718457}};
    const SeparablePairForce h0{-17.0, 2.0, -17.0, 2.0};
    for (double h0Mev : {0.0, 20.0}) {
      const double fullMs = benchMs([&]() {
        (void)explicitSectorStates(c.particles, fx.basis, force, h0, c.twoS,
                                   c.twoT, h0Mev, fx.overlapTolerance,
                                   fx.physConst, 0, false);
      });
      const double eoMs = benchMs([&]() {
        (void)explicitSectorStates(c.particles, fx.basis, force, h0, c.twoS,
                                   c.twoT, h0Mev, fx.overlapTolerance,
                                   fx.physConst, 0, true);
      });
      const double sepMs = benchMs([&]() {
        (void)explicitSeparablePairPotential(
            c.particles, fx.basis, fx.kernelForce.rangeFm, c.twoS, c.twoT, 0,
            SeparablePairForce{-12.0, 1.7, -6.0, 1.7});
      });
      const DerivativePairForce dp{0.5, 0.25, 1.7};
      const double dpMs = benchMs([&]() {
        (void)explicitSectorDerivativePairPotential(c.particles, fx.basis,
                                                    fx.kernelForce.rangeFm,
                                                    c.twoS, c.twoT, 0, dp);
      });
      std::printf("BENCH explicit %s omega=%.1f full=%.2f energyOnly=%.2f "
                  "W1sep=%.2f W1deriv=%.2f\n",
                  c.label, h0Mev, fullMs, eoMs, sepMs, dpMs);
    }
  }
  for (int particles : {5, 6}) {
    for (int shapes : {8, 16}) {
      const Basis basis = syntheticClusterBasis(particles, shapes);
      const int ell = particles == 5 ? 1 : 0;
      const double rangeFm = 2.0;
      const PhysConst pc;
      const double spinFull = benchMs([&]() {
        (void)buildClusterSpinMatrices(particles, basis, rangeFm, pc, ell);
      });
      const double spinSel = benchMs([&]() {
        (void)buildClusterSpinMatrices(particles, basis, rangeFm, pc, ell, 0);
      });
      const SeparablePairForce sep{-12.0, 1.7, -6.0, 1.7};
      const double sepFull = benchMs([&]() {
        (void)buildClusterSeparablePairPotential(particles, basis, sep, ell);
      });
      const double sepSel = benchMs([&]() {
        (void)buildClusterSeparablePairPotential(particles, basis, sep, ell, 0);
      });
      const DerivativePairForce dp{0.5, 0.25, 1.7};
      const double dpFull = benchMs([&]() {
        (void)buildClusterDerivativePairPotential(particles, basis, dp, ell);
      });
      const double dpSel = benchMs([&]() {
        (void)buildClusterDerivativePairPotential(particles, basis, dp, ell, 0);
      });
      Interaction manyForce;
      manyForce.kind = "spin-local";
      manyForce.rangeFm = rangeFm;
      manyForce.terms = {{3, 1.0, 2.0}};
      const double mbFull = benchMs([&]() {
        (void)buildClusterManyBodyPotential(particles, basis, manyForce, ell);
      });
      const double mbSel = benchMs([&]() {
        (void)buildClusterManyBodyPotential(particles, basis, manyForce, ell,
                                            0);
      });
      std::printf("BENCH cluster A=%d n=%d ell=%d spin full=%.2f sel=%.2f "
                  "sep full=%.2f sel=%.2f deriv full=%.2f sel=%.2f "
                  "many full=%.2f sel=%.2f\n",
                  particles, shapes, ell, spinFull, spinSel, sepFull, sepSel,
                  dpFull, dpSel, mbFull, mbSel);
    }
  }
}

} // namespace

int main() {
  const std::string root = GAUSSCODE_SOURCE_DIR;
  const std::string toy = root + "/examples/force-sets/toy-bases/";
  std::unique_ptr<Engine> engine = makeSet0CoreEngine();
  CHECK(engine != nullptr);
  CHECK(engine->name() == "analytic-set0-core");
  const EngineCapabilities caps = engine->capabilities();
  CHECK(caps.pairSeparable && caps.derivativePair && caps.manyBodyScalar);
  CHECK(!caps.tables && !caps.radii);
  CHECK(caps.minManyBodyRank == 3);
  CHECK(caps.maxManyBodyRank == 4 && caps.maxParticles == 6);
  CHECK(caps.cluster);
  CHECK(caps.clusterMinParticles == 5 && caps.clusterMaxParticles == 6);

  // R264 audit fix: standalone backend capabilities keep their solve max
  // distinct from the combined Set-0 capability context.
  {
    const std::unique_ptr<Engine> analytic = makeAnalyticEngine();
    CHECK(analytic->name() == "analytic-set0-core");
    const EngineCapabilities ac = analytic->capabilities();
    CHECK(ac.maxParticles == 4 && !ac.cluster && ac.derivativePair);
    bool threw = false;
    try {
      analytic->validateSupport(
          5, makeRequest(toy + "triton.txt", 3, {}).operators);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    const std::unique_ptr<Engine> cluster = makeClusterEngine();
    CHECK(cluster->name() == "analytic-set0-cluster");
    const EngineCapabilities cc = cluster->capabilities();
    CHECK(cc.maxParticles == 6 && cc.cluster && cc.derivativePair);
    threw = false;
    try {
      RunRequest alphaReq = makeRequest(
          toy + "alpha.txt", 4, {RunCase{0, 0, std::nullopt, "A=4 L=0"}});
      cluster->validate(alphaReq);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
  }

  // R269 analytic W1 S-wave derivative pair:
  // 1) A=5 P S0 parity gate against the legacy linear table kernel;
  // 2) A=5 P S2 parity against the legacy matched contact table and the
  //    width-derivative finite difference;
  // 3) engine source/linearity/stop checks.
  {
    const Fixture fx = readFixture(toy + "nalpha.txt");
    const Basis basis = fx.basis;
    const double R = 1.7;
#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
    const RadialGrid grid = glTailGrid(64, 32, 8.0);
    const SeparablePairForce sep{-12.0, R, -6.0, R};
    const NNTable unit = separableTable(grid, 1.0, R);
    NNTable sepTab;
    sepTab.p = grid.p;
    sepTab.w = grid.w;
    sepTab.s1s0.resize(unit.s1s0.size());
    sepTab.s3s1.resize(unit.s3s1.size());
    for (size_t z = 0; z < unit.s1s0.size(); ++z) {
      sepTab.s1s0[z] = -12.0 * unit.s1s0[z];
      sepTab.s3s1[z] = -6.0 * unit.s3s1[z];
    }
    std::vector<double> analytic0 =
        buildClusterSeparablePairPotential(5, basis, sep, 1);
    std::vector<double> table0 =
        buildClusterLinearPairWavePotential(5, basis, sepTab);
    double max0 = 0.0, scale0 = 0.0;
    for (size_t z = 0; z < analytic0.size(); ++z) {
      max0 = std::max(max0, std::fabs(analytic0[z] - table0[z]));
      scale0 = std::max(scale0, std::fabs(table0[z]));
    }
    CHECK(scale0 > 1e-10);
    CHECK(max0 <= 1e-7 * std::max(1.0, scale0));
#endif

    const DerivativePairForce dp{0.08, -0.03, R};
    const std::vector<double> analytic2 =
        buildClusterDerivativePairPotential(5, basis, dp, 1);
#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
    const PhysConst pc;
    EftRegulator reg;
    reg.lambdaMev = (2.0 / R) * pc.hbarC;
    reg.power = 2;
    reg.hbarC = pc.hbarC;
    const double kPi = 3.14159265358979323846;
    // Matched momentum-table conversion CG_FewBody
    // [eq:coord-ct-table-conversion] for the legacy parity oracle.
    EftContactCoefficients cc;
    cc.c2sMevFm5 = std::sqrt(2.0 / kPi) * R * R * R * dp.singletC2MevFm2;
    cc.c2tMevFm5 = std::sqrt(2.0 / kPi) * R * R * R * dp.tripletC2MevFm2;
    const NNTable contact = eftContactTable(grid, cc, reg);
    const std::vector<double> table2 =
        buildClusterLinearPairWavePotential(5, basis, contact);
    double max2 = 0.0, scale2 = 0.0;
    for (size_t z = 0; z < analytic2.size(); ++z) {
      max2 = std::max(max2, std::fabs(analytic2[z] - table2[z]));
      scale2 = std::max(scale2, std::fabs(table2[z]));
    }
    CHECK(scale2 > 1e-10);
    CHECK(max2 <= 1e-5 * std::max(1.0, scale2));
#endif

    // Width-derivative finite difference: S^(2) = -2/R dS0/dR + 6/R^2 S0.
    const double h = 1e-5;
    const SeparablePairForce sepP{dp.singletC2MevFm2, R + h, dp.tripletC2MevFm2,
                                  R + h};
    const SeparablePairForce sepM{dp.singletC2MevFm2, R - h, dp.tripletC2MevFm2,
                                  R - h};
    const std::vector<double> s0P =
        buildClusterSeparablePairPotential(5, basis, sepP, 1);
    const std::vector<double> s0M =
        buildClusterSeparablePairPotential(5, basis, sepM, 1);
    const std::vector<double> s0 = buildClusterSeparablePairPotential(
        5, basis,
        SeparablePairForce{dp.singletC2MevFm2, R, dp.tripletC2MevFm2, R}, 1);
    double fderr = 0.0, fscale = 0.0;
    for (size_t z = 0; z < analytic2.size(); ++z) {
      const double dS0 = (s0P[z] - s0M[z]) / (2.0 * h);
      const double want = -2.0 / R * dS0 + 6.0 / (R * R) * s0[z];
      fderr = std::max(fderr, std::fabs(analytic2[z] - want));
      fscale = std::max(fscale, std::fabs(want));
    }
    CHECK(fscale > 1e-10);
    CHECK(fderr <= 1e-5 * std::max(1.0, fscale));

    // A=5 P engine source linearity/stop behavior.
    RunRequest base = makeRequest(
        toy + "nalpha.txt", 5, {RunCase{0, 0, std::nullopt, "A=5 cluster P"}});
    base.clusterChannel = "P";
    base.clusterComponent = 0;
    const RunResult baseRes = engine->solve(base);
    CHECK(baseRes.rows.size() == 1);
    RunRequest withContact = base;
    withContact.operators.terms.push_back(
        derivativeTerm("c2-w1", dp.singletC2MevFm2, dp.tripletC2MevFm2, R));
    const RunResult contactRes = engine->solve(withContact);
    CHECK(contactRes.rows.size() == 1);
    if (baseRes.rows.size() == 1 && contactRes.rows.size() == 1) {
      const double d1 = contactRes.rows[0].e1Mev - baseRes.rows[0].e1Mev;
      CHECK(std::fabs(d1) > 1e-12);
      CHECK(std::find(contactRes.rows[0].sourceNames.begin(),
                      contactRes.rows[0].sourceNames.end(),
                      "c2-w1") != contactRes.rows[0].sourceNames.end());
      CHECK_CLOSE(contactRes.rows[0].e0Mev, baseRes.rows[0].e0Mev, 1e-12);
      RunRequest twice = withContact;
      twice.operators.terms.back() = derivativeTerm(
          "c2-w1", 2.0 * dp.singletC2MevFm2, 2.0 * dp.tripletC2MevFm2, R);
      const RunResult twiceRes = engine->solve(twice);
      CHECK(twiceRes.rows.size() == 1);
      if (twiceRes.rows.size() == 1) {
        const double d2 = twiceRes.rows[0].e1Mev - baseRes.rows[0].e1Mev;
        CHECK_CLOSE(d2, 2.0 * d1, 1e-9);
      }
      RunRequest stopW1 = withContact;
      stopW1.stop = RunStop::W1;
      const RunResult stopRes = engine->solve(stopW1);
      CHECK(stopRes.rows.size() == 1);
      if (stopRes.rows.size() == 1) {
        CHECK(stopRes.rows[0].e2Mev == 0.0);
        CHECK(!stopRes.rows[0].hasW2);
      }
    }
    // Scalar A=2 contact path and invalid placement validation.
    RunRequest a2Base = makeRequest(toy + "deuteron.txt", 2,
                                    {RunCase{0, 2, std::nullopt, "1S0"},
                                     RunCase{2, 0, std::nullopt, "3S1"}});
    RunRequest a2 = a2Base;
    a2.operators.terms.push_back(derivativeTerm("c2-a2", 0.05, -0.02, R));
    const RunResult a2Res = engine->solve(a2);
    CHECK(a2Res.rows.size() == 2);
    bool threw = false;
    try {
      RunRequest bad =
          makeRequest(toy + "nalpha.txt", 5,
                      {RunCase{0, 0, std::nullopt, "A=5 cluster P"}});
      bad.clusterChannel = "P";
      OperatorTerm t = derivativeTerm("bad", 0.1, 0.0, R);
      t.placement = OperatorPlacement::H0;
      bad.operators.terms.push_back(t);
      engine->validate(bad);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);

    // R269 explicit A=2..4 scalar S^(2): width-derivative finite difference
    // against the separable kernel in each physical (S,T) sector.
    const struct {
      const char *fixture;
      int particles;
      int twoS;
      int twoT;
    } explicitCases[] = {
        {"deuteron.txt", 2, 0, 2},
        {"deuteron.txt", 2, 2, 0},
        {"triton.txt", 3, 1, 1},
        {"alpha.txt", 4, 0, 0},
    };
    for (const auto &c : explicitCases) {
      const Fixture fx = readFixture(toy + c.fixture);
      const double ref = fx.kernelForce.rangeFm;
      const std::vector<double> got = explicitSectorDerivativePairPotential(
          c.particles, fx.basis, ref, c.twoS, c.twoT, 0, dp);
      const SeparablePairForce sep0{dp.singletC2MevFm2, R, dp.tripletC2MevFm2,
                                    R};
      const SeparablePairForce sepP{dp.singletC2MevFm2, R + h,
                                    dp.tripletC2MevFm2, R + h};
      const SeparablePairForce sepM{dp.singletC2MevFm2, R - h,
                                    dp.tripletC2MevFm2, R - h};
      const std::vector<double> s0 = explicitSeparablePairPotential(
          c.particles, fx.basis, ref, c.twoS, c.twoT, 0, sep0);
      const std::vector<double> sP = explicitSeparablePairPotential(
          c.particles, fx.basis, ref, c.twoS, c.twoT, 0, sepP);
      const std::vector<double> sM = explicitSeparablePairPotential(
          c.particles, fx.basis, ref, c.twoS, c.twoT, 0, sepM);
      double fderr = 0.0, fscale = 0.0;
      for (size_t z = 0; z < got.size(); ++z) {
        const double want =
            -2.0 / R * (sP[z] - sM[z]) / (2.0 * h) + 6.0 / (R * R) * s0[z];
        fderr = std::max(fderr, std::fabs(got[z] - want));
        fscale = std::max(fscale, std::fabs(want));
      }
      CHECK(fscale > 1e-10);
      CHECK(fderr <= 1e-5 * std::max(1.0, fscale));
      threw = false;
      try {
        (void)explicitSectorDerivativePairPotential(c.particles, fx.basis, ref,
                                                    c.twoS, c.twoT, 3, dp);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);

      // R274 energy-only explicit-sector states skip unused central/spin,
      // proton and zero-trap rho slots without changing the retained H0.
      Interaction force;
      force.kind = "spin-local";
      force.rangeFm = ref;
      force.strengthMev = 0.0;
      force.spinMev = 0.0;
      if (c.particles >= 3)
        force.terms = {{3, 1.0, 12.1012896718457}};
      const SeparablePairForce h0Pair{-17.0, 2.0, -17.0, 2.0};
      for (double h0Mev : {0.0, 20.0}) {
        const ExplicitSectorStates fullStates = explicitSectorStates(
            c.particles, fx.basis, force, h0Pair, c.twoS, c.twoT, h0Mev,
            fx.overlapTolerance, fx.physConst, 0, false);
        const ExplicitSectorStates eoStates = explicitSectorStates(
            c.particles, fx.basis, force, h0Pair, c.twoS, c.twoT, h0Mev,
            fx.overlapTolerance, fx.physConst, 0, true);
        CHECK(fullStates.rank == eoStates.rank);
        CHECK(fullStates.h0.size() == eoStates.h0.size());
        for (size_t z = 0; z < fullStates.h0.size(); ++z)
          CHECK_CLOSE(eoStates.h0[z], fullStates.h0[z], 1e-12);
        CHECK(fullStates.map.C.size() == eoStates.map.C.size());
        for (size_t z = 0; z < fullStates.map.C.size(); ++z)
          CHECK_CLOSE(eoStates.map.C[z], fullStates.map.C[z], 1e-12);
        CHECK(fullStates.values.size() == eoStates.values.size());
        for (size_t z = 0; z < fullStates.values.size(); ++z)
          CHECK_CLOSE(eoStates.values[z], fullStates.values[z], 1e-11);
      }
    }
    // R280/R281 explicit A=3/4 L=1/2 linear/quadratic derivative pair:
    // width-derivative finite difference against the separable pair kernel.
    {
      const struct {
        int particles;
        int twoS;
        int twoT;
        int L;
      } lCases[] = {{3, 1, 1, 1}, {3, 1, 3, 1}, {4, 0, 0, 1},
                    {3, 1, 1, 2}, {3, 1, 3, 2}, {4, 0, 0, 2}};
      for (const auto &c : lCases) {
        const Basis basis = syntheticExplicitBasis(c.particles, 3);
        const double ref = 2.0;
        const double R = dp.rangeFm;
        const double h = 1e-5;
        const std::vector<double> got = explicitSectorDerivativePairPotential(
            c.particles, basis, ref, c.twoS, c.twoT, c.L, dp);
        const SeparablePairForce sep0{dp.singletC2MevFm2, R, dp.tripletC2MevFm2,
                                      R};
        const SeparablePairForce sepP{dp.singletC2MevFm2, R + h,
                                      dp.tripletC2MevFm2, R + h};
        const SeparablePairForce sepM{dp.singletC2MevFm2, R - h,
                                      dp.tripletC2MevFm2, R - h};
        const std::vector<double> s0 = explicitSeparablePairPotential(
            c.particles, basis, ref, c.twoS, c.twoT, c.L, sep0);
        const std::vector<double> sP = explicitSeparablePairPotential(
            c.particles, basis, ref, c.twoS, c.twoT, c.L, sepP);
        const std::vector<double> sM = explicitSeparablePairPotential(
            c.particles, basis, ref, c.twoS, c.twoT, c.L, sepM);
        double fderr = 0.0, fscale = 0.0;
        for (size_t z = 0; z < got.size(); ++z) {
          const double want =
              -2.0 / R * (sP[z] - sM[z]) / (2.0 * h) + 6.0 / (R * R) * s0[z];
          fderr = std::max(fderr, std::fabs(got[z] - want));
          fscale = std::max(fscale, std::fabs(want));
        }
        CHECK(fscale > 1e-10);
        CHECK(fderr <= 1e-5 * std::max(1.0, fscale));
      }
    }

    // R269 cluster scalar L=0 (A=5 S, A=6 L=0): matched contact-table
    // conversion, width-derivative finite difference and diagonal
    // internal-component blocks.
    const struct {
      const char *fixture;
      int particles;
    } scalarClusterCases[] = {{"nalpha.txt", 5}, {"a6.txt", 6}};
    for (const auto &c : scalarClusterCases) {
      const Fixture fx = readFixture(toy + c.fixture);
      const Basis &basis = fx.basis;
      const std::vector<double> got =
          buildClusterDerivativePairPotential(c.particles, basis, dp, 0);
#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
      const NNTable contact = eftContactTable(grid, cc, reg);
      const std::vector<double> table =
          buildClusterPairWavePotential(c.particles, basis, contact);
      double maxd = 0.0, scale = 0.0;
      for (size_t z = 0; z < got.size(); ++z) {
        maxd = std::max(maxd, std::fabs(got[z] - table[z]));
        scale = std::max(scale, std::fabs(table[z]));
      }
      CHECK(scale > 1e-10);
      CHECK(maxd <= 1e-5 * std::max(1.0, scale));
#endif

      const SeparablePairForce sep0{dp.singletC2MevFm2, R, dp.tripletC2MevFm2,
                                    R};
      const SeparablePairForce sepP{dp.singletC2MevFm2, R + h,
                                    dp.tripletC2MevFm2, R + h};
      const SeparablePairForce sepM{dp.singletC2MevFm2, R - h,
                                    dp.tripletC2MevFm2, R - h};
      const std::vector<double> s0 =
          buildClusterSeparablePairPotential(c.particles, basis, sep0, 0);
      const std::vector<double> sP =
          buildClusterSeparablePairPotential(c.particles, basis, sepP, 0);
      const std::vector<double> sM =
          buildClusterSeparablePairPotential(c.particles, basis, sepM, 0);
      double fderr = 0.0, fscale = 0.0;
      for (size_t z = 0; z < got.size(); ++z) {
        const double want =
            -2.0 / R * (sP[z] - sM[z]) / (2.0 * h) + 6.0 / (R * R) * s0[z];
        fderr = std::max(fderr, std::fabs(got[z] - want));
        fscale = std::max(fscale, std::fabs(want));
      }
      CHECK(fscale > 1e-10);
      CHECK(fderr <= 1e-5 * std::max(1.0, fscale));

      const int nint = (c.particles == 5 ? 4 : 6);
      const int n = basis.shapes;
      const int N = nint * n;
      double fullScale = 0.0;
      std::vector<double> diagScale((size_t)nint, 0.0);
      for (int a = 0; a < nint; ++a)
        for (int b = 0; b < nint; ++b)
          for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
              const double v =
                  got[(size_t)(a * n + i) * N + (size_t)(b * n + j)];
              fullScale = std::max(fullScale, std::fabs(v));
              if (a == b)
                diagScale[(size_t)a] =
                    std::max(diagScale[(size_t)a], std::fabs(v));
              else
                CHECK(std::fabs(v) <= 1e-12 * std::max(1.0, fullScale));
            }
      for (double v : diagScale)
        CHECK(v > 1e-12);

      // R274 selected-component builders must match the diagonal block of
      // the full builders exactly and reject invalid components.
      for (int comp = 0; comp < nint; ++comp) {
        const std::vector<double> dsel = buildClusterDerivativePairPotential(
            c.particles, basis, dp, 0, comp);
        const std::vector<double> ssel = buildClusterSeparablePairPotential(
            c.particles, basis, sep0, 0, comp);
        CHECK(dsel.size() == (size_t)n * n);
        CHECK(ssel.size() == (size_t)n * n);
        for (int i = 0; i < n; ++i)
          for (int j = 0; j < n; ++j) {
            const size_t fullIdx =
                (size_t)(comp * n + i) * N + (size_t)(comp * n + j);
            CHECK_CLOSE(dsel[(size_t)i * n + j], got[fullIdx], 1e-12);
            CHECK_CLOSE(ssel[(size_t)i * n + j], s0[fullIdx], 1e-12);
          }
        const ClusterSpinMatrices msel = buildClusterSpinMatrices(
            c.particles, basis, fx.kernelForce.rangeFm, fx.physConst, 0, comp);
        const ClusterSpinMatrices mfull = buildClusterSpinMatrices(
            c.particles, basis, fx.kernelForce.rangeFm, fx.physConst, 0);
        CHECK(msel.components == 1);
        CHECK(msel.shapes == n);
        CHECK(msel.central.empty());
        CHECK(msel.spin.empty());
        CHECK(msel.overlap.size() == (size_t)n * n);
        for (int i = 0; i < n; ++i)
          for (int j = 0; j < n; ++j) {
            const size_t fullIdx =
                (size_t)(comp * n + i) * N + (size_t)(comp * n + j);
            CHECK_CLOSE(msel.overlap[(size_t)i * n + j], mfull.overlap[fullIdx],
                        1e-12);
            CHECK_CLOSE(msel.kinetic[(size_t)i * n + j], mfull.kinetic[fullIdx],
                        1e-12);
            CHECK_CLOSE(msel.rho[(size_t)i * n + j], mfull.rho[fullIdx], 1e-12);
          }
      }
      Interaction manyForce;
      manyForce.kind = "spin-local";
      manyForce.rangeFm = fx.kernelForce.rangeFm;
      manyForce.terms = {{3, 1.0, 2.0}};
      const std::vector<double> mbfull =
          buildClusterManyBodyPotential(c.particles, basis, manyForce, 0);
      for (int comp = 0; comp < nint; ++comp) {
        const std::vector<double> mbsel = buildClusterManyBodyPotential(
            c.particles, basis, manyForce, 0, comp);
        CHECK(mbsel.size() == (size_t)n * n);
        for (int i = 0; i < n; ++i)
          for (int j = 0; j < n; ++j) {
            const size_t fullIdx =
                (size_t)(comp * n + i) * N + (size_t)(comp * n + j);
            CHECK_CLOSE(mbsel[(size_t)i * n + j], mbfull[fullIdx], 1e-12);
          }
      }
      threw = false;
      try {
        (void)buildClusterSeparablePairPotential(c.particles, basis, sep0, 0,
                                                 nint);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      threw = false;
      try {
        (void)buildClusterSpinMatrices(
            c.particles, basis, fx.kernelForce.rangeFm, fx.physConst, 0, -2);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      const auto cachedPair =
          clusterPairBlocksCached(c.particles, ClusterPairOperator::Project1S0);
      const auto cachedPairAgain =
          clusterPairBlocksCached(c.particles, ClusterPairOperator::Project1S0);
      CHECK(cachedPair.get() == cachedPairAgain.get());
      CHECK(
          cachedPair->data ==
          clusterPairBlocks(c.particles, ClusterPairOperator::Project1S0).data);
    }
    {
      const Fixture fx5 = readFixture(toy + "nalpha.txt");
      const std::vector<double> full =
          buildClusterDerivativePairPotential(5, fx5.basis, dp, 1);
      const int nint = 4, n = fx5.basis.shapes, N = nint * n;
      double fullScale = 0.0;
      std::vector<double> diagScale((size_t)nint, 0.0);
      for (int a = 0; a < nint; ++a)
        for (int b = 0; b < nint; ++b)
          for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
              const double v =
                  full[(size_t)(a * n + i) * N + (size_t)(b * n + j)];
              fullScale = std::max(fullScale, std::fabs(v));
              if (a == b)
                diagScale[(size_t)a] =
                    std::max(diagScale[(size_t)a], std::fabs(v));
              else
                CHECK(std::fabs(v) <= 1e-12 * std::max(1.0, fullScale));
            }
      for (double v : diagScale)
        CHECK(v > 1e-12);
      for (int comp = 0; comp < nint; ++comp) {
        const std::vector<double> sel =
            buildClusterDerivativePairPotential(5, fx5.basis, dp, 1, comp);
        CHECK(sel.size() == (size_t)n * n);
        for (int i = 0; i < n; ++i)
          for (int j = 0; j < n; ++j)
            CHECK_CLOSE(
                sel[(size_t)i * n + j],
                full[(size_t)(comp * n + i) * N + (size_t)(comp * n + j)],
                1e-12);
      }
      const ClusterSpinMatrices msel = buildClusterSpinMatrices(
          5, fx5.basis, fx5.kernelForce.rangeFm, fx5.physConst, 1, 2);
      const ClusterSpinMatrices mfull = buildClusterSpinMatrices(
          5, fx5.basis, fx5.kernelForce.rangeFm, fx5.physConst, 1);
      CHECK(msel.components == 1 && msel.shapes == n);
      CHECK(msel.central.empty() && msel.spin.empty());
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
          const size_t fullIdx = (size_t)(2 * n + i) * N + (size_t)(2 * n + j);
          CHECK_CLOSE(msel.overlap[(size_t)i * n + j], mfull.overlap[fullIdx],
                      1e-12);
          CHECK_CLOSE(msel.kinetic[(size_t)i * n + j], mfull.kinetic[fullIdx],
                      1e-12);
          CHECK_CLOSE(msel.rho[(size_t)i * n + j], mfull.rho[fullIdx], 1e-12);
        }
      threw = false;
      try {
        (void)buildClusterDerivativePairPotential(5, fx5.basis, dp, 2);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      const Fixture fx6 = readFixture(toy + "a6.txt");
      threw = false;
      try {
        (void)buildClusterDerivativePairPotential(6, fx6.basis, dp, 1);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
    }
  }

#ifdef _OPENMP
  // R276/R278 cluster serial/OpenMP parity above the shape threshold (16):
  // A=5/A=6 spin, ell=2, pair-wave, separable/derivative and the EngineCluster
  // hPrim combination loop (n=64 triggers its 4096-element threshold).
  {
    const Basis b5 = syntheticClusterBasis(5, 16);
    const Basis b6 = syntheticClusterBasis(6, 16);
    const PhysConst pc;
    const double rangeFm = 2.0;
    const SeparablePairForce sep{-12.0, 1.7, -6.0, 1.7};
    const DerivativePairForce dp{0.5, 0.25, 1.7};
#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
    NNTable table;
    table.p = {0.4, 0.8};
    table.w = {0.2, 0.15};
    table.s1s0 = {0.5, 0.1, 0.1, 0.3};
    table.s3s1 = {0.3, -0.05, -0.05, 0.2};
#endif
    auto maxDiff = [](const std::vector<double> &a,
                      const std::vector<double> &b) {
      CHECK(a.size() == b.size());
      double diff = 0.0, scale = 0.0;
      for (size_t z = 0; z < std::min(a.size(), b.size()); ++z) {
        diff = std::max(diff, std::fabs(a[z] - b[z]));
        scale = std::max({scale, std::fabs(a[z]), std::fabs(b[z])});
      }
      return diff <= 1e-12 * std::max(1.0, scale);
    };
    auto checkSpin = [&](const ClusterSpinMatrices &a,
                         const ClusterSpinMatrices &b) {
      CHECK(maxDiff(a.overlap, b.overlap));
      CHECK(maxDiff(a.kinetic, b.kinetic));
      CHECK(maxDiff(a.rho, b.rho));
      CHECK(maxDiff(a.central, b.central));
      CHECK(maxDiff(a.spin, b.spin));
    };
    auto makeH0ClusterReq = [&]() {
      RunRequest req;
      req.particles = 5;
      req.system = "a5";
      req.basis0 = syntheticClusterBasis(5, 64);
      req.cases = {RunCase{0, 0, std::nullopt, "A=5 cluster P"}};
      req.clusterComponent = 0;
      req.clusterChannel = "P";
      req.h0Mev = 20.0;
      req.overlapTolerance = 1e-8;
      req.basisRangeFm = 2.0;
      req.physConst = pc;
      req.stop = RunStop::H0;
      req.operators.terms.push_back(
          pairTerm(OperatorPlacement::H0, "nn-h0", 0.0, 0.0, 2.0));
      return req;
    };
    const int originalThreads = omp_get_max_threads();
    omp_set_num_threads(1);
    const ClusterSpinMatrices spin5Serial =
        buildClusterSpinMatrices(5, b5, rangeFm, pc, 1);
    const std::vector<double> sepSerial =
        buildClusterSeparablePairPotential(5, b5, sep, 1);
    const std::vector<double> dpSerial =
        buildClusterDerivativePairPotential(5, b5, dp, 1);
    const ClusterSpinMatrices spin6Serial =
        buildClusterSpinMatrices(6, b6, rangeFm, pc, 0);
    const ClusterSpinMatrices spin6L2Serial =
        buildClusterSpinMatrices(6, b6, rangeFm, pc, 2);
#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
    const std::vector<double> pw5Serial =
        buildClusterPairWavePotential(5, b5, table);
    const std::vector<double> pw6Serial =
        buildClusterPairWavePotential(6, b6, table);
#endif
    const std::unique_ptr<Engine> clusterEngine = makeClusterEngine();
    const RunResult h0ClusterSerial = clusterEngine->solve(makeH0ClusterReq());
    omp_set_num_threads(4);
    const ClusterSpinMatrices spin5Parallel =
        buildClusterSpinMatrices(5, b5, rangeFm, pc, 1);
    const std::vector<double> sepParallel =
        buildClusterSeparablePairPotential(5, b5, sep, 1);
    const std::vector<double> dpParallel =
        buildClusterDerivativePairPotential(5, b5, dp, 1);
    const ClusterSpinMatrices spin6Parallel =
        buildClusterSpinMatrices(6, b6, rangeFm, pc, 0);
    const ClusterSpinMatrices spin6L2Parallel =
        buildClusterSpinMatrices(6, b6, rangeFm, pc, 2);
#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
    const std::vector<double> pw5Parallel =
        buildClusterPairWavePotential(5, b5, table);
    const std::vector<double> pw6Parallel =
        buildClusterPairWavePotential(6, b6, table);
#endif
    const RunResult h0ClusterParallel =
        clusterEngine->solve(makeH0ClusterReq());
    // Invalid (non-SPD) widths must still throw cleanly out of the new
    // parallel cluster loops rather than terminating the process.
    Basis badBasis = syntheticClusterBasis(5, 16);
    badBasis.widths[0] = -1.0;
    bool badThrew = false;
#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
    try {
      (void)buildClusterPairWavePotential(5, badBasis, table);
    } catch (const std::exception &) {
      badThrew = true;
    }
    CHECK(badThrew);
    badThrew = false;
#endif
    try {
      (void)buildClusterSpinMatrices(5, badBasis, rangeFm, pc, 2);
    } catch (const std::exception &) {
      badThrew = true;
    }
    CHECK(badThrew);
    omp_set_num_threads(originalThreads);
    checkSpin(spin5Serial, spin5Parallel);
    CHECK(maxDiff(sepSerial, sepParallel));
    CHECK(maxDiff(dpSerial, dpParallel));
    checkSpin(spin6Serial, spin6Parallel);
    checkSpin(spin6L2Serial, spin6L2Parallel);
#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
    CHECK(maxDiff(pw5Serial, pw5Parallel));
    CHECK(maxDiff(pw6Serial, pw6Parallel));
#endif
    CHECK(h0ClusterSerial.rows.size() == 1);
    CHECK(h0ClusterParallel.rows.size() == 1);
    if (h0ClusterSerial.rows.size() == 1 &&
        h0ClusterParallel.rows.size() == 1) {
      CHECK_CLOSE(h0ClusterParallel.rows[0].e0Mev,
                  h0ClusterSerial.rows[0].e0Mev, 1e-12);
    }
  }
#endif

  // R279: A=3,4 explicit-sector L/S/T/MT/J parity for the scalar core models.
  {
    auto makeExplicitSectorRequest = [&](int particles, int L, int twoS,
                                         int twoT, int twoJ,
                                         std::optional<int> twoMT) {
      RunRequest req;
      req.particles = particles;
      req.system = particles == 3 ? "triton" : "alpha";
      req.basis0 = syntheticExplicitBasis(particles, 3);
      RunCase rc;
      rc.twoS = twoS;
      rc.twoT = twoT;
      rc.twoMT = twoMT;
      rc.channel = "L=" + std::to_string(L);
      rc.orbitalL = L;
      rc.twoJ = twoJ;
      req.cases = {rc};
      req.h0Mev = 2.0;
      req.overlapTolerance = 1e-8;
      req.basisRangeFm = 2.0;
      req.physConst = PhysConst{};
      req.parameterSet = "test-explicit";
      req.forceSet = "0";
      req.h0Model = "su4-common";
      req.operators.terms.push_back(
          pairTerm(OperatorPlacement::H0, "nn-h0", -17.0, -17.0, 2.0));
      req.operators.terms.push_back(manyBodyTerm(
          OperatorPlacement::H0, "3nf-h0", 3, 1.0, 12.1012896718457));
      req.operators.terms.push_back(
          pairTerm(OperatorPlacement::W1, "pair-w1", -12.0, -6.0, 1.7));
      req.operators.terms.push_back(
          manyBodyTerm(OperatorPlacement::W1, "3nf-w1", 3, 2.0, -4.0));
      return req;
    };
    auto compareExplicit = [&](const RunRequest &req) {
      const std::unique_ptr<Engine> analytic = makeAnalyticEngine();
      const RunResult res = analytic->solve(req);
      CHECK(res.rows.size() == 1);
      if (res.rows.empty())
        return;
#ifdef GAUSSCODE_BUILD_LEGACY_CLI
      const PerturbativeSectorSpec spec = makeLegacySpec(req, req.cases[0]);
      const PerturbativeSystem sys = buildPerturbativeSystem(spec);
      const PerturbativeLevel lv = solvePerturbativeSystem(sys);
      CHECK_CLOSE(res.rows[0].e0Mev, lv.e0, 1e-9);
      CHECK_CLOSE(res.rows[0].e1Mev, lv.e1, 1e-9);
      CHECK_CLOSE(res.rows[0].e2Mev, lv.e2, 1e-9);
      CHECK_CLOSE(res.rows[0].cumulativeMev, lv.cumulative, 1e-9);
#else
      CHECK(std::isfinite(res.rows[0].e0Mev));
      CHECK(std::isfinite(res.rows[0].e1Mev));
      CHECK(std::isfinite(res.rows[0].e2Mev));
      CHECK(std::isfinite(res.rows[0].cumulativeMev));
#endif
    };
    const RunRequest a3L1 = makeExplicitSectorRequest(3, 1, 1, 3, 3, -3);
    const RunRequest a3L2 = makeExplicitSectorRequest(3, 2, 1, 3, 3, -3);
    const RunRequest a4L1 = makeExplicitSectorRequest(4, 1, 0, 0, 2, 0);
    const RunRequest a4L2 = makeExplicitSectorRequest(4, 2, 0, 0, 4, 0);
    compareExplicit(a3L1);
    compareExplicit(a3L2);
    compareExplicit(a4L1);
    compareExplicit(a4L2);
    // J-degeneracy and M_T independence for the current scalar models.
    {
      const std::unique_ptr<Engine> analytic = makeAnalyticEngine();
      const RunRequest a3J1 = makeExplicitSectorRequest(3, 1, 1, 3, 1, -3);
      const RunResult r1 = analytic->solve(a3J1);
      const RunResult r3 = analytic->solve(a3L1);
      CHECK(r1.rows.size() == 1 && r3.rows.size() == 1);
      if (!r1.rows.empty() && !r3.rows.empty())
        CHECK_CLOSE(r1.rows[0].e0Mev, r3.rows[0].e0Mev, 1e-12);
      const RunRequest a3L2J5 = makeExplicitSectorRequest(3, 2, 1, 3, 5, -3);
      const RunResult rL2J3 = analytic->solve(a3L2);
      const RunResult rL2J5 = analytic->solve(a3L2J5);
      CHECK(rL2J3.rows.size() == 1 && rL2J5.rows.size() == 1);
      if (!rL2J3.rows.empty() && !rL2J5.rows.empty())
        CHECK_CLOSE(rL2J3.rows[0].e0Mev, rL2J5.rows[0].e0Mev, 1e-12);
      const RunRequest a3MtOther = makeExplicitSectorRequest(3, 1, 1, 3, 3, -1);
      const RunResult rMtOther = analytic->solve(a3MtOther);
      CHECK(rMtOther.rows.size() == 1);
      if (!rMtOther.rows.empty() && !r3.rows.empty())
        CHECK_CLOSE(rMtOther.rows[0].e0Mev, r3.rows[0].e0Mev, 1e-12);
    }
    // Validation of L, J, MT, directions, A=2 L>0, and Phase-1 DerivativePair
    // gate.
    {
      const std::unique_ptr<Engine> analytic = makeAnalyticEngine();
      RunRequest bad = makeExplicitSectorRequest(3, 1, 1, 3, 3, -3);
      bad.cases[0].orbitalL = 3;
      bool threw = false;
      try {
        analytic->validate(bad);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      bad = makeExplicitSectorRequest(3, 1, 1, 3, 0, -3);
      threw = false;
      try {
        analytic->validate(bad);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      bad = makeExplicitSectorRequest(3, 1, 1, 3, 3, 4);
      threw = false;
      try {
        analytic->validate(bad);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      // Parity-invalid M_T (|M_T| <= T but twoT - twoMT odd).
      bad = makeExplicitSectorRequest(3, 1, 1, 3, 3, -2);
      threw = false;
      try {
        analytic->validate(bad);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      // Mixed L within one RunRequest is rejected.
      RunRequest mixed = makeExplicitSectorRequest(3, 1, 1, 3, 3, -3);
      mixed.cases.push_back(
          makeExplicitSectorRequest(3, 2, 1, 3, 3, -3).cases.front());
      threw = false;
      try {
        analytic->validate(mixed);
      } catch (const std::exception &error) {
        threw = std::string(error.what()).find("mixed orbital L") !=
                std::string::npos;
      }
      CHECK(threw);
      bad = makeExplicitSectorRequest(3, 1, 1, 3, 3, -3);
      bad.basis0.directions.assign(bad.basis0.shapes * bad.basis0.dim, 0.0);
      threw = false;
      try {
        analytic->validate(bad);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      RunRequest a2 = makeRequest(toy + "deuteron.txt", 2,
                                  {RunCase{0, 2, std::nullopt, "1S0"}});
      a2.cases[0].orbitalL = 1;
      a2.cases[0].twoJ = 2;
      threw = false;
      try {
        analytic->validate(a2);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      RunRequest deriv = makeExplicitSectorRequest(3, 1, 1, 3, 3, -3);
      const RunResult dbase = analytic->solve(deriv);
      CHECK(dbase.rows.size() == 1);
      deriv.operators.terms.push_back(
          derivativeTerm("c2-w1", 0.08, -0.03, 1.7));
      const RunResult dres = analytic->solve(deriv);
      CHECK(dres.rows.size() == 1);
      if (!dres.rows.empty()) {
        CHECK(std::fabs(dres.rows[0].e1Mev) > 1e-12);
        if (!dbase.rows.empty()) {
          CHECK_CLOSE(dres.rows[0].e0Mev, dbase.rows[0].e0Mev, 1e-12);
          RunRequest deriv2 = deriv;
          deriv2.operators.terms.back() =
              derivativeTerm("c2-w1", 0.16, -0.06, 1.7);
          const RunResult dres2 = analytic->solve(deriv2);
          CHECK(dres2.rows.size() == 1);
          if (!dres2.rows.empty())
            CHECK_CLOSE(dres2.rows[0].e1Mev - dbase.rows[0].e1Mev,
                        2.0 * (dres.rows[0].e1Mev - dbase.rows[0].e1Mev), 1e-9);
        }
      }
      RunRequest derivL2 = makeExplicitSectorRequest(3, 2, 1, 3, 3, -3);
      const RunResult dbaseL2 = analytic->solve(derivL2);
      CHECK(dbaseL2.rows.size() == 1);
      derivL2.operators.terms.push_back(
          derivativeTerm("c2-w1", 0.08, -0.03, 1.7));
      const RunResult dresL2 = analytic->solve(derivL2);
      CHECK(dresL2.rows.size() == 1);
      if (!dresL2.rows.empty()) {
        CHECK(std::fabs(dresL2.rows[0].e1Mev) > 1e-12);
        if (!dbaseL2.rows.empty())
          CHECK_CLOSE(dresL2.rows[0].e0Mev, dbaseL2.rows[0].e0Mev, 1e-12);
      }
      RunRequest derivA4L2 = makeExplicitSectorRequest(4, 2, 0, 0, 4, 0);
      const RunResult dbaseA4L2 = analytic->solve(derivA4L2);
      CHECK(dbaseA4L2.rows.size() == 1);
      derivA4L2.operators.terms.push_back(
          derivativeTerm("c2-w1", 0.08, -0.03, 1.7));
      const RunResult dresA4L2 = analytic->solve(derivA4L2);
      CHECK(dresA4L2.rows.size() == 1);
      if (!dresA4L2.rows.empty()) {
        CHECK(std::fabs(dresA4L2.rows[0].e1Mev) > 1e-12);
        if (!dbaseA4L2.rows.empty())
          CHECK_CLOSE(dresA4L2.rows[0].e0Mev, dbaseA4L2.rows[0].e0Mev, 1e-12);
      }
      // R284: the fixture diagonal_floor is forwarded into canonicalization.
      RunRequest floorReq = makeExplicitSectorRequest(3, 1, 1, 3, 3, -3);
      floorReq.diagonalFloor = 1e9;
      threw = false;
      try {
        (void)analytic->solve(floorReq);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      floorReq = makeExplicitSectorRequest(3, 1, 1, 3, 3, -3);
      floorReq.diagonalFloor = -1.0;
      threw = false;
      try {
        analytic->validate(floorReq);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      // Direct explicit API honors the same absolute diagonal floor.
      const Basis floorBasis = syntheticExplicitBasis(3, 3);
      Interaction floorForce;
      floorForce.kind = "spin-local";
      floorForce.rangeFm = 2.0;
      floorForce.strengthMev = 0.0;
      floorForce.spinMev = 0.0;
      threw = false;
      try {
        (void)explicitSectorStates(3, floorBasis, floorForce, 1, 1, 2.0, 1e-8,
                                   PhysConst{}, 1, true, 1e9);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      // R287: central floor semantics.
      {
        const std::vector<double> norm = {1.0, 0.0, 0.0, 1e-6};
        const CanonicalResult c0 = canonicalize(norm, {norm}, 1e-8, 0.0);
        const CanonicalResult c1 = canonicalize(norm, {norm}, 1e-8, 1e-4);
        CHECK(c0.map.rank == 2 && c1.map.rank == 1);
        bool badFloor = false;
        try {
          (void)canonicalize(norm, {norm}, 1e-8, -1.0);
        } catch (const std::exception &) {
          badFloor = true;
        }
        CHECK(badFloor);
        badFloor = false;
        try {
          (void)canonicalize(norm, {norm}, 1e-8,
                             std::numeric_limits<double>::quiet_NaN());
        } catch (const std::exception &) {
          badFloor = true;
        }
        CHECK(badFloor);
      }
      RunRequest refFloor = makeExplicitSectorRequest(3, 1, 1, 3, 3, -3);
      refFloor.diagonalFloor = 1e9;
      threw = false;
      try {
        (void)analytic->solve(refFloor);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
    }
    // R283: scalar many-body b=A behavior at L>0 (empty spectator space):
    // A=3 3NF and A=4 4NF vanish; A=4 3NF remains nonzero.
    {
      const Basis b3 = syntheticExplicitBasis(3, 3);
      const Basis b4 = syntheticExplicitBasis(4, 3);
      const ForceTerm t3{3, 1.0, 2.0};
      const ForceTerm t4{4, 1.2, 1.5};
      auto maxAbs = [](const std::vector<double> &v) {
        double m = 0.0;
        for (double x : v)
          m = std::max(m, std::fabs(x));
        return m;
      };
      for (int L : {1, 2}) {
        const std::vector<double> m3 =
            explicitSectorManyBodyOperator(3, b3, {t3}, 2.0, 1, 1, L);
        CHECK(maxAbs(m3) == 0.0);
        const std::vector<double> m4 =
            explicitSectorManyBodyOperator(4, b4, {t4}, 2.0, 0, 0, L);
        CHECK(maxAbs(m4) == 0.0);
        const std::vector<double> m43 =
            explicitSectorManyBodyOperator(4, b4, {t3}, 2.0, 0, 0, L);
        CHECK(maxAbs(m43) > 1e-10);
      }
    }
  }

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

  // R254/R263/R264: support/request validation covers body-rank scope and
  // particle count without requiring a basis/sector; A=5/6 now dispatches
  // to the cluster engine and solves through the cluster primitives.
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

    // R264 derivative-free cluster engine: A=5 S/P and A=6 L=0 parity
    // against the legacy PerturbativeSector cluster driver.
    struct ClusterCase {
      const char *fixture;
      int particles;
      const char *channel;
      const char *label;
      int component;
    };
    const ClusterCase clusterCases[] = {
        {"nalpha.txt", 5, "P", "A=5 cluster P", 0},
        {"nalpha.txt", 5, "P", "A=5 cluster P", 3},
        {"nalpha.txt", 5, "S", "A=5 cluster S", 1},
        {"a6.txt", 6, "", "A=6 cluster L=0", 0},
        {"a6.txt", 6, "", "A=6 cluster L=0", 5},
    };
    for (const ClusterCase &cc : clusterCases) {
      const std::vector<RunCase> runCases = {
          RunCase{0, 0, std::nullopt, cc.label}};
      RunRequest clusterReq =
          makeRequest(toy + cc.fixture, cc.particles, runCases);
      clusterReq.clusterChannel = cc.channel;
      clusterReq.clusterComponent = cc.component;
      const RunResult result = engine->solve(clusterReq);
      CHECK(result.rows.size() == 1);
      if (!result.rows.empty())
        compareOne(clusterReq, runCases[0], result.rows[0]);
      CHECK(result.radiiComputed == false);
    }

    // R285: the fixture diagonal_floor is forwarded into cluster
    // canonicalization for A=5 and A=6; negative values are rejected.
    for (int A : {5, 6}) {
      const char *fixture = A == 5 ? "nalpha.txt" : "a6.txt";
      const std::string channel = A == 5 ? "P" : "";
      const std::string label = A == 5 ? "A=5 cluster P" : "A=6 cluster L=0";
      RunRequest floorReq =
          makeRequest(toy + fixture, A, {RunCase{0, 0, std::nullopt, label}});
      floorReq.clusterChannel = channel;
      floorReq.diagonalFloor = -1.0;
      threw = false;
      try {
        engine->validate(floorReq);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      floorReq.diagonalFloor = 1e9;
      threw = false;
      try {
        (void)engine->solve(floorReq);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
    }

    // R287: direct A=5/A=6/D/SD paths honor the same floor and reject
    // negative floors; the direct A=2..4 solver validates too.
    {
      const Fixture fx5 = readFixture(toy + "nalpha.txt");
      const Fixture fx6 = readFixture(toy + "a6.txt");
      const Fixture fx2 = readFixture(toy + "deuteron.txt");
      const Basis alpha = syntheticClusterBasis(4, 2);
      Interaction local;
      local.kind = "local";
      local.rangeFm = 2.0;
      local.strengthMev = -10.0;
      bool threw = false;
      try {
        (void)solveNucleus(2, {0.5}, local, fx2.basis, 1, 1e-8, "1S0", -1.0);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      threw = false;
      try {
        (void)solveNalpha({20.0}, fx5.kernelForce, fx5.basis, alpha, 1, 1e-8,
                          "S", nullptr, nullptr, EigenOptions{}, nullptr,
                          fx5.physConst, nullptr, -1.0);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      threw = false;
      try {
        (void)solveNalpha({20.0}, fx5.kernelForce, fx5.basis, alpha, 1, 1e-8,
                          "S", nullptr, nullptr, EigenOptions{}, nullptr,
                          fx5.physConst, nullptr, 1e9);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      threw = false;
      try {
        (void)solveA6({20.0}, fx6.kernelForce, fx6.basis, alpha, 1, 1e-8,
                      nullptr, nullptr, EigenOptions{}, nullptr, fx6.physConst,
                      nullptr, -1.0);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      threw = false;
      try {
        (void)solveA6({20.0}, fx6.kernelForce, fx6.basis, alpha, 1, 1e-8,
                      nullptr, nullptr, EigenOptions{}, nullptr, fx6.physConst,
                      nullptr, 1e9);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      threw = false;
      try {
        (void)solveClusterOrbital(5, {20.0}, fx5.kernelForce, fx5.basis,
                                  fx5.basis, alpha, 1, 1e-8, "D", nullptr,
                                  nullptr, EigenOptions{}, nullptr,
                                  fx5.physConst, -1.0);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      threw = false;
      try {
        (void)solveClusterOrbital(
            5, {20.0}, fx5.kernelForce, fx5.basis, fx5.basis, alpha, 1, 1e-8,
            "D", nullptr, nullptr, EigenOptions{}, nullptr, fx5.physConst, 1e9);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
    }

    // R266: committed A=5 P/S and A=6 L=0 golden rows must match the
    // legacy PerturbativeSector cluster driver (and the engine rows).
    {
      const std::vector<ClusterGoldenRow> golden = readClusterGolden(
          root + "/examples/force-sets/set0/a5a6-core-golden.txt");
      CHECK(golden.size() == 3);
      struct GoldenCase {
        const char *fixture;
        int particles;
        const char *channel;
        const char *label;
        int component;
      };
      const GoldenCase cases[] = {
          {"nalpha.txt", 5, "P", "A=5 cluster P", 0},
          {"nalpha.txt", 5, "S", "A=5 cluster S", 1},
          {"a6.txt", 6, "", "A=6 cluster L=0", 0},
      };
      for (size_t i = 0; i < golden.size() && i < 3; ++i) {
        const GoldenCase &gc = cases[i];
        const std::vector<RunCase> runCases = {
            RunCase{0, 0, std::nullopt, gc.label}};
        RunRequest req = makeRequest(toy + gc.fixture, gc.particles, runCases);
        req.clusterChannel = gc.channel;
        req.clusterComponent = gc.component;
        const ClusterGoldenRow &g = golden[i];
        CHECK(g.system == req.system);
        CHECK(g.channel == runCases[0].channel);
#ifdef GAUSSCODE_BUILD_LEGACY_CLI
        const PerturbativeSectorSpec spec = makeLegacySpec(req, runCases[0]);
        const PerturbativeSystem system = buildPerturbativeSystem(spec);
        const PerturbativeLevel lv = solvePerturbativeSystem(system);
        CHECK(g.referenceRank == system.referenceStates.rank);
        CHECK(g.totalRank == system.space.dim);
        CHECK(g.responseDimension == lv.responseDimension);
        CHECK_CLOSE(g.e0, lv.e0, 1e-10);
        CHECK_CLOSE(g.e1, lv.e1, 1e-10);
        CHECK_CLOSE(g.e2, lv.e2, 1e-10);
        CHECK_CLOSE(g.cumulative, lv.cumulative, 1e-10);
#endif
        const RunResult res = engine->solve(req);
        CHECK(res.rows.size() == 1);
        if (!res.rows.empty()) {
          compareOne(req, runCases[0], res.rows[0]);
          CHECK(res.rows[0].referenceRank == g.referenceRank);
          CHECK(res.rows[0].totalRank == g.totalRank);
          CHECK(res.rows[0].responseDimension == g.responseDimension);
          CHECK_CLOSE(res.rows[0].e0Mev, g.e0, 1e-9);
          CHECK_CLOSE(res.rows[0].e1Mev, g.e1, 1e-9);
          CHECK_CLOSE(res.rows[0].e2Mev, g.e2, 1e-9);
          CHECK_CLOSE(res.rows[0].cumulativeMev, g.cumulative, 1e-9);
        }
      }
    }

    // Generic derivative-free core inventory with H0 scalar 3NF exercises
    // the cluster H0 many-body branch against the legacy driver.
    {
      RunRequest withH0 =
          makeRequest(toy + "nalpha.txt", 5,
                      {RunCase{0, 0, std::nullopt, "A=5 cluster P"}});
      withH0.operators.terms.clear();
      addSet0CoreTerms(withH0.operators, 5);
      withH0.parameterSet = "example-set0-core";
      withH0.clusterComponent = 1;
      withH0.clusterChannel = "P";
      const RunResult res = engine->solve(withH0);
      CHECK(res.rows.size() == 1);
      if (!res.rows.empty())
        compareOne(withH0, withH0.cases[0], res.rows[0]);
    }

    // A=5 default channel is P; A=6 omits channel. Stop levels and invalid
    // cluster options are checked through the cluster engine.
    RunRequest pDefault = makeRequest(
        toy + "nalpha.txt", 5, {RunCase{0, 0, std::nullopt, "A=5 cluster P"}});
    pDefault.clusterComponent = 2;
    pDefault.clusterChannel.clear();
    const RunResult pResult = engine->solve(pDefault);
    CHECK(pResult.rows.size() == 1);
    if (!pResult.rows.empty()) {
      CHECK(std::isfinite(pResult.rows[0].e0Mev));
      compareOne(pDefault, pDefault.cases[0], pResult.rows[0]);
      // Compare default-P against explicit-P parity through the legacy path.
      RunRequest explicitP = pDefault;
      explicitP.clusterChannel = "P";
      const RunResult explicitRes = engine->solve(explicitP);
      CHECK(explicitRes.rows.size() == 1);
      if (!explicitRes.rows.empty())
        CHECK_CLOSE(pResult.rows[0].e2Mev, explicitRes.rows[0].e2Mev, 1e-12);
    }
    for (RunStop stop : {RunStop::H0, RunStop::W1}) {
      RunRequest stopReq = pDefault;
      stopReq.stop = stop;
      const RunResult stopRes = engine->solve(stopReq);
      CHECK(stopRes.rows.size() == 1);
      if (stopRes.rows.empty())
        continue;
      if (stop == RunStop::H0) {
        CHECK(stopRes.rows[0].e1Mev == 0.0);
        CHECK(stopRes.rows[0].e2Mev == 0.0);
        CHECK(stopRes.rows[0].responseDimension == 0);
      } else {
        CHECK(stopRes.rows[0].e2Mev == 0.0);
        CHECK(!stopRes.rows[0].hasW2);
      }
    }
    auto expectReject = [&](RunRequest bad, const char *needle) {
      bool rejected = false;
      try {
        engine->validate(bad);
      } catch (const std::exception &error) {
        rejected = std::string(error.what()).find(needle) != std::string::npos;
      }
      CHECK(rejected);
    };
    RunRequest noTrap = pDefault;
    noTrap.h0Mev = 0.0;
    expectReject(noTrap, "positive trap");
    RunRequest badComponent = pDefault;
    badComponent.clusterComponent = 4;
    expectReject(badComponent, "cluster component");
    RunRequest badChannel = pDefault;
    badChannel.clusterChannel = "SD";
    expectReject(badChannel, "cluster channel");
    RunRequest zeroDirections = pDefault;
    zeroDirections.basis0.directions.assign(
        (size_t)zeroDirections.basis0.shapes * zeroDirections.basis0.dim, 0.0);
    expectReject(zeroDirections, "nonzero directions");
    RunRequest a6Channel = makeRequest(
        toy + "a6.txt", 6, {RunCase{0, 0, std::nullopt, "A=6 cluster L=0"}});
    a6Channel.clusterComponent = 0;
    a6Channel.clusterChannel = "P";
    expectReject(a6Channel, "does not take a channel");
  }

  // R301: analytic A=3 excited H0 reference via NTE (levels/referenceLevel
  // semantics, H0-only companion rows, full retained W1 assembly and direct
  // small-x / spectral reference checks).
  {
    const std::vector<RunCase> cases = {RunCase{1, 1, std::nullopt, "L=0"}};
    RunRequest req = makeRequest(toy + "triton.txt", 3, cases);
    req.levels = 2;
    req.referenceLevel = 1;
    const std::unique_ptr<Engine> analytic = makeAnalyticEngine();
    analytic->validate(req);
    const auto start = std::chrono::steady_clock::now();
    const RunResult res = analytic->solve(req);
    const double elapsedMs = std::chrono::duration<double, std::milli>(
                                 std::chrono::steady_clock::now() - start)
                                 .count();
    CHECK(res.rows.size() == 2);
    if (res.rows.size() == 2) {
      CHECK(res.rows[0].index == 0);
      CHECK(res.rows[0].referenceLevel == 1);
      CHECK(res.rows[1].index == 1);
      CHECK(res.rows[1].referenceLevel == 1);
      CHECK(res.rows[0].e1Mev == 0.0 && res.rows[0].e2Mev == 0.0);
      CHECK(res.rows[0].cumulativeMev == res.rows[0].e0Mev);
      CHECK(!res.rows[1].hasW2);
      CHECK_CLOSE(res.rows[1].cumulativeMev,
                  res.rows[1].e0Mev + res.rows[1].e1Mev +
                      res.rows[1].e2Mev,
                  1e-12);

      // Independent retained H0/W1 assembly from explicit-sector primitives.
      Interaction force;
      force.kind = "spin-local";
      force.rangeFm = req.basisRangeFm;
      force.strengthMev = 0.0;
      force.spinMev = 0.0;
      SeparablePairForce h0Pair;
      SeparablePairForce w1Pair;
      std::vector<ForceTerm> w1Many;
      bool haveH0Pair = false, haveW1Pair = false;
      for (const OperatorTerm &term : req.operators.terms) {
        if (term.family == OperatorFamily::PairSeparable &&
            term.pairSeparable) {
          const PairSeparableOperator &p = *term.pairSeparable;
          SeparablePairForce sep{p.singletMev, p.singletRangeFm, p.tripletMev,
                                 p.tripletRangeFm};
          if (term.placement == OperatorPlacement::H0) {
            h0Pair = sep;
            haveH0Pair = true;
          } else if (term.placement == OperatorPlacement::W1) {
            w1Pair = sep;
            haveW1Pair = true;
          }
        } else if (term.family == OperatorFamily::ManyBodyScalar &&
                   term.manyBody) {
          const ManyBodyOperator &b = *term.manyBody;
          ForceTerm ft{b.bodyRank, b.kappaFm2, b.strengthMev};
          if (term.placement == OperatorPlacement::H0)
            force.terms.push_back(ft);
          else if (term.placement == OperatorPlacement::W1)
            w1Many.push_back(ft);
        }
      }
      CHECK(haveH0Pair && haveW1Pair);
      const ExplicitSectorStates states = explicitSectorStates(
          3, req.basis0, force, h0Pair, 1, 1, req.h0Mev, req.overlapTolerance,
          req.physConst, 0, true, req.diagonalFloor);
      CHECK(states.rank >= 2);
      if (states.rank >= 2) {
        const MetricMap &map = states.map;
        const int n = map.inputShapes;
        const int r = map.rank;
        auto retain = [&](const std::vector<double> &prim) {
          CHECK((int)prim.size() == n * n);
          std::vector<double> out((size_t)r * r, 0.0);
          for (int i = 0; i < r; ++i)
            for (int j = 0; j < r; ++j) {
              double s = 0.0;
              for (int a = 0; a < n; ++a) {
                const double ca = map.C[(size_t)a * r + i];
                for (int b = 0; b < n; ++b)
                  s += ca * prim[(size_t)a * n + b] *
                       map.C[(size_t)b * r + j];
              }
              out[(size_t)i * r + j] = s;
            }
          return out;
        };
        std::vector<double> w1Prim((size_t)n * n, 0.0);
        const std::vector<double> w1PairPrim =
            explicitSeparablePairPotential(3, req.basis0, req.basisRangeFm, 1,
                                           1, 0, w1Pair);
        for (size_t z = 0; z < w1Prim.size(); ++z)
          w1Prim[z] += w1PairPrim[z];
        if (!w1Many.empty()) {
          const std::vector<double> w1ManyPrim =
              explicitSectorManyBodyOperator(3, req.basis0, w1Many,
                                             req.basisRangeFm, 1, 1, 0);
          for (size_t z = 0; z < w1Prim.size(); ++z)
            w1Prim[z] += w1ManyPrim[z];
        }
        const std::vector<double> w1 = retain(w1Prim);
        const RetainedEigenSystem eig =
            retainedEigenSystem(states.h0, states.rank);
        const std::vector<double> &ref = eig.vectors[1];
        const double e0 = eig.values[1];
        std::vector<double> w1Ref((size_t)r, 0.0);
        for (int i = 0; i < r; ++i)
          for (int j = 0; j < r; ++j)
            w1Ref[(size_t)i] += w1[(size_t)i * r + j] * ref[(size_t)j];
        double wantE1 = 0.0;
        for (int i = 0; i < r; ++i)
          wantE1 += ref[(size_t)i] * w1Ref[(size_t)i];
        double wantE2 = 0.0;
        for (int k = 0; k < r; ++k) {
          if (k == 1)
            continue;
          double overlap = 0.0;
          for (int i = 0; i < r; ++i)
            overlap += eig.vectors[(size_t)k][(size_t)i] * w1Ref[(size_t)i];
          wantE2 += overlap * overlap / (e0 - eig.values[(size_t)k]);
        }
        CHECK_CLOSE(res.rows[0].e0Mev, eig.values[0], 1e-9);
        CHECK_CLOSE(res.rows[1].e0Mev, e0, 1e-9);
        CHECK_CLOSE(res.rows[1].e1Mev, wantE1, 1e-7);
        CHECK_CLOSE(res.rows[1].e2Mev, wantE2, 1e-6);
        CHECK_CLOSE(res.rows[1].e2IterMev, wantE2, 1e-6);
        CHECK(res.rows[1].e2DirectMev == 0.0);

        // Direct small-x diagonalization of H0 +/- h W1, tracking the
        // branch by overlap with the selected excited reference.
        auto branchEnergy = [&](double x) {
          std::vector<double> h = states.h0;
          for (size_t z = 0; z < h.size(); ++z)
            h[z] += x * w1[z];
          const RetainedEigenSystem e = retainedEigenSystem(h, r);
          int best = 0;
          double bestOverlap = -1.0;
          for (int k = 0; k < r; ++k) {
            double overlap = 0.0;
            for (int i = 0; i < r; ++i)
              overlap += ref[(size_t)i] * e.vectors[(size_t)k][(size_t)i];
            if (std::fabs(overlap) > bestOverlap) {
              bestOverlap = std::fabs(overlap);
              best = k;
            }
          }
          return e.values[(size_t)best];
        };
        const double h = 1e-4;
        const double ep = branchEnergy(h);
        const double em = branchEnergy(-h);
        const double e1Fd = (ep - em) / (2.0 * h);
        const double e2Fd = (ep + em - 2.0 * e0) / (2.0 * h * h);
        CHECK_CLOSE(e1Fd, wantE1, 1e-5);
        CHECK_CLOSE(e2Fd, wantE2, 1e-3);
        std::printf("  A=3 excited: rank %d, E0 %.9f E1 %.9f E2 %.9f "
                    "(FD %.9f), NTE %.2f ms\n",
                    r, e0, res.rows[1].e1Mev, res.rows[1].e2Mev, e2Fd,
                    elapsedMs);
      }
    }

    // A=4 analytic excited-reference smoke (same retained/NTE path).
    RunRequest a4 =
        makeRequest(toy + "alpha.txt", 4,
                    {RunCase{0, 0, std::nullopt, "L=0"}});
    a4.levels = 2;
    a4.referenceLevel = 1;
    const RunResult a4Res = analytic->solve(a4);
    CHECK(a4Res.rows.size() == 2);
    if (a4Res.rows.size() == 2) {
      CHECK(a4Res.rows[0].index == 0 && a4Res.rows[0].referenceLevel == 1);
      CHECK(a4Res.rows[1].index == 1 && a4Res.rows[1].referenceLevel == 1);
      CHECK(a4Res.rows[0].e1Mev == 0.0 && a4Res.rows[0].e2Mev == 0.0);
      CHECK(std::fabs(a4Res.rows[1].e1Mev) > 1e-8);
      CHECK(std::isfinite(a4Res.rows[1].e2Mev));
      CHECK_CLOSE(a4Res.rows[1].cumulativeMev,
                  a4Res.rows[1].e0Mev + a4Res.rows[1].e1Mev +
                      a4Res.rows[1].e2Mev,
                  1e-12);
    }

    // levels=2, referenceLevel=0 keeps the ground PT1 reference record and
    // emits the excited H0 level as H0-only.
    RunRequest ground = req;
    ground.referenceLevel = 0;
    const RunResult groundRes = analytic->solve(ground);
    CHECK(groundRes.rows.size() == 2);
    if (groundRes.rows.size() == 2) {
      CHECK(groundRes.rows[0].index == 0 &&
            groundRes.rows[0].referenceLevel == 0);
      CHECK(groundRes.rows[1].index == 1 &&
            groundRes.rows[1].referenceLevel == 0);
      CHECK(groundRes.rows[0].e1Mev != 0.0 || groundRes.rows[0].e2Mev != 0.0);
      CHECK(groundRes.rows[1].e1Mev == 0.0 &&
            groundRes.rows[1].e2Mev == 0.0);
      CHECK(groundRes.rows[1].cumulativeMev == groundRes.rows[1].e0Mev);
      RunRequest baseline = ground;
      baseline.levels = 1;
      const RunResult baseRes = analytic->solve(baseline);
      CHECK(baseRes.rows.size() == 1);
      if (!baseRes.rows.empty()) {
        CHECK_CLOSE(groundRes.rows[0].e0Mev, baseRes.rows[0].e0Mev, 1e-12);
        CHECK_CLOSE(groundRes.rows[0].e1Mev, baseRes.rows[0].e1Mev, 1e-12);
        CHECK_CLOSE(groundRes.rows[0].e2Mev, baseRes.rows[0].e2Mev, 1e-12);
      }
    }

    // stop_at H0/ W1 behavior for an excited reference and validation.
    RunRequest stopH0 = req;
    stopH0.stop = RunStop::H0;
    const RunResult stopH0Res = analytic->solve(stopH0);
    CHECK(stopH0Res.rows.size() == 2);
    for (const PerturbativeRow &row : stopH0Res.rows) {
      CHECK(row.e1Mev == 0.0 && row.e2Mev == 0.0);
      CHECK(row.referenceLevel == 1);
    }
    RunRequest stopW1 = req;
    stopW1.stop = RunStop::W1;
    const RunResult stopW1Res = analytic->solve(stopW1);
    CHECK(stopW1Res.rows.size() == 2);
    if (stopW1Res.rows.size() == 2) {
      CHECK(stopW1Res.rows[1].e2Mev == 0.0);
      CHECK(!stopW1Res.rows[1].hasW2);
      CHECK(stopW1Res.rows[1].e1Mev != 0.0);
    }
    auto expectAnalyticReject = [&](RunRequest bad, const char *needle) {
      bool rejected = false;
      try {
        analytic->validate(bad);
      } catch (const std::exception &error) {
        rejected = std::string(error.what()).find(needle) != std::string::npos;
      }
      CHECK(rejected);
    };
    RunRequest badRef = req;
    badRef.levels = 1;
    badRef.referenceLevel = 2;
    expectAnalyticReject(badRef, "reference_level");
    RunRequest badLevels = req;
    badLevels.levels = 0;
    expectAnalyticReject(badLevels, "levels");
    RunRequest tooMany = req;
    tooMany.levels = 128;
    tooMany.referenceLevel = 1;
    bool tooManyThrew = false;
    try {
      (void)analytic->solve(tooMany);
    } catch (const std::exception &error) {
      tooManyThrew =
          std::string(error.what()).find("exceed retained H0 rank") !=
          std::string::npos;
    }
    CHECK(tooManyThrew);

    // Cluster excited references remain explicitly deferred.
    RunRequest clusterReq =
        makeRequest(toy + "nalpha.txt", 5,
                    {RunCase{0, 0, std::nullopt, "A=5 cluster P"}});
    clusterReq.clusterComponent = 0;
    clusterReq.clusterChannel = "P";
    clusterReq.levels = 2;
    clusterReq.referenceLevel = 1;
    bool clusterThrew = false;
    try {
      engine->validate(clusterReq);
    } catch (const std::exception &error) {
      clusterThrew =
          std::string(error.what()).find("deferred") != std::string::npos;
    }
    CHECK(clusterThrew);
  }

  // Default rows carry inert SVM output fields until the schema decision.
  {
    const std::vector<RunCase> cases = {RunCase{1, 1, std::nullopt, "A=3 L=0"}};
    const RunRequest req = makeRequest(toy + "triton.txt", 3, cases);
    const RunResult res = engine->solve(req);
    CHECK(res.rows.size() == 1);
    if (!res.rows.empty()) {
      CHECK(res.rows[0].responseSvm == "off");
      CHECK(res.rows[0].responseSvmKets == 0);
    }
  }

  if (const char *bench = std::getenv("GAUSSCODE_TWO_RUNNER_BENCHMARK");
      bench != nullptr && std::string(bench) == "1")
    runTwoRunnerBenchmark(root);

  if (failures == 0)
    std::printf("TestTwoRunnerEngine: ok (0 failures)\n");
  else
    std::printf("TestTwoRunnerEngine: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
