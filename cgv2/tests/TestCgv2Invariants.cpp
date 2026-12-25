// CG-v2 independent validation (R177): oracle-free invariants through the
// ForceSet -> SectorAdapter -> PerturbativeSector path. Complements the
// cgv1 oracle parity (TestCgv2Adapter) and pinned rows (TestCgv2GoldenRows).
#include "cgv2/ForceSet.h"
#include "cgv2/SectorAdapter.h"
#include "cgv2/StateExport.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/ClusterSpin.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Fixture.h"
#include "gausscode/Interaction.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Momentum.h"
#include "gausscode/Perturbation.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"

namespace fs = std::filesystem;
using namespace cgv2;
namespace gs = gausscode;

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

template <typename Fn> void expectThrow(const Fn &fn, const char *fragment) {
  bool threw = false;
  std::string message;
  try {
    fn();
  } catch (const std::exception &e) {
    threw = true;
    message = e.what();
  }
  check(threw, "expected exception", __LINE__);
  if (threw && message.find(fragment) == std::string::npos) {
    std::printf("FAIL %s:%d: message '%s' does not contain '%s'\n", __FILE__,
                __LINE__, message.c_str(), fragment);
    ++failures;
  }
}

double maxAbs(const std::vector<double> &values) {
  double out = 0.0;
  for (double value : values)
    out = std::max(out, std::fabs(value));
  return out;
}

bool isSymmetric(const std::vector<double> &matrix, int n, double tol) {
  if ((int)matrix.size() != n * n)
    return false;
  double scale = std::max(1.0, maxAbs(matrix));
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j)
      if (std::fabs(matrix[(size_t)i * n + j] - matrix[(size_t)j * n + i]) >
          tol * scale)
        return false;
  return true;
}

double dot(const std::vector<double> &a, const std::vector<double> &b) {
  double sum = 0.0;
  for (size_t i = 0; i < a.size() && i < b.size(); ++i)
    sum += a[i] * b[i];
  return sum;
}

std::string fixtureName(int A) {
  if (A == 2)
    return "deuteron.txt";
  if (A == 3)
    return "triton.txt";
  if (A == 4)
    return "alpha.txt";
  return A == 5 ? "nalpha.txt" : "a6.txt";
}

struct FixtureCase {
  const char *set;
  int A;
  int component;
};

struct Run {
  ResolvedForceSet forceSet;
  gs::PerturbativeSectorSpec spec;
  gs::PerturbativeSystem system;
  gs::PerturbativeLevel level;
};

ResolvedForceSet loadSet(const fs::path &root, const char *set) {
  const fs::path inv =
      root / "examples" / "force-sets" / set / (std::string(set) + ".inv");
  return readForceSetInventory(inv.string());
}

gs::PerturbativeSectorSpec makeSpec(const ResolvedForceSet &forceSet,
                                    const gs::Fixture &fx, int A, int twoS,
                                    int twoT, int component,
                                    std::optional<int> twoMT = std::nullopt) {
  gs::PerturbativeSectorSpec base;
  base.particles = A;
  base.basis0 = fx.basis;
  base.basis2 = fx.basis;
  base.force = fx.kernelForce;
  base.twoS = twoS;
  base.twoT = twoT;
  base.h0Mev = fx.traps.empty() ? 0.0 : fx.traps[0];
  base.overlapTolerance = fx.overlapTolerance;
  base.physConst = fx.physConst;
  QuantumContext ctx;
  ctx.particles = A;
  ctx.orbitalL = 0;
  ctx.twoMT = twoMT;
  if (A == 5 || A == 6)
    ctx.clusterComponent = component;
  return adaptForceSet(forceSet, ctx, base);
}

Run runCase(const fs::path &root, const FixtureCase &c) {
  const fs::path fxPath =
      root / "examples" / "force-sets" / "toy-bases" / fixtureName(c.A);
  const gs::Fixture fx = gs::readFixture(fxPath.string());
  Run run;
  run.forceSet = loadSet(root, c.set);
  int twoS = fx.sector.twoS;
  int twoT = fx.sector.twoT;
  if (c.A == 2) {
    twoS = 0;
    twoT = 2;
  }
  run.spec = makeSpec(run.forceSet, fx, c.A, twoS, twoT, c.component);
  run.system = gs::buildPerturbativeSystem(run.spec);
  run.level = gs::solvePerturbativeSystem(run.system);
  return run;
}

gs::PerturbativeSectorSpec scaleW1(gs::PerturbativeSectorSpec spec,
                                   double lambda) {
  for (gs::SectorOperatorGroup &group : spec.w1) {
    if (group.separablePair) {
      group.separablePair->singletMev *= lambda;
      group.separablePair->tripletMev *= lambda;
    }
    for (gs::ExplicitPairTerm &term : group.pairTerms)
      term.strength *= lambda;
    for (gs::ExplicitTensorTerm &term : group.tensorTerms)
      term.strength *= lambda;
    for (gs::ExplicitTensorTerm &term : group.pairWaveTerms)
      term.strength *= lambda;
    for (gs::ForceTerm &term : group.manyBodyTerms)
      term.strengthMev *= lambda;
  }
  return spec;
}

void checkOverlapIdentity(const Run &run, int &checked) {
  const gs::MetricMap &map = run.system.referenceStates.map;
  const int n = map.inputShapes;
  const int rank = map.rank;
  std::vector<double> overlap;
  if (run.spec.particles == 3 || run.spec.particles == 4) {
    const gs::ExplicitSectorMatrices m = gs::buildExplicitSectorMatrices(
        run.spec.particles, run.spec.basis0, run.spec.twoS, run.spec.twoT, 0);
    overlap = m.overlap;
  } else if (run.spec.particles == 5 || run.spec.particles == 6) {
    const gs::ClusterSpinMatrices m = gs::buildClusterSpinMatrices(
        run.spec.particles, run.spec.basis0, run.spec.force.rangeFm,
        run.spec.physConst, 0);
    const int nint = m.components;
    const int nfull = nint * m.shapes;
    const int comp = run.spec.clusterComponent;
    overlap.assign((size_t)n * n, 0.0);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        overlap[(size_t)i * n + j] =
            m.overlap[(size_t)(comp * n + i) * nfull + (size_t)(comp * n + j)];
  } else {
    return; // A=2 radial path has no explicit-sector overlap matrix here
  }
  CHECK((int)overlap.size() == n * n);
  if ((int)overlap.size() != n * n)
    return;
  std::vector<double> congruence((size_t)rank * rank, 0.0);
  for (int r1 = 0; r1 < rank; ++r1) {
    for (int r2 = 0; r2 < rank; ++r2) {
      double sum = 0.0;
      for (int i = 0; i < n; ++i) {
        const double ci = map.C[(size_t)i * rank + r1];
        for (int j = 0; j < n; ++j)
          sum += ci * overlap[(size_t)i * n + j] * map.C[(size_t)j * rank + r2];
      }
      congruence[(size_t)r1 * rank + r2] = sum;
    }
  }
  CHECK(isSymmetric(congruence, rank, 1e-10));
  for (int r1 = 0; r1 < rank; ++r1)
    for (int r2 = 0; r2 < rank; ++r2) {
      const double want = r1 == r2 ? 1.0 : 0.0;
      CHECK(std::fabs(congruence[(size_t)r1 * rank + r2] - want) <= 1e-9);
    }
  ++checked;
}

void checkSpaceAndPerturbation(const Run &run) {
  const gs::PerturbativeSystem &sys = run.system;
  const gs::PerturbativeLevel &lv = run.level;
  const int dim = sys.space.dim;
  CHECK(dim > 0 && (int)sys.reference.size() == dim);
  CHECK(isSymmetric(sys.space.h0, dim, 1e-11));
  // Reference eigen equation and normalization.
  const double zNorm2 = dot(sys.reference, sys.reference);
  CHECK(std::fabs(zNorm2 - 1.0) <= 1e-10);
  const double e0 = sys.referenceStates.values[0];
  CHECK_CLOSE(e0, lv.e0, 1e-12);
  double res2 = 0.0;
  for (int i = 0; i < dim; ++i) {
    double sum = 0.0;
    for (int j = 0; j < dim; ++j)
      sum += sys.space.h0[(size_t)i * dim + j] * sys.reference[(size_t)j];
    sum -= e0 * sys.reference[(size_t)i];
    res2 += sum * sum;
  }
  CHECK(std::sqrt(res2) <= 1e-8 * std::max(1.0, std::fabs(e0)));
  CHECK(sys.referenceBlock == 0);
  // Response columns orthonormal and orthogonal to the reference.
  const int m = sys.responseKets;
  CHECK(m > 0);
  for (int k = 0; k < m; ++k) {
    std::vector<double> column((size_t)dim);
    for (int i = 0; i < dim; ++i)
      column[(size_t)i] = sys.response[(size_t)i * m + k];
    CHECK(std::fabs(dot(sys.reference, column)) <= 1e-10);
    CHECK(std::fabs(dot(column, column) - 1.0) <= 1e-10);
    for (int q = k + 1; q < m; ++q) {
      std::vector<double> other((size_t)dim);
      for (int i = 0; i < dim; ++i)
        other[(size_t)i] = sys.response[(size_t)i * m + q];
      CHECK(std::fabs(dot(column, other)) <= 1e-10);
    }
  }
  // Perturbation arithmetic identities.
  const gs::PerturbationResult &pt = lv.pt;
  CHECK((int)pt.psi1.size() == dim);
  CHECK(pt.hasW2 == false);
  CHECK(lv.hasW2 == false);
  CHECK(lv.w2DeferredTerms == 0);
  CHECK_CLOSE(pt.e2, pt.e2Direct + pt.e2Iter, 1e-12);
  CHECK_CLOSE(pt.e0PlusE1, pt.e0 + pt.e1, 1e-12);
  CHECK_CLOSE(pt.cumulative, pt.e0PlusE1 + pt.e2, 1e-12);
  CHECK_CLOSE(lv.e0, pt.e0, 1e-12);
  CHECK_CLOSE(lv.e1, pt.e1, 1e-12);
  CHECK_CLOSE(lv.e2, pt.e2, 1e-12);
  CHECK_CLOSE(lv.cumulative, pt.cumulative, 1e-12);
  CHECK_CLOSE(pt.capturedNorm2 + pt.missedNorm2, pt.sourceNorm2, 1e-10);
  CHECK(pt.sourceNorm2 > 0.0);
  double e1Sum = 0.0;
  for (double part : pt.e1Split)
    e1Sum += part;
  CHECK_CLOSE(e1Sum, lv.e1, 1e-10);
  const int nsrc = (int)pt.e1Split.size();
  CHECK((int)pt.sourceSplit.size() == nsrc * nsrc);
  if ((int)pt.sourceSplit.size() == nsrc * nsrc) {
    const double scale = std::max(1.0, maxAbs(pt.sourceSplit));
    for (int a = 0; a < nsrc; ++a)
      for (int b = a + 1; b < nsrc; ++b)
        CHECK(std::fabs(pt.sourceSplit[(size_t)a * nsrc + b] -
                        pt.sourceSplit[(size_t)b * nsrc + a]) <= 1e-10 * scale);
  }
  CHECK(std::fabs(dot(sys.reference, pt.psi1)) <= 1e-10);
  CHECK(pt.referenceResidual <= 1e-8 * std::max(1.0, std::fabs(lv.e0)));
  CHECK(pt.solveResidual <= 1e-7);
  CHECK(lv.matterRadius.r > 0.0);
  CHECK(std::isfinite(lv.matterRadius.delta));
}

void checkExportConsistency(const Run &run) {
  const double r2 = run.spec.force.rangeFm * run.spec.force.rangeFm;
  gs::Basis physical = run.spec.basis0;
  for (double &width : physical.widths)
    width /= r2;
  StateExport exported = perturbativeReferenceExport(run.system, &run.level, 0);
  exported.basis = physical;
  exported.context.particles = run.spec.particles;
  exported.context.orbitalL = 0;
  exported.twoS = run.spec.twoS;
  exported.twoT = run.spec.twoT;
  exported.twoJ = run.spec.twoS;
  exported.parity = 1;
  exported.permutationConvention = "perturbative-reference";
  exported.spinIsospinConvention = "spin-local";
  const std::string text = stateExportText(exported);
  const StateExport parsed = parseStateExportText(text);
  CHECK(stateExportText(parsed) == text);
  CHECK_CLOSE(exported.state.energyMev, run.level.e0, 1e-10);
  const std::vector<double> &psi1 = run.level.pt.psi1;
  const int rank0 = run.system.referenceStates.rank;
  CHECK((int)psi1.size() == run.system.space.dim);
  CHECK(exported.psi1Dimension == rank0);
  double maxErr = 0.0;
  for (int i = 0; i < rank0; ++i)
    maxErr = std::max(maxErr, std::fabs(exported.psi1Scale *
                                            exported.psi1Direction[(size_t)i] -
                                        psi1[(size_t)i]));
  CHECK(maxErr <= 1e-11 * std::max(1.0, maxAbs(psi1)));
}

void checkScaling(const fs::path &root, const FixtureCase &c) {
  const Run base = runCase(root, c);
  for (double lambda : {0.5, 2.0, 0.0}) {
    gs::PerturbativeSectorSpec spec = scaleW1(base.spec, lambda);
    const gs::PerturbativeSystem sys = gs::buildPerturbativeSystem(spec);
    const gs::PerturbativeLevel lv = gs::solvePerturbativeSystem(sys);
    CHECK_CLOSE(lv.e0, base.level.e0, 1e-12);
    if (lambda == 0.0) {
      const double scale = std::max(1.0, std::fabs(base.level.e0));
      CHECK(std::fabs(lv.e1) <= 1e-12 * scale);
      CHECK(std::fabs(lv.e2) <= 1e-12 * scale);
    } else {
      CHECK_CLOSE(lv.e1, lambda * base.level.e1, 1e-8);
      CHECK_CLOSE(lv.e2, lambda * lambda * base.level.e2, 1e-7);
    }
  }
}

double spread(const std::vector<double> &values) {
  if (values.empty())
    return 0.0;
  const auto bounds = std::minmax_element(values.begin(), values.end());
  return *bounds.second - *bounds.first;
}

void checkSymmetry(const fs::path &root) {
  const gs::Fixture fx = gs::readFixture(
      (root / "examples" / "force-sets" / "toy-bases" / "triton.txt").string());
  const ResolvedForceSet committed = loadSet(root, "set0");
  const std::vector<std::pair<int, int>> sectors = {{1, 1}, {3, 1}, {1, 3}};
  auto runSectors = [&](const ResolvedForceSet &fs) {
    std::vector<Run> runs;
    for (const auto &st : sectors) {
      Run run;
      run.spec = makeSpec(fs, fx, 3, st.first, st.second, 0);
      run.system = gs::buildPerturbativeSystem(run.spec);
      run.level = gs::solvePerturbativeSystem(run.system);
      runs.push_back(std::move(run));
    }
    return runs;
  };
  auto contains = [](const std::vector<double> &values, double target,
                     double tol) {
    const double scale = std::max(1.0, std::fabs(target));
    for (double value : values)
      if (std::fabs(value - target) <= tol * scale)
        return true;
    return false;
  };
  // Committed set0 has singlet != triplet W1 pair: the [21] partners
  // (3/2,1/2) and (1/2,3/2) keep the same H0 ground energy but split at
  // first order; the (1/2,1/2) retained spectrum contains that [21]
  // eigenvalue (its own lowest state is the spatial [3] component).
  {
    const std::vector<Run> runs = runSectors(committed);
    CHECK_CLOSE(runs[1].level.e0, runs[2].level.e0, 1e-9);
    CHECK(std::fabs(runs[1].level.e1 - runs[2].level.e1) >
          1e-6 * std::max(1.0, std::fabs(runs[1].level.e1)));
    CHECK(contains(runs[0].system.referenceStates.values, runs[1].level.e0,
                   1e-8));
  }
  // Equal singlet/triplet pair + equal contacts + scalar many-body are
  // SU(4) scalars: the [21] partners become degenerate in E0 and E1.
  {
    ResolvedForceSet su4 = committed;
    su4.w1Pair.value.triplet = su4.w1Pair.value.singlet;
    const std::vector<Run> runs = runSectors(su4);
    CHECK_CLOSE(runs[1].level.e0, runs[2].level.e0, 1e-9);
    CHECK_CLOSE(runs[1].level.e1, runs[2].level.e1, 1e-8);
    CHECK(contains(runs[0].system.referenceStates.values, runs[1].level.e0,
                   1e-8));
  }
  // A=4 alpha (S,T) = (2,0) and (0,2) partners share the [31]/[211] spectra.
  {
    const gs::Fixture alpha = gs::readFixture(
        (root / "examples" / "force-sets" / "toy-bases" / "alpha.txt")
            .string());
    ResolvedForceSet su4 = committed;
    su4.w1Pair.value.triplet = su4.w1Pair.value.singlet;
    std::vector<double> e0, e1;
    for (const auto &st :
         {std::pair<int, int>{2, 0}, std::pair<int, int>{0, 2}}) {
      const gs::PerturbativeSectorSpec spec =
          makeSpec(su4, alpha, 4, st.first, st.second, 0);
      const gs::PerturbativeLevel lv = gs::perturbSector(spec);
      e0.push_back(lv.e0);
      e1.push_back(lv.e1);
    }
    CHECK(spread(e0) <= 1e-9 * std::max(1.0, std::fabs(e0[0])));
    CHECK(spread(e1) <= 1e-8 * std::max(1.0, std::fabs(e1[0])));
  }
}

void checkManyBodyKernels(const fs::path &root) {
  const gs::Fixture fx = gs::readFixture(
      (root / "examples" / "force-sets" / "toy-bases" / "triton.txt").string());
  const ResolvedForceSet fs = loadSet(root, "set0");
  const gs::PerturbativeSectorSpec spec = makeSpec(fs, fx, 3, 1, 1, 0);
  std::vector<gs::ForceTerm> terms;
  for (const gs::SectorOperatorGroup &group : spec.w1)
    for (const gs::ForceTerm &term : group.manyBodyTerms)
      terms.push_back(term);
  CHECK(!terms.empty());
  const int dim = gs::spinIsospinSpace(3, spec.twoS, spec.twoT).dim;
  const int n = spec.basis0.shapes * dim;
  for (const gs::ForceTerm &term : terms) {
    const std::vector<double> matrix = gs::explicitSectorManyBodyOperator(
        3, spec.basis0, {term}, spec.force.rangeFm, spec.twoS, spec.twoT, 0);
    CHECK((int)matrix.size() == n * n);
    CHECK(isSymmetric(matrix, n, 1e-10));
    const double scale = std::max(1.0, maxAbs(matrix));
    if (term.strengthMev != 0.0) {
      std::vector<double> kernel = matrix;
      for (double &value : kernel)
        value /= term.strengthMev;
      const gs::RetainedEigenSystem eig = gs::retainedEigenSystem(kernel, n);
      const double minValue =
          *std::min_element(eig.values.begin(), eig.values.end());
      const double eigScale = std::max(
          1.0, *std::max_element(eig.values.begin(), eig.values.end()));
      CHECK(minValue >= -1e-8 * eigScale);
    }
    gs::ForceTerm zero = term;
    zero.strengthMev = 0.0;
    const std::vector<double> zeroMatrix = gs::explicitSectorManyBodyOperator(
        3, spec.basis0, {zero}, spec.force.rangeFm, spec.twoS, spec.twoT, 0);
    CHECK(maxAbs(zeroMatrix) <= 1e-14 * scale);
  }
}

gs::PerturbativeLevel trapCase(const fs::path &root, int A) {
  const gs::NNTable contact = gs::readNNTable(
      (root / "examples" / "force-sets" / "tables" / "contact.txt").string());
  auto tablePtr = std::make_shared<gs::NNTable>(contact);
  ResolvedForceSet fs;
  fs.set = ForceSet::Set0;
  fs.h0Model = H0Model::Su4Common;
  fs.parameterSet = "invariant-trap";
  fs.noW1ThreeNf = true;
  fs.noW1FourNf = true;
  fs.h0Pair = {"h0-pair", PairStrength{0.0, 0.0, 2.0, 2.0}, "none", "invariant",
               PairScatteringTargets{}};
  fs.w1Pair = {"pair-w1", PairStrength{0.0, 0.0, 1.7, 1.7}, "separable",
               "invariant", PairScatteringTargets{}};
  fs.contacts.push_back({"c1s0-w1", ContactChannel::OneS0, 0.0, tablePtr,
                         "gaussian2:Lambda=600MeV", "invariant"});
  fs.contacts.push_back({"c3s1-w1", ContactChannel::ThreeS1, 0.0, tablePtr,
                         "gaussian2:Lambda=600MeV", "invariant"});
  const double h0 = 12.0;
  const double R = 2.0;
  const gs::PhysConst pc;
  const int d = A - 1;
  gs::Basis basis;
  basis.particles = A;
  basis.dim = d;
  basis.shapes = 1;
  basis.widths.assign((size_t)d * d, 0.0);
  for (int a = 0; a < d; ++a)
    basis.widths[(size_t)a * d + a] = R * R * h0 / pc.K();
  basis.directions.assign((size_t)d, 0.0);
  basis.directions[0] = 1.0;
  gs::PerturbativeSectorSpec base;
  base.particles = A;
  base.basis0 = basis;
  base.basis2 = basis;
  base.force = gs::makeInteraction("spin-local", R, 0.0, 0.0, true, true, true);
  base.twoS = A == 3 ? 1 : 0;
  base.twoT = A == 3 ? 1 : 0;
  base.h0Mev = h0;
  base.overlapTolerance = 1e-8;
  base.physConst = pc;
  QuantumContext ctx;
  ctx.particles = A;
  ctx.orbitalL = 0;
  const gs::PerturbativeSectorSpec spec = adaptForceSet(fs, ctx, base);
  const gs::PerturbativeSystem sys = gs::buildPerturbativeSystem(spec);
  const gs::PerturbativeLevel lv = gs::solvePerturbativeSystem(sys);
  CHECK(sys.referenceStates.rank == 1);
  CHECK_CLOSE(lv.e0, 1.5 * d * h0, 1e-9);
  const double radius = std::sqrt(1.5 * d * pc.K() / (A * h0));
  CHECK_CLOSE(lv.matterRadius.r, radius, 1e-8);
  CHECK(lv.pointProtonRadius.has_value());
  if (lv.pointProtonRadius)
    CHECK_CLOSE(lv.pointProtonRadius->r, radius, 1e-8);
  CHECK(std::fabs(lv.e1) <= 1e-12 * std::max(1.0, std::fabs(lv.e0)));
  CHECK(std::fabs(lv.e2) <= 1e-12 * std::max(1.0, std::fabs(lv.e0)));
  return lv;
}

// R182: independent M_T check. Build the proton projector directly in the
// |T, M_T> space (twoMS = S, twoMT = M) with the 8-argument explicit-sector
// builder and contract it with the reference retained vector (the
// reference coefficients are M-independent for isospin-scalar forces). No
// highest-weight linear combination is used.
double directPointProtonRadiusSquared(const gs::PerturbativeSectorSpec &spec,
                                      const std::vector<double> &z, int twoMT) {
  const gs::ExplicitSectorMatrices m =
      gs::buildExplicitSectorMatrices(spec.particles, spec.basis0, spec.twoS,
                                      spec.twoT, 0, spec.twoS, twoMT, true);
  const gs::CanonicalResult can = gs::canonicalize(
      m.overlap, {m.protonProjector}, spec.overlapTolerance, 0.0);
  const int n = (int)z.size();
  CHECK(can.map.rank == n);
  if (can.map.rank != n)
    return -1.0;
  const std::vector<double> &P = can.operators[0];
  double p0 = 0.0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      p0 += z[(size_t)i] * P[(size_t)i * n + j] * z[(size_t)j];
  const int protons = (spec.particles + twoMT) / 2;
  if (protons < 1)
    return -1.0;
  const double r2 = spec.force.rangeFm * spec.force.rangeFm;
  return r2 * p0 / (double)protons;
}

void checkMT(const fs::path &root) {
  const gs::Fixture fx = gs::readFixture(
      (root / "examples" / "force-sets" / "toy-bases" / "triton.txt").string());
  const ResolvedForceSet fs = loadSet(root, "set0");
  auto run = [&](std::optional<int> mt) {
    const gs::PerturbativeSectorSpec spec = makeSpec(fs, fx, 3, 1, 1, 0, mt);
    return gs::solvePerturbativeSystem(gs::buildPerturbativeSystem(spec));
  };
  const gs::PerturbativeLevel base = run(std::nullopt);
  const gs::PerturbativeLevel triton = run(-1);
  const gs::PerturbativeLevel helion = run(1);
  CHECK(base.pointProtonRadius.has_value());
  CHECK(triton.pointProtonRadius.has_value());
  CHECK(helion.pointProtonRadius.has_value());
  if (!base.pointProtonRadius || !triton.pointProtonRadius ||
      !helion.pointProtonRadius)
    return;
  // Unset keeps the legacy triton (M_T = -1/2) insertion.
  CHECK_CLOSE(triton.e0, base.e0, 1e-10);
  CHECK_CLOSE(triton.e1, base.e1, 1e-10);
  CHECK_CLOSE(triton.e2, base.e2, 1e-10);
  CHECK_CLOSE(triton.matterRadius.r, base.matterRadius.r, 1e-10);
  CHECK_CLOSE(triton.matterRadius.delta, base.matterRadius.delta, 1e-10);
  CHECK_CLOSE(triton.pointProtonRadius->r, base.pointProtonRadius->r, 1e-9);
  CHECK_CLOSE(triton.pointProtonRadius->delta, base.pointProtonRadius->delta,
              1e-9);
  // Helion shares the spatial state and differs only in Z/N.
  CHECK_CLOSE(helion.e0, base.e0, 1e-9);
  CHECK_CLOSE(helion.e1, base.e1, 1e-9);
  CHECK_CLOSE(helion.e2, base.e2, 1e-9);
  CHECK_CLOSE(helion.matterRadius.r, base.matterRadius.r, 1e-9);
  const double rm = base.matterRadius.r;
  const double rpH = base.pointProtonRadius->r;
  const double rpHe = helion.pointProtonRadius->r;
  CHECK_CLOSE(rpHe * rpHe, 0.5 * (3.0 * rm * rm - rpH * rpH), 1e-7);
  const double dRm = base.matterRadius.delta;
  const double drH = base.pointProtonRadius->delta;
  const double drHe = helion.pointProtonRadius->delta;
  CHECK_CLOSE(2.0 * rpHe * drHe, 3.0 * rm * dRm - rpH * drH, 1e-7);
  CHECK(base.chargeRadius.has_value() && helion.chargeRadius.has_value());
  if (base.chargeRadius && helion.chargeRadius)
    CHECK(std::fabs(helion.chargeRadius->r - base.chargeRadius->r) > 1e-3);
  // R182: direct evaluation in the |T, M_T> space without the highest-weight
  // combination. Highest weight (twoMT = +twoT) is the space of the
  // reference map itself: helion M_T = +1/2 checks the Z = 2 normalization.
  // Intermediate M_T uses spin-isospin irreps with multiplicity one per
  // (M_S, M_T) so the retained reference vector is shared across M_T:
  // A=3 (S,T) = (3/2,3/2) (twoT = 3, twoMT = 1) and A=4 (S,T) = (0,1)
  // (twoT = 2, twoMT = 0).
  {
    const gs::PerturbativeSectorSpec specHe = makeSpec(fs, fx, 3, 1, 1, 0, 1);
    const gs::PerturbativeSystem sysHe = gs::buildPerturbativeSystem(specHe);
    const gs::PerturbativeLevel lvHe = gs::solvePerturbativeSystem(sysHe);
    CHECK(lvHe.pointProtonRadius.has_value());
    if (lvHe.pointProtonRadius) {
      const double r2 = directPointProtonRadiusSquared(
          specHe, sysHe.referenceStates.vectors[0], 1);
      CHECK(r2 > 0.0);
      if (r2 > 0.0)
        CHECK_CLOSE(std::sqrt(r2), lvHe.pointProtonRadius->r, 1e-7);
    }
  }
  for (int mt : {1, -1}) {
    const gs::PerturbativeSectorSpec spec = makeSpec(fs, fx, 3, 3, 3, 0, mt);
    const gs::PerturbativeSystem sys = gs::buildPerturbativeSystem(spec);
    const gs::PerturbativeLevel lv = gs::solvePerturbativeSystem(sys);
    CHECK(lv.pointProtonRadius.has_value());
    if (!lv.pointProtonRadius)
      continue;
    const double r2 = directPointProtonRadiusSquared(
        spec, sys.referenceStates.vectors[0], mt);
    CHECK(r2 > 0.0);
    if (r2 > 0.0) {
      CHECK_CLOSE(std::sqrt(r2), lv.pointProtonRadius->r, 1e-7);
      std::printf("  A=3 T=3/2 twoMT=%d direct rpp %.9f combo %.9f\n", mt,
                  std::sqrt(r2), lv.pointProtonRadius->r);
    }
  }
  {
    const gs::Fixture alpha = gs::readFixture(
        (root / "examples" / "force-sets" / "toy-bases" / "alpha.txt")
            .string());
    const gs::PerturbativeSectorSpec spec = makeSpec(fs, alpha, 4, 0, 2, 0, 0);
    const gs::PerturbativeSystem sys = gs::buildPerturbativeSystem(spec);
    const gs::PerturbativeLevel lv = gs::solvePerturbativeSystem(sys);
    CHECK(lv.pointProtonRadius.has_value());
    if (lv.pointProtonRadius) {
      const double r2Direct = directPointProtonRadiusSquared(
          spec, sys.referenceStates.vectors[0], 0);
      CHECK(r2Direct > 0.0);
      if (r2Direct > 0.0) {
        CHECK_CLOSE(std::sqrt(r2Direct), lv.pointProtonRadius->r, 1e-7);
        std::printf("  A=4 T=1 twoMT=0 direct rpp %.9f combo %.9f\n",
                    std::sqrt(r2Direct), lv.pointProtonRadius->r);
      }
      CHECK_CLOSE(lv.pointProtonRadius->r, lv.matterRadius.r, 1e-7);
    }
  }
  // Export carries the twoMT context.
  const gs::PerturbativeSectorSpec heSpec = makeSpec(fs, fx, 3, 1, 1, 0, 1);
  const gs::PerturbativeSystem heSystem = gs::buildPerturbativeSystem(heSpec);
  const gs::PerturbativeLevel heLv = gs::solvePerturbativeSystem(heSystem);
  const double r2 = heSpec.force.rangeFm * heSpec.force.rangeFm;
  gs::Basis physical = heSpec.basis0;
  for (double &width : physical.widths)
    width /= r2;
  StateExport exported = perturbativeReferenceExport(heSystem, &heLv, 0);
  exported.basis = physical;
  exported.context.particles = 3;
  exported.context.orbitalL = 0;
  exported.twoS = 1;
  exported.twoT = 1;
  exported.twoJ = 1;
  exported.parity = 1;
  exported.permutationConvention = "perturbative-reference";
  exported.spinIsospinConvention = "spin-local";
  const std::string text = stateExportText(exported);
  CHECK(text.find("twoMT 1\n") != std::string::npos);
  CHECK(stateExportText(parseStateExportText(text)) == text);
  // A=4 T=0 explicit twoMT=0 matches the legacy r_pp = r_m path.
  {
    const gs::Fixture alpha = gs::readFixture(
        (root / "examples" / "force-sets" / "toy-bases" / "alpha.txt")
            .string());
    const gs::PerturbativeSectorSpec legacy = makeSpec(fs, alpha, 4, 0, 0, 0);
    const gs::PerturbativeSectorSpec explicitMt =
        makeSpec(fs, alpha, 4, 0, 0, 0, 0);
    CHECK(explicitMt.twoMT.has_value() && *explicitMt.twoMT == 0);
    const gs::PerturbativeLevel lvLegacy = gs::perturbSector(legacy);
    const gs::PerturbativeLevel lvMt = gs::perturbSector(explicitMt);
    CHECK_CLOSE(lvMt.e0, lvLegacy.e0, 1e-10);
    CHECK_CLOSE(lvMt.e1, lvLegacy.e1, 1e-10);
    CHECK(lvMt.pointProtonRadius.has_value());
    if (lvMt.pointProtonRadius)
      CHECK_CLOSE(lvMt.pointProtonRadius->r, lvMt.matterRadius.r, 1e-9);
  }
  // Invalid magnetic labels / sectors are rejected.
  expectThrow([&] { (void)makeSpec(fs, fx, 3, 1, 1, 0, 0); }, "twoMT");
  expectThrow([&] { (void)run(3); }, "twoMT");
  gs::PerturbativeSectorSpec cluster = makeSpec(fs, fx, 3, 1, 1, 0);
  cluster.twoMT = 1;
  cluster.particles = 5;
  expectThrow([&] { (void)gs::buildPerturbativeSystem(cluster); }, "twoMT");
}

// R189: H0/W1/W2 stop levels. H0 stops at the reference (E1 = E2 = 0,
// no W1 source evaluation or response solve, zero delta radii); W1 keeps
// E1, psi1 and the first-order radius corrections with E2 = 0; W2 is the
// full default.
void checkPerturbationStops(const fs::path &root) {
  auto solveSpec = [](gs::PerturbativeSectorSpec spec) {
    return gs::solvePerturbativeSystem(gs::buildPerturbativeSystem(spec));
  };
  const gs::Fixture tri = gs::readFixture(
      (root / "examples" / "force-sets" / "toy-bases" / "triton.txt").string());
  const ResolvedForceSet fs = loadSet(root, "set0");
  const gs::PerturbativeSectorSpec base = makeSpec(fs, tri, 3, 1, 1, 0);
  const gs::PerturbativeLevel full = solveSpec(base);
  gs::PerturbativeSectorSpec w1Spec = base;
  w1Spec.stop = gs::PerturbationStop::W1;
  gs::PerturbativeSectorSpec h0Spec = base;
  h0Spec.stop = gs::PerturbationStop::H0;
  const gs::PerturbativeLevel w1 = solveSpec(w1Spec);
  const gs::PerturbativeLevel h0 = solveSpec(h0Spec);
  // H0 stop: reference only.
  CHECK_CLOSE(h0.e0, full.e0, 1e-12);
  CHECK(h0.e1 == 0.0 && h0.e2 == 0.0);
  CHECK(h0.e2Direct == 0.0 && h0.e2Iter == 0.0);
  CHECK_CLOSE(h0.cumulative, h0.e0, 1e-12);
  CHECK(h0.responseDimension == 0);
  CHECK(h0.sourceNames.empty() && h0.sourceSplit.empty());
  CHECK(!h0.hasW2);
  CHECK(h0.w2SourceNames.empty() && h0.w2DirectSplit.empty());
  CHECK(!h0.pt.psi1.empty() && maxAbs(h0.pt.psi1) == 0.0);
  CHECK_CLOSE(h0.matterRadius.r, full.matterRadius.r, 1e-12);
  CHECK(h0.matterRadius.delta == 0.0);
  CHECK(h0.pointProtonRadius && full.pointProtonRadius);
  if (h0.pointProtonRadius && full.pointProtonRadius) {
    CHECK_CLOSE(h0.pointProtonRadius->r, full.pointProtonRadius->r, 1e-12);
    CHECK(h0.pointProtonRadius->delta == 0.0);
  }
  CHECK(h0.chargeRadius && full.chargeRadius);
  if (h0.chargeRadius && full.chargeRadius) {
    CHECK_CLOSE(h0.chargeRadius->r, full.chargeRadius->r, 1e-12);
    CHECK(h0.chargeRadius->delta == 0.0);
  }
  // W1 stop: first-order correction kept, second-order terms zero.
  CHECK_CLOSE(w1.e0, full.e0, 1e-12);
  CHECK_CLOSE(w1.e1, full.e1, 1e-12);
  CHECK(w1.e2Direct == 0.0 && w1.e2Iter == 0.0 && w1.e2 == 0.0);
  CHECK_CLOSE(w1.cumulative, w1.e0 + w1.e1, 1e-12);
  CHECK(w1.responseDimension == full.responseDimension);
  CHECK(w1.sourceNames == full.sourceNames && !w1.sourceNames.empty());
  CHECK(maxAbs(w1.sourceSplit) == 0.0);
  CHECK(!w1.hasW2);
  CHECK(w1.w2SourceNames.empty() && w1.w2DirectSplit.empty());
  CHECK(w1.pt.psi1 == full.pt.psi1);
  CHECK_CLOSE(w1.matterRadius.r, full.matterRadius.r, 1e-12);
  CHECK_CLOSE(w1.matterRadius.delta, full.matterRadius.delta, 1e-12);
  CHECK(w1.pointProtonRadius && full.pointProtonRadius);
  if (w1.pointProtonRadius && full.pointProtonRadius) {
    CHECK_CLOSE(w1.pointProtonRadius->delta, full.pointProtonRadius->delta,
                1e-12);
  }
  CHECK(w1.chargeRadius && full.chargeRadius);
  if (w1.chargeRadius && full.chargeRadius) {
    CHECK_CLOSE(w1.chargeRadius->delta, full.chargeRadius->delta, 1e-12);
  }
  // W1 stop agrees between dense and CG solvers.
  gs::PerturbativeSectorSpec cgW1 = w1Spec;
  cgW1.ptOptions.solver = gs::PerturbationSolver::ConjugateGradient;
  const gs::PerturbativeLevel cg = solveSpec(cgW1);
  CHECK_CLOSE(cg.e1, w1.e1, 1e-8);
  CHECK(cg.e2 == 0.0);
  CHECK_CLOSE(cg.matterRadius.delta, w1.matterRadius.delta, 1e-7);
  // A=4 alpha H0 stop: reference radii with zero delta.
  {
    const gs::Fixture alpha = gs::readFixture(
        (root / "examples" / "force-sets" / "toy-bases" / "alpha.txt")
            .string());
    const gs::PerturbativeSectorSpec baseA = makeSpec(fs, alpha, 4, 0, 0, 0);
    const gs::PerturbativeLevel fullA = solveSpec(baseA);
    gs::PerturbativeSectorSpec h0A = baseA;
    h0A.stop = gs::PerturbationStop::H0;
    const gs::PerturbativeLevel lv = solveSpec(h0A);
    CHECK_CLOSE(lv.e0, fullA.e0, 1e-12);
    CHECK(lv.e1 == 0.0 && lv.e2 == 0.0 && lv.responseDimension == 0);
    CHECK_CLOSE(lv.matterRadius.r, fullA.matterRadius.r, 1e-12);
    CHECK(lv.matterRadius.delta == 0.0);
    CHECK(lv.pointProtonRadius && lv.pointProtonRadius->delta == 0.0);
  }
  // A=5 cluster H0 stop goes through the cluster builder.
  {
    const gs::Fixture na = gs::readFixture(
        (root / "examples" / "force-sets" / "toy-bases" / "nalpha.txt")
            .string());
    const gs::PerturbativeSectorSpec baseA = makeSpec(fs, na, 5, 0, 0, 1);
    const gs::PerturbativeLevel fullA = solveSpec(baseA);
    gs::PerturbativeSectorSpec h0A = baseA;
    h0A.stop = gs::PerturbationStop::H0;
    const gs::PerturbativeLevel lv = solveSpec(h0A);
    CHECK_CLOSE(lv.e0, fullA.e0, 1e-12);
    CHECK(lv.e1 == 0.0 && lv.e2 == 0.0 && lv.responseDimension == 0);
    CHECK_CLOSE(lv.matterRadius.r, fullA.matterRadius.r, 1e-12);
    CHECK(lv.matterRadius.delta == 0.0);
  }
}

} // namespace

int main() {
  const fs::path root = fs::path(CGV2_SOURCE_DIR);
  const std::vector<FixtureCase> cases = {
      {"set0", 3, 0}, {"set2", 4, 0}, {"set0", 5, 1}};
  int overlapChecks = 0;
  for (const FixtureCase &c : cases) {
    const Run run = runCase(root, c);
    checkSpaceAndPerturbation(run);
    checkOverlapIdentity(run, overlapChecks);
    if (c.A == 3 || c.A == 4)
      checkExportConsistency(run);
    std::printf("  invariant case %s A=%d: E0 %.9f E1 %.9f E2 %.9f\n", c.set,
                c.A, run.level.e0, run.level.e1, run.level.e2);
  }
  CHECK(overlapChecks == 3);
  checkScaling(root, {"set0", 3, 0});
  checkScaling(root, {"set2", 4, 0});
  checkSymmetry(root);
  checkManyBodyKernels(root);
  checkMT(root);
  checkPerturbationStops(root);
  trapCase(root, 3);
  trapCase(root, 4);
  if (failures == 0)
    std::printf("TestCgv2Invariants: ok (0 failures)\n");
  else
    std::printf("TestCgv2Invariants: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
