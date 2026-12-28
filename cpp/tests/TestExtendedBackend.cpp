// R294: minimal compile/link and runtime smoke test for the opt-in extended
// backend. Extended-only builds must have a tested configuration even when
// the legacy CLI is disabled.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <vector>

#include <memory>

#include "gausscode/Basis.h"
#include "gausscode/BasisGen.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Interaction.h"
#include "gausscode/Momentum.h"
#include "gausscode/PhysConst.h"
#include "gausscode/ResponseSvm.h"
#include "gausscode/Solver.h"
#include "gausscode/Svm.h"
#include "gausscode/extended/TableForce.h"
#include "gausscode/extended/TableSolver.h"

using namespace gausscode;

int main() {
  const PhysConst pc;
  const Interaction sep = defaultInteraction("separable");
  const Basis all = compactBasis(3, 6, 513, sep, pc);
  Basis init;
  init.particles = all.particles;
  init.dim = all.dim;
  init.shapes = 4;
  init.widths.assign(all.widths.begin(), all.widths.begin() + 4 * 4);
  init.directions.assign(all.directions.begin(),
                         all.directions.begin() + 4 * 2);
  Basis pool;
  pool.particles = all.particles;
  pool.dim = all.dim;
  pool.shapes = 2;
  pool.widths.assign(all.widths.begin() + 4 * 4, all.widths.begin() + 6 * 4);
  pool.directions.assign(all.directions.begin() + 4 * 2,
                         all.directions.begin() + 6 * 2);
  CHECK(concatBasis(init, pool).shapes == 6);

  SvmBasisGenerator gen = [pool](int batch, uint64_t) {
    return batch == 0 ? pool : Basis{};
  };
  SvmOptions options;
  options.maxShapes = 6;
  options.batchSize = 2;
  options.maxBatches = 1;
  options.energyTolerance = 1e-10;
  options.overlapTolerance = 1e-8;
  const SvmResult result = referenceSvm(3, sep, init, gen, options);
  CHECK(result.basis.shapes >= init.shapes && result.basis.shapes <= 6);
  CHECK(std::isfinite(result.initialEnergy) &&
        std::isfinite(result.finalEnergy));
  CHECK(result.finalEnergy <= result.initialEnergy + 1e-8);
  CHECK(!svmStatusName(result.status).empty());

  // Response-view smoke: split the two retained states around the ground
  // state, with a unit excitation and unit source projection.
  RetainedSpace space;
  space.dim = 2;
  space.blockCount = 1;
  space.offsets = {0, 2};
  space.labels = {"smoke"};
  space.h0 = {0.0, 0.0, 0.0, 1.0};
  const std::vector<double> reference = {1.0, 0.0};
  const std::vector<PerturbationSource> sources = {{"w1", {0.0, 1.0}}};
  const ResponseSvmView view{&space, &reference, &sources, 1, 1e-10};
  const ResponseSvmResult selection = selectResponseSvm(view);
  CHECK(selection.accepted == 1 && selection.responseKets == 1);
  CHECK(selection.finalE2Iter <= -1.0 + 1e-12);

  // R296b: TableForce handle, digest provenance and SolveExtras table seam.
  {
    NNTable t;
    t.p = {0.5};
    t.w = {0.25};
    t.s1s0 = {-1.0};
    t.s3s1 = {-2.0};
    const auto sp = std::make_shared<NNTable>(t);
    const TableForce tf = makeTableForce(sp, "memory");
    CHECK(!tf.contentDigest.empty());
    CHECK(&resolvedTable(tf) == sp.get());
    CHECK(tf.contentDigest ==
          makeTableForce(std::make_shared<NNTable>(t), "other").contentDigest);
    Basis b;
    b.particles = 2;
    b.dim = 1;
    b.shapes = 1;
    b.widths = {0.5};
    b.directions = {1.0};
    const std::vector<double> extra = su4TablePotential(2, b, t);
    const std::vector<double> direct =
        momentumPairOperator(2, b, t, NNBlock::S3S1);
    CHECK(extra.size() == direct.size());
    for (size_t k = 0; k < std::min(extra.size(), direct.size()); ++k)
      CHECK_CLOSE(extra[k], direct[k], 1e-12);
    SolveExtras sx;
    sx.extraPotentials[0] = &extra;
    const SolveResult plain =
        solveNucleus(2, {0.0}, sep, b, 1, 1e-8, "0", 0.0, nullptr, nullptr,
                     nullptr, EigenOptions{}, nullptr, pc);
    const SolveResult withExtra =
        solveNucleus(2, {0.0}, sep, b, 1, 1e-8, "0", 0.0, nullptr, nullptr,
                     nullptr, EigenOptions{}, nullptr, pc, sx);
    CHECK(std::fabs(withExtra.levels.at(0).energyMev -
                    plain.levels.at(0).energyMev) > 1e-8);
  }

  // Spin-local cluster SVM table input flows through SvmOptions::tableForce
  // into the cluster reference solve.
  {
    NNTable t;
    t.p = {0.4, 0.8};
    t.w = {0.2, 0.15};
    t.s1s0 = {-1.0, -0.2, -0.2, -0.8};
    t.s3s1 = {-2.0, -0.4, -0.4, -1.5};
    const auto tp = std::make_shared<NNTable>(t);
    Basis b5;
    b5.particles = 5;
    b5.dim = 4;
    b5.shapes = 1;
    b5.widths.assign(16, 0.0);
    for (int a = 0; a < 4; ++a)
      b5.widths[(size_t)a * 4 + a] = 1.0 + 0.1 * a;
    b5.directions = {1.0, 0.0, 0.0, 0.0};
    const Interaction spin =
        makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
    SvmOptions opt;
    opt.maxShapes = 1;
    opt.trapMev = 20.0;
    opt.overlapTolerance = 1e-8;
    opt.physConst = pc;
    opt.tableForce = std::make_shared<TableForce>(makeTableForce(tp, "mem"));
    SvmBasisGenerator empty = [](int, uint64_t) { return Basis{}; };
    const SvmResult res = explicitReferenceSvm(5, spin, b5, empty, 0, 0, opt);
    const std::vector<double> extra = clusterTablePotential(5, b5, t, 0);
    SolveExtras sx;
    sx.extraPotentials[0] = &extra;
    const ExplicitSectorStates st = clusterSpinReferenceStates(
        5, b5, spin, 0, opt.trapMev, opt.overlapTolerance, 0.0, pc, sx);
    CHECK_CLOSE(res.initialEnergy, st.values.at(0), 1e-10);
  }
  return gausscode_test::finish("TestExtendedBackend");
}
