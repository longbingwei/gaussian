// P8a-2 reference-state SVM gates: candidate rows against the full spatial
// kernel, exact generalized-eigenvalue scoring on SU(4) A=2..4, nested
// acceptance/monotonicity, dependent/residual rejection, status reporting
// and deterministic checkpoint/restart.
#include "TestHarness.h"
#include "TestSections.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <unistd.h>

#include "gausscode/BasisGen.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/EftOperators.h"
#include "gausscode/Fixture.h"
#include "gausscode/Momentum.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/PhysConst.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/Solver.h"
#include "gausscode/Svm.h"
#include "gausscode/SvmSpec.h"
#include "gausscode/TablePotential.h"
#include "gausscode/extended/TableForce.h"

#include "gausscode/extended/ExplicitSpinTable.h"
using namespace gausscode;
namespace fs = std::filesystem;

namespace {

Basis rangeBasis(const Basis &src, int first, int count) {
  Basis out;
  out.particles = src.particles;
  out.dim = src.dim;
  out.shapes = 0;
  const int d = src.dim;
  for (int k = 0; k < count && first + k < src.shapes; ++k) {
    const int idx = first + k;
    out.widths.insert(out.widths.end(),
                      src.widths.begin() + (size_t)idx * d * d,
                      src.widths.begin() + (size_t)(idx + 1) * d * d);
    out.directions.insert(out.directions.end(),
                          src.directions.begin() + (size_t)idx * d,
                          src.directions.begin() + (size_t)(idx + 1) * d);
    ++out.shapes;
  }
  return out;
}

double directEnergy(int A, const Interaction &force, const Basis &basis,
                    const PhysConst &pc, const SolveExtras &extras = {}) {
  return solveNucleus(A, {0.0}, force, basis, 1, 1e-8, "0", 0.0, nullptr,
                      nullptr, nullptr, EigenOptions{}, nullptr, pc, extras)
      .levels[0]
      .energyMev;
}

} // namespace

int main(int argc, char **argv) {
  const std::vector<std::string> sections = {
      "core",           "reference",   "cluster_spin", "cluster_l2",
      "cluster_stageb", "cluster_sep", "table",        "cli",
      "cli_cluster",    "l1"};
  const gausscode_test::SectionSelection selection =
      gausscode_test::parseSectionSelection(argc, argv, sections);
  if (!selection.valid) {
    std::fprintf(stderr, "TestSvm: %s\n", selection.error.c_str());
    return 2;
  }
  if (selection.list) {
    gausscode_test::printSections(sections);
    return 0;
  }
  const PhysConst pc;
  const Interaction sep = defaultInteraction("separable");
  // 1. Candidate rows agree with the full union spatial matrices.
  gausscode_test::runSelectedSection(selection, "core", [&]() {
    const Basis all = compactBasis(3, 15, 513, sep, pc);
    const Basis accepted = rangeBasis(all, 0, 9);
    const Basis candidates = rangeBasis(all, 9, 6);
    const Basis unionBasis = concatBasis(accepted, candidates);
    CHECK(unionBasis.shapes == 15 && unionBasis.widths.size() == 15 * 4 &&
          unionBasis.directions.size() == 15 * 2);
    const SpatialCandidateRows rows =
        spatialCandidateRows(3, accepted, candidates, sep, 0.0, pc);
    const Slots slots = spatialMatrices(3, unionBasis, sep, true, nullptr);
    const PrimitiveOperators ops = spatialOperators(slots, sep, 0, pc);
    double worstN = 0.0, worstH = 0.0;
    for (int c = 0; c < 6; ++c) {
      const int row = 9 + c;
      for (int a = 0; a < 9; ++a) {
        worstN = std::max(worstN, std::fabs(rows.overlap[(size_t)c * 9 + a] -
                                            ops.norm[(size_t)row * 15 + a]));
        worstH =
            std::max(worstH, std::fabs(rows.hamiltonian[(size_t)c * 9 + a] -
                                       (ops.kinetic[(size_t)row * 15 + a] +
                                        ops.potential[(size_t)row * 15 + a])));
      }
      CHECK_CLOSE(rows.overlapSelf[(size_t)c], ops.norm[(size_t)row * 15 + row],
                  1e-14);
      CHECK_CLOSE(rows.hamiltonianSelf[(size_t)c],
                  ops.kinetic[(size_t)row * 15 + row] +
                      ops.potential[(size_t)row * 15 + row],
                  1e-14);
    }
    CHECK(worstN < 1e-14 && worstH < 1e-14);
    std::printf("  candidate rows vs full union: max diffs %.1e / %.1e\n",
                worstN, worstH);
  });
  // 2. Full-pool SVM reaches the fixed-basis Ritz energy on A=3 and A=4.
  gausscode_test::runSelectedSection(selection, "core", [&]() {
    for (int A : {3, 4}) {
      const Basis all = compactBasis(A, 12, A == 3 ? 513 : 817, sep, pc);
      const Basis initial = rangeBasis(all, 0, 9);
      const Basis pool = rangeBasis(all, 9, 3);
      SvmBasisGenerator gen = [pool](int batch, uint64_t) {
        if (batch == 0)
          return pool;
        return Basis{};
      };
      SvmOptions opt;
      opt.maxShapes = 12;
      opt.energyTolerance = 1e-10;
      opt.overlapTolerance = 1e-8;
      opt.stagnationWindow = 1;
      const SvmResult res = referenceSvm(A, sep, initial, gen, opt);
      const double full = directEnergy(A, sep, all, pc);
      const double own = directEnergy(A, sep, res.basis, pc);
      if (A == 3) {
        CHECK(res.basis.shapes == 12 && res.accepted == 3);
        CHECK(res.status == SvmStatus::BudgetExhausted);
        CHECK_CLOSE(res.finalEnergy, full,
                    1e-8 * std::max(1.0, std::fabs(full)));
      } else {
        // A=4 shape 12 triggers a relative-cutoff retained-direction drop;
        // the nested acceptance rule rejects it instead of losing the
        // previous span and reports Converged when the batch is exhausted.
        CHECK(res.basis.shapes == 11 && res.accepted == 2);
        CHECK(res.status == SvmStatus::Converged);
        CHECK(res.rejected >= 1);
      }
      CHECK_CLOSE(res.finalEnergy, own, 1e-10 * std::max(1.0, std::fabs(own)));
      CHECK(res.finalEnergy < res.initialEnergy);
      for (size_t k = 1; k < res.acceptedEnergies.size(); ++k)
        CHECK(res.acceptedEnergies[k] < res.acceptedEnergies[k - 1]);
      std::printf("  A=%d SVM: accepted %d, E %.9f -> %.9f (full %.9f, "
                  "own %.9f, rank %d)\n",
                  A, res.accepted, res.initialEnergy, res.finalEnergy, full,
                  own, res.map.rank);
    }
  });
  // 3. Partial budget, dependent candidate rejection and stagnation status.
  gausscode_test::runSelectedSection(selection, "core", [&]() {
    const Basis all = compactBasis(3, 15, 513, sep, pc);
    const Basis initial = rangeBasis(all, 0, 9);
    const Basis pool = rangeBasis(all, 9, 6);
    SvmBasisGenerator gen = [pool](int batch, uint64_t) {
      if (batch == 0)
        return pool;
      return Basis{};
    };
    SvmOptions opt;
    opt.maxShapes = 11;
    opt.energyTolerance = 1e-10;
    const SvmResult partial = referenceSvm(3, sep, initial, gen, opt);
    CHECK(partial.accepted == 2 && partial.basis.shapes == 11);
    CHECK(partial.status == SvmStatus::BudgetExhausted);
    CHECK(partial.finalEnergy < partial.initialEnergy);

    const Basis dupBatch = rangeBasis(initial, 0, 1);
    SvmBasisGenerator dup = [dupBatch](int, uint64_t) { return dupBatch; };
    SvmOptions optDup;
    optDup.maxShapes = 12;
    optDup.stagnationWindow = 2;
    const SvmResult rejected = referenceSvm(3, sep, initial, dup, optDup);
    CHECK(rejected.accepted == 0 && rejected.rejected >= 2);
    CHECK(rejected.basis.shapes == 9);
    CHECK(rejected.status == SvmStatus::Stagnated);
    CHECK(rejected.batches == 2);
    CHECK_CLOSE(rejected.finalEnergy, rejected.initialEnergy, 1e-14);
    std::printf("  partial accepted %d; dependency rejection batches %d "
                "(rejected %d)\n",
                partial.accepted, rejected.batches, rejected.rejected);
  });
  // 4. Determinism and checkpoint/restart parity.
  gausscode_test::runSelectedSection(selection, "core", [&]() {
    const Basis all = compactBasis(3, 15, 513, sep, pc);
    const Basis initial = rangeBasis(all, 0, 9);
    const Basis pool = rangeBasis(all, 9, 6);
    SvmBasisGenerator oneByOne = [pool](int batch, uint64_t) {
      if (batch < pool.shapes)
        return rangeBasis(pool, batch, 1);
      return Basis{};
    };
    const fs::path ck =
        fs::temp_directory_path() /
        ("gausscode_test_svm_" + std::to_string((long long)getpid()) + ".ckpt");
    fs::remove(ck);
    SvmOptions opt;
    opt.maxShapes = 15;
    opt.energyTolerance = 1e-10;
    opt.maxBatches = 3;
    opt.checkpointPath = ck.string();
    const SvmResult first = referenceSvm(3, sep, initial, oneByOne, opt);
    CHECK(first.basis.shapes == 12 && first.batches == 3);
    CHECK(fs::exists(ck));
    opt.maxBatches = 6;
    opt.resumeCheckpoint = true;
    const SvmResult resumed = referenceSvm(3, sep, initial, oneByOne, opt);
    // R51b: resume restores counters and accepted history, and rejects a
    // checkpoint whose run settings differ.
    CHECK(resumed.accepted == 5 && first.accepted == 3 && first.batches == 3);
    {
      SvmOptions bad = opt;
      bad.seed = 999;
      bool threw = false;
      try {
        referenceSvm(3, sep, initial, oneByOne, bad);
      } catch (const std::runtime_error &) {
        threw = true;
      }
      CHECK(threw);
    }
    opt.checkpointPath.clear();
    opt.resumeCheckpoint = false;
    const SvmResult uninterrupted =
        referenceSvm(3, sep, initial, oneByOne, opt);
    CHECK(resumed.basis.shapes == uninterrupted.basis.shapes);
    CHECK(resumed.basis.shapes > first.basis.shapes);
    CHECK(resumed.basis.widths == uninterrupted.basis.widths);
    CHECK_CLOSE(resumed.finalEnergy, uninterrupted.finalEnergy, 1e-12);
    CHECK(resumed.accepted == uninterrupted.accepted);
    CHECK(resumed.rejected == uninterrupted.rejected);
    CHECK(resumed.batches == uninterrupted.batches);
    CHECK(resumed.spanChanges == uninterrupted.spanChanges);
    CHECK(resumed.acceptedLabels == uninterrupted.acceptedLabels);
    CHECK(resumed.acceptedEnergies == uninterrupted.acceptedEnergies);
    CHECK(resumed.acceptedRadii == uninterrupted.acceptedRadii);
    CHECK(resumed.acceptedObjectives == uninterrupted.acceptedObjectives);
    CHECK_CLOSE(resumed.finalMatterRadius, uninterrupted.finalMatterRadius,
                1e-12);
    CHECK_CLOSE(resumed.finalObjective, uninterrupted.finalObjective, 1e-12);
    CHECK(resumed.status == uninterrupted.status);
    const SvmResult again = referenceSvm(3, sep, initial, oneByOne, opt);
    CHECK(again.basis.widths == uninterrupted.basis.widths &&
          again.finalEnergy == uninterrupted.finalEnergy);
    fs::remove(ck);
    std::printf("  checkpoint/restart: %d -> %d shapes, E %.9f (uninterrupted "
                "%.9f)\n",
                first.basis.shapes, resumed.basis.shapes, resumed.finalEnergy,
                uninterrupted.finalEnergy);
  });
  // 5. SU(4) many-body terms enter candidate rows and SVM evaluation.
  gausscode_test::runSelectedSection(selection, "core", [&]() {
    Interaction withTerm = sep;
    withTerm.terms.push_back({3, 1.0, -1.0});
    const Basis all = compactBasis(3, 12, 513, withTerm, pc);
    const Basis initial = rangeBasis(all, 0, 9);
    const Basis pool = rangeBasis(all, 9, 3);
    SvmBasisGenerator gen = [pool](int batch, uint64_t) {
      if (batch == 0)
        return pool;
      return Basis{};
    };
    SvmOptions opt;
    opt.maxShapes = 12;
    opt.energyTolerance = 1e-10;
    const SvmResult res = referenceSvm(3, withTerm, initial, gen, opt);
    const double full = directEnergy(3, withTerm, all, pc);
    CHECK_CLOSE(res.finalEnergy, full, 1e-8 * std::max(1.0, std::fabs(full)));
    std::printf("  many-body term SVM: E %.9f (full %.9f)\n", res.finalEnergy,
                full);
  });
  // 5b. Spin-local explicit-sector reference SVM (X/R widths).
  gausscode_test::runSelectedSection(selection, "reference", [&]() {
    const Interaction spin = defaultInteraction("spin-local");
    const Basis all = trialShapes(3, spin, 12, 38603, pc);
    const Basis initial = rangeBasis(all, 0, 9);
    const Basis pool = rangeBasis(all, 9, 3);
    SvmBasisGenerator gen = [pool](int batch, uint64_t) {
      if (batch == 0)
        return pool;
      return Basis{};
    };
    SvmOptions opt;
    opt.maxShapes = 12;
    opt.energyTolerance = 1e-8;
    opt.overlapTolerance = 1e-8;
    opt.physConst = pc;
    const SvmResult res =
        explicitReferenceSvm(3, spin, initial, gen, 1, 1, opt);
    const ExplicitSectorStates own =
        explicitSectorStates(3, res.basis, spin, 1, 1, 0.0, 1e-8, pc, 0);
    CHECK(res.accepted >= 1 && res.finalEnergy < res.initialEnergy);
    CHECK_CLOSE(res.finalEnergy, own.values[0],
                1e-10 * std::max(1.0, std::fabs(own.values[0])));
    SvmOptions badFloor = opt;
    badFloor.diagonalFloor = 1e9;
    bool threw = false;
    try {
      (void)explicitReferenceSvm(3, spin, initial, gen, 1, 1, badFloor);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    badFloor.diagonalFloor = -1.0;
    threw = false;
    try {
      (void)explicitReferenceSvm(3, spin, initial, gen, 1, 1, badFloor);
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    std::printf("  explicit spin-local SVM: accepted %d, E %.9f -> %.9f "
                "(%d shapes, rank %d)\n",
                res.accepted, res.initialEnergy, res.finalEnergy,
                res.basis.shapes, res.map.rank);
  });
  // 5b2. O30/C: A=5,6 spin-local cluster reference SVM (physical fm^-2
  // widths, trap included). The selected basis must match the direct
  // clusterSpinReferenceStates solve and the full solveNalpha/solveA6
  // energy on the same basis.
  gausscode_test::runSelectedSection(selection, "cluster_spin", [&]() {
    const Interaction spin = defaultInteraction("spin-local");
    for (int A : {5, 6}) {
      const Basis all = trialShapes(A, spin, 2, A == 5 ? 991 : 1669, pc);
      const Basis initial = rangeBasis(all, 0, 1);
      const Basis pool = rangeBasis(all, 1, 1);
      SvmBasisGenerator gen = [pool](int batch, uint64_t) {
        return batch == 0 ? pool : Basis{};
      };
      SvmOptions opt;
      opt.maxShapes = 2;
      opt.energyTolerance = 1e-10;
      opt.overlapTolerance = 1e-8;
      opt.trapMev = 20.0;
      opt.physConst = pc;
      const SvmResult res =
          explicitReferenceSvm(A, spin, initial, gen, 0, 0, opt);
      const double floor = A == 6 ? 1e-8 : 0.0;
      const ExplicitSectorStates own = clusterSpinReferenceStates(
          A, res.basis, spin, 0, 20.0, 1e-8, floor, pc);
      CHECK(res.accepted >= 1);
      CHECK_CLOSE(res.finalEnergy, own.values[0],
                  1e-10 * std::max(1.0, std::fabs(own.values[0])));
      const std::vector<double> traps = {20.0};
      const Basis alpha = compactBasis(4, 2, 817, spin, pc);
      if (A == 5) {
        const SolveResult sr =
            solveNalpha(traps, spin, res.basis, alpha, 1, 1e-8, "S", nullptr,
                        nullptr, EigenOptions{}, nullptr, pc);
        CHECK_CLOSE(res.finalEnergy, sr.levels[0].energyMev,
                    1e-8 * std::max(1.0, std::fabs(sr.levels[0].energyMev)));
      } else {
        const SolveResult sr = solveA6(traps, spin, res.basis, alpha, 1, 1e-8);
        CHECK_CLOSE(res.finalEnergy, sr.levels[0].energyMev,
                    1e-8 * std::max(1.0, std::fabs(sr.levels[0].energyMev)));
      }
      SvmOptions badFloor = opt;
      badFloor.diagonalFloor = 1e9;
      bool threw = false;
      try {
        (void)explicitReferenceSvm(A, spin, initial, gen, 0, 0, badFloor);
      } catch (const std::exception &) {
        threw = true;
      }
      CHECK(threw);
      std::printf("  A=%d cluster spin-local SVM: accepted %d E %.9f -> "
                  "%.9f (rank %d)\n",
                  A, res.accepted, res.initialEnergy, res.finalEnergy,
                  res.map.rank);
    }
    // A=5 P-channel (ell=1) spin-local SVM requires nonzero directions.
    {
      const Basis all = trialShapes(5, spin, 2, 1991, pc);
      Basis allDir = all;
      for (int s = 0; s < allDir.shapes; ++s)
        for (int k = 0; k < 4; ++k)
          allDir.directions[(size_t)s * 4 + k] = (k == (s % 4)) ? 1.0 : 0.25;
      const Basis initial = rangeBasis(allDir, 0, 1);
      const Basis pool = rangeBasis(allDir, 1, 1);
      SvmBasisGenerator gen = [pool](int batch, uint64_t) {
        return batch == 0 ? pool : Basis{};
      };
      SvmOptions opt;
      opt.maxShapes = 2;
      opt.energyTolerance = 1e-10;
      opt.overlapTolerance = 1e-8;
      opt.trapMev = 20.0;
      opt.ell = 1;
      opt.physConst = pc;
      const SvmResult res =
          explicitReferenceSvm(5, spin, initial, gen, 0, 0, opt);
      const ExplicitSectorStates own = clusterSpinReferenceStates(
          5, res.basis, spin, 1, 20.0, 1e-8, 0.0, pc);
      CHECK(res.accepted >= 1);
      CHECK_CLOSE(res.finalEnergy, own.values[0],
                  1e-10 * std::max(1.0, std::fabs(own.values[0])));
      std::printf("  A=5 cluster spin-local P SVM: accepted %d E %.9f -> "
                  "%.9f\n",
                  res.accepted, res.initialEnergy, res.finalEnergy);
    }
  });
  // 5b3. O30 R94: A=5,6 cluster quadratic L=2 / coupled SD reference SVM.
  gausscode_test::runSelectedSection(selection, "cluster_l2", [&]() {
    const Interaction spin = defaultInteraction("spin-local");
    for (int A : {5, 6}) {
      const Basis all = trialShapes(A, spin, 3, A == 5 ? 991 : 1669, pc);
      Basis init = rangeBasis(all, 0, 1);
      for (int k = 0; k < A - 1; ++k)
        init.directions[(size_t)k] = 0.17 * (k + 1);
      Basis pool = rangeBasis(all, 2, 1);
      pool.directions.assign((size_t)(A - 1), 0.0); // fallback directions
      for (const std::string &ch : {"D", "SD"}) {
        SvmOptions opt;
        opt.maxShapes = 2;
        opt.energyTolerance = 1e-10;
        opt.overlapTolerance = 1e-8;
        opt.trapMev = 20.0;
        opt.physConst = pc;
        opt.clusterChannel = ch;
        opt.l2Basis = init;
        SvmBasisGenerator gen = [pool](int batch, uint64_t) {
          return batch == 0 ? pool : Basis{};
        };
        const SvmResult res =
            explicitReferenceSvm(A, spin, init, gen, 0, 0, opt);
        SvmOptions badFloor = opt;
        badFloor.diagonalFloor = 1e9;
        bool threw = false;
        try {
          (void)explicitReferenceSvm(A, spin, init, gen, 0, 0, badFloor);
        } catch (const std::exception &) {
          threw = true;
        }
        CHECK(threw);
        const bool includeL0 = ch == "SD";
        const ExplicitSectorStates st0 = clusterOrbitalReferenceStates(
            A, init, init, spin, includeL0, 20.0, 1e-8, pc);
        const ExplicitSectorStates st1 = clusterOrbitalReferenceStates(
            A, res.basis, res.l2Basis, spin, includeL0, 20.0, 1e-8, pc);
        CHECK(res.accepted >= 1);
        CHECK(res.finalEnergy < res.initialEnergy);
        CHECK_CLOSE(res.initialEnergy, st0.values[0],
                    1e-10 * std::max(1.0, std::fabs(st0.values[0])));
        CHECK_CLOSE(res.finalEnergy, st1.values[0],
                    1e-10 * std::max(1.0, std::fabs(st1.values[0])));
        CHECK(res.basis.shapes == 2 && res.l2Basis.shapes == 2);
        for (int i = 0; i < res.l2Basis.shapes; ++i) {
          double n2 = 0.0;
          for (int k = 0; k < A - 1; ++k) {
            const double v = res.l2Basis.directions[(size_t)i * (A - 1) + k];
            n2 += v * v;
          }
          CHECK(n2 > 0.0);
        }
        const Basis alpha = compactBasis(4, 2, 817, spin, pc);
        const SolveResult direct = solveClusterOrbital(
            A, {20.0}, spin, res.basis, res.l2Basis, alpha, 1, 1e-8, ch);
        CHECK_CLOSE(res.finalEnergy, direct.levels[0].energyMev,
                    1e-8 *
                        std::max(1.0, std::fabs(direct.levels[0].energyMev)));
        CHECK_CLOSE(res.finalMatterRadius, direct.levels[0].matterRadiusFm,
                    1e-8 * std::max(1.0, direct.levels[0].matterRadiusFm));
        std::printf("  A=%d cluster L2 %s SVM: accepted %d E %.9f -> %.9f "
                    "r %.5f\n",
                    A, ch.c_str(), res.accepted, res.initialEnergy,
                    res.finalEnergy, res.finalMatterRadius);
        if (A == 5 && ch == "SD") {
          const fs::path ck = fs::temp_directory_path() /
                              ("gausscode_test_cluster_l2_" +
                               std::to_string((long long)getpid()) + ".ckpt");
          SvmOptions wopt = opt;
          wopt.checkpointPath = ck.string();
          const SvmResult rw =
              explicitReferenceSvm(A, spin, init, gen, 0, 0, wopt);
          SvmOptions ropt = wopt;
          ropt.resumeCheckpoint = true;
          const SvmResult rr =
              explicitReferenceSvm(A, spin, init, gen, 0, 0, ropt);
          CHECK(rr.accepted == rw.accepted);
          CHECK_CLOSE(rr.finalEnergy, rw.finalEnergy,
                      1e-10 * std::max(1.0, std::fabs(rw.finalEnergy)));
          CHECK(rr.l2Basis.widths == rw.l2Basis.widths);
          CHECK(rr.l2Basis.directions == rw.l2Basis.directions);
          fs::remove(ck);
        }
      }
    }
  });

  // 5b4. O30 R96: A=5,6 cluster Stage B coupled reference SVM.
  gausscode_test::runSelectedSection(selection, "cluster_stageb", [&]() {
    const PhysConst pc2;
    auto synth = [&](int A, const Basis &b, double scale) {
      NNTable t;
      t.p = {0.4, 0.8};
      t.w = {0.2, 0.15};
      t.s1s0 = {0.5 * scale, 0.1 * scale, 0.1 * scale, 0.3 * scale};
      t.s3s1 = {0.3 * scale, -0.05 * scale, -0.05 * scale, 0.2 * scale};
      t.sd = {1.0 * scale, 0.2 * scale, 0.2 * scale, 0.5 * scale};
      t.ds = t.sd;
      t.d3d1 = {0.8 * scale, 0.2 * scale, 0.2 * scale, 0.6 * scale};
      (void)A;
      (void)b;
      return t;
    };
    for (int A : {5, 6}) {
      const int d = A - 1;
      Basis b;
      b.particles = A;
      b.dim = d;
      b.shapes = 1;
      b.widths.assign((size_t)d * d, 0.0);
      b.directions.assign((size_t)d, 0.0);
      for (int a = 0; a < d; ++a) {
        b.widths[(size_t)a * d + a] = 1.0 + 0.1 * a;
        b.directions[(size_t)a] = 0.11 * (a + 1);
        for (int c = 0; c < d; ++c)
          if (a != c)
            b.widths[(size_t)a * d + c] = 0.01 * (a + c + 1);
      }
      const NNTable h0 = synth(A, b, 1.0);
      const TablePotentialSet tset = makeTablePotentialSet(
          TablePieces::Incremental, std::make_shared<NNTable>(h0), nullptr,
          nullptr);
      PerturbativeSectorSpec spec;
      spec.particles = A;
      spec.basis0 = b;
      spec.basis2 = b;
      spec.force =
          makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
      spec.h0Mev = 20.0;
      spec.overlapTolerance = 1e-8;
      spec.physConst = pc2;
      spec.clusterChannel = "SD";
      spec.tables = std::make_shared<TablePotentialSet>(tset);
      spec.iterateTensor = true;
      Basis cand = b;
      cand.widths.assign((size_t)d * d, 0.0);
      for (int a = 0; a < d; ++a) {
        cand.widths[(size_t)a * d + a] = 1.15 + 0.1 * a;
        for (int c = 0; c < d; ++c)
          if (a != c)
            cand.widths[(size_t)a * d + c] = 0.012 * (a + c + 1);
      }
      SvmBasisGenerator gen = [cand](int batch, uint64_t) {
        return batch == 0 ? cand : Basis{};
      };
      SvmOptions opt;
      opt.maxShapes = 2;
      opt.batchSize = 1;
      opt.maxBatches = 1;
      opt.trapMev = 20.0;
      opt.overlapTolerance = 1e-8;
      opt.physConst = pc2;
      opt.clusterChannel = "SD";
      opt.l2Basis = b;
      const ReferenceGroup rg0 = buildReferenceGroup(spec);
      const SvmResult res = explicitReferenceSvm(spec, b, gen, opt);
      CHECK(res.referenceBlocks == 2);
      CHECK(res.l2Rank > 0);
      CHECK(res.basis.shapes == 2 && res.l2Basis.shapes == 2);
      CHECK_CLOSE(res.initialEnergy, rg0.groundEnergy,
                  1e-10 * std::max(1.0, std::fabs(rg0.groundEnergy)));
      PerturbativeSectorSpec trial = spec;
      trial.basis0 = res.basis;
      trial.basis2 = res.l2Basis;
      const ReferenceGroup rg1 = buildReferenceGroup(trial);
      CHECK_CLOSE(res.finalEnergy, rg1.groundEnergy,
                  1e-10 * std::max(1.0, std::fabs(rg1.groundEnergy)));
      CHECK(res.finalEnergy <= res.initialEnergy + 1e-10);
      CHECK(res.referenceBlocks == 2);
      std::printf("  A=%d cluster Stage B SVM: E %.6f -> %.6f l2rank %d "
                  "dwave %.3e\n",
                  A, res.initialEnergy, res.finalEnergy, res.l2Rank,
                  res.finalDWaveProbability);
    }
  });

  // 5b5. R99: A=5,6 direct dependent-singlet/triplet separable H0 SVM
  // for L=0, A=5 L=1, L=2 (D) and coupled L=0/L=2 (SD), including scalar
  // many-body H0 terms in the API reference path.
  gausscode_test::runSelectedSection(selection, "cluster_sep", [&]() {
    const PhysConst pc3;
    auto anisSvm = [](int A) {
      Basis b;
      b.particles = A;
      b.dim = A - 1;
      b.shapes = 1;
      const int d = b.dim;
      b.widths.assign((size_t)d * d, 0.0);
      b.directions.assign((size_t)d, 0.0);
      for (int a = 0; a < d; ++a) {
        b.widths[(size_t)a * d + a] = 1.0 + 0.13 * a;
        b.directions[(size_t)a] = 0.11 * (a + 1);
        for (int c = 0; c < d; ++c)
          if (a != c)
            b.widths[(size_t)a * d + c] = 0.015 * (a + c + 1);
      }
      return b;
    };
    for (int A : {5, 6}) {
      const Basis b = anisSvm(A);
      Basis cand = b;
      for (double &w : cand.widths)
        w *= 1.2;
      SvmBasisGenerator gen = [cand](int batch, uint64_t) {
        return batch == 0 ? cand : Basis{};
      };
      Interaction fsep =
          makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
      fsep.separablePair = SeparablePairForce{-17.0, 1.8, -9.0, 1.25};
      fsep.terms = {{3, 2.0, -5.0}};
      SvmOptions opt;
      opt.maxShapes = 2;
      opt.batchSize = 1;
      opt.maxBatches = 1;
      opt.trapMev = 20.0;
      opt.overlapTolerance = 1e-8;
      opt.physConst = pc3;
      const double floor = A == 6 ? 1e-8 : 0.0;
      // L=0 S (A=5) / L=0 [42] (A=6).
      const SvmResult res = explicitReferenceSvm(A, fsep, b, gen, 0, 0, opt);
      const ExplicitSectorStates st0 =
          clusterSpinReferenceStates(A, b, fsep, 0, 20.0, 1e-8, floor, pc3);
      const ExplicitSectorStates st1 = clusterSpinReferenceStates(
          A, res.basis, fsep, 0, 20.0, 1e-8, floor, pc3);
      CHECK(res.accepted >= 1);
      CHECK_CLOSE(res.initialEnergy, st0.values[0],
                  1e-10 * std::max(1.0, std::fabs(st0.values[0])));
      CHECK_CLOSE(res.finalEnergy, st1.values[0],
                  1e-10 * std::max(1.0, std::fabs(st1.values[0])));
      std::printf("  A=%d direct separable-pair SVM L0: E %.9f -> %.9f\n", A,
                  res.initialEnergy, res.finalEnergy);
      // A=5 L=1 (P) channel.
      if (A == 5) {
        SvmOptions optP = opt;
        optP.ell = 1;
        const SvmResult resP =
            explicitReferenceSvm(A, fsep, b, gen, 0, 0, optP);
        const ExplicitSectorStates p0 =
            clusterSpinReferenceStates(A, b, fsep, 1, 20.0, 1e-8, 0.0, pc3);
        const ExplicitSectorStates p1 = clusterSpinReferenceStates(
            A, resP.basis, fsep, 1, 20.0, 1e-8, 0.0, pc3);
        CHECK(resP.accepted >= 1);
        CHECK_CLOSE(resP.initialEnergy, p0.values[0],
                    1e-10 * std::max(1.0, std::fabs(p0.values[0])));
        CHECK_CLOSE(resP.finalEnergy, p1.values[0],
                    1e-10 * std::max(1.0, std::fabs(p1.values[0])));
        std::printf("  A=5 direct separable-pair SVM P: E %.9f -> %.9f\n",
                    resP.initialEnergy, resP.finalEnergy);
      }
      // L=2 D and coupled L=0/L=2 SD reference paths.
      for (const std::string &ch : {std::string("D"), std::string("SD")}) {
        SvmOptions optL2 = opt;
        optL2.clusterChannel = ch;
        optL2.l2Basis = b;
        const SvmResult resL2 =
            explicitReferenceSvm(A, fsep, b, gen, 0, 0, optL2);
        const bool includeL0 = ch == "SD";
        const ExplicitSectorStates ref0 = clusterOrbitalReferenceStates(
            A, b, b, fsep, includeL0, 20.0, 1e-8, pc3);
        const ExplicitSectorStates ref1 = clusterOrbitalReferenceStates(
            A, resL2.basis, resL2.l2Basis, fsep, includeL0, 20.0, 1e-8, pc3);
        CHECK(resL2.accepted >= 1);
        CHECK_CLOSE(resL2.initialEnergy, ref0.values[0],
                    1e-10 * std::max(1.0, std::fabs(ref0.values[0])));
        CHECK_CLOSE(resL2.finalEnergy, ref1.values[0],
                    1e-10 * std::max(1.0, std::fabs(ref1.values[0])));
        std::printf("  A=%d direct separable-pair SVM %s: E %.9f -> %.9f\n", A,
                    ch.c_str(), resL2.initialEnergy, resL2.finalEnergy);
      }
    }
  });

  // 5c. Observable radius tracking/tolerance and seed repeats (R53).
  gausscode_test::runSelectedSection(selection, "core", [&]() {
    const Basis all = compactBasis(3, 13, 513, sep, pc);
    const Basis initial = rangeBasis(all, 0, 9);
    const Basis pool = rangeBasis(all, 9, 4);
    SvmBasisGenerator gen = [pool](int batch, uint64_t) {
      if (batch == 0)
        return pool;
      return Basis{};
    };
    SvmOptions opt;
    opt.maxShapes = 13;
    opt.energyTolerance = 1e-10;
    opt.overlapTolerance = 1e-8;
    const SvmResult res = referenceSvm(3, sep, initial, gen, opt);
    CHECK(res.accepted == 4 &&
          res.acceptedRadii.size() == (size_t)res.accepted);
    CHECK(res.initialMatterRadius > 0.0 && res.finalMatterRadius > 0.0 &&
          res.observableConverged);
    const SolveResult direct =
        solveNucleus(3, {0.0}, sep, res.basis, 1, 1e-8, "0", 0.0, nullptr,
                     nullptr, nullptr, EigenOptions{}, nullptr, pc);
    CHECK_CLOSE(res.finalMatterRadius, direct.levels[0].matterRadiusFm,
                1e-8 * direct.levels[0].matterRadiusFm);
    SvmOptions loose = opt;
    loose.observableTolerance = 1.0;
    CHECK(referenceSvm(3, sep, initial, gen, loose).observableConverged);
    const double prevRadius =
        res.acceptedRadii.size() > 1
            ? res.acceptedRadii[res.acceptedRadii.size() - 2]
            : res.initialMatterRadius;
    const double rstep = std::fabs(res.finalMatterRadius - prevRadius);
    SvmOptions tight = opt;
    tight.observableTolerance = 1e-14;
    CHECK(rstep > 1e-12);
    CHECK(!referenceSvm(3, sep, initial, gen, tight).observableConverged);
    // Explicit spin-local path rejects observableTolerance.
    {
      const Interaction spin = defaultInteraction("spin-local");
      const Basis sall = trialShapes(3, spin, 9, 38603, pc);
      SvmBasisGenerator sgen = [](int, uint64_t) { return Basis{}; };
      SvmOptions sopt;
      sopt.observableTolerance = 0.1;
      sopt.physConst = pc;
      bool threw = false;
      try {
        explicitReferenceSvm(3, spin, sall, sgen, 1, 1, sopt);
      } catch (const std::invalid_argument &) {
        threw = true;
      }
      CHECK(threw);
    }
    // Seed repeats: same seed deterministic, budget-limited spread across
    // three native candidate streams.
    const Basis baseInit = compactBasis(3, 9, 513, sep, pc);
    auto seedGen = [sep, pc](uint64_t seed) {
      return SvmBasisGenerator([sep, pc, seed](int batch, uint64_t) {
        if (batch != 0)
          return Basis{};
        const Basis stream = compactBasis(3, 18, seed, sep, pc);
        return rangeBasis(stream, 9, stream.shapes - 9);
      });
    };
    std::vector<double> seedEnergies;
    for (uint64_t seed : {513ULL, 514ULL, 515ULL}) {
      SvmOptions sopt;
      sopt.maxShapes = 12;
      sopt.energyTolerance = 1e-10;
      sopt.overlapTolerance = 1e-8;
      sopt.seed = seed;
      const SvmResult r1 = referenceSvm(3, sep, baseInit, seedGen(seed), sopt);
      const SvmResult r2 = referenceSvm(3, sep, baseInit, seedGen(seed), sopt);
      CHECK(r1.basis.shapes == 12 && r1.accepted == 3);
      CHECK(r1.finalEnergy == r2.finalEnergy &&
            r1.basis.widths == r2.basis.widths);
      CHECK(r1.finalEnergy < r1.initialEnergy);
      seedEnergies.push_back(r1.finalEnergy);
    }
    const double spread =
        *std::max_element(seedEnergies.begin(), seedEnergies.end()) -
        *std::min_element(seedEnergies.begin(), seedEnergies.end());
    std::printf("  seed repeats (3 seeds, 3-ket budget): E %.9f..%.9f spread "
                "%.3e\n",
                *std::min_element(seedEnergies.begin(), seedEnergies.end()),
                *std::max_element(seedEnergies.begin(), seedEnergies.end()),
                spread);
    CHECK(spread >= 0.0 && spread < 0.2);
  });
  // 5d. Excited-state subspace objective (R54).
  gausscode_test::runSelectedSection(selection, "core", [&]() {
    const Basis all = compactBasis(3, 12, 513, sep, pc);
    const Basis initial = rangeBasis(all, 0, 9);
    const Basis pool = rangeBasis(all, 9, 3);
    SvmBasisGenerator gen = [pool](int batch, uint64_t) {
      if (batch == 0)
        return pool;
      return Basis{};
    };
    SvmOptions opt;
    opt.maxShapes = 12;
    opt.energyTolerance = 1e-10;
    opt.overlapTolerance = 1e-8;
    opt.targetLevel = 1;
    const SvmResult res = referenceSvm(3, sep, initial, gen, opt);
    CHECK(res.accepted == 3 && res.basis.shapes == 12);
    CHECK(res.targetLevel == 1);
    const SolveResult direct =
        solveNucleus(3, {0.0}, sep, res.basis, 2, 1e-8, "0", 0.0, nullptr,
                     nullptr, nullptr, EigenOptions{}, nullptr, pc);
    CHECK_CLOSE(res.finalEnergy, direct.levels[1].energyMev,
                1e-8 * std::max(1.0, std::fabs(direct.levels[1].energyMev)));
    const double objective =
        direct.levels[0].energyMev + direct.levels[1].energyMev;
    CHECK_CLOSE(res.finalObjective, objective,
                1e-8 * std::max(1.0, std::fabs(objective)));
    CHECK(res.acceptedObjectives.size() == (size_t)res.accepted);
    for (size_t k = 1; k < res.acceptedObjectives.size(); ++k)
      CHECK(res.acceptedObjectives[k] < res.acceptedObjectives[k - 1]);
    CHECK(res.finalObjective < res.initialObjective);
    std::printf("  excited subspace (spatial): E1 %.9f -> %.9f, objective "
                "%.9f -> %.9f\n",
                res.initialEnergy, res.finalEnergy, res.initialObjective,
                res.finalObjective);
    // Explicit spin-local path: same subspace objective on all levels.
    const Interaction spin = defaultInteraction("spin-local");
    const Basis sall = trialShapes(3, spin, 12, 38603, pc);
    const Basis sinit = rangeBasis(sall, 0, 9);
    const Basis spool = rangeBasis(sall, 9, 3);
    SvmBasisGenerator sgen = [spool](int batch, uint64_t) {
      if (batch == 0)
        return spool;
      return Basis{};
    };
    SvmOptions sopt;
    sopt.maxShapes = 12;
    sopt.energyTolerance = 1e-8;
    sopt.overlapTolerance = 1e-8;
    sopt.targetLevel = 1;
    sopt.physConst = pc;
    const SvmResult sres =
        explicitReferenceSvm(3, spin, sinit, sgen, 1, 1, sopt);
    const ExplicitSectorStates own =
        explicitSectorStates(3, sres.basis, spin, 1, 1, 0.0, 1e-8, pc, 0);
    CHECK(sres.accepted >= 1 && sres.targetLevel == 1);
    CHECK_CLOSE(sres.finalEnergy, own.values[1],
                1e-8 * std::max(1.0, std::fabs(own.values[1])));
    CHECK_CLOSE(sres.finalObjective, own.values[0] + own.values[1],
                1e-8 * std::max(1.0, std::fabs(own.values[0] + own.values[1])));
    std::printf("  excited subspace (spin-local): E1 %.9f -> %.9f, objective "
                "%.9f -> %.9f\n",
                sres.initialEnergy, sres.finalEnergy, sres.initialObjective,
                sres.finalObjective);
  });

  // 5e. P6d-2 (R59): reference SVM against a table-driven H0 (Stage A: H0
  // table L=0 reference). Monotonicity, fixed-basis parity with the driver,
  // checkpoint restore parity and table-change options-hash rejection.
  gausscode_test::runSelectedSection(selection, "table", [&]() {
    const std::string nnPath = std::string(GAUSSCODE_SOURCE_DIR) +
                               "/cpp/tests/fixtures/nn/pionlessG_600_h0.txt";
    const NNTable h0 = readNNTable(nnPath);
    const TablePotentialSet tset =
        makeTablePotentialSet(TablePieces::Incremental,
                              std::make_shared<NNTable>(h0), nullptr, nullptr);
    const Interaction f0 =
        makeInteraction("spin-local", 2.06472, 0.0, 0.0, true, true, true);
    const Basis poolAll = trialShapes(3, f0, 12, 38603, pc);
    const Basis initial = rangeBasis(poolAll, 0, 9);
    const Basis pool = rangeBasis(poolAll, 9, 3);
    SvmBasisGenerator gen = [pool](int batch, uint64_t) {
      if (batch == 0)
        return pool;
      return Basis{};
    };
    PerturbativeSectorSpec spec;
    spec.particles = 3;
    spec.basis0 = initial;
    spec.basis2 = initial;
    spec.force = f0;
    spec.tables = std::make_shared<TablePotentialSet>(tset);
    spec.twoS = 1;
    spec.twoT = 1;
    spec.overlapTolerance = 1e-8;
    spec.physConst = pc;
    spec.ptOptions.overlapTolerance = 1e-8;
    SvmOptions opt;
    opt.maxShapes = 12;
    opt.energyTolerance = 1e-8;
    opt.overlapTolerance = 1e-8;
    opt.physConst = pc;
    const SvmResult res = explicitReferenceSvm(spec, initial, gen, opt);
    const ExplicitSectorStates own =
        explicitSectorStates(3, res.basis, f0, tset, 1, 1, 0.0, 1e-8, pc, 0);
    CHECK(res.accepted >= 1 && res.finalEnergy < res.initialEnergy);
    CHECK_CLOSE(res.finalEnergy, own.values[0],
                1e-10 * std::max(1.0, std::fabs(own.values[0])));
    for (size_t k = 1; k < res.acceptedEnergies.size(); ++k)
      CHECK(res.acceptedEnergies[k] < res.acceptedEnergies[k - 1]);
    // Fixed-basis PT driver reference equals the SVM final energy.
    PerturbativeSectorSpec fixed = spec;
    fixed.basis0 = res.basis;
    fixed.basis2 = res.basis;
    fixed.basis2.directions.assign((size_t)res.basis.shapes * 2, 0.0);
    const PerturbativeSystem sys = buildPerturbativeSystem(fixed);
    CHECK_CLOSE(sys.referenceStates.values[0], res.finalEnergy,
                1e-9 * std::max(1.0, std::fabs(res.finalEnergy)));
    // SvmOptions trap/overlap/physConst control the table-spec H0 build.
    {
      SvmBasisGenerator noGen = [](int, uint64_t) { return Basis{}; };
      PerturbativeSectorSpec specTrap = spec;
      specTrap.h0Mev = 0.0;
      SvmOptions optTrap = opt;
      optTrap.maxShapes = initial.shapes;
      optTrap.trapMev = 9.0;
      const SvmResult rTrap =
          explicitReferenceSvm(specTrap, initial, noGen, optTrap);
      const ExplicitSectorStates ownTrap =
          explicitSectorStates(3, initial, f0, tset, 1, 1, 9.0, 1e-8, pc, 0);
      CHECK_CLOSE(rTrap.finalEnergy, ownTrap.values[0],
                  1e-9 * std::max(1.0, std::fabs(ownTrap.values[0])));
      SvmOptions badTol = optTrap;
      badTol.overlapTolerance = 2.0;
      bool threwOpt = false;
      try {
        (void)explicitReferenceSvm(specTrap, initial, noGen, badTol);
      } catch (const std::invalid_argument &) {
        threwOpt = true;
      }
      CHECK(threwOpt);
      SvmOptions badPc = optTrap;
      badPc.physConst.hbarC = 1.0;
      threwOpt = false;
      try {
        (void)explicitReferenceSvm(specTrap, initial, noGen, badPc);
      } catch (const std::invalid_argument &e) {
        threwOpt = std::string(e.what()).find("physconst") != std::string::npos;
      }
      CHECK(threwOpt);
    }
    // Checkpoint restore parity and table-change options-hash rejection.
    const fs::path ck = fs::temp_directory_path() /
                        ("gausscode_test_svm_r59_" +
                         std::to_string((long long)getpid()) + ".ckpt");
    fs::remove(ck);
    SvmOptions optW = opt;
    optW.checkpointPath = ck.string();
    const SvmResult resW = explicitReferenceSvm(spec, initial, gen, optW);
    CHECK(fs::exists(ck));
    SvmOptions optR = opt;
    optR.checkpointPath = ck.string();
    optR.resumeCheckpoint = true;
    const SvmResult resR = explicitReferenceSvm(spec, initial, gen, optR);
    CHECK(resR.basis.shapes == resW.basis.shapes);
    CHECK_CLOSE(resR.finalEnergy, resW.finalEnergy,
                1e-8 * std::max(1.0, std::fabs(resW.finalEnergy)));
    CHECK_CLOSE(resW.finalEnergy, res.finalEnergy,
                1e-8 * std::max(1.0, std::fabs(res.finalEnergy)));
    NNTable h0b = h0;
    h0b.s1s0[0] += 1e-3;
    const TablePotentialSet tset2 =
        makeTablePotentialSet(TablePieces::Incremental,
                              std::make_shared<NNTable>(h0b), nullptr, nullptr);
    PerturbativeSectorSpec spec2 = spec;
    spec2.tables = std::make_shared<TablePotentialSet>(tset2);
    bool threw = false;
    std::string msg;
    try {
      (void)explicitReferenceSvm(spec2, initial, gen, optR);
    } catch (const std::runtime_error &e) {
      threw = true;
      msg = e.what();
    }
    CHECK(threw);
    CHECK(msg.find("does not match the current options") != std::string::npos);
    fs::remove(ck);
    std::printf("  explicit table-H0 SVM: accepted %d, E %.9f -> %.9f "
                "(%d shapes, rank %d)\n",
                res.accepted, res.initialEnergy, res.finalEnergy,
                res.basis.shapes, res.map.rank);
  });

  // 5f. P6d-3 (R62): Stage B coupled reference SVM with separate L=2
  // shapes, checkpoint parity and table-change rejection.
  gausscode_test::runSelectedSection(selection, "table", [&]() {
    const RadialGrid tg = glTailGrid(6, 2, 6.0);
    const EftRegulator treg{600.0, 2, pc.hbarC};
    auto withProv = [&](NNTable t) {
      t.preset = "manuf_table";
      t.regulator = "gaussian";
      t.gaussianPower = 2;
      t.nz = 16;
      t.lambdaRegMev = 600.0;
      t.channels = "";
      t.hbarC = pc.hbarC;
      t.massN = pc.massN;
      return t;
    };
    NNTable h0 = separableTable(tg, -8.0, 1.5);
    for (double &v : h0.s3s1)
      v *= 0.8;
    const NNTable contact =
        eftContactTable(tg, EftContactCoefficients{-0.5, -0.4, 0.0, 0.3}, treg);
    const NNTable local = localGaussianTable(tg, -1.0, 1.5, 2);
    h0.sd = contact.sd;
    h0.ds = contact.ds;
    for (double &v : h0.sd)
      v *= 5.0;
    for (double &v : h0.ds)
      v *= 5.0;
    h0.d3d1 = local.scalar[2];
    for (double &v : h0.d3d1)
      v *= 2.0;
    h0 = withProv(h0);
    const TablePotentialSet loSet =
        makeTablePotentialSet(TablePieces::Incremental,
                              std::make_shared<NNTable>(h0), nullptr, nullptr);
    const Interaction f0 =
        makeInteraction("spin-local", 2.06472, 0.0, 0.0, true, true, true);
    const Basis all = trialShapes(3, f0, 3, 38603, pc);
    const Basis init0 = rangeBasis(all, 0, 2);
    Basis init2 = init0;
    init2.directions = {1.0, 0.0, 0.6, 0.8};
    const Basis pool = rangeBasis(all, 2, 1);
    SvmBasisGenerator gen = [pool](int batch, uint64_t) {
      if (batch == 0)
        return pool;
      return Basis{};
    };
    PerturbativeSectorSpec spec;
    spec.particles = 3;
    spec.basis0 = init0;
    spec.basis2 = init2;
    spec.force = f0;
    spec.tables = std::make_shared<TablePotentialSet>(loSet);
    spec.twoS = 1;
    spec.twoT = 1;
    spec.overlapTolerance = 1e-8;
    spec.physConst = pc;
    spec.ptOptions.overlapTolerance = 1e-8;
    spec.iterateTensor = true;
    SvmOptions opt;
    opt.maxShapes = 3;
    opt.energyTolerance = 1e-10;
    opt.overlapTolerance = 1e-8;
    opt.physConst = pc;
    const SvmResult res = explicitReferenceSvm(spec, init0, gen, opt);
    CHECK(res.accepted >= 1 && res.basis.shapes == 3 &&
          res.l2Basis.shapes == 3);
    CHECK(res.finalEnergy < res.initialEnergy);
    CHECK(res.finalDWaveProbability > 1e-8 && res.referenceBlocks == 5);
    CHECK(res.l2Rank > 0);
    for (int i = 0; i < res.l2Basis.shapes; ++i) {
      double n2 = 0.0;
      for (int k = 0; k < 2; ++k) {
        const double v = res.l2Basis.directions[(size_t)i * 2 + k];
        n2 += v * v;
      }
      CHECK(n2 > 0.0);
    }
    PerturbativeSectorSpec fixed = spec;
    fixed.basis0 = res.basis;
    fixed.basis2 = res.l2Basis;
    const ReferenceGroup rg = buildReferenceGroup(fixed);
    CHECK_CLOSE(rg.groundEnergy, res.finalEnergy,
                1e-9 * std::max(1.0, std::fabs(res.finalEnergy)));
    CHECK_CLOSE(rg.dWaveProbability, res.finalDWaveProbability, 1e-9);
    CHECK(rg.referenceBlocks == res.referenceBlocks);
    // R62b: maxShapes caps both bases and a separate L=2 candidate generator
    // supplies L=2 widths/directions independently.
    {
      CHECK(res.basis.shapes <= opt.maxShapes &&
            res.l2Basis.shapes <= opt.maxShapes);
      Basis init2big = init2;
      init2big.widths.insert(init2big.widths.end(), init2.widths.begin(),
                             init2.widths.begin() + 4);
      for (int k = 0; k < 4; ++k)
        init2big.widths[(size_t)2 * 4 + k] =
            init2.widths[(size_t)0 * 4 + k] * 1.3;
      init2big.directions.insert(init2big.directions.end(),
                                 init2.directions.begin(),
                                 init2.directions.begin() + 2);
      init2big.shapes = 3;
      PerturbativeSectorSpec specBig = spec;
      specBig.basis2 = init2big;
      SvmOptions optBig = opt;
      optBig.maxShapes = init0.shapes;
      bool threwBig = false;
      try {
        (void)explicitReferenceSvm(specBig, init0, gen, optBig);
      } catch (const std::invalid_argument &e) {
        threwBig = std::string(e.what()).find("L=2") != std::string::npos;
      }
      CHECK(threwBig);
      optBig.maxShapes = 3;
      SvmBasisGenerator noGen = [](int, uint64_t) { return Basis{}; };
      const SvmResult rBig =
          explicitReferenceSvm(specBig, init0, noGen, optBig);
      CHECK(rBig.accepted == 0 && rBig.basis.shapes == 2 &&
            rBig.l2Basis.shapes == 3 &&
            rBig.status == SvmStatus::BudgetExhausted);
      Basis l2Cand = pool;
      for (double &v : l2Cand.widths)
        v *= 1.25;
      l2Cand.directions = {0.8, 0.6};
      l2Cand.shapes = 1;
      SvmBasisGenerator l2gen = [l2Cand](int batch, uint64_t) {
        if (batch == 0)
          return l2Cand;
        return Basis{};
      };
      const SvmResult rL2 = explicitReferenceSvm(spec, init0, gen, opt, l2gen);
      CHECK(rL2.accepted >= 1 && rL2.l2Basis.shapes == 3);
      if (rL2.accepted >= 1) {
        const int last = rL2.l2Basis.shapes - 1;
        for (int k = 0; k < 4; ++k)
          CHECK_CLOSE(rL2.l2Basis.widths[(size_t)last * 4 + k],
                      l2Cand.widths[(size_t)k], 1e-12);
        CHECK_CLOSE(rL2.l2Basis.directions[(size_t)last * 2 + 0], 0.8, 1e-12);
        CHECK_CLOSE(rL2.l2Basis.directions[(size_t)last * 2 + 1], 0.6, 1e-12);
      }
    }
    // SvmOptions trap/overlap/physConst control the Stage B spec build.
    {
      SvmBasisGenerator noGen = [](int, uint64_t) { return Basis{}; };
      PerturbativeSectorSpec specTrap = spec;
      specTrap.h0Mev = 0.0;
      SvmOptions optTrap = opt;
      optTrap.maxShapes = init0.shapes;
      optTrap.trapMev = 7.0;
      const SvmResult rTrap =
          explicitReferenceSvm(specTrap, init0, noGen, optTrap);
      PerturbativeSectorSpec cmp = spec;
      cmp.iterateTensor = true;
      cmp.h0Mev = optTrap.trapMev;
      const ReferenceGroup rgTrap = buildReferenceGroup(cmp);
      CHECK_CLOSE(rTrap.finalEnergy, rgTrap.groundEnergy,
                  1e-9 * std::max(1.0, std::fabs(rgTrap.groundEnergy)));
      CHECK_CLOSE(rTrap.finalDWaveProbability, rgTrap.dWaveProbability, 1e-9);
      SvmOptions badTol = optTrap;
      badTol.overlapTolerance = 2.0;
      bool threwOpt = false;
      try {
        (void)explicitReferenceSvm(specTrap, init0, noGen, badTol);
      } catch (const std::invalid_argument &) {
        threwOpt = true;
      }
      CHECK(threwOpt);
      SvmOptions badPc = optTrap;
      badPc.physConst.hbarC = 1.0;
      threwOpt = false;
      try {
        (void)explicitReferenceSvm(specTrap, init0, noGen, badPc);
      } catch (const std::invalid_argument &e) {
        threwOpt = std::string(e.what()).find("physconst") != std::string::npos;
      }
      CHECK(threwOpt);
    }
    // Checkpoint restore parity and table-change options-hash rejection.
    const fs::path ck = fs::temp_directory_path() /
                        ("gausscode_test_svm_r62_" +
                         std::to_string((long long)getpid()) + ".ckpt");
    fs::remove(ck);
    SvmOptions optW = opt;
    optW.checkpointPath = ck.string();
    const SvmResult resW = explicitReferenceSvm(spec, init0, gen, optW);
    SvmOptions optR = opt;
    optR.checkpointPath = ck.string();
    optR.resumeCheckpoint = true;
    const SvmResult resR = explicitReferenceSvm(spec, init0, gen, optR);
    CHECK(resR.basis.shapes == resW.basis.shapes);
    CHECK(resR.l2Basis.shapes == resW.l2Basis.shapes);
    CHECK(resR.l2Basis.widths == resW.l2Basis.widths &&
          resR.l2Basis.directions == resW.l2Basis.directions);
    CHECK_CLOSE(resR.finalEnergy, resW.finalEnergy,
                1e-8 * std::max(1.0, std::fabs(resW.finalEnergy)));
    NNTable h0b = h0;
    h0b.s1s0[0] += 1e-3;
    const TablePotentialSet loSet2 =
        makeTablePotentialSet(TablePieces::Incremental,
                              std::make_shared<NNTable>(h0b), nullptr, nullptr);
    PerturbativeSectorSpec spec2 = spec;
    spec2.tables = std::make_shared<TablePotentialSet>(loSet2);
    bool threw = false;
    std::string msg;
    try {
      (void)explicitReferenceSvm(spec2, init0, gen, optR);
    } catch (const std::runtime_error &e) {
      threw = true;
      msg = e.what();
    }
    CHECK(threw);
    CHECK(msg.find("does not match the current options") != std::string::npos);
    fs::remove(ck);
    std::printf("  explicit Stage B SVM: accepted %d, E %.9f -> %.9f "
                "(%d/%d shapes, dw %.3e)\n",
                res.accepted, res.initialEnergy, res.finalEnergy,
                res.basis.shapes, res.l2Basis.shapes,
                res.finalDWaveProbability);
  });

  // 5g. R63: SU(4) spatial SVM with an NN table in the 3S1 S-S channel.
  gausscode_test::runSelectedSection(selection, "table", [&]() {
    const RadialGrid g = glTailGrid(64, 48, 12.0);
    const Interaction plain = defaultInteraction("separable");
    const NNTable table = separableTable(g, plain.strengthMev, plain.rangeFm);
    Basis initial;
    initial.particles = 2;
    initial.dim = 1;
    initial.shapes = 4;
    initial.widths = {0.2, 0.4, 0.8, 1.2};
    initial.directions.assign(4, 1.0);
    Basis pool;
    pool.particles = 2;
    pool.dim = 1;
    pool.shapes = 4;
    pool.widths = {0.3, 0.5, 0.9, 1.4};
    pool.directions.assign(4, 1.0);
    SvmBasisGenerator gen = [pool](int batch, uint64_t) {
      if (batch == 0)
        return pool;
      return Basis{};
    };
    SvmOptions opt;
    opt.maxShapes = 8;
    opt.energyTolerance = 1e-10;
    opt.overlapTolerance = 1e-8;
    opt.physConst = pc;
    const SvmResult plainRes = referenceSvm(2, plain, initial, gen, opt);
    // referenceOrbitalL is explicit-path only; spatial SVM rejects it.
    {
      SvmOptions badSpatial = opt;
      badSpatial.referenceOrbitalL = 1;
      bool badThrew = false;
      try {
        (void)referenceSvm(2, plain, initial, gen, badSpatial);
      } catch (const std::invalid_argument &) {
        badThrew = true;
      }
      CHECK(badThrew);
    }
    // Disk-backed NN table: repeated evaluations use the cache and a rewritten
    // table with equal size/timestamp invalidates it via the content digest.
    {
      const fs::path nnPath = fs::temp_directory_path() /
                              ("gausscode_test_svm_nncache_" +
                               std::to_string((long long)getpid()) + ".txt");
      fs::remove(nnPath);
      NNTable cacheTable = table;
      cacheTable.p = {0.30, 0.60};
      cacheTable.w = {0.25, 0.25};
      cacheTable.s1s0 = {-1.0, 0.0, 0.0, -2.0};
      cacheTable.s3s1 = cacheTable.s1s0;
      cacheTable.sd.clear();
      cacheTable.ds.clear();
      cacheTable.d3d1.clear();
      cacheTable.p30.clear();
      cacheTable.scalar.clear();
      cacheTable.pw.clear();
      writeNNTable(nnPath.string(), cacheTable);
      Interaction withNN = plain;
      withNN.strengthMev = 0.0;
      SvmOptions optDisk = opt;
      optDisk.tableForce =
          std::make_shared<TableForce>(loadTableForce(nnPath.string()));
      const SvmResult firstDisk =
          referenceSvm(2, withNN, initial, gen, optDisk);
      CHECK(std::isfinite(firstDisk.finalEnergy));
      // Disk-backed and in-memory tables must give the same result.
      SvmOptions optMem = opt;
      optMem.tableForce = std::make_shared<TableForce>(
          makeTableForce(std::make_shared<NNTable>(cacheTable), "memory"));
      const SvmResult memRes = referenceSvm(2, withNN, initial, gen, optMem);
      CHECK_CLOSE(firstDisk.finalEnergy, memRes.finalEnergy,
                  1e-10 * std::max(1.0, std::fabs(memRes.finalEnergy)));
      // Rewrite one value with the same serialized byte size and restore the
      // original timestamp; the content-digest cache must still reload.
      const auto oldStamp = fs::last_write_time(nnPath);
      const auto oldSize = fs::file_size(nnPath);
      NNTable changed = cacheTable;
      changed.s3s1[0] = -3.0;
      writeNNTable(nnPath.string(), changed);
      CHECK(fs::file_size(nnPath) == oldSize);
      fs::last_write_time(nnPath, oldStamp);
      CHECK(fs::last_write_time(nnPath) == oldStamp);
      optDisk.tableForce =
          std::make_shared<TableForce>(loadTableForce(nnPath.string()));
      const SvmResult secondDisk =
          referenceSvm(2, withNN, initial, gen, optDisk);
      CHECK(std::isfinite(secondDisk.finalEnergy));
      CHECK(std::fabs(secondDisk.initialEnergy - firstDisk.initialEnergy) >
            1e-8);
      fs::remove(nnPath);
      SvmOptions optNN = opt;
      optNN.tableForce = std::make_shared<TableForce>(
          makeTableForce(std::make_shared<NNTable>(table), "memory"));
      const SvmResult nnRes = referenceSvm(2, withNN, initial, gen, optNN);
      CHECK(nnRes.accepted == plainRes.accepted);
      CHECK(nnRes.basis.shapes == plainRes.basis.shapes);
      CHECK_CLOSE(nnRes.finalEnergy, plainRes.finalEnergy,
                  1e-7 * std::max(1.0, std::fabs(plainRes.finalEnergy)));
      std::vector<double> directTableExtra =
          momentumPairOperator(2, nnRes.basis, table, NNBlock::S3S1);
      SolveExtras directTableExtras;
      directTableExtras.extraPotentials[0] = &directTableExtra;
      const double directNN =
          directEnergy(2, withNN, nnRes.basis, pc, directTableExtras);
      CHECK_CLOSE(nnRes.finalEnergy, directNN,
                  1e-8 * std::max(1.0, std::fabs(directNN)));
      CHECK(nnRes.finalEnergy < nnRes.initialEnergy);
      const fs::path ck = fs::temp_directory_path() /
                          ("gausscode_test_svm_r63_" +
                           std::to_string((long long)getpid()) + ".ckpt");
      fs::remove(ck);
      SvmOptions optW = optNN;
      optW.checkpointPath = ck.string();
      (void)referenceSvm(2, withNN, initial, gen, optW);
      NNTable table2 = table;
      table2.s3s1[0] += 1e-3;
      SvmOptions optR = opt;
      optR.tableForce = std::make_shared<TableForce>(
          makeTableForce(std::make_shared<NNTable>(table2), "memory"));
      optR.checkpointPath = ck.string();
      optR.resumeCheckpoint = true;
      bool threw = false;
      try {
        (void)referenceSvm(2, withNN, initial, gen, optR);
      } catch (const std::runtime_error &e) {
        threw =
            std::string(e.what()).find("does not match") != std::string::npos;
      }
      CHECK(threw);
      fs::remove(ck);
      std::printf("  spatial NN SVM: E %.9f -> %.9f (plain %.9f)\n",
                  nnRes.initialEnergy, nnRes.finalEnergy, plainRes.finalEnergy);
    }
  });

  // 6. CLI svm subcommand: initial fixture -> accepted fixture + record.
  gausscode_test::runSelectedSection(selection, "cli", [&]() {
    const fs::path dir =
        fs::temp_directory_path() /
        ("gausscode_test_svm_cli_" + std::to_string((long long)getpid()));
    fs::create_directories(dir);
    const fs::path initFile = dir / "init.txt";
    const fs::path outFile = dir / "out.txt";
    const fs::path recFile = dir / "svm.record";
    const fs::path ckFile = dir / "svm.ckpt";
    const std::string basisCmd =
        std::string("\"") + GAUSSCODE_BINARY + "\" basis triton --out \"" +
        initFile.string() +
        "\" --kind separable --family compact --shapes 9 --seed 513 "
        "--traps 0 > /dev/null 2>&1";
    CHECK(std::system(basisCmd.c_str()) == 0);
    const std::string svmCmd =
        std::string("\"") + GAUSSCODE_BINARY + "\" svm triton --basis \"" +
        initFile.string() + "\" --out \"" + outFile.string() +
        "\" --shapes 12 --batch 3 --seed 513 --record \"" + recFile.string() +
        "\" --checkpoint \"" + ckFile.string() + "\" > /dev/null 2>&1";
    CHECK(std::system(svmCmd.c_str()) == 0);
    const Fixture fxInit = readFixture(initFile.string());
    const Fixture fxOut = readFixture(outFile.string());
    CHECK(fxOut.generator == "native-svm-v1" && fxOut.generatorSeed == 513 &&
          fxOut.generatorRequested == 12);
    CHECK(fxOut.basis.shapes >= fxInit.basis.shapes);
    const double eInit = directEnergy(3, sep, fxInit.basis, pc);
    const double eOut = directEnergy(3, sep, fxOut.basis, pc);
    CHECK(eOut < eInit);
    std::ifstream in(recFile);
    std::string line;
    std::getline(in, line);
    CHECK(line.find("record: mode=svm ") == 0);
    CHECK(line.find(" basis_hash=" + fixtureBasisHash(fxOut.basis)) !=
          std::string::npos);
    CHECK(line.find(" input_basis_hash=" + (fxInit.basisHash.empty()
                                                ? std::string("-")
                                                : fxInit.basisHash)) !=
          std::string::npos);
    CHECK(line.find(" generator=native-svm-v1 ") != std::string::npos);
    CHECK(line.find(" status=") != std::string::npos);
    CHECK(line.find(" final_energy=") != std::string::npos);
    CHECK(fs::exists(ckFile));
    {
      std::ifstream ckIn(ckFile);
      std::string ckLine;
      std::getline(ckIn, ckLine); // header
      std::getline(ckIn, ckLine); // particles
      std::getline(ckIn, ckLine); // shapes
      std::getline(ckIn, ckLine); // seed
      std::getline(ckIn, ckLine); // code_commit
      CHECK(ckLine.find("code_commit ") == 0);
    }
    // P8 audit R51a-1: the svm output fixture carries the input's terms,
    // channel and display force, and re-solving it reproduces final_energy.
    {
      auto readText = [](const fs::path &path) {
        std::ifstream in(path);
        std::ostringstream ss;
        ss << in.rdbuf();
        return ss.str();
      };
      std::string text = readText(initFile);
      auto replaceOnce = [&](const std::string &from, const std::string &to) {
        const size_t at = text.find(from);
        CHECK(at != std::string::npos);
        if (at != std::string::npos)
          text.replace(at, from.size(), to);
      };
      replaceOnce("channel 0", "channel 3S1");
      replaceOnce("force separable 1.77479439 -16.95832788 0.0",
                  "force spin-local 2.06472 -38.814608 -5.013184");
      replaceOnce("expected 0", "term 3 2.0 -1.0\nexpected 0");
      const fs::path fidInit = dir / "fid_init.txt";
      const fs::path fidOut = dir / "fid_out.txt";
      const fs::path fidRec = dir / "fid.record";
      {
        std::ofstream out(fidInit);
        out << text;
      }
      const std::string fidCmd =
          std::string("\"") + GAUSSCODE_BINARY + "\" svm triton --basis \"" +
          fidInit.string() + "\" --out \"" + fidOut.string() +
          "\" --shapes 12 --batch 3 --seed 513 --record \"" + fidRec.string() +
          "\" > /dev/null 2>&1";
      CHECK(std::system(fidCmd.c_str()) == 0);
      const Fixture fo = readFixture(fidOut.string());
      CHECK(fo.channel == "3S1" && fo.force.kind == "spin-local" &&
            fo.kernelForce.kind == "separable" && fo.terms.size() == 1 &&
            fo.terms[0].bodyRank == 3 && fo.terms[0].kappa == 2.0 &&
            fo.terms[0].strengthMev == -1.0 && fo.hasGeneratorSeed &&
            fo.generatorSeed == 513);
      Interaction withTerm = sep;
      withTerm.terms = fo.terms;
      const double eTerm = directEnergy(3, withTerm, fo.basis, pc);
      std::ifstream frec(fidRec);
      std::string fline;
      std::getline(frec, fline);
      const std::string key = " final_energy=";
      const size_t at = fline.find(key);
      CHECK(at != std::string::npos);
      double reported = 0.0;
      if (at != std::string::npos)
        reported = std::stod(fline.substr(at + key.size()));
      CHECK_CLOSE(eTerm, reported, 1e-8 * std::max(1.0, std::fabs(reported)));
    }
    // P8 audit R51a-2: designed candidate pools.
    {
      const fs::path cand = dir / "candidates.txt";
      {
        std::ofstream out(cand);
        out << "1.5 0 0 1.5\n";
      }
      const fs::path poolOut = dir / "pool_out.txt";
      const fs::path poolRec = dir / "pool.record";
      const std::string poolCmd =
          std::string("\"") + GAUSSCODE_BINARY + "\" svm triton --basis \"" +
          initFile.string() + "\" --out \"" + poolOut.string() +
          "\" --candidates \"" + cand.string() + "\" --batch 1 --record \"" +
          poolRec.string() + "\" > /dev/null 2>&1";
      CHECK(std::system(poolCmd.c_str()) == 0);
      const Fixture pfx = readFixture(poolOut.string());
      CHECK(pfx.generatorFamily == "import" && pfx.shapes >= 10);
      std::ifstream pin(poolRec);
      std::string pline;
      std::getline(pin, pline);
      CHECK(pline.find(" generator_family=import ") != std::string::npos);
      CHECK(pline.find(" candidate_pool=1 ") != std::string::npos);
      CHECK(pline.find(" native_stream=off ") != std::string::npos);
      // A duplicate of an existing initial shape is rejected as dependent.
      const fs::path dup = dir / "dup_candidate.txt";
      {
        std::ofstream out(dup);
        out << fxInit.basis.widths[0] << " " << fxInit.basis.widths[1] << " "
            << fxInit.basis.widths[2] << " " << fxInit.basis.widths[3] << "\n";
      }
      const fs::path dupOut = dir / "dup_out.txt";
      const std::string dupCmd =
          std::string("\"") + GAUSSCODE_BINARY + "\" svm triton --basis \"" +
          initFile.string() + "\" --out \"" + dupOut.string() +
          "\" --candidates \"" + dup.string() + "\" --batch 1" +
          " > /dev/null 2>&1";
      CHECK(std::system(dupCmd.c_str()) == 0);
      const Fixture dfx = readFixture(dupOut.string());
      CHECK(dfx.shapes == fxInit.basis.shapes);
      // Designed pool followed by the native stream.
      const fs::path mixOut = dir / "mix_out.txt";
      const std::string mixCmd =
          std::string("\"") + GAUSSCODE_BINARY + "\" svm triton --basis \"" +
          initFile.string() + "\" --out \"" + mixOut.string() +
          "\" --candidates \"" + cand.string() +
          "\" --native-stream --batch 1 --shapes 12 > /dev/null 2>&1";
      CHECK(std::system(mixCmd.c_str()) == 0);
      const Fixture mfx = readFixture(mixOut.string());
      CHECK(mfx.generatorFamily == "compact+import");
    }
    // R53: observable tolerance and seed-repeat CLI fields.
    {
      const fs::path obsOut = dir / "obs_out.txt";
      const fs::path obsRec = dir / "obs.record";
      const std::string obsCmd =
          std::string("\"") + GAUSSCODE_BINARY + "\" svm triton --basis \"" +
          initFile.string() + "\" --out \"" + obsOut.string() +
          "\" --shapes 12 --batch 3 --seed 513 --observable-tolerance 0.05 "
          "--record \"" +
          obsRec.string() + "\" > /dev/null 2>&1";
      CHECK(std::system(obsCmd.c_str()) == 0);
      std::ifstream oin(obsRec);
      std::string oline;
      std::getline(oin, oline);
      CHECK(oline.find(" observable_tolerance=0.05 ") != std::string::npos);
      CHECK(oline.find(" observable_converged=") != std::string::npos);
      CHECK(oline.find(" matter_radius_fm=") != std::string::npos);
      const fs::path seedsOut = dir / "seeds_out.txt";
      const fs::path seedsRec = dir / "seeds.record";
      const std::string seedsCmd =
          std::string("\"") + GAUSSCODE_BINARY + "\" svm triton --basis \"" +
          initFile.string() + "\" --out \"" + seedsOut.string() +
          "\" --shapes 12 --batch 2 --seeds 513,514 --record \"" +
          seedsRec.string() + "\" > /dev/null 2>&1";
      CHECK(std::system(seedsCmd.c_str()) == 0);
      std::ifstream sin(seedsRec);
      std::string sline;
      std::getline(sin, sline);
      CHECK(sline.find(" seed_repeats=513:") != std::string::npos);
      CHECK(sline.find(",514:") != std::string::npos);
      CHECK(sline.find(" seed_spread=") != std::string::npos);
      const Fixture sf = readFixture(seedsOut.string());
      CHECK(sf.hasGeneratorSeed &&
            (sf.generatorSeed == 513 || sf.generatorSeed == 514));
      // R54: excited-state subspace objective via --level.
      const fs::path lvlOut = dir / "level_out.txt";
      const fs::path lvlRec = dir / "level.record";
      const std::string lvlCmd =
          std::string("\"") + GAUSSCODE_BINARY + "\" svm triton --basis \"" +
          initFile.string() + "\" --out \"" + lvlOut.string() +
          "\" --shapes 12 --batch 3 --seed 513 --level 1 --record \"" +
          lvlRec.string() + "\" > /dev/null 2>&1";
      CHECK(std::system(lvlCmd.c_str()) == 0);
      std::ifstream lin(lvlRec);
      std::string lline;
      std::getline(lin, lline);
      CHECK(lline.find(" target_level=1 ") != std::string::npos);
      CHECK(lline.find(" subspace_energy=") != std::string::npos);
    }
    // Seed 0 is a valid generator seed and is continued, not replaced by the
    // default seed when svm is called without --seed.
    {
      const fs::path zeroInit = dir / "zero_init.txt";
      const fs::path zeroOut = dir / "zero_out.txt";
      const std::string zeroBasis =
          std::string("\"") + GAUSSCODE_BINARY + "\" basis triton --out \"" +
          zeroInit.string() + "\" --shapes 9 --seed 0 > /dev/null 2>&1";
      CHECK(std::system(zeroBasis.c_str()) == 0);
      const std::string zeroSvm =
          std::string("\"") + GAUSSCODE_BINARY + "\" svm triton --basis \"" +
          zeroInit.string() + "\" --out \"" + zeroOut.string() +
          "\" --shapes 10 --batch 1 > /dev/null 2>&1";
      CHECK(std::system(zeroSvm.c_str()) == 0);
      const Fixture zf = readFixture(zeroOut.string());
      CHECK(zf.hasGeneratorSeed && zf.generatorSeed == 0ULL);
    }
    // Spin-local CLI path (explicit-sector SVM).
    const fs::path spinInit = dir / "spin_init.txt";
    const fs::path spinOut = dir / "spin_out.txt";
    const fs::path spinRec = dir / "spin.record";
    const std::string spinBasisCmd =
        std::string("\"") + GAUSSCODE_BINARY + "\" basis triton --out \"" +
        spinInit.string() +
        "\" --kind spin-local --family trial --shapes 9 --seed 38603 "
        "--traps 0 > /dev/null 2>&1";
    CHECK(std::system(spinBasisCmd.c_str()) == 0);
    const std::string spinSvmCmd =
        std::string("\"") + GAUSSCODE_BINARY + "\" svm triton --basis \"" +
        spinInit.string() + "\" --out \"" + spinOut.string() +
        "\" --shapes 12 --batch 3 --seed 38603 --record \"" + spinRec.string() +
        "\" > /dev/null 2>&1";
    CHECK(std::system(spinSvmCmd.c_str()) == 0);
    const Fixture sfi = readFixture(spinInit.string());
    const Fixture sfo = readFixture(spinOut.string());
    const Interaction spin = defaultInteraction("spin-local");
    const double se0 =
        explicitSectorStates(3, sfi.basis, spin, 1, 1, 0.0, 1e-8, pc, 0)
            .values[0];
    const double se1 =
        explicitSectorStates(3, sfo.basis, spin, 1, 1, 0.0, 1e-8, pc, 0)
            .values[0];
    CHECK(sfo.hasSector && sfo.generatorFamily == "trial" &&
          sfo.generator == "native-svm-v1" && se1 < se0);
    std::ifstream sin(spinRec);
    std::string sline;
    std::getline(sin, sline);
    CHECK(sline.find(" generator_family=trial ") != std::string::npos);
    CHECK(sline.find(" sector=0,1,1,1,1") != std::string::npos);
    std::printf("  CLI spin-local svm: E %.9f -> %.9f (%d shapes)\n", se0, se1,
                sfo.basis.shapes);

    fs::remove_all(dir);
    std::printf("  CLI svm: E %.9f -> %.9f (%d shapes)\n", eInit, eOut,
                fxOut.basis.shapes);
  });

  // Cluster and table-H0 CLI checks.
  gausscode_test::runSelectedSection(selection, "cli_cluster", [&]() {
    const fs::path dir =
        fs::temp_directory_path() / ("gausscode_test_svm_cli_cluster_" +
                                     std::to_string((long long)getpid()));
    fs::create_directories(dir);
    const fs::path spinInit = dir / "spin_init.txt";
    const std::string spinBasisCmd =
        std::string("\"") + GAUSSCODE_BINARY + "\" basis triton --out \"" +
        spinInit.string() +
        "\" --kind spin-local --family trial --shapes 9 --seed 38603 "
        "--traps 0 > /dev/null 2>&1";
    CHECK(std::system(spinBasisCmd.c_str()) == 0);
    const Fixture sfi = readFixture(spinInit.string());
    // O30/C: A=5,6 spin-local cluster SVM through basis import + svm.
    for (int A : {5, 6}) {
      const int d = A - 1;
      const Interaction spinCli = defaultInteraction("spin-local");
      const Basis allCli = trialShapes(A, spinCli, 2, A == 5 ? 991 : 1669, pc);
      const Basis initCli = rangeBasis(allCli, 0, 1);
      const Basis candCli = rangeBasis(allCli, 1, 1);
      const fs::path wf = dir / ("spin_cluster_w" + std::to_string(A) + ".txt");
      const fs::path df = dir / ("spin_cluster_d" + std::to_string(A) + ".txt");
      const fs::path af = dir / ("spin_cluster_a" + std::to_string(A) + ".txt");
      const fs::path cf = dir / ("spin_cluster_c" + std::to_string(A) + ".txt");
      auto writeBasisWidths = [&](const fs::path &path, const Basis &b) {
        std::ofstream out(path);
        out << std::setprecision(17);
        for (int s = 0; s < b.shapes; ++s) {
          for (int k = 0; k < d * d; ++k)
            out << (k ? " " : "") << b.widths[(size_t)s * d * d + k];
          out << "\n";
        }
      };
      writeBasisWidths(wf, initCli);
      writeBasisWidths(cf, candCli);
      {
        std::ofstream out(df);
        for (int s = 0; s < initCli.shapes; ++s)
          for (int k = 0; k < d; ++k)
            out << (k ? " " : "") << 0.2 + 0.1 * (k + 1);
        out << "\n";
      }
      {
        std::ofstream out(af);
        out << "1 0 0 0 1 0 0 0 1\n";
      }
      const fs::path inF =
          dir / ("spin_cluster_in" + std::to_string(A) + ".txt");
      const fs::path outF =
          dir / ("spin_cluster_out" + std::to_string(A) + ".txt");
      const fs::path recF =
          dir / ("spin_cluster_rec" + std::to_string(A) + ".txt");
      const std::string imp =
          std::string("\"") + GAUSSCODE_BINARY + "\" basis import " +
          (A == 5 ? "n-alpha" : "a6") + " --kind spin-local --out \"" +
          inF.string() + "\" --widths \"" + wf.string() + "\" --directions \"" +
          df.string() + "\" --alpha-widths \"" + af.string() +
          "\" --traps 20 > /dev/null "
          "2>&1";
      CHECK(std::system(imp.c_str()) == 0);
      std::string svmCmd = std::string("\"") + GAUSSCODE_BINARY + "\" svm " +
                           (A == 5 ? "n-alpha" : "a6") + " --basis \"" +
                           inF.string() + "\" --out \"" + outF.string() +
                           "\" --candidates \"" + cf.string() +
                           "\" --shapes 2 --batch 1 --seed 991";
      if (A == 5)
        svmCmd += " --channel S";
      svmCmd += " --record \"" + recF.string() + "\" > /dev/null 2>&1";
      CHECK(std::system(svmCmd.c_str()) == 0);
      const Fixture fin = readFixture(inF.string());
      const Fixture fout = readFixture(outF.string());
      const Interaction spin = defaultInteraction("spin-local");
      const double e0 =
          clusterSpinReferenceStates(A, fin.basis, spin, 0, 20.0, 1e-8,
                                     A == 6 ? 1e-8 : 0.0, pc)
              .values[0];
      const double e1 =
          clusterSpinReferenceStates(A, fout.basis, spin, 0, 20.0, 1e-8,
                                     A == 6 ? 1e-8 : 0.0, pc)
              .values[0];
      CHECK(fout.force.kind == "spin-local");
      CHECK(fout.basis.shapes == 2);
      CHECK(e1 < e0);
      std::ifstream rin(recF);
      std::string rline;
      std::getline(rin, rline);
      CHECK(rline.find(" generator=native-svm-v1 ") != std::string::npos);
      if (A == 5)
        CHECK(rline.find(" svm_channel=S ") != std::string::npos);
      std::printf("  CLI A=%d spin-local cluster svm: E %.9f -> %.9f "
                  "(%d shapes)\n",
                  A, e0, e1, fout.basis.shapes);
      // R94: cluster L=2 / SD reference SVM through the same fixture.
      const std::string chL2 = A == 5 ? "SD" : "D";
      const fs::path outL2 =
          dir / ("cluster_l2_out" + std::to_string(A) + ".txt");
      const fs::path recL2 =
          dir / ("cluster_l2_rec" + std::to_string(A) + ".txt");
      const std::string svmL2 =
          std::string("\"") + GAUSSCODE_BINARY + "\" svm " +
          (A == 5 ? "n-alpha" : "a6") + " --basis \"" + inF.string() +
          "\" --out \"" + outL2.string() + "\" --candidates \"" + cf.string() +
          "\" --shapes 2 --batch 1 --seed 991 --channel " + chL2 +
          " --record \"" + recL2.string() + "\" > /dev/null 2>&1";
      CHECK(std::system(svmL2.c_str()) == 0);
      const Fixture fl2 = readFixture(outL2.string());
      CHECK(fl2.hasL2Basis && fl2.l2Basis.shapes == 2 && fl2.basis.shapes == 2);
      CHECK(fl2.basisHash == fixtureBasisHash(fl2.basis, &fl2.l2Basis));
      const ExplicitSectorStates sl20 = clusterOrbitalReferenceStates(
          A, fin.basis, fin.basis, spin, chL2 == "SD", 20.0, 1e-8, pc);
      const ExplicitSectorStates sl21 = clusterOrbitalReferenceStates(
          A, fl2.basis, fl2.l2Basis, spin, chL2 == "SD", 20.0, 1e-8, pc);
      CHECK(sl21.values[0] < sl20.values[0]);
      std::ifstream rl2in(recL2);
      std::string rl2line;
      std::getline(rl2in, rl2line);
      CHECK(rl2line.find(" svm_channel=" + chL2 + " ") != std::string::npos);
      CHECK(rl2line.find(" cluster_channel=" + chL2 + " ") !=
            std::string::npos);
      CHECK(rl2line.find(" l2_shapes=2 ") != std::string::npos);
      CHECK(rl2line.find(" l2_rank=") != std::string::npos);
      std::printf("  CLI A=%d cluster L2 %s SVM OK\n", A, chL2.c_str());
      // R96: cluster Stage B coupled-reference SVM via table-driven inventory.
      {
        NNTable sb;
        sb.p = {0.4, 0.8};
        sb.w = {0.2, 0.15};
        sb.s1s0 = {0.5, 0.1, 0.1, 0.3};
        sb.s3s1 = {0.3, -0.05, -0.05, 0.2};
        sb.sd = {1.0, 0.2, 0.2, 0.5};
        sb.ds = sb.sd;
        sb.d3d1 = {0.8, 0.2, 0.2, 0.6};
        const fs::path sbTable =
            dir / ("stageb_table" + std::to_string(A) + ".txt");
        writeNNTable(sbTable.string(), sb);
        const fs::path sbInv =
            dir / ("stageb_inv" + std::to_string(A) + ".inv");
        {
          std::ofstream out(sbInv);
          out << "gausscode operator inventory v1\n"
                 "prescription = table-driven\n"
                 "pieces = incremental\n"
                 "term label=nn-h0 kind=NNTablePotential placement=H0 "
                 "strength=1 "
                 "regulator=none source=test table="
              << sbTable.string() << "\n";
        }
        const fs::path sbw = dir / ("stageb_w" + std::to_string(A) + ".txt");
        const fs::path sbd = dir / ("stageb_d" + std::to_string(A) + ".txt");
        {
          std::ofstream out(sbw);
          out << std::setprecision(17);
          for (int a = 0; a < d; ++a) {
            for (int c = 0; c < d; ++c) {
              if (c)
                out << ' ';
              out << ((a == c)
                          ? (1.0 + 0.13 * a)
                          : 0.015 * (a + c + 1) + 0.004 * (a + 1) * (c + 1));
            }
            out << "\n";
          }
        }
        {
          std::ofstream out(sbd);
          for (int a = 0; a < d; ++a)
            out << (a ? " " : "") << 0.11 * (a + 1);
          out << "\n";
        }
        const fs::path sbIn = dir / ("stageb_in" + std::to_string(A) + ".txt");
        const fs::path sbOut =
            dir / ("stageb_out" + std::to_string(A) + ".txt");
        const fs::path sbRec =
            dir / ("stageb_rec" + std::to_string(A) + ".txt");
        const std::string sbImp =
            std::string("\"") + GAUSSCODE_BINARY + "\" basis import " +
            (A == 5 ? "n-alpha" : "a6") + " --kind spin-local --out \"" +
            sbIn.string() + "\" --widths \"" + sbw.string() +
            "\" --directions \"" + sbd.string() + "\" --alpha-widths \"" +
            af.string() + "\" --traps 20 > /dev/null 2>&1";
        CHECK(std::system(sbImp.c_str()) == 0);
        const std::string sbCmd = std::string("\"") + GAUSSCODE_BINARY +
                                  "\" svm " + (A == 5 ? "n-alpha" : "a6") +
                                  " --basis \"" + sbIn.string() +
                                  "\" --out \"" + sbOut.string() +
                                  "\" --inventory \"" + sbInv.string() +
                                  "\" --channel SD --iterate-tensor --shapes 2 "
                                  "--batch 1 --seed 991 --record \"" +
                                  sbRec.string() + "\" > /dev/null 2>&1";
        CHECK(std::system(sbCmd.c_str()) == 0);
        const Fixture fsb = readFixture(sbOut.string());
        CHECK(fsb.hasL2Basis && fsb.l2Basis.shapes == 2);
        std::ifstream rsin(sbRec);
        std::string rsline;
        std::getline(rsin, rsline);
        CHECK(rsline.find(" tensor_mode=iterated ") != std::string::npos);
        CHECK(rsline.find(" reference_blocks=2 ") != std::string::npos);
        CHECK(rsline.find(" l2_shapes=") != std::string::npos);
        std::printf("  CLI A=%d cluster Stage B %s SVM OK\n", A,
                    (A == 5 ? "n-alpha" : "a6"));

        // R99: CLI direct separable-pair SVM for all direct cluster
        // channels (force.separablePair override).
        {
          Interaction fsepCli = fin.kernelForce;
          fsepCli.separablePair = SeparablePairForce{-17.0, 1.8, -9.0, 1.25};
          std::vector<std::string> svmChannels;
          if (A == 5)
            svmChannels = {"S", "P", "D", "SD"};
          else
            svmChannels = {"", "D", "SD"};
          auto recordField = [](const std::string &line,
                                const std::string &key) {
            const std::string item = " " + key + "=";
            const size_t p0 = line.find(item);
            if (p0 == std::string::npos)
              return std::string();
            const size_t b = p0 + item.size();
            const size_t e = line.find(' ', b);
            return line.substr(b, e == std::string::npos ? e : e - b);
          };
          for (const std::string &ch : svmChannels) {
            const std::string tag = ch.empty() ? "L0" : ch;
            const fs::path sbSepOut =
                dir / ("seppair_out" + std::to_string(A) + tag + ".txt");
            const fs::path sbSepRec =
                dir / ("seppair_rec" + std::to_string(A) + tag + ".txt");
            std::string sepCmd =
                std::string("\"") + GAUSSCODE_BINARY + "\" svm " +
                (A == 5 ? "n-alpha" : "a6") + " --basis \"" + inF.string() +
                "\" --out \"" + sbSepOut.string() +
                "\" --separable-pair -17,1.8,-9,1.25 --shapes 2 --batch 1 "
                "--seed 991 --record \"" +
                sbSepRec.string() + "\"";
            if (!ch.empty())
              sepCmd += " --channel " + ch;
            sepCmd += " > /dev/null 2>&1";
            CHECK(std::system(sepCmd.c_str()) == 0);
            const Fixture fsep = readFixture(sbSepOut.string());
            CHECK(fsep.kernelForce.separablePair.has_value());
            if (fsep.kernelForce.separablePair) {
              CHECK_CLOSE(fsep.kernelForce.separablePair->singletMev, -17.0,
                          1e-14);
              CHECK_CLOSE(fsep.kernelForce.separablePair->tripletMev, -9.0,
                          1e-14);
            }
            double expected = 0.0;
            if (ch == "D" || ch == "SD") {
              const bool includeL0 = ch == "SD";
              expected = clusterOrbitalReferenceStates(A, fin.basis, fin.basis,
                                                       fsepCli, includeL0, 20.0,
                                                       1e-8, pc)
                             .values[0];
            } else {
              const int ell = ch == "P" ? 1 : 0;
              expected =
                  clusterSpinReferenceStates(A, fin.basis, fsepCli, ell, 20.0,
                                             1e-8, A == 6 ? 1e-8 : 0.0, pc)
                      .values[0];
            }
            std::ifstream rsinp(sbSepRec);
            std::string rslsep;
            std::getline(rsinp, rslsep);
            CHECK(rslsep.find(" status=") != std::string::npos);
            const double got = std::stod(recordField(rslsep, "initial_energy"));
            CHECK_CLOSE(got, expected,
                        1e-9 * std::max(1.0, std::fabs(expected)));
            if (ch == "D" || ch == "SD")
              CHECK(fsep.hasL2Basis && fsep.l2Basis.shapes == 2);
          }
          std::printf("  CLI A=%d direct separable-pair SVM (all channels) "
                      "OK\n",
                      A);
        }
      }
    }

    // R59: table-driven reference SVM (--inventory, H0 table).
    {
      const fs::path nnDir =
          fs::path(GAUSSCODE_SOURCE_DIR) / "cpp/tests/fixtures/nn";
      const fs::path inv = dir / "svm_table.inv";
      {
        std::ofstream out(inv);
        out << "gausscode operator inventory v1\n"
               "prescription = table-driven\n"
               "pieces = incremental\n"
               "term label=nn-h0 kind=NNTablePotential placement=H0 strength=1 "
               "regulator=gaussian source=fdv2 table="
            << (nnDir / "pionlessG_600_h0.txt").string() << "\n";
      }
      const fs::path tOut = dir / "table_spin_out.txt";
      const fs::path tRec = dir / "table_spin.record";
      const std::string tCmd =
          std::string("\"") + GAUSSCODE_BINARY + "\" svm triton --basis \"" +
          spinInit.string() + "\" --inventory \"" + inv.string() +
          "\" --out \"" + tOut.string() +
          "\" --shapes 12 --batch 3 --seed 38603 --record \"" + tRec.string() +
          "\" > /dev/null 2>&1";
      CHECK(std::system(tCmd.c_str()) == 0);
      const Fixture tf = readFixture(tOut.string());
      const Interaction fz =
          makeInteraction("spin-local", 2.06472, 0.0, 0.0, true, true, true);
      const NNTable h0 = readNNTable((nnDir / "pionlessG_600_h0.txt").string());
      const TablePotentialSet tset = makeTablePotentialSet(
          TablePieces::Incremental, std::make_shared<NNTable>(h0), nullptr,
          nullptr);
      const double tInit =
          explicitSectorStates(3, sfi.basis, fz, tset, 1, 1, 0.0, 1e-8, pc, 0)
              .values[0];
      const double tFinal =
          explicitSectorStates(3, tf.basis, fz, tset, 1, 1, 0.0, 1e-8, pc, 0)
              .values[0];
      CHECK(tf.hasSector && tf.generator == "native-svm-v1" &&
            tf.generatorFamily == "trial");
      CHECK(tf.kernelForce.kind == "spin-local" &&
            tf.kernelForce.strengthMev == 0.0 && tf.kernelForce.spinMev == 0.0);
      CHECK(tFinal < tInit);
      std::ifstream tin(tRec);
      std::string tline;
      std::getline(tin, tline);
      CHECK(tline.find(" h0=table h0_table_sha256=") != std::string::npos);
      CHECK(tline.find("h0_table_sha256=" + h0.sha256) != std::string::npos);
      CHECK(tline.find(" nn_parameters_h0=") != std::string::npos);
      CHECK(tline.find(" pieces=incremental ") != std::string::npos);
      CHECK(tline.find(" consumed_blocks=1S0,3S1,SD,DS,D3D1 ") !=
            std::string::npos);
      CHECK(tline.find(" ignored_blocks=none ") != std::string::npos);
      CHECK(tline.find(" l2_shapes=0 ") != std::string::npos);
      // --nn-table is rejected in the svm command.
      const fs::path rejectOut = dir / "reject_out.txt";
      const std::string ntCmd =
          std::string("\"") + GAUSSCODE_BINARY + "\" svm triton --basis \"" +
          spinInit.string() + "\" --nn-table \"" +
          (nnDir / "pionlessG_600_h0.txt").string() + "\" --out \"" +
          rejectOut.string() + "\" > /dev/null 2>&1";
      CHECK(std::system(ntCmd.c_str()) != 0);
      // A non-table-driven inventory is rejected for svm --inventory.
      const fs::path su4Inv = dir / "svm_su4.inv";
      {
        std::ofstream out(su4Inv);
        out << "gausscode operator inventory v1\n"
               "prescription = su4-study\n"
               "term label=nn-common kind=NNCommon strength=-30 "
               "range_fm=2.0 regulator=none source=x\n";
      }
      const std::string su4Cmd =
          std::string("\"") + GAUSSCODE_BINARY + "\" svm triton --basis \"" +
          spinInit.string() + "\" --inventory \"" + su4Inv.string() +
          "\" --out \"" + rejectOut.string() + "\" > /dev/null 2>&1";
      CHECK(std::system(su4Cmd.c_str()) != 0);
      // Determinism: a second run reproduces the record.
      const fs::path tOut2 = dir / "table_spin_out2.txt";
      const fs::path tRec2 = dir / "table_spin2.record";
      const std::string tCmd2 =
          std::string("\"") + GAUSSCODE_BINARY + "\" svm triton --basis \"" +
          spinInit.string() + "\" --inventory \"" + inv.string() +
          "\" --out \"" + tOut2.string() +
          "\" --shapes 12 --batch 3 --seed 38603 --record \"" + tRec2.string() +
          "\" > /dev/null 2>&1";
      CHECK(std::system(tCmd2.c_str()) == 0);
      std::ifstream tin2(tRec2);
      std::string tline2;
      std::getline(tin2, tline2);
      CHECK(tline == tline2);
      std::printf("  CLI table-H0 svm: E %.9f -> %.9f (%d shapes)\n", tInit,
                  tFinal, tf.basis.shapes);
    }

    fs::remove_all(dir);
  });
  // R67: separate L=1 (odd-parity) explicit reference SVM and L=1 solve.
  gausscode_test::runSelectedSection(selection, "l1", [&]() {
    Interaction force =
        makeInteraction("spin-local", 1.8, -8.0, 0.0, true, true, true);
    Basis init;
    init.particles = 3;
    init.dim = 2;
    init.shapes = 2;
    init.widths = {1.1, 0.35, 0.35, 0.85, 0.9, -0.2, -0.2, 1.2};
    init.directions = {0.8, -0.3, -0.4, 0.6};
    Basis pool;
    pool.particles = 3;
    pool.dim = 2;
    pool.shapes = 1;
    pool.widths = {0.75, 0.2, 0.2, 0.95};
    pool.directions = {0.5, 0.8};
    SvmBasisGenerator gen = [pool](int batch, uint64_t) {
      return batch == 0 ? pool : Basis{};
    };
    SvmOptions opt;
    opt.maxShapes = 3;
    opt.energyTolerance = 1e-10;
    opt.overlapTolerance = 1e-8;
    opt.trapMev = 20.0;
    opt.physConst = pc;
    opt.referenceOrbitalL = 1;
    const SvmResult r = explicitReferenceSvm(3, force, init, gen, 1, 1, opt);
    CHECK(r.referenceOrbitalL == 1 && r.accepted >= 1 && r.basis.shapes == 3);
    CHECK(std::isfinite(r.finalEnergy) &&
          r.finalEnergy <= r.initialEnergy + 1e-12);
    // Width-only L=1 candidates receive deterministic nonzero directions.
    {
      Basis poolNoDir = pool;
      poolNoDir.directions.clear();
      SvmBasisGenerator genNoDir = [poolNoDir](int batch, uint64_t) {
        return batch == 0 ? poolNoDir : Basis{};
      };
      const SvmResult rNoDir =
          explicitReferenceSvm(3, force, init, genNoDir, 1, 1, opt);
      CHECK(rNoDir.basis.shapes == r.basis.shapes);
      CHECK((int)rNoDir.basis.directions.size() ==
            rNoDir.basis.shapes * rNoDir.basis.dim);
      for (int i = 0; i < rNoDir.basis.shapes; ++i) {
        double n2 = 0.0;
        for (int k = 0; k < rNoDir.basis.dim; ++k) {
          const double v =
              rNoDir.basis.directions[(size_t)i * rNoDir.basis.dim + k];
          n2 += v * v;
        }
        CHECK(n2 > 0.0);
      }
    }
    // L=1 checkpoint restore preserves the basis directions.
    {
      const fs::path l1ck = fs::temp_directory_path() /
                            ("gausscode_test_svm_l1ck_" +
                             std::to_string((long long)getpid()) + ".ckpt");
      fs::remove(l1ck);
      SvmOptions ckOpt = opt;
      ckOpt.checkpointPath = l1ck.string();
      const SvmResult rCk =
          explicitReferenceSvm(3, force, init, gen, 1, 1, ckOpt);
      SvmOptions resOpt = ckOpt;
      resOpt.resumeCheckpoint = true;
      const SvmResult rRes =
          explicitReferenceSvm(3, force, init, gen, 1, 1, resOpt);
      CHECK(rRes.basis.shapes == rCk.basis.shapes);
      CHECK(rRes.basis.directions == rCk.basis.directions);
      CHECK_CLOSE(rRes.finalEnergy, rCk.finalEnergy,
                  1e-9 * std::max(1.0, std::fabs(rCk.finalEnergy)));
      fs::remove(l1ck);
    }
    SvmOptions bad = opt;
    bad.referenceOrbitalL = 2;
    bool threw = false;
    try {
      (void)explicitReferenceSvm(3, force, init, gen, 1, 1, bad);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    // Table-driven L=1 reference H0 uses the H0 S-wave blocks.
    NNTable table = separableTable(glTailGrid(16, 8, 8.0), -8.0, 1.5);
    table.scalar.clear();
    table.preset = "manuf_table";
    table.regulator = "gaussian";
    table.gaussianPower = 2;
    table.nz = 16;
    table.lambdaRegMev = 600.0;
    table.channels = "";
    table.hbarC = pc.hbarC;
    table.massN = pc.massN;
    const TablePotentialSet set = makeTablePotentialSet(
        TablePieces::Incremental, std::make_shared<NNTable>(table), nullptr,
        nullptr);
    Interaction f0 =
        makeInteraction("spin-local", 1.8, 0.0, 0.0, true, true, true);
    PerturbativeSectorSpec spec;
    spec.particles = 3;
    spec.basis0 = init;
    spec.basis2 = init;
    spec.force = f0;
    spec.tables = std::make_shared<TablePotentialSet>(set);
    spec.twoS = 1;
    spec.twoT = 1;
    spec.overlapTolerance = 1e-8;
    spec.physConst = pc;
    SvmOptions topt = opt;
    topt.trapMev = 0.0;
    const SvmResult rt = explicitReferenceSvm(spec, init, gen, topt);
    const ExplicitSectorStates st = buildReferenceSpace(spec, 1);
    CHECK(rt.referenceOrbitalL == 1 && std::isfinite(rt.finalEnergy));
    CHECK_CLOSE(rt.initialEnergy, st.values[0],
                1e-10 * std::max(1.0, std::fabs(st.values[0])));
    // solveExplicitSector accepts an L=1 odd-parity spin-local sector.
    const SolveResult sr = solveExplicitSector(
        3, init, force, {0.0}, 1, 1e-8, Sector{3, 1, 1, 1, 1, -1}, nullptr, pc);
    CHECK(sr.levels.size() == 1 && std::isfinite(sr.levels[0].energyMev));
    std::printf("  L=1 reference SVM: E %.9f -> %.9f (%d shapes), "
                "solveExplicitSector %.9f MeV\n",
                r.initialEnergy, r.finalEnergy, r.basis.shapes,
                sr.levels[0].energyMev);
  });
  return gausscode_test::finish("TestSvm");
}
