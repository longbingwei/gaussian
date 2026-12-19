// P8c production-basis hand-off gates: native reference bases with SVM vs
// fixed solves for A=2..4 and spin-local explicit A=3, plus response-SVM
// convergence against the full P6 response space.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include <unistd.h>

#include "gausscode/BasisGen.h"
#include "gausscode/EftOperators.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Fixture.h"
#include "gausscode/Momentum.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"
#include "gausscode/ResponseSvm.h"
#include "gausscode/Solver.h"
#include "gausscode/Svm.h"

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

Basis makeBasis(int A, const std::vector<std::vector<double>> &w,
                const std::vector<double> &dir) {
  Basis b;
  b.particles = A;
  b.dim = A - 1;
  b.shapes = (int)w.size();
  for (const auto &x : w)
    b.widths.insert(b.widths.end(), x.begin(), x.end());
  b.directions = dir;
  return b;
}

} // namespace

int main() {
  const PhysConst pc;
  const Interaction sep = defaultInteraction("separable");
  // 1. Native SU(4) reference bases: fixed full basis vs SVM-selected subset.
  {
    const int configs[3][3] = {{2, 15, 9}, {3, 21, 9}, {4, 11, 9}};
    for (const auto &cfg : configs) {
      const int A = cfg[0], fixedN = cfg[1], initN = cfg[2];
      const Basis all =
          compactBasis(A, fixedN, A == 2 ? 233 : (A == 3 ? 513 : 817), sep, pc);
      const Basis init = rangeBasis(all, 0, initN);
      const Basis pool = rangeBasis(all, initN, fixedN - initN);
      SvmBasisGenerator gen = [pool](int batch, uint64_t) {
        if (batch == 0)
          return pool;
        return Basis{};
      };
      SvmOptions opt;
      opt.maxShapes = fixedN;
      opt.energyTolerance = 1e-9;
      opt.overlapTolerance = 1e-8;
      const SvmResult svm = referenceSvm(A, sep, init, gen, opt);
      const SolveResult full =
          solveNucleus(A, {0.0}, sep, all, 1, 1e-8, "0", 0.0, nullptr, nullptr,
                       nullptr, EigenOptions{}, nullptr, pc);
      const SolveResult own =
          solveNucleus(A, {0.0}, sep, svm.basis, 1, 1e-8, "0", 0.0, nullptr,
                       nullptr, nullptr, EigenOptions{}, nullptr, pc);
      // Equal-dimension control: the first fixed compact shapes truncated to
      // the SVM-selected shape count.
      const Basis sameDim = rangeBasis(all, 0, svm.basis.shapes);
      const SolveResult same =
          solveNucleus(A, {0.0}, sep, sameDim, 1, 1e-8, "0", 0.0, nullptr,
                       nullptr, nullptr, EigenOptions{}, nullptr, pc);
      const double fullE = full.levels[0].energyMev;
      const double ownE = own.levels[0].energyMev;
      const double sameE = same.levels[0].energyMev;
      CHECK_CLOSE(svm.finalEnergy, ownE, 1e-8 * std::max(1.0, std::fabs(ownE)));
      CHECK(svm.finalEnergy <= ownE + 1e-8);
      CHECK(svm.finalEnergy <= sameE + 1e-8);
      std::printf("  prod reference A=%d: fixed %d/%d E %.9f | fixed@SVM "
                  "%d/%d E %.9f | SVM %d/%d E %.9f\n",
                  A, all.shapes, full.rank, fullE, sameDim.shapes, same.rank,
                  sameE, svm.basis.shapes, own.rank, svm.finalEnergy);
    }
  }
  // 2. Spin-local explicit A=3 production-style reference SVM.
  {
    const Interaction spin = defaultInteraction("spin-local");
    const Basis all = trialShapes(3, spin, 15, 38603, pc);
    const Basis init = rangeBasis(all, 0, 9);
    const Basis pool = rangeBasis(all, 9, 6);
    SvmBasisGenerator gen = [pool](int batch, uint64_t) {
      if (batch == 0)
        return pool;
      return Basis{};
    };
    SvmOptions opt;
    opt.maxShapes = 15;
    opt.energyTolerance = 1e-8;
    opt.overlapTolerance = 1e-8;
    opt.physConst = pc;
    const SvmResult svm = explicitReferenceSvm(3, spin, init, gen, 1, 1, opt);
    const ExplicitSectorStates own =
        explicitSectorStates(3, svm.basis, spin, 1, 1, 0.0, 1e-8, pc, 0);
    const ExplicitSectorStates full =
        explicitSectorStates(3, all, spin, 1, 1, 0.0, 1e-8, pc, 0);
    const Basis sameDim = rangeBasis(all, 0, svm.basis.shapes);
    const ExplicitSectorStates same =
        explicitSectorStates(3, sameDim, spin, 1, 1, 0.0, 1e-8, pc, 0);
    CHECK_CLOSE(svm.finalEnergy, own.values[0],
                1e-8 * std::max(1.0, std::fabs(own.values[0])));
    CHECK(svm.finalEnergy < svm.initialEnergy);
    CHECK(svm.finalEnergy <= same.values[0] + 1e-8);
    std::printf("  prod reference spin-local triton: fixed %d/%d E %.9f | "
                "fixed@SVM %d/%d E %.9f | SVM %d/%d E %.9f\n",
                all.shapes, full.rank, full.values[0], sameDim.shapes,
                same.rank, same.values[0], svm.basis.shapes, own.rank,
                svm.finalEnergy);
  }
  // 3. Response-SVM convergence table on the triton P6 tensor benchmark.
  {
    const double tol = 1e-8;
    const EftRegulator reg{600.0, 2, 197.3269804};
    const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
    const NNTable opeT =
        eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Tensor, 12);
    EftContactCoefficients cc;
    cc.c2sdMevFm5 = 0.3;
    const NNTable contact = eftContactTable(grid, cc, reg);
    NNTable tens = opeT;
    for (size_t k = 0; k < tens.sd.size(); ++k) {
      tens.sd[k] += contact.sd[k];
      tens.ds[k] += contact.ds[k];
    }
    const std::vector<std::vector<double>> W3 = {{1.1, 0.4, 0.4, 0.9},
                                                 {0.7, -0.25, -0.25, 1.3}};
    PerturbativeSectorSpec spec;
    spec.particles = 3;
    spec.basis0 = makeBasis(3, W3, {0, 0, 0, 0});
    spec.basis2 = makeBasis(3, W3, {1.0, 0.0, 0.6, 0.8});
    spec.force = defaultInteraction("spin-local");
    spec.twoS = 1;
    spec.twoT = 1;
    spec.overlapTolerance = tol;
    spec.physConst = pc;
    SectorOperatorGroup tensor;
    tensor.name = "tensor";
    tensor.operatorId = "tensor|prod";
    tensor.tensorTerms = {{&tens.sd, 0, 2, 1, 1, 0, 1.0, &tens},
                          {&tens.ds, 2, 0, 1, 1, 0, 1.0, &tens},
                          {&tens.d3d1, 2, 2, 1, 1, 0, 1.0, &tens}};
    spec.w1 = {tensor};
    const PerturbativeSystem sys = buildPerturbativeSystem(spec);
    const PerturbativeLevel full = solvePerturbativeSystem(sys);
    const std::vector<std::vector<double>> cands =
        responseCandidatesFromBlocks(sys, true);
    const int cuts[] = {5, 10, 20, 0};
    double prevErr = 1e9;
    for (int cut : cuts) {
      ResponseSvmOptions ropt;
      ropt.maxKets = cut;
      const ResponseSvmResult r = selectResponseSvm(sys, ropt, &cands);
      const double err = std::fabs(r.finalE2Iter - full.e2Iter);
      CHECK(err <= prevErr * (1.0 + 1e-12) + 1e-12);
      prevErr = err;
      std::printf("  prod response: budget %3d -> %2d kets, E2 %.9f (full "
                  "%.9f, err %.2e, %s)\n",
                  cut, r.responseKets, r.finalE2Iter, full.e2Iter, err,
                  svmStatusName(r.status).c_str());
      if (cut == 0) {
        CHECK(r.status == SvmStatus::Converged);
        CHECK_CLOSE(r.finalE2Iter, full.e2Iter,
                    1e-9 * std::max(1.0, std::fabs(full.e2Iter)));
      }
    }
  }
  // 4. Trapped-channel reference SVM (R52): n-alpha S/P and a6 [42] with
  // fixed full, equal-dimension fixed and SVM-selected bases.
  {
    const std::vector<double> traps5 = {1.0};
    const Basis alpha = compactBasis(4, 4, 817, sep, pc);
    const Basis core5 = clusterCore(traps5, sep, 4, 2, 1e-8, false, pc);
    const Basis rel5 = clusterBasis(core5, {0.5, 2.0, 8.0}, pc);
    const Basis comp5 = compactBasis(5, 9, 991, sep, pc);
    const Basis full5 = concatBasis(rel5, comp5);
    const Basis init5 = rangeBasis(full5, 0, rel5.shapes);
    const Basis pool5 = rangeBasis(full5, rel5.shapes, comp5.shapes);
    for (const std::string channel : {"S", "P"}) {
      SvmBasisGenerator gen = [pool5](int batch, uint64_t) {
        if (batch * 4 >= pool5.shapes)
          return Basis{};
        return rangeBasis(pool5, batch * 4,
                          std::min(4, pool5.shapes - batch * 4));
      };
      SvmOptions opt;
      opt.maxShapes = full5.shapes;
      opt.energyTolerance = 1e-8;
      opt.overlapTolerance = 1e-8;
      opt.trapMev = traps5[0];
      opt.ell = channel == "P" ? 1 : 0;
      opt.physConst = pc;
      const SvmResult svm = referenceSvm(5, sep, init5, gen, opt);
      const SolveResult fullRes =
          solveNalpha(traps5, sep, full5, alpha, 1, 1e-8, channel);
      const SolveResult sameRes =
          solveNalpha(traps5, sep, rangeBasis(full5, 0, svm.basis.shapes),
                      alpha, 1, 1e-8, channel);
      const SolveResult ownRes =
          solveNalpha(traps5, sep, svm.basis, alpha, 1, 1e-8, channel);
      const double fullE = fullRes.levels[0].energyMev;
      const double sameE = sameRes.levels[0].energyMev;
      const double ownE = ownRes.levels[0].energyMev;
      CHECK(svm.basis.shapes >= init5.shapes);
      CHECK_CLOSE(svm.finalEnergy, ownE, 1e-8 * std::max(1.0, std::fabs(ownE)));
      CHECK(svm.finalEnergy <= sameE + 1e-7);
      std::printf("  prod trapped n-alpha %s: fixed %d/%d E %.9f | fixed@SVM "
                  "%d/%d E %.9f | SVM %d/%d E %.9f\n",
                  channel.c_str(), full5.shapes, fullRes.levels[0].rank, fullE,
                  svm.basis.shapes, sameRes.levels[0].rank, sameE,
                  svm.basis.shapes, ownRes.levels[0].rank, svm.finalEnergy);
    }
    // A=6 [42] L=0 with primitive normalization scale and 1e-8 floor.
    const std::vector<double> traps6 = {1.0};
    const Basis core6 = clusterCore(traps6, sep, 4, 2, 1e-8, false, pc);
    const Basis full6 = a6Basis(core6, traps6, 2, 8, 1669, sep, pc);
    const Basis init6 = rangeBasis(full6, 0, 10);
    const Basis pool6 = rangeBasis(full6, 10, full6.shapes - 10);
    // Deliver the whole pool as one batch so the greedy selection compares
    // all candidates before the 4-shape budget is reached.
    SvmBasisGenerator gen6 = [pool6](int batch, uint64_t) {
      if (batch == 0)
        return pool6;
      return Basis{};
    };
    SvmOptions opt6;
    opt6.maxShapes = init6.shapes + 4; // budget-limited selection of the pool
    opt6.energyTolerance = 1e-8;
    opt6.overlapTolerance = 1e-8;
    opt6.trapMev = traps6[0];
    opt6.physConst = pc;
    const SvmResult svm6 = referenceSvm(6, sep, init6, gen6, opt6);
    const SolveResult full6Res = solveA6(traps6, sep, full6, alpha, 1, 1e-8);
    const SolveResult same6Res = solveA6(
        traps6, sep, rangeBasis(full6, 0, svm6.basis.shapes), alpha, 1, 1e-8);
    const SolveResult own6Res =
        solveA6(traps6, sep, svm6.basis, alpha, 1, 1e-8);
    CHECK_CLOSE(svm6.finalEnergy, own6Res.levels[0].energyMev,
                1e-8 * std::max(1.0, std::fabs(own6Res.levels[0].energyMev)));
    CHECK(svm6.finalEnergy <= same6Res.levels[0].energyMev + 1e-7);
    std::printf("  prod trapped a6: fixed %d/%d E %.9f | fixed@SVM %d/%d E "
                "%.9f | SVM %d/%d E %.9f\n",
                full6.shapes, full6Res.levels[0].rank,
                full6Res.levels[0].energyMev, svm6.basis.shapes,
                same6Res.levels[0].rank, same6Res.levels[0].energyMev,
                svm6.basis.shapes, own6Res.levels[0].rank, svm6.finalEnergy);
    // CLI smoke: generated n-alpha/a6 fixtures as SVM input, output keeps
    // the alpha block and channel labels; n-alpha selects S or P explicitly.
    const fs::path dir =
        fs::temp_directory_path() /
        ("gausscode_test_trapped_svm_" + std::to_string((long long)getpid()));
    fs::create_directories(dir);
    auto run = [](const std::string &cmd) { return std::system(cmd.c_str()); };
    const fs::path nf = dir / "nalpha.txt";
    const fs::path nout = dir / "nalpha_out.txt";
    const fs::path nrec = dir / "nalpha.record";
    CHECK(run(std::string("\"") + GAUSSCODE_BINARY +
              "\" basis n-alpha --out \"" + nf.string() +
              "\" --traps 1.0 --alpha-shapes 4 --core-shapes 2 "
              "--relative-widths 1 --shapes 9 > /dev/null 2>&1") == 0);
    const Fixture nfi = readFixture(nf.string());
    const int nshapes = nfi.basis.shapes + 2;
    CHECK(run(std::string("\"") + GAUSSCODE_BINARY +
              "\" svm n-alpha --basis \"" + nf.string() + "\" --out \"" +
              nout.string() + "\" --shapes " + std::to_string(nshapes) +
              " --batch 1 --channel P --record \"" + nrec.string() +
              "\" > /dev/null 2>&1") == 0);
    const Fixture nfo = readFixture(nout.string());
    CHECK(nfo.hasAlphaBasis && nfo.channel == "both" &&
          nfo.basis.shapes >= nfi.basis.shapes);
    {
      std::ifstream in(nrec);
      std::string line;
      std::getline(in, line);
      CHECK(line.find(" svm_channel=P ") != std::string::npos);
    }
    const fs::path af = dir / "a6.txt";
    const fs::path aout = dir / "a6_out.txt";
    CHECK(run(std::string("\"") + GAUSSCODE_BINARY + "\" basis a6 --out \"" +
              af.string() +
              "\" --traps 1.0 --alpha-shapes 4 --core-shapes 2 "
              "--relative-widths 1 --shapes 2 > /dev/null 2>&1") == 0);
    const Fixture afi = readFixture(af.string());
    const int ashapes = afi.basis.shapes + 2;
    CHECK(run(std::string("\"") + GAUSSCODE_BINARY + "\" svm a6 --basis \"" +
              af.string() + "\" --out \"" + aout.string() + "\" --shapes " +
              std::to_string(ashapes) + " --batch 1 > /dev/null 2>&1") == 0);
    const Fixture afo = readFixture(aout.string());
    CHECK(afo.hasAlphaBasis && afo.channel == "0+ [42]" &&
          afo.basis.shapes >= afi.basis.shapes);
    fs::remove_all(dir);
  }
  return gausscode_test::finish("TestProductionBasis");
}
