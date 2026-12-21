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
#include "gausscode/ExplicitMomentum.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Fixture.h"
#include "gausscode/Momentum.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PpiProduction.h"
#include "gausscode/PhysConst.h"
#include "gausscode/ResponseSvm.h"
#include "gausscode/Sector.h"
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

// Expectation of a primitive matrix in the retained ground state c = C z.
double retainedExpectation(const ExplicitSectorStates &st,
                           const std::vector<double> &prim) {
  const int n = st.map.inputShapes, rank = st.map.rank;
  const std::vector<double> &z = st.vectors[0];
  std::vector<double> c((size_t)n, 0.0);
  for (int a = 0; a < n; ++a)
    for (int r = 0; r < rank; ++r)
      c[(size_t)a] += st.map.C[(size_t)a * rank + r] * z[(size_t)r];
  double e = 0.0;
  for (int a = 0; a < n; ++a) {
    double row = 0.0;
    for (int b = 0; b < n; ++b)
      row += prim[(size_t)a * n + b] * c[(size_t)b];
    e += c[(size_t)a] * row;
  }
  return e;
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
  // 5. Production PPI-inspired fit (PPIG400 Gaussian PWA LECs + fitted
  // scalar 3NF): provenance/conversion anchors, complete W1/W2 inventory,
  // production triton fixture and LO/NLO/N2LO rows.
  {
    const PpiProductionFit fit = ppiProductionFit();
    CHECK(fit.cutoffMev == 400 && fit.hbarC == pc.hbarC &&
          fit.massN == pc.massN);
    CHECK_CLOSE(fit.rangeFm, 2.0 * fit.hbarC / 400.0, 1e-15);
    const double conv = std::pow(fit.hbarC, 3) / fit.massN;
    CHECK_CLOSE(fit.singletContactMevFm3, conv * fit.singletCs[0],
                1e-13 * std::fabs(fit.singletContactMevFm3));
    CHECK_CLOSE(fit.tripletContactMevFm3, conv * fit.tripletCs[0],
                1e-13 * std::fabs(fit.tripletContactMevFm3));
    CHECK_CLOSE(fit.lo.singletMev,
                projectorFromContact(fit.singletContactMevFm3, fit.rangeFm),
                1e-13 * std::fabs(fit.lo.singletMev));
    CHECK_CLOSE(fit.lo.tripletMev,
                projectorFromContact(fit.tripletContactMevFm3, fit.rangeFm),
                1e-13 * std::fabs(fit.lo.tripletMev));
    CHECK(fit.lo.singletMev < 0.0 && fit.lo.tripletMev < 0.0);
    CHECK_CLOSE(fit.lo.singletRangeFm, fit.rangeFm, 0.0);
    CHECK_CLOSE(fit.lo.tripletRangeFm, fit.rangeFm, 0.0);
    CHECK_CLOSE(fit.threeBodyKappaFm2, std::pow(fit.cutoffMev / fit.hbarC, 2),
                1e-14);
    CHECK(fit.threeBodyStrengthMev > 0.0 && fit.threeBodyNloShiftMev < 0.0 &&
          fit.source == "fdv2-chengdu-ppi400-gaussian2-pwa");
    std::printf("  PPI production fit: Lambda %d MeV R %.9f gs %.9f gt %.9f "
                "g3 %.9f dg3nlo %.9f kappa3 %.9f\n",
                fit.cutoffMev, fit.rangeFm, fit.lo.singletMev,
                fit.lo.tripletMev, fit.threeBodyStrengthMev,
                fit.threeBodyNloShiftMev, fit.threeBodyKappaFm2);

    const RadialGrid grid =
        glTailGrid(16, 8, static_cast<double>(fit.cutoffMev) / fit.hbarC);
    const OperatorInventory inv = ppiProductionInventory(grid, 4);
    const std::string rec = orderingRecord(inv);
    CHECK(rec == "prescription=ppi-inspired; "
                 "iterated=3nf-lo(LO),nn-lo-singlet(LO),nn-lo-triplet(LO); "
                 "w1=3nf-lo-nlo(NLO),c2s-nlo(NLO),c2sd-nlo(NLO),c2t-nlo(NLO),"
                 "cp0-nlo(NLO),nn-lo-singlet-nlo(NLO),nn-lo-triplet-nlo(NLO),"
                 "ope-3p0(NLO),ope-central(NLO),ope-tensor(NLO); "
                 "w2=c-n2lo-1s0(N2LO),c-n2lo-3p0(N2LO),c-n2lo-3s1(N2LO),"
                 "c-n2lo-sd(N2LO); 4nf=none; iteration=W1+W2");
    CHECK(inv.terms.size() == 17);
    const InventoryTerm *shift3 = nullptr;
    for (const InventoryTerm &term : inv.terms)
      if (term.label == "3nf-lo-nlo")
        shift3 = &term;
    CHECK(shift3 != nullptr && shift3->kind == InventoryKind::FittedShift &&
          shift3->order == 1 && shift3->shifts == "3nf-lo" &&
          shift3->placement == InventoryPlacement::W1);
    if (shift3 != nullptr) {
      CHECK_CLOSE(shift3->strength, fit.threeBodyNloShiftMev, 1e-15);
      CHECK(shift3->kappaFm2 == 0.0);
      CHECK(shift3->source == "gausscode-triton-binding-nlo-fit-B3-8.4818MeV");
    }
    // Check one production contact table value against the raw fitted LEC
    // polynomial: 1S0 N2LO Cs4 + Cs5 Q^2 + Cs6 p'^2 p^2.
    const InventoryTerm *n2s = nullptr;
    for (const InventoryTerm &term : inv.terms)
      if (term.label == "c-n2lo-1s0")
        n2s = &term;
    CHECK(n2s != nullptr && n2s->table != nullptr);
    if (n2s != nullptr && n2s->table != nullptr) {
      const NNTable &tab = *n2s->table;
      const int i = 2, j = 3;
      const double pp = tab.p[(size_t)i], pm = tab.p[(size_t)j];
      const double lam = fit.cutoffMev / fit.hbarC;
      const double f = std::exp(-(pp * pp + pm * pm) / (lam * lam));
      const double hc2 = fit.hbarC * fit.hbarC;
      const double want =
          conv *
          (fit.singletCs[3] + fit.singletCs[4] * hc2 * (pp * pp + pm * pm) +
           fit.singletCs[5] * hc2 * hc2 * pp * pp * pm * pm) *
          f;
      CHECK_CLOSE(tab.at(tab.s1s0, i, j), want,
                  1e-12 * std::max(1.0, std::fabs(want)));
    }

    const Interaction spin =
        makeInteraction("spin-local", fit.rangeFm, 0.0, 0.0, true, true, true);
    // Production triton fixture: sep_pair + 3NF term round-trip and pinned
    // 12-shape H0 row.
    const fs::path prodFixture = fs::path(GAUSSCODE_SOURCE_DIR) /
                                 "cpp/tests/fixtures/ppi" /
                                 "triton_ppig400.txt";
    const Fixture fx = readFixture(prodFixture.string());
    CHECK(fx.particles == 3 && fx.hasSector && fx.kernelForce.separablePair);
    CHECK(fx.kernelForce.terms.size() == 1);
    if (fx.kernelForce.separablePair)
      CHECK_CLOSE(fx.kernelForce.separablePair->singletMev, fit.lo.singletMev,
                  1e-9 * std::fabs(fit.lo.singletMev));
    const ExplicitSectorStates stFixture = explicitSectorStates(
        3, fx.basis, fx.kernelForce, 1, 1, 0.0, 1e-8, pc, 0);
    CHECK_CLOSE(stFixture.values[0], -7.103094342851, 2e-9);
    // N=80 fit basis reproduces the fitted triton binding energy.
    const Basis b80 = trialShapes(3, spin, 80, 38603, pc);
    Interaction lo = spin;
    lo.separablePair = fit.lo;
    lo.terms = {{3, fit.threeBodyKappaFm2, fit.threeBodyStrengthMev, 1}};
    const ExplicitSectorStates stFit =
        explicitSectorStates(3, b80, lo, 1, 1, 0.0, 1e-8, pc, 0);
    CHECK_CLOSE(stFit.values[0], -8.4818, 5e-6);
    // NLO anchor: all W1 pair terms plus the 3NF FittedShift give
    // E0 + E1 = -8.4818 MeV on the declared N=80 production basis.
    {
      PerturbativeSectorSpec anchor;
      anchor.particles = 3;
      anchor.basis0 = b80;
      anchor.basis2 = b80;
      anchor.force = spin;
      anchor.force.terms = lo.terms;
      anchor.twoS = 1;
      anchor.twoT = 1;
      anchor.overlapTolerance = 1e-8;
      anchor.physConst = pc;
      const PerturbativeSectorSpec filled =
          sectorSpecFromInventory(inv, anchor);
      Basis phys = b80;
      const double r2 = fit.rangeFm * fit.rangeFm;
      for (double &w : phys.widths)
        w /= r2;
      const SpinIsospinSpace space = spinIsospinSpace(3, 1, 1);
      double e1 = 0.0, e1Shift3 = 0.0;
      for (const SectorOperatorGroup &g : filled.w1) {
        double val = 0.0;
        if (!g.pairTerms.empty()) {
          const NNTable &gridTable = *g.pairTerms.front().table;
          const std::vector<double> prim = momentumExplicitPairOperator(
              3, phys, space, gridTable, g.pairTerms);
          val = retainedExpectation(stFit, prim);
        }
        if (!g.manyBodyTerms.empty()) {
          const std::vector<double> prim = explicitSectorManyBodyOperator(
              3, b80, g.manyBodyTerms, fit.rangeFm, 1, 1, 0);
          val = retainedExpectation(stFit, prim);
        }
        e1 += val;
        if (g.name == "3nf-lo-nlo")
          e1Shift3 = val;
      }
      CHECK(std::fabs(e1Shift3) > 1e-4);
      CHECK_CLOSE(stFit.values[0] + e1, -8.4818, 1e-7);
      std::printf("  PPI NLO anchor N=80: E0 %.9f E1 %.9f (3NF shift %.9f) "
                  "total %.9f\n",
                  stFit.values[0], e1, e1Shift3, stFit.values[0] + e1);
    }
    // Production NLO/N2LO perturbative rows on the declared small bases.
    for (int N : {4, 6}) {
      Basis b0 = trialShapes(3, spin, N, 38603, pc);
      Basis b2 = b0;
      for (int i = 0; i < b2.shapes; ++i) {
        b2.directions[(size_t)i * 2] = 1.0;
        b2.directions[(size_t)i * 2 + 1] = 0.0;
      }
      PerturbativeSectorSpec spec;
      spec.particles = 3;
      spec.basis0 = b0;
      spec.basis2 = b2;
      spec.force = spin;
      spec.force.terms = {
          {3, fit.threeBodyKappaFm2, fit.threeBodyStrengthMev, 1}};
      spec.twoS = 1;
      spec.twoT = 1;
      spec.overlapTolerance = 1e-8;
      spec.physConst = pc;
      const PerturbativeSectorSpec filled = sectorSpecFromInventory(inv, spec);
      CHECK(filled.separableH0.has_value());
      if (filled.separableH0) {
        CHECK_CLOSE(filled.separableH0->singletMev, fit.lo.singletMev, 1e-13);
        CHECK_CLOSE(filled.separableH0->tripletRangeFm, fit.rangeFm, 1e-13);
      }
      bool sawOpe3p0 = false, sawShift3 = false;
      for (const SectorOperatorGroup &g : filled.w1) {
        if (g.name == "3nf-lo-nlo") {
          sawShift3 = true;
          CHECK(g.manyBodyTerms.size() == 1);
          if (!g.manyBodyTerms.empty()) {
            CHECK(g.manyBodyTerms[0].bodyRank == 3);
            CHECK_CLOSE(g.manyBodyTerms[0].kappa, fit.threeBodyKappaFm2, 1e-14);
            CHECK_CLOSE(g.manyBodyTerms[0].strengthMev,
                        fit.threeBodyNloShiftMev, 1e-15);
          }
        }
        if (g.name != "ope-3p0")
          continue;
        sawOpe3p0 = true;
        CHECK(g.pairWaveTerms.size() == 1);
        if (!g.pairWaveTerms.empty()) {
          const ExplicitTensorTerm &t = g.pairWaveTerms.front();
          CHECK(t.lp == 1 && t.l == 1 && t.s == 1 && t.j == 0 && t.t == 1);
        }
      }
      CHECK(sawOpe3p0 && sawShift3);
      const PerturbativeLevel lv = perturbSector(filled);
      bool sawShift3Source = false;
      for (const std::string &nm : lv.sourceNames)
        if (nm == "3nf-lo-nlo")
          sawShift3Source = true;
      CHECK(sawShift3Source);
      if (N == 4) {
        CHECK_CLOSE(lv.e0, -5.809210, 1e-5);
        CHECK_CLOSE(lv.e1, -1.980615, 2e-5);
        CHECK_CLOSE(lv.e2, 5.320861, 2e-5);
      } else {
        CHECK_CLOSE(lv.e0, -6.050136, 2e-5);
        CHECK_CLOSE(lv.e1, -1.287847, 2e-5);
        CHECK_CLOSE(lv.e2, 4.555672, 2e-5);
      }
      // The H0 energy equals the direct explicit-sector solve with the same
      // production force and 3NF term.
      const ExplicitSectorStates direct =
          explicitSectorStates(3, b0, lo, 1, 1, 0.0, 1e-8, pc, 0);
      CHECK_CLOSE(lv.e0, direct.values[0],
                  1e-8 * std::max(1.0, std::fabs(direct.values[0])));
      std::printf("  PPI production N=%d: E0 %.6f E1 %.6f E2 %.6f r_m "
                  "%.5f dr %.5f\n",
                  N, lv.e0, lv.e1, lv.e2, lv.matterRadius.r,
                  lv.matterRadius.delta);
    }
  }

  return gausscode_test::finish("TestProductionBasis");
}
