// P8c production-basis hand-off gates: native reference bases with SVM vs
// fixed solves for A=2..4 and spin-local explicit A=3, plus response-SVM
// convergence against the full P6 response space.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "gausscode/BasisGen.h"
#include "gausscode/EftOperators.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Momentum.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"
#include "gausscode/ResponseSvm.h"
#include "gausscode/Solver.h"
#include "gausscode/Svm.h"

using namespace gausscode;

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
  return gausscode_test::finish("TestProductionBasis");
}
