// P8b-1 response-state SVM gates: candidate extraction from perturbative
// response blocks, exact Hylleraas gain formula vs direct minimization,
// nested greedy selection, and comparison with the full P6 driver.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/BasisGen.h"
#include "gausscode/EftOperators.h"
#include "gausscode/Momentum.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"
#include "gausscode/ResponseSvm.h"
#include "gausscode/ResponseSvmSpec.h"

using namespace gausscode;

namespace {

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

double dotv(const std::vector<double> &a, const std::vector<double> &b) {
  double s = 0.0;
  for (size_t i = 0; i < a.size(); ++i)
    s += a[i] * b[i];
  return s;
}

} // namespace

int main() {
  const double tol = 1e-8;
  const PhysConst pc;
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
  const Basis tri0 = makeBasis(3, W3, {0, 0, 0, 0});
  const Basis tri2 = makeBasis(3, W3, {1.0, 0.0, 0.6, 0.8});
  const Interaction spin = defaultInteraction("spin-local");
  PerturbativeSectorSpec spec;
  spec.particles = 3;
  spec.basis0 = tri0;
  spec.basis2 = tri2;
  spec.force = spin;
  spec.twoS = 1;
  spec.twoT = 1;
  spec.overlapTolerance = tol;
  spec.physConst = pc;
  SectorOperatorGroup tensor;
  tensor.name = "tensor";
  tensor.operatorId = "tensor|test";
  tensor.tensorTerms = {{&tens.sd, 0, 2, 1, 1, 0, 1.0, &tens},
                        {&tens.ds, 2, 0, 1, 1, 0, 1.0, &tens},
                        {&tens.d3d1, 2, 2, 1, 1, 0, 1.0, &tens}};
  spec.w1 = {tensor};
  const PerturbativeSystem sys = buildPerturbativeSystem(spec);
  const PerturbativeLevel full = solvePerturbativeSystem(sys);
  // 1. Candidate extraction from retained blocks.
  const std::vector<std::vector<double>> cands =
      responseCandidatesFromBlocks(sys, true);
  CHECK((int)cands.size() == sys.responseKets);
  double worstOrtho = 0.0;
  for (size_t a = 0; a < cands.size(); ++a) {
    CHECK_CLOSE(dotv(sys.reference, cands[a]), 0.0, 1e-12);
    CHECK_CLOSE(dotv(cands[a], cands[a]), 1.0, 1e-12);
    if (a > 0) {
      worstOrtho =
          std::max(worstOrtho, std::fabs(dotv(cands[a], cands[a - 1])));
    }
  }
  CHECK(worstOrtho < 1e-10);
  // 2. Greedy selection with a budget of 5: exact gain formula, direct
  // minimization equality, and monotone decrease of the Hylleraas functional.
  ResponseSvmOptions opt;
  opt.maxKets = 5;
  const ResponseSvmResult r5 = selectResponseSvm(sys, opt, &cands);
  CHECK(r5.accepted == 5 && r5.responseKets == 5);
  CHECK(r5.status == SvmStatus::BudgetExhausted);
  CHECK_CLOSE(r5.finalE2Iter, -0.461647408, 1e-7);
  double gainSum = 0.0;
  for (double g : r5.selectedGains)
    gainSum += g;
  CHECK_CLOSE(r5.finalE2Iter, -gainSum,
              1e-9 * std::max(1.0, std::fabs(r5.finalE2Iter)));
  const PerturbationResult direct = perturbSecondOrder(
      sys.space.h0, sys.space.dim, sys.reference, sys.w1.sources, r5.response,
      r5.responseKets, sys.w2Direct, sys.ptOptions);
  CHECK_CLOSE(direct.e2Iter, r5.finalE2Iter,
              1e-10 * std::max(1.0, std::fabs(r5.finalE2Iter)));
  // 3. Unbudgeted selection: zero-gain candidates stop the greedy run but
  // the selected response reproduces the full P6 response E2Iter exactly.
  ResponseSvmOptions all;
  all.compareWithFull = true;
  const ResponseSvmResult ra = selectResponseSvm(sys, all, &cands);
  CHECK(ra.accepted > 5 && ra.accepted <= (int)cands.size());
  CHECK_CLOSE(ra.finalE2Iter, full.e2Iter,
              1e-9 * std::max(1.0, std::fabs(full.e2Iter)));
  CHECK_CLOSE(ra.fullE2Iter, full.e2Iter, 1e-12);
  CHECK(ra.status == SvmStatus::Converged);
  CHECK(ra.minPivot > 0.0);
  CHECK(ra.rejected == (int)cands.size() - ra.accepted);
  double worstPair = 0.0;
  for (size_t a = 0; a < cands.size(); ++a)
    for (size_t b = 0; b < a; ++b)
      worstPair = std::max(worstPair, std::fabs(dotv(cands[a], cands[b])));
  CHECK(worstPair < 1e-12);
  {
    std::vector<std::vector<double>> bad = cands;
    bad[0] = cands[1];
    bool threw = false;
    try {
      selectResponseSvm(sys, ResponseSvmOptions{}, &bad);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
  }
  {
    // Two-source selection: each component (and the cross term) agrees
    // with the full driver, not only the possibly cancelling total.
    PerturbativeSystem split = sys;
    const std::vector<double> src = sys.w1.sources[0].values;
    PerturbationSource a, b;
    a.name = "a";
    b.name = "b";
    a.values.resize(src.size());
    b.values.resize(src.size());
    for (size_t k = 0; k < src.size(); ++k) {
      const double delta = ((k % 2 == 0) ? 1.0 : -1.0) * 0.15 * src[k];
      a.values[k] = 0.6 * src[k] + delta;
      b.values[k] = 0.4 * src[k] - delta;
    }
    split.w1.sources = {a, b};
    const PerturbativeLevel fullSplit = solvePerturbativeSystem(split);
    ResponseSvmOptions sopt;
    const ResponseSvmResult ssel = selectResponseSvm(split, sopt, &cands);
    CHECK(ssel.status == SvmStatus::Converged && ssel.accepted > 0);
    const PerturbativeLevel selLevel = solvePerturbativeSystemWithResponse(
        split, ssel.response, ssel.responseKets);
    CHECK_CLOSE(selLevel.e2Iter, fullSplit.e2Iter,
                1e-9 * std::max(1.0, std::fabs(fullSplit.e2Iter)));
    CHECK(selLevel.pt.sourceSplit.size() == 4 &&
          fullSplit.pt.sourceSplit.size() == 4);
    double maxRel = 0.0;
    for (size_t k = 0; k < selLevel.pt.sourceSplit.size(); ++k) {
      const double denom =
          std::max(1.0, std::fabs(fullSplit.pt.sourceSplit[k]));
      maxRel = std::max(maxRel, std::fabs(selLevel.pt.sourceSplit[k] -
                                          fullSplit.pt.sourceSplit[k]) /
                                    denom);
    }
    CHECK(maxRel < 1e-8);
    std::printf("  two-source split: %d kets, sourceSplit max rel %.2e\n",
                ssel.accepted, maxRel);
  }
  const PerturbationResult directAll = perturbSecondOrder(
      sys.space.h0, sys.space.dim, sys.reference, sys.w1.sources, ra.response,
      ra.responseKets, sys.w2Direct, sys.ptOptions);
  CHECK_CLOSE(directAll.e2Iter, full.e2Iter,
              1e-9 * std::max(1.0, std::fabs(full.e2Iter)));
  const PerturbativeLevel selectedLevel =
      solvePerturbativeSystemWithResponse(sys, ra.response, ra.responseKets);
  CHECK_CLOSE(selectedLevel.e2Iter, full.e2Iter,
              1e-9 * std::max(1.0, std::fabs(full.e2Iter)));
  CHECK_CLOSE(selectedLevel.matterRadius.r, full.matterRadius.r, 1e-9);
  CHECK_CLOSE(selectedLevel.matterRadius.delta, full.matterRadius.delta, 1e-8);
  std::printf("  response SVM: candidates %d, 5-ket E2 %.9f (direct %.9f), "
              "full-selected %d kets E2 %.9f (driver %.9f, status %s)\n",
              (int)cands.size(), r5.finalE2Iter, direct.e2Iter, ra.accepted,
              ra.finalE2Iter, full.e2Iter, svmStatusName(ra.status).c_str());
  // 4. Excluding the reference-sector excited candidates removes the
  // block-0 complement but retains the L=2 channel candidates.
  const std::vector<std::vector<double>> noRefBlock =
      responseCandidatesFromBlocks(sys, false);
  CHECK(!noRefBlock.empty() && noRefBlock.size() < cands.size());
  CHECK((int)cands.size() - (int)noRefBlock.size() ==
        sys.space.offsets[1] - sys.space.offsets[0] - 1);
  // 7. R55: new response shapes beyond the retained space (source assembly
  // on each trial L=2 basis rebuild).
  {
    Basis cand;
    cand.particles = 3;
    cand.dim = 2;
    cand.shapes = 2;
    cand.widths = {1.3, 0.45, 0.45, 1.05, 0.8, -0.28, -0.28, 1.45};
    cand.directions = {1.0, 0.0, 0.6, 0.8};
    ResponseShapeSvmOptions one;
    one.maxShapes = 1;
    const ResponseShapeSvmResult r1 = selectResponseShapes(spec, cand, one);
    CHECK(r1.selected.size() == 1 && r1.status == SvmStatus::BudgetExhausted);
    CHECK(r1.selectedGains.size() == 1 && r1.selectedGains[0] > 0.0);
    CHECK(r1.basis2.shapes == spec.basis2.shapes + 1);
    CHECK(r1.finalE2Iter < r1.initialE2Iter);
    const PerturbativeLevel r1Full = solvePerturbativeSystem(r1.system);
    CHECK_CLOSE(r1.ketSelection.finalE2Iter, r1Full.e2Iter,
                1e-9 * std::max(1.0, std::fabs(r1Full.e2Iter)));
    CHECK_CLOSE(r1.level.e2Iter, r1.ketSelection.finalE2Iter, 1e-10);
    ResponseShapeSvmOptions allOpt;
    allOpt.compareWithFull = true;
    const ResponseShapeSvmResult rAll =
        selectResponseShapes(spec, cand, allOpt);
    CHECK(rAll.selected.size() >= r1.selected.size() &&
          rAll.selected.size() <= 2);
    CHECK(rAll.finalE2Iter <= r1.finalE2Iter + 1e-9);
    PerturbativeSectorSpec fullSpec = spec;
    fullSpec.basis2 = concatBasis(spec.basis2, cand);
    const PerturbativeLevel fullShape =
        solvePerturbativeSystem(buildPerturbativeSystem(fullSpec));
    CHECK_CLOSE(rAll.fullE2Iter, fullShape.e2Iter,
                1e-9 * std::max(1.0, std::fabs(fullShape.e2Iter)));
    CHECK_CLOSE(rAll.finalE2Iter, fullShape.e2Iter,
                1e-9 * std::max(1.0, std::fabs(fullShape.e2Iter)));
    std::printf("  response shapes: base E2 %.9f, 1-shape E2 %.9f, all %d "
                "shapes E2 %.9f (full %.9f, status %s)\n",
                r1.initialE2Iter, r1.finalE2Iter, (int)rAll.selected.size(),
                rAll.finalE2Iter, fullShape.e2Iter,
                svmStatusName(rAll.status).c_str());
  }
  return gausscode_test::finish("TestResponseSvm");
}
