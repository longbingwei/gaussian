// R266: legacy PerturbativeSystem/PerturbativeSector response-SVM and
// response-shape SVM entry points. The view-only response-ket selector used
// by the two-runner analytic engine stays in ResponseSvm.cpp so the new
// engine link closure does not pull the legacy PerturbativeSector driver.
#include "gausscode/ResponseSvmSpec.h"

#include <algorithm>
#include <stdexcept>
#include <utility>
#include <vector>

namespace gausscode {
namespace {

Basis singleShapeBasis(const Basis &src, int idx) {
  Basis out;
  out.particles = src.particles;
  out.dim = src.dim;
  out.shapes = 1;
  const int d = src.dim;
  out.widths.insert(out.widths.end(), src.widths.begin() + (size_t)idx * d * d,
                    src.widths.begin() + (size_t)(idx + 1) * d * d);
  out.directions.insert(out.directions.end(),
                        src.directions.begin() + (size_t)idx * d,
                        src.directions.begin() + (size_t)(idx + 1) * d);
  return out;
}

} // namespace

std::vector<std::vector<double>>
responseCandidatesFromBlocks(const PerturbativeSystem &system,
                             bool includeReferenceSectorExcited) {
  const ResponseSvmView view{&system.space, &system.reference,
                             &system.w1.sources, system.responseKets,
                             system.ptOptions.overlapTolerance};
  return responseCandidatesFromBlocks(view, includeReferenceSectorExcited);
}

ResponseSvmResult
selectResponseSvm(const PerturbativeSystem &system,
                  const ResponseSvmOptions &options,
                  const std::vector<std::vector<double>> *candidatesIn) {
  const ResponseSvmView view{&system.space, &system.reference,
                             &system.w1.sources, system.responseKets,
                             system.ptOptions.overlapTolerance};
  ResponseSvmOptions viewOptions = options;
  viewOptions.compareWithFull = false;
  ResponseSvmResult res = selectResponseSvm(view, viewOptions, candidatesIn);
  if (options.compareWithFull)
    res.fullE2Iter = solvePerturbativeSystem(system).e2Iter;
  return res;
}

ResponseShapeSvmResult
selectResponseShapes(const PerturbativeSectorSpec &baseSpec,
                     const Basis &candidates,
                     const ResponseShapeSvmOptions &options) {
  const int A = baseSpec.particles;
  const int d = A - 1;
  if (candidates.particles != A || candidates.dim != d ||
      candidates.shapes < 1 ||
      (int)candidates.widths.size() != candidates.shapes * d * d ||
      (int)candidates.directions.size() != candidates.shapes * d)
    throw std::invalid_argument(
        "selectResponseShapes: candidate basis does not match the sector");
  PerturbativeSystem currentSystem = buildPerturbativeSystem(baseSpec);
  PerturbativeLevel currentLevel = solvePerturbativeSystem(currentSystem);
  ResponseShapeSvmResult res;
  res.initialE2Iter = currentLevel.e2Iter;
  res.basis2 = baseSpec.basis2;
  const int M = candidates.shapes;
  const int maxShapes =
      options.maxShapes > 0 ? std::min(options.maxShapes, M) : M;
  std::vector<int> selected;
  double currentE2 = currentLevel.e2Iter;
  while ((int)selected.size() < maxShapes) {
    int best = -1;
    double bestGain = options.gainTolerance;
    double bestE2 = 0.0;
    Basis bestBasis2;
    PerturbativeSystem bestSystem;
    PerturbativeLevel bestLevel;
    for (int c = 0; c < M; ++c) {
      if (std::find(selected.begin(), selected.end(), c) != selected.end())
        continue;
      Basis trialBasis2 =
          concatBasis(res.basis2, singleShapeBasis(candidates, c));
      PerturbativeSectorSpec trialSpec = baseSpec;
      trialSpec.basis2 = trialBasis2;
      PerturbativeSystem trialSystem = buildPerturbativeSystem(trialSpec);
      PerturbativeLevel trialLevel = solvePerturbativeSystem(trialSystem);
      const double gain = currentE2 - trialLevel.e2Iter;
      if (gain > bestGain) {
        best = c;
        bestGain = gain;
        bestE2 = trialLevel.e2Iter;
        bestBasis2 = std::move(trialBasis2);
        bestSystem = std::move(trialSystem);
        bestLevel = std::move(trialLevel);
      }
    }
    if (best < 0) {
      res.status =
          selected.empty() ? SvmStatus::Stagnated : SvmStatus::Converged;
      break;
    }
    selected.push_back(best);
    res.selectedGains.push_back(bestGain);
    res.basis2 = std::move(bestBasis2);
    currentSystem = std::move(bestSystem);
    currentLevel = std::move(bestLevel);
    currentE2 = bestE2;
    if ((int)selected.size() == maxShapes) {
      res.status = (int)selected.size() == M ? SvmStatus::Converged
                                             : SvmStatus::BudgetExhausted;
      break;
    }
  }
  res.selected = selected;
  res.system = std::move(currentSystem);
  // Retained-ket selection in the final (enlarged) response space.
  res.ketSelection = selectResponseSvm(res.system, options.ketOptions);
  res.level = solvePerturbativeSystemWithResponse(
      res.system, res.ketSelection.response, res.ketSelection.responseKets);
  res.finalE2Iter = res.ketSelection.finalE2Iter;
  if (options.compareWithFull) {
    PerturbativeSectorSpec fullSpec = baseSpec;
    fullSpec.basis2 = concatBasis(baseSpec.basis2, candidates);
    const PerturbativeSystem fullSystem = buildPerturbativeSystem(fullSpec);
    res.fullE2Iter = solvePerturbativeSystem(fullSystem).e2Iter;
  }
  return res;
}

} // namespace gausscode
