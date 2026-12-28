#ifndef GAUSSCODE_RESPONSESVMS_H
#define GAUSSCODE_RESPONSESVMS_H

// Legacy/extended adapter entry points for response SVM against the full
// PerturbativeSystem/PerturbativeSectorSpec driver. The view-based selector
// lives in ResponseSvm.h and does not depend on PerturbativeSector.

#include <vector>

#include "gausscode/PerturbativeSector.h"
#include "gausscode/ResponseSvm.h"

namespace gausscode {

std::vector<std::vector<double>>
responseCandidatesFromBlocks(const PerturbativeSystem &system,
                             bool includeReferenceSectorExcited = true);
ResponseSvmResult
selectResponseSvm(const PerturbativeSystem &system,
                  const ResponseSvmOptions &options = ResponseSvmOptions{},
                  const std::vector<std::vector<double>> *candidates = nullptr);

// R55 (O24): new response-shape SVM beyond the retained space. Each shape
// of `candidates` (widths and L=2 directions) is appended to the response
// basis2; its trial system is rebuilt (L=2 channel blocks + source
// assembly via buildPerturbativeSystem) and the greedy gain is the drop of
// the iterated E2 in the rebuilt full retained response space. Accepted
// shapes are cached in the running basis2/system; the final system is
// passed through the retained-ket response SVM.
struct ResponseShapeSvmOptions {
  int maxShapes{0}; // 0: until no gain above gainTolerance (or exhausted)
  double gainTolerance{1e-10};
  bool compareWithFull{false};
  ResponseSvmOptions ketOptions{};
};
struct ResponseShapeSvmResult {
  SvmStatus status{SvmStatus::Stagnated};
  std::vector<int> selected;
  Basis basis2;              // final response basis (base + selected shapes)
  PerturbativeSystem system; // rebuilt system for the final basis2
  ResponseSvmResult ketSelection;
  PerturbativeLevel level;
  double initialE2Iter{0.0};
  double finalE2Iter{0.0};
  double fullE2Iter{0.0}; // with compareWithFull: base + all candidates
  std::vector<double> selectedGains;
};
ResponseShapeSvmResult
selectResponseShapes(const PerturbativeSectorSpec &baseSpec,
                     const Basis &candidates,
                     const ResponseShapeSvmOptions &options = {});

} // namespace gausscode

#endif
