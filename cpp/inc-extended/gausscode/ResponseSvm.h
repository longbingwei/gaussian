#ifndef GAUSSCODE_RESPONSESVM_H
#define GAUSSCODE_RESPONSESVM_H
#include <vector>
#include "gausscode/Perturbation.h"
#include "gausscode/Svm.h"
// P8b-1 response-state SVM: greedy Hylleraas-functional selection
// (CG_FewBody [eq:pt-hylleraas], [eq:svm-response-gain]) of retained
// response kets (or response blocks) with the exact rank-one gain formula
// and orthonormal candidates orthogonal to the reference. Candidates are
// unit vectors in the retained coordinates; the greedy score sums
// per-source gains so every source component converges.
namespace gausscode {
struct ResponseSvmOptions {
  int maxKets{0}; // 0: select until no gain above gainTolerance
  double gainTolerance{1e-10};
  double pivotTolerance{1e-12};
  bool includeReferenceSectorExcited{true};
  // Opt-in full-driver solve for fullE2Iter (off by default: the CLI solves
  // the selected response itself, so enabling this doubles the work).
  bool compareWithFull{false};
};
struct ResponseSvmResult {
  // Converged: the pool is exhausted to within gainTolerance (or empty).
  // Stagnated: nothing in the pool improved. BudgetExhausted: maxKets.
  SvmStatus status{SvmStatus::Stagnated};
  std::vector<int> selected;
  std::vector<double> response; // dim x selected row-major
  int responseKets{0};
  int accepted{0};
  int rejected{0}; // distinct unselected candidates (M - accepted)
  int fullResponseKets{0};
  double initialE2Iter{0.0};
  double finalE2Iter{0.0};
  double fullE2Iter{0.0}; // only computed with compareWithFull
  double minPivot{0.0};   // smallest accepted Schur-pivot
  std::vector<double> selectedGains;
};
// Narrow engine-independent view used by the analytic runner (no full
// PerturbativeSectorSpec/system assembly needed). compareWithFull is not
// supported on the view overload.
struct ResponseSvmView {
  const RetainedSpace *space{nullptr};
  const std::vector<double> *reference{nullptr};
  const std::vector<PerturbationSource> *sources{nullptr};
  int responseKets{0};
  double overlapTolerance{1e-8};
};
std::vector<std::vector<double>>
responseCandidatesFromBlocks(const ResponseSvmView &view,
                             bool includeReferenceSectorExcited = true);
ResponseSvmResult
selectResponseSvm(const ResponseSvmView &view,
                  const ResponseSvmOptions &options = ResponseSvmOptions{},
                  const std::vector<std::vector<double>> *candidates = nullptr);
} // namespace gausscode
#endif
