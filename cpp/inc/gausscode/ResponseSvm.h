#ifndef GAUSSCODE_RESPONSESVM_H
#define GAUSSCODE_RESPONSESVM_H
#include <vector>
#include "gausscode/PerturbativeSector.h"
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
  double minPivot{0.0};   // smallest accepted Schur-complement pivot
  std::vector<double> selectedGains;
};
std::vector<std::vector<double>>
responseCandidatesFromBlocks(const PerturbativeSystem &system,
                             bool includeReferenceSectorExcited = true);
ResponseSvmResult
selectResponseSvm(const PerturbativeSystem &system,
                  const ResponseSvmOptions &options = ResponseSvmOptions{},
                  const std::vector<std::vector<double>> *candidates = nullptr);
} // namespace gausscode
#endif
