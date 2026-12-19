#ifndef GAUSSCODE_RESPONSESVM_H
#define GAUSSCODE_RESPONSESVM_H
#include <vector>
#include "gausscode/PerturbativeSector.h"
#include "gausscode/Svm.h"
// P8b-1 response-state SVM: greedy Hylleraas-functional selection of
// retained response kets (or response blocks) with the exact rank-one gain
// formula and nested orthonormal candidates. Candidate basis vectors live in
// the enlarged retained coordinates and are orthogonal to the reference.
namespace gausscode {
struct ResponseSvmOptions {
  int maxKets{0};
  double gainTolerance{1e-10};
  double pivotTolerance{1e-12};
  bool includeReferenceSectorExcited{true};
};
struct ResponseSvmResult {
  SvmStatus status{SvmStatus::Stagnated};
  std::vector<int> selected;
  std::vector<double> response; // dim x selected row-major
  int responseKets{0};
  int accepted{0};
  int rejected{0};
  int fullResponseKets{0};
  double initialE2Iter{0.0};
  double finalE2Iter{0.0};
  double fullE2Iter{0.0};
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
