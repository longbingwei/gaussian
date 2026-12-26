#ifndef GAUSSCODE_SVM_INTERNAL_H
#define GAUSSCODE_SVM_INTERNAL_H

// R266: shared internal SVM helpers used by Svm.cpp and SvmSpec.cpp.
// These declarations are private to cpp/src; they are not part of the
// public gausscode API.

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Geometry.h"
#include "gausscode/Interaction.h"
#include "gausscode/Svm.h"

namespace gausscode {
struct NNTable;

namespace svm_detail {

struct Checkpoint {
  Basis basis;
  double energy{0.0};
  int batches{0};
  int accepted{0};
  int rejected{0};
  int spanChanges{0};
  std::string optionsHash;
  std::string codeCommit;
  std::vector<std::string> labels;
  std::vector<double> energies;
  std::vector<double> radii;
  std::vector<double> objectives;
  double objective{0.0};
  bool hasObjective{false};
  Basis l2Basis;
  bool hasL2Basis{false};
};

void appendShape(Basis &dst, const Basis &src, int idx);
Basis removeShape(const Basis &src, int idx);
std::shared_ptr<const NNTable> resolveNNTable(const Interaction &force);
double subspaceObjective(const std::vector<double> &values, int targetLevel);
std::string nnTableOptionsKey(const Interaction &force);
std::string svmOptionsHash(int particles, const Interaction &force,
                           const SvmOptions &opt, int twoS, int twoT,
                           const std::string &tableKey = std::string(),
                           bool iterateTensor = false);
void writeCheckpoint(const std::string &path, int particles,
                     const Interaction &force, const SvmOptions &opt,
                     const SvmResult &res, int batches, int twoS = -1,
                     int twoT = -1, const std::string &tableKey = std::string(),
                     const Basis *l2Basis = nullptr,
                     bool iterateTensor = false);
bool readCheckpoint(const std::string &path, Checkpoint &ck);
std::vector<double> stageBFallbackDirection(const Geometry &geo,
                                            int shapeIndex);
std::vector<double> stageBCandidateDirection(const Geometry &geo,
                                             const Basis &batch, int idx,
                                             int l2Index);
void appendStageBShape(Basis &dst, const Basis &src, int idx,
                       const std::vector<double> *direction);
SvmResult runExplicitReferenceSvm(
    int particles, const Interaction &force, const Basis &initial,
    const SvmBasisGenerator &generator, int twoS, int twoT,
    const SvmOptions &options, const std::string &tableKey,
    const std::function<ExplicitSectorStates(const Basis &)> &statesOf);

} // namespace svm_detail
} // namespace gausscode

#endif
