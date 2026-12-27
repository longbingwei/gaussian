#ifndef GAUSSCODE_RUNNER_SERVICES_H
#define GAUSSCODE_RUNNER_SERVICES_H

// R254: shared engine-agnostic services for both runner profiles. Input
// adapters (fixture/force-set/cgv2 schema) live in the service
// implementation; runner headers depend on OperatorModel and metadata only.

#include <map>
#include <optional>
#include <ostream>
#include <string>
#include <vector>

#include "gausscode/Engine.h"
#include "gausscode/OperatorModel.h"
#include "gausscode/RunnerMetadata.h"
#include "gausscode/TableOutput.h"

namespace gausscode {

double runnerParseSingleDouble(const std::string &text,
                               const std::string &what);
int runnerParseSingleInt(const std::string &text, const std::string &what);

OperatorTerm makePairSeparableTerm(OperatorPlacement placement,
                                   const std::string &label, double singletMev,
                                   double tripletMev, double singletRangeFm,
                                   double tripletRangeFm);
OperatorTerm makeDerivativePairTerm(OperatorPlacement placement,
                                    const std::string &label,
                                    double singletC2MevFm2,
                                    double tripletC2MevFm2, double rangeFm);
OperatorTerm makeManyBodyScalarTerm(OperatorPlacement placement,
                                    const std::string &label, int bodyRank,
                                    double kappaFm2, double strengthMev);

// R269: warn-only range-consistency tokens (derivative_w1, w1_h0) for a
// W1 DerivativePair; returns empty for contact-free operator sets.
std::vector<std::string>
runnerDerivativeRangeWarnings(const OperatorSet &operators);
void emitRunnerRangeWarnings(const std::vector<std::string> &warnings);

RunStop parseRunStop(const std::string &text);
std::string runStopName(RunStop stop);

// Apply reference-SVM and response-SVM boundary options from job-key
// values (snake_case) onto a prepared RunRequest.
void applySvmOptionsFromValues(const std::map<std::string, std::string> &values,
                               RunRequest &request);

// R264: A=5/6 cluster context options (component required; A=5 channel
// P default or S; A=6 L=0 only). Shared by easy job/run and expert
// solve/perturb; component/channel are rejected for A=2..4.
void applyClusterOptionsFromValues(
    int particles, const std::map<std::string, std::string> &values,
    RunRequest &request);
std::string runnerClusterChannelToken(const RunRequest &request);

std::string runnerReferenceSvmCapability(const EngineCapabilities &caps,
                                         int particles);
std::string runnerResponseSvmCapability(const EngineCapabilities &caps,
                                        int particles);
std::string runnerResponseShapeSvmCapability(const EngineCapabilities &caps);
std::string runnerClusterCapability(const EngineCapabilities &caps,
                                    int particles);
bool runnerCapabilitySupported(const EngineCapabilities &caps, int particles);
void printRunnerCapability(std::ostream &out, const EngineCapabilities &caps,
                           int particles);

// Plain, engine-agnostic view of a core force set and optional fixture.
struct CoreForceSetView {
  OperatorSet operators;
  PerturbativeSummaryContext summary;
  std::string forceSetName;
  std::string h0ModelName;
  std::string parameterSet;
  std::string system;
  int particles{0};
  bool haveFixture{false};
  std::vector<std::string> rangeWarnings;
};

CoreForceSetView
loadCoreForceSetView(const std::string &inventoryPath,
                     const std::string &basisPath,
                     const std::map<std::string, std::string> &values);

struct PreparedCoreRun {
  RunRequest request;
  PerturbativeSummaryContext summary;
  std::string forceSetName;
  std::string h0ModelName;
  std::string parameterSet;
  std::string system;
  std::string basisHash;
  int particles{0};
};

PreparedCoreRun prepareCoreRun(const std::string &inventoryPath,
                               const std::string &basisPath,
                               const std::map<std::string, std::string> &values,
                               bool requireSystemKey);

struct PreparedExplicitRun {
  RunRequest request;
  std::string system;
  std::string basisHash;
  int particles{0};
};

PreparedExplicitRun
prepareExplicitRun(const std::string &basisPath, const OperatorSet &operators,
                   const std::string &sectorText, std::optional<int> twoMT,
                   const std::optional<double> &omega0Override,
                   const std::optional<double> &overlapToleranceOverride,
                   RunStop stop);

void writeRunnerRecord(const std::string &path, RunnerProfile profile,
                       const std::string &command, const std::string &program,
                       const RunRequest &request, const std::string &basisPath,
                       const std::string &basisHash,
                       const std::string &inventoryPath,
                       const std::string &jobSource,
                       const RunResult *result = nullptr);

// Shared CSV/table renderer for both runner profiles. The CSV writer uses
// explicit n/a for rows whose radiiComputed flag is false.
void writeRunnerOutput(const std::string &format, const std::string &csvPath,
                       const RunResult &result,
                       const PerturbativeSummaryContext &summary = {},
                       std::ostream *stream = nullptr);

} // namespace gausscode

#endif
