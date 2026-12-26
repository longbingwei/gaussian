#ifndef GAUSSCODE_RUNNER_SERVICES_H
#define GAUSSCODE_RUNNER_SERVICES_H

// R253: shared runner services: force-set to OperatorSet adapter, run-case
// resolution, request construction and record output. No standalone CLI.

#include <optional>
#include <ostream>
#include <string>
#include <vector>

#include "cgv2/ForceSet.h"
#include "gausscode/Fixture.h"
#include "gausscode/OperatorModel.h"
#include "gausscode/RunnerMetadata.h"
#include "gausscode/Sector.h"
#include "gausscode/TableOutput.h"

namespace gausscode {

OperatorSet operatorSetFromForceSet(const cgv2::ResolvedForceSet &forceSet);
RunStop parseRunStop(const std::string &text);
std::string runStopName(RunStop stop);

std::vector<RunCase> makeRunCases(int particles, const std::string &sectorText,
                                  const Fixture &fixture,
                                  std::optional<int> twoMT);

RunRequest makeRunRequest(const Fixture &fixture, const std::string &system,
                          const OperatorSet &operators,
                          const std::vector<RunCase> &cases, double h0Mev,
                          double overlapTolerance, RunStop stop,
                          const std::string &parameterSet,
                          const std::string &forceSet = "0",
                          const std::string &h0Model = "su4-common");

void writeRunnerRecord(const std::string &path, RunnerProfile profile,
                       const std::string &command, const std::string &program,
                       const RunRequest &request, const Fixture &fixture,
                       const std::string &basisPath,
                       const std::string &inventoryPath,
                       const std::string &jobSource);

// Shared CSV/table renderer for both runner profiles. The CSV writer uses
// explicit n/a for rows whose radiiComputed flag is false.
void writeRunnerOutput(const std::string &format, const std::string &csvPath,
                       const RunResult &result,
                       const PerturbativeSummaryContext &summary = {});

} // namespace gausscode

#endif
