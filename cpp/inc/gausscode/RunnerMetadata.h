#ifndef GAUSSCODE_RUNNER_METADATA_H
#define GAUSSCODE_RUNNER_METADATA_H

// R254: shared metadata-driven command/option/job-key table for the two
// runner profiles. One parser, one applicability/conflict checker and one
// usage generator serve both gausscode-easy and gausscode-expert.

#include <map>
#include <string>
#include <vector>

#include "gausscode/JobSchema.h"

namespace gausscode {

enum class RunnerProfile { Easy, Expert };
enum class RunnerValueType {
  Bool,
  String,
  Path,
  Double,
  Int,
  UInt64,
  Choice,
  List
};

struct RunnerCommandSpec {
  const char *name;
  const char *summary;
  const char *options;  // comma-separated canonical flag names
  const char *required; // comma-separated required flags or job keys
};

struct RunnerFlagSpec {
  const char *name;  // canonical kebab-case CLI option
  const char *alias; // optional legacy snake_case alias
  const char *valueName;
  const char *help;
  bool takesValue;
  RunnerValueType type;
  const char *defaultValue;  // optional metadata default
  const char *allowedValues; // comma-separated for Choice
  const char *commands;      // comma-separated applicable commands
  const char *conflicts;     // comma-separated conflicting canonical flags
  const char *requiresFlags; // comma-separated required canonical flags
  bool repeatable;
  bool multiValue; // consume all following non-option tokens
};

const std::vector<RunnerCommandSpec> &runnerCommandSpecs(RunnerProfile profile);
const std::vector<JobKeyInfo> &runnerJobKeyInfos(RunnerProfile profile);
const std::vector<RunnerFlagSpec> &runnerFlagSpecs(RunnerProfile profile);
std::string runnerProfileName(RunnerProfile profile);
std::string runnerValueTypeName(RunnerValueType type);

// Resolve a canonical option name or its legacy alias.
const RunnerFlagSpec *findRunnerFlag(RunnerProfile profile,
                                     const std::string &nameOrAlias);
bool runnerFlagApplicable(RunnerProfile profile, const RunnerFlagSpec &flag,
                          const std::string &command);
std::string runnerFlagToJobKey(const std::string &flagName);

std::string runnerUsage(RunnerProfile profile, const std::string &program,
                        const std::string &command = {});
std::string runnerCommandOptionsHelp(RunnerProfile profile,
                                     const std::string &command);
bool isRunnerJobKey(RunnerProfile profile, const std::string &key);
std::string runnerJobKeyNamesText(RunnerProfile profile);

struct RunnerParsedArgs {
  std::map<std::string, std::vector<std::string>> values;
  std::vector<std::string> positional;

  bool has(const std::string &name) const;
  std::string last(const std::string &name,
                   const std::string &fallback = {}) const;
};

// Parse canonical CLI flags and legacy aliases. When command is nonempty,
// options not applicable to that command are rejected and the metadata
// conflict/requirement policies are enforced.
RunnerParsedArgs parseRunnerArgs(RunnerProfile profile,
                                 const std::vector<std::string> &args,
                                 const std::string &command = {});

} // namespace gausscode

#endif
