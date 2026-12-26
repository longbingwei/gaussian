#ifndef GAUSSCODE_RUNNER_METADATA_H
#define GAUSSCODE_RUNNER_METADATA_H

// R253: shared command/flag/job-key metadata for the two runner profiles.
// Both gausscode-easy and gausscode-expert parse and render help through
// this table; runners differ only by profile metadata and command modules.

#include <map>
#include <string>
#include <vector>

#include "gausscode/JobSchema.h"

namespace gausscode {

enum class RunnerProfile { Easy, Expert };

struct RunnerCommandSpec {
  const char *name;
  const char *summary;
};

struct RunnerFlagSpec {
  const char *name;
  const char *valueName;
  const char *help;
  bool takesValue;
};

const std::vector<RunnerCommandSpec> &runnerCommandSpecs(RunnerProfile profile);
const std::vector<JobKeyInfo> &runnerJobKeyInfos(RunnerProfile profile);
const std::vector<RunnerFlagSpec> &runnerFlagSpecs(RunnerProfile profile);
std::string runnerProfileName(RunnerProfile profile);
std::string runnerUsage(RunnerProfile profile, const std::string &program);
bool isRunnerJobKey(RunnerProfile profile, const std::string &key);
std::string runnerJobKeyNamesText(RunnerProfile profile);

struct RunnerParsedArgs {
  std::map<std::string, std::vector<std::string>> values;
  std::vector<std::string> positional;

  bool has(const std::string &name) const;
  std::string last(const std::string &name,
                   const std::string &fallback = {}) const;
};

RunnerParsedArgs parseRunnerArgs(RunnerProfile profile,
                                 const std::vector<std::string> &args);

} // namespace gausscode

#endif
