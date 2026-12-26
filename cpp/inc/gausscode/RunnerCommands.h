#ifndef GAUSSCODE_RUNNER_COMMANDS_H
#define GAUSSCODE_RUNNER_COMMANDS_H

#include <string>
#include <vector>

#include "gausscode/RunnerMetadata.h"

namespace gausscode {

int runRunnerCommand(RunnerProfile profile,
                     const std::vector<std::string> &args,
                     const std::string &program);

int runEasyCommand(const std::string &command,
                   const std::vector<std::string> &args,
                   const std::string &program);

int runExpertCommand(const std::string &command,
                     const std::vector<std::string> &args,
                     const std::string &program);

} // namespace gausscode

#endif
