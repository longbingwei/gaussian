// R253: temporary high-level two-runner entrypoint. Replaced by gausscode
// in Phase 5 after compatibility callers migrate.
#include <string>
#include <vector>

#include "gausscode/RunnerCommands.h"

int main(int argc, char **argv) {
  std::vector<std::string> args;
  for (int i = 1; i < argc; ++i)
    args.emplace_back(argv[i]);
  return gausscode::runRunnerCommand(gausscode::RunnerProfile::Easy, args,
                                     "gausscode-easy");
}
