// R292: high-level two-runner entrypoint, promoted from the temporary
// gausscode-easy name to the default `gausscode` binary.
#include <string>
#include <vector>

#include "gausscode/RunnerCommands.h"

int main(int argc, char **argv) {
  std::vector<std::string> args;
  for (int i = 1; i < argc; ++i)
    args.emplace_back(argv[i]);
  return gausscode::runRunnerCommand(gausscode::RunnerProfile::Easy, args,
                                     "gausscode");
}
