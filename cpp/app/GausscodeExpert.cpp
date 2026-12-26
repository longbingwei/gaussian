// R253: low-level two-runner entrypoint.
#include <string>
#include <vector>

#include "gausscode/RunnerCommands.h"

int main(int argc, char **argv) {
  std::vector<std::string> args;
  for (int i = 1; i < argc; ++i)
    args.emplace_back(argv[i]);
  return gausscode::runRunnerCommand(gausscode::RunnerProfile::Expert, args,
                                     "gausscode-expert");
}
