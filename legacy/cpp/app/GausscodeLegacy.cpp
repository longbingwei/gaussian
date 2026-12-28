// Thin gausscode-legacy test/reference app (R231): legacy
// prescription/table-driven/PPI/W2 paths over the shared in-process cgv1
// entry point. Not a primary user-facing CLI.
#include <string>
#include <vector>

#include "gausscode/GausscodeMain.h"

int main(int argc, char **argv) {
  std::vector<std::string> args;
  for (int i = 1; i < argc; ++i)
    args.emplace_back(argv[i]);
  return gausscode::runGausscodeMain(args, gausscode::GausscodeMode::Legacy,
                                     "gausscode-legacy");
}
