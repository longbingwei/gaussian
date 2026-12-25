// Thin gausscode-direct app (R230): direct-Hamiltonian solve routing over
// the shared in-process cgv1 entry point.
#include <string>
#include <vector>

#include "gausscode/GausscodeMain.h"

int main(int argc, char **argv) {
  std::vector<std::string> args;
  for (int i = 1; i < argc; ++i)
    args.emplace_back(argv[i]);
  return gausscode::runGausscodeMain(args, gausscode::GausscodeMode::Direct,
                                     "gausscode-direct");
}
