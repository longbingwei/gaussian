// Thin gausscode-basis app (R228): basis generation/import over the shared
// gausscode_cli entry point. `gausscode basis` remains a compatibility alias.
#include <exception>
#include <iostream>
#include <string>
#include <vector>

#include "gausscode/BasisCli.h"

int main(int argc, char **argv) {
  std::vector<std::string> args;
  args.emplace_back("basis");
  for (int i = 1; i < argc; ++i)
    args.emplace_back(argv[i]);
  try {
    return gausscode::runBasisCommand(args, "gausscode-basis");
  } catch (const std::exception &error) {
    std::cerr << "gausscode-basis: " << error.what() << "\n";
    return 2;
  }
}
