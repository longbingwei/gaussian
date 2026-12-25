// Thin gausscode-svm app (R229): SVM driver over the shared gausscode_cli
// entry point. `gausscode svm` remains a compatibility alias.
#include <exception>
#include <iostream>
#include <string>
#include <vector>

#include "gausscode/SvmCli.h"

int main(int argc, char **argv) {
  std::vector<std::string> args;
  args.emplace_back("svm");
  for (int i = 1; i < argc; ++i)
    args.emplace_back(argv[i]);
  try {
    return gausscode::runSvmCommand(args, "gausscode-svm");
  } catch (const std::exception &error) {
    std::cerr << "gausscode-svm: " << error.what() << "\n";
    return 2;
  }
}
