// Permanent thin gausscode compatibility facade (R230): delegates to the
// shared in-process entry point with the original program name.
#include <exception>
#include <iostream>
#include <string>
#include <vector>

#include "gausscode/GausscodeMain.h"

int main(int argc, char **argv) {
  std::vector<std::string> args;
  for (int i = 1; i < argc; ++i)
    args.emplace_back(argv[i]);
  return gausscode::runGausscodeMain(args, gausscode::GausscodeMode::Facade,
                                     "gausscode");
}
