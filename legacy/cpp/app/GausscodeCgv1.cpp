// R292: legacy cgv1 facade, built only with GAUSSCODE_BUILD_LEGACY_CLI=ON
// and installed under the legacy output directory. It keeps the historical
// program name in diagnostics for compatibility with the legacy tests.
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
