#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <sys/resource.h>

#include "gausscode/Csv.h"
#include "gausscode/Fixture.h"
#include "gausscode/Solver.h"

using namespace gausscode;

namespace {

void usage(std::ostream &os) {
  os << "usage: gausscode <deuteron|triton|alpha|n-alpha|a6> --basis FILE\n"
        "                 [--omega0 MW ...] [--levels N] [--channel S|P|both]\n"
        "                 [--cutoff C] [--csv PATH] [--profile]\n"
        "Native dense solver on a saved basis fixture written by\n"
        "scripts/export_basis.py. Native basis generation is deferred (P8).\n";
}

// Parse the whole token: trailing characters are an error, as in argparse.
double parseDouble(const std::string &token, const std::string &option) {
  size_t used = 0;
  const double value = std::stod(token, &used);
  if (used != token.size())
    throw std::runtime_error(option + " expects a number, got '" + token + "'");
  return value;
}

int parseInt(const std::string &token, const std::string &option) {
  size_t used = 0;
  const int value = std::stoi(token, &used);
  if (used != token.size())
    throw std::runtime_error(option + " expects an integer, got '" + token +
                             "'");
  return value;
}

double peakRssMb() {
  struct rusage ru;
  getrusage(RUSAGE_SELF, &ru);
#ifdef __APPLE__
  return ru.ru_maxrss / (1024.0 * 1024.0);
#else
  return ru.ru_maxrss / 1024.0;
#endif
}

} // namespace

int main(int argc, char **argv) {
  const std::vector<std::string> args(argv + 1, argv + argc);
  if (args.empty()) {
    usage(std::cerr);
    return 2;
  }
  if (args[0] == "-h" || args[0] == "--help") {
    usage(std::cout);
    return 0;
  }
  const std::string command = args[0];
  if (command != "deuteron" && command != "triton" && command != "alpha" &&
      command != "n-alpha" && command != "a6") {
    std::cerr << "gausscode: unknown system '" << command
              << "' (use deuteron, triton, alpha, n-alpha or a6)\n";
    return 2;
  }
  std::optional<std::string> basisPath, csvPath, channelArg;
  std::vector<double> omega;
  bool hasOmega = false, hasLevels = false, hasCutoff = false, profile = false;
  int levels = 0;
  double cutoff = 0.0;
  for (size_t i = 1; i < args.size(); ++i) {
    const std::string &a = args[i];
    try {
      auto value = [&]() -> std::string {
        if (i + 1 >= args.size())
          throw std::runtime_error(a + " needs a value");
        return args[++i];
      };
      if (a == "--basis") {
        basisPath = value();
      } else if (a == "--csv") {
        csvPath = value();
      } else if (a == "--levels") {
        levels = parseInt(value(), a);
        hasLevels = true;
      } else if (a == "--cutoff") {
        cutoff = parseDouble(value(), a);
        hasCutoff = true;
      } else if (a == "--omega0") {
        hasOmega = true;
        omega.clear();
        while (i + 1 < args.size() && args[i + 1].rfind("--", 0) != 0)
          omega.push_back(parseDouble(args[++i], a));
        if (omega.empty())
          throw std::runtime_error("--omega0 needs at least one value");
      } else if (a == "--channel" && command == "n-alpha") {
        channelArg = value();
      } else if (a == "--profile") {
        profile = true;
      } else if (a == "--help" || a == "-h") {
        usage(std::cout);
        return 0;
      } else {
        std::cerr << "gausscode: unrecognized or unsupported option '" << a
                  << "' (the basis is replayed from --basis; force and shape "
                     "flags are deferred to P8)\n";
        return 2;
      }
    } catch (const std::exception &e) {
      std::cerr << "gausscode: " << e.what() << "\n";
      return 2;
    }
  }
  if (!basisPath) {
    std::cerr << "gausscode: --basis FILE is required (native basis "
                 "generation is deferred to P8)\n";
    return 2;
  }
  try {
    using clock = std::chrono::steady_clock;
    const auto t0 = clock::now();
    const Fixture fx = readFixture(*basisPath);
    const auto t1 = clock::now();
    if (fx.system != command)
      throw std::runtime_error("fixture system '" + fx.system +
                               "' does not match command '" + command + "'");
    const std::vector<double> &traps = hasOmega ? omega : fx.traps;
    const int lev = hasLevels ? levels : fx.levels;
    const double cut = hasCutoff ? cutoff : fx.cutoff;
    SolveTimings timings;
    SolveResult result;
    if (command == "n-alpha") {
      if (!fx.hasAlphaBasis)
        throw std::runtime_error("fixture has no alpha reference basis");
      const std::string channel = channelArg ? *channelArg : fx.channel;
      result = solveNalpha(traps, fx.kernelForce, fx.basis, fx.alphaBasis, lev,
                           cut, channel, &timings);
    } else if (command == "a6") {
      if (!fx.hasAlphaBasis)
        throw std::runtime_error("fixture has no alpha reference basis");
      result = solveA6(traps, fx.kernelForce, fx.basis, fx.alphaBasis, lev, cut,
                       &timings);
    } else {
      result =
          solveNucleus(fx.particles, traps, fx.kernelForce, fx.basis, lev, cut,
                       fx.channel, fx.diagonalFloor, nullptr, &timings);
    }
    const auto t2 = clock::now();
    std::ostream *out = &std::cout;
    std::ofstream file;
    if (csvPath) {
      file.open(*csvPath, std::ios::binary);
      if (!file)
        throw std::runtime_error("cannot write " + *csvPath);
      out = &file;
    }
    writeLevels(*out, result.levels, fx.force);
    const auto t3 = clock::now();
    if (profile) {
      auto ms = [](auto a, auto b) {
        return std::chrono::duration<double, std::milli>(b - a).count();
      };
      std::cerr << "profile: read " << ms(t0, t1) << " ms, assembly "
                << timings.assemblyMs << " ms, operators "
                << timings.operatorsMs << " ms, metric map " << timings.metricMs
                << " ms, alpha " << timings.alphaMs << " ms, ritz "
                << timings.solveMs << " ms, write " << ms(t2, t3)
                << " ms, peak RSS " << peakRssMb() << " MB\n";
    }
  } catch (const std::exception &e) {
    std::cerr << "gausscode: " << e.what() << "\n";
    return 2;
  }
  return 0;
}
