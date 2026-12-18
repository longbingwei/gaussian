#include <algorithm>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <sys/resource.h>

#include "gausscode/Csv.h"
#include "gausscode/Fixture.h"
#include "gausscode/Hash.h"
#include "gausscode/Memory.h"
#include "gausscode/Solver.h"

using namespace gausscode;

namespace {

void usage(std::ostream &os) {
  os << "usage: gausscode <deuteron|triton|alpha|n-alpha|a6> --basis FILE\n"
        "                 [--omega0 MW ...] [--levels N] [--channel S|P|both]\n"
        "                 [--cutoff C] [--term b,kappa,g[,order]]...\n"
        "                 [--eigen dense|lanczos]\n"
        "                 [--lanczos-tol T] [--lanczos-restarts N]\n"
        "                 [--max-memory-gb X] [--csv PATH] [--record PATH]\n"
        "                 [--profile]\n"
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

std::vector<std::string> splitComma(const std::string &s) {
  std::vector<std::string> parts;
  std::string current;
  for (char c : s) {
    if (c == ',') {
      parts.push_back(current);
      current.clear();
    } else {
      current.push_back(c);
    }
  }
  parts.push_back(current);
  return parts;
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
  std::optional<std::string> basisPath, csvPath, channelArg, recordPath;
  std::vector<double> omega;
  bool hasOmega = false, hasLevels = false, hasCutoff = false, profile = false;
  int levels = 0;
  double cutoff = 0.0;
  EigenOptions eigen;
  std::vector<ForceTerm> cliTerms;
  double maxMemoryGb = -1.0; // -1: default (75% of physical RAM), 0: no cap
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
      } else if (a == "--record") {
        recordPath = value();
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
      } else if (a == "--term") {
        const auto parts = splitComma(value());
        if (parts.size() != 3 && parts.size() != 4)
          throw std::runtime_error("--term expects b,kappa,g[,order]");
        ForceTerm term;
        term.bodyRank = parseInt(parts[0], a);
        term.kappa = parseDouble(parts[1], a);
        term.strengthMev = parseDouble(parts[2], a);
        term.order = parts.size() == 4 ? parseInt(parts[3], a) : 1;
        validateForceTerm(term);
        cliTerms.push_back(term);
      } else if (a == "--eigen") {
        const std::string choice = value();
        if (choice == "dense")
          eigen.solver = EigenSolver::Dense;
        else if (choice == "lanczos")
          eigen.solver = EigenSolver::Lanczos;
        else
          throw std::runtime_error("--eigen expects dense or lanczos");
      } else if (a == "--lanczos-tol") {
        eigen.tolerance = parseDouble(value(), a);
        if (!(eigen.tolerance > 0.0))
          throw std::runtime_error("--lanczos-tol must be positive");
      } else if (a == "--lanczos-restarts") {
        eigen.maxRestarts = parseInt(value(), a);
        if (eigen.maxRestarts < 0)
          throw std::runtime_error("--lanczos-restarts must be nonnegative");
      } else if (a == "--max-memory-gb") {
        maxMemoryGb = parseDouble(value(), a);
        if (maxMemoryGb < 0.0)
          throw std::runtime_error("--max-memory-gb must be nonnegative");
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
    if (lev < 1 || !(cut > 0.0 && cut < 1.0))
      throw std::invalid_argument(
          "Use a positive level count and a cutoff between zero and one");
    // Many-body projector terms: fixture terms followed by --term flags.
    Interaction solveForce = fx.kernelForce;
    solveForce.terms.insert(solveForce.terms.end(), cliTerms.begin(),
                            cliTerms.end());
    Interaction displayForce = fx.force;
    if (!solveForce.terms.empty()) {
      std::vector<int> ranks;
      for (const ForceTerm &t : solveForce.terms)
        if (t.bodyRank <= fx.particles) // b > A contributes zero
          ranks.push_back(t.bodyRank);
      std::sort(ranks.begin(), ranks.end());
      ranks.erase(std::unique(ranks.begin(), ranks.end()), ranks.end());
      std::string label = fx.force.kind;
      for (int b : ranks)
        label += "+" + std::to_string(b) + "b";
      displayForce.kind = label;
    }

    // Memory preflight (plan sec. 4 P2): estimate and enforce the budget
    // before any large allocation.
    MemoryEstimate estimate;
    if (command == "n-alpha" || command == "a6") {
      if (!fx.hasAlphaBasis)
        throw std::runtime_error("fixture has no alpha reference basis");
      const int particles = command == "n-alpha" ? 5 : 6;
      const MemoryEstimate main =
          estimateMemory(particles, fx.basis, solveForce);
      Basis alpha = fx.alphaBasis;
      if (command == "a6") {
        std::vector<double> unique = traps;
        std::sort(unique.begin(), unique.end());
        unique.erase(std::unique(unique.begin(), unique.end()), unique.end());
        alpha.shapes += (int)unique.size(); // trap-matched widths appended
      }
      const MemoryEstimate alphaEst = estimateMemory(4, alpha, solveForce);
      estimate = main.total() >= alphaEst.total() ? main : alphaEst;
    } else {
      estimate = estimateMemory(fx.particles, fx.basis, solveForce);
    }
    const std::size_t limit =
        maxMemoryGb < 0.0 ? defaultMemoryLimitBytes()
                          : (maxMemoryGb == 0.0
                                 ? 0
                                 : static_cast<std::size_t>(
                                       maxMemoryGb * 1024.0 * 1024.0 * 1024.0));
    enforceMemoryBudget(estimate, limit);

    SolveTimings timings;
    EigensolveInfo info;
    EigensolveInfo *infoPtr =
        eigen.solver == EigenSolver::Lanczos ? &info : nullptr;
    SolveResult result;
    if (command == "n-alpha") {
      const std::string channel = channelArg ? *channelArg : fx.channel;
      result = solveNalpha(traps, solveForce, fx.basis, fx.alphaBasis, lev, cut,
                           channel, &timings, nullptr, eigen, infoPtr);
    } else if (command == "a6") {
      result = solveA6(traps, solveForce, fx.basis, fx.alphaBasis, lev, cut,
                       &timings, nullptr, eigen, infoPtr);
    } else {
      result = solveNucleus(fx.particles, traps, solveForce, fx.basis, lev, cut,
                            fx.channel, fx.diagonalFloor, nullptr, &timings,
                            nullptr, eigen, infoPtr);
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
    writeLevels(*out, result.levels, displayForce);
    const auto t3 = clock::now();
    // Run record (plan sec. 2): force and basis hashes, trap grid, solver,
    // requested roots, cutoffs, memory limit and status.
    std::ostringstream record;
    record << "record: basis_sha256=" << sha256File(*basisPath)
           << " basis_hash=" << (fx.basisHash.empty() ? "-" : fx.basisHash);
    std::string forceText =
        "kind=" + solveForce.kind +
        ";range=" + formatDouble(solveForce.rangeFm) +
        ";strength=" + formatDouble(solveForce.strengthMev) +
        ";spin=" + formatDouble(solveForce.spinMev);
    for (const ForceTerm &t : solveForce.terms)
      forceText += ";term=" + std::to_string(t.bodyRank) + ":" +
                   formatDouble(t.kappa) + ":" + formatDouble(t.strengthMev) +
                   ":" + std::to_string(t.order);
    record << " force_sha256=" << sha256Hex(forceText)
           << " force=" << displayForce.kind << " traps=";
    for (size_t k = 0; k < traps.size(); ++k) {
      if (k > 0)
        record << ',';
      record << formatDouble(traps[k]);
    }
    record << " levels=" << lev << " cutoff=" << formatDouble(cut)
           << " diagonal_floor=" << formatDouble(fx.diagonalFloor) << " solver="
           << (eigen.solver == EigenSolver::Lanczos ? "lanczos" : "dense")
           << " lanczos_tol=" << formatDouble(eigen.tolerance)
           << " lanczos_restarts=" << eigen.maxRestarts
           << " memory_limit_mb=" << formatDouble(limit / (1024.0 * 1024.0))
           << " status=ok";
    if (recordPath) {
      std::ofstream rec(*recordPath);
      if (!rec)
        throw std::runtime_error("cannot write " + *recordPath);
      rec << record.str() << "\n";
    }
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
      std::cerr << estimate.describe() << "\n";
      std::cerr << record.str() << "\n";
      if (infoPtr) {
        double maxResidual = 0.0;
        for (double r : info.residuals)
          maxResidual = std::max(maxResidual, r);
        std::cerr << "profile lanczos: " << info.products << " products, "
                  << info.restarts << " restarts, "
                  << (info.fellBackToDense
                          ? "fell back to dense"
                          : (info.converged ? "converged" : "not converged"))
                  << ", " << info.msPerProduct() << " ms/product, max residual "
                  << maxResidual << "\n";
      }
    }
  } catch (const std::exception &e) {
    if (recordPath) {
      std::ofstream rec(*recordPath);
      if (rec)
        rec << "status=error\n";
    }
    std::cerr << "gausscode: " << e.what() << "\n";
    return 2;
  }
  return 0;
}
