#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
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
#include "gausscode/JobFile.h"
#include "gausscode/Memory.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Solver.h"

using namespace gausscode;

namespace {

void usage(std::ostream &os) {
  os << "usage: gausscode <deuteron|triton|alpha|n-alpha|a6> --basis FILE\n"
        "                 [--omega0 MW ...] [--levels N] [--channel S|P|both]\n"
        "                 [--overlap-tolerance T] [--term "
        "b,kappa,g[,order]]...\n"
        "                 [--eigen dense|lanczos]\n"
        "                 [--lanczos-tol T] [--lanczos-restarts N]\n"
        "                 [--max-memory-gb X] [--csv PATH] [--record PATH]\n"
        "                 [--nn-table PATH] [--profile]\n"
        "       gausscode job FILE [key=value ...]   (job file, or stdin)\n"
        "Native dense solver on a saved basis fixture written by\n"
        "legacy/scripts/export_basis.py. Native basis generation is deferred "
        "(P8).\n";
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

std::vector<std::string> splitWords(const std::string &s) {
  std::istringstream ss(s);
  std::vector<std::string> words;
  std::string word;
  while (ss >> word)
    words.push_back(word);
  return words;
}

ForceTerm parseTerm(const std::string &text, const std::string &what) {
  const auto parts = splitComma(text);
  if (parts.size() != 3 && parts.size() != 4)
    throw std::runtime_error(what + " expects b,kappa,g[,order]");
  ForceTerm term;
  term.bodyRank = parseInt(parts[0], what);
  term.kappa = parseDouble(parts[1], what);
  term.strengthMev = parseDouble(parts[2], what);
  term.order = parts.size() == 4 ? parseInt(parts[3], what) : 1;
  validateForceTerm(term);
  return term;
}

EigenSolver parseSolver(const std::string &choice, const std::string &what) {
  if (choice == "dense")
    return EigenSolver::Dense;
  if (choice == "lanczos")
    return EigenSolver::Lanczos;
  throw std::runtime_error(what + " expects dense or lanczos");
}

struct Options {
  std::optional<std::string> basisPath, csvPath, channelArg, recordPath;
  std::optional<std::string> nnTablePath;
  std::vector<double> omega;
  bool hasOmega = false, hasLevels = false, hasOverlapTolerance = false;
  bool profile = false;
  int levels = 0;
  double overlapTolerance = 0.0;
  EigenOptions eigen;
  std::vector<ForceTerm> cliTerms;
  double maxMemoryGb = -1.0; // -1: default (75% of physical RAM), 0: no cap
  PhysConst physConst;
  std::string jobSource = "-";
};

void parseFlags(const std::string &command,
                const std::vector<std::string> &args, Options &opt) {
  for (size_t i = 1; i < args.size(); ++i) {
    const std::string &a = args[i];
    auto value = [&]() -> std::string {
      if (i + 1 >= args.size())
        throw std::runtime_error(a + " needs a value");
      return args[++i];
    };
    if (a == "--basis") {
      opt.basisPath = value();
    } else if (a == "--csv") {
      opt.csvPath = value();
    } else if (a == "--nn-table") {
      opt.nnTablePath = value();
    } else if (a == "--record") {
      opt.recordPath = value();
    } else if (a == "--levels") {
      opt.levels = parseInt(value(), a);
      opt.hasLevels = true;
    } else if (a == "--overlap-tolerance") {
      opt.overlapTolerance = parseDouble(value(), a);
      opt.hasOverlapTolerance = true;
    } else if (a == "--cutoff") {
      throw std::runtime_error(
          "--cutoff was renamed --overlap-tolerance ('cutoff' is reserved "
          "for physics cutoffs)");
    } else if (a == "--omega0") {
      opt.hasOmega = true;
      opt.omega.clear();
      while (i + 1 < args.size() && args[i + 1].rfind("--", 0) != 0)
        opt.omega.push_back(parseDouble(args[++i], a));
      if (opt.omega.empty())
        throw std::runtime_error("--omega0 needs at least one value");
    } else if (a == "--channel" && command == "n-alpha") {
      opt.channelArg = value();
    } else if (a == "--term") {
      opt.cliTerms.push_back(parseTerm(value(), a));
    } else if (a == "--eigen") {
      opt.eigen.solver = parseSolver(value(), a);
    } else if (a == "--lanczos-tol") {
      opt.eigen.tolerance = parseDouble(value(), a);
      if (!(opt.eigen.tolerance > 0.0))
        throw std::runtime_error("--lanczos-tol must be positive");
    } else if (a == "--lanczos-restarts") {
      opt.eigen.maxRestarts = parseInt(value(), a);
      if (opt.eigen.maxRestarts < 0)
        throw std::runtime_error("--lanczos-restarts must be nonnegative");
    } else if (a == "--max-memory-gb") {
      opt.maxMemoryGb = parseDouble(value(), a);
      if (opt.maxMemoryGb < 0.0)
        throw std::runtime_error("--max-memory-gb must be nonnegative");
    } else if (a == "--profile") {
      opt.profile = true;
    } else if (a == "--help" || a == "-h") {
      usage(std::cout);
      std::exit(0);
    } else {
      std::cerr << "gausscode: unrecognized or unsupported option '" << a
                << "' (the basis is replayed from --basis; force and shape "
                   "flags are deferred to P8)\n";
      std::exit(2);
    }
  }
}

// Convert a loaded job into Options (the system name is returned).
std::string parseJob(const JobFile &job, Options &opt) {
  static const char *pythonOnly[] = {
      "force",           "range",       "strength",
      "spin_strength",   "shapes",      "seed",
      "alpha_shapes",    "core_shapes", "compact_shapes",
      "relative_widths", "threads"};
  static const char *constantKeys[] = {
      "hbarC", "mN",  "massN", "mpi",      "massPi",
      "gA",    "fpi", "massP", "r_proton", "r2_neutron"};
  static const char *nativeKeys[] = {"system",        "basis",
                                     "omega0",        "levels",
                                     "channel",       "overlap_tolerance",
                                     "term",          "eigensolver",
                                     "lanczos_tol",   "lanczos_restarts",
                                     "max_memory_gb", "csv",
                                     "record",        "profile",
                                     "nn_table"};
  auto contains = [](const char *const *list, size_t n,
                     const std::string &key) {
    for (size_t k = 0; k < n; ++k)
      if (key == list[k])
        return true;
    return false;
  };
  for (const auto &kv : job.all()) {
    const std::string &key = kv.first;
    if (contains(nativeKeys, sizeof nativeKeys / sizeof *nativeKeys, key) ||
        contains(constantKeys, sizeof constantKeys / sizeof *constantKeys, key))
      continue;
    if (contains(pythonOnly, sizeof pythonOnly / sizeof *pythonOnly, key))
      std::cerr << "gausscode: warning: job key '" << key
                << "' is not used by the native front-end\n";
    else
      std::cerr << "gausscode: warning: unknown job key '" << key << "'\n";
  }
  if (!job.has("system"))
    throw std::runtime_error("the job requires the key 'system'");
  const std::string system = job.get("system", "");
  if (system != "deuteron" && system != "triton" && system != "alpha" &&
      system != "n-alpha" && system != "a6")
    throw std::runtime_error("unknown system '" + system +
                             "' (use deuteron, triton, alpha, n-alpha or a6)");
  if (job.has("basis"))
    opt.basisPath = job.get("basis", "");
  if (job.has("omega0")) {
    opt.hasOmega = true;
    opt.omega = parseNumList(job.get("omega0", ""));
  }
  if (job.has("levels")) {
    opt.levels = job.getInt("levels", 0);
    opt.hasLevels = true;
  }
  if (job.has("channel")) {
    if (system == "n-alpha")
      opt.channelArg = job.get("channel", "");
    else
      std::cerr << "gausscode: warning: job key 'channel' is only used for "
                   "n-alpha\n";
  }
  if (job.has("overlap_tolerance")) {
    opt.overlapTolerance = job.getDouble("overlap_tolerance", 0.0);
    opt.hasOverlapTolerance = true;
  }
  if (job.has("term"))
    for (const std::string &token : splitWords(job.get("term", "")))
      opt.cliTerms.push_back(parseTerm(token, "term"));
  if (job.has("eigensolver"))
    opt.eigen.solver = parseSolver(job.get("eigensolver", ""), "eigensolver");
  if (job.has("lanczos_tol")) {
    opt.eigen.tolerance = job.getDouble("lanczos_tol", opt.eigen.tolerance);
    if (!(opt.eigen.tolerance > 0.0))
      throw std::runtime_error("lanczos_tol must be positive");
  }
  if (job.has("lanczos_restarts")) {
    opt.eigen.maxRestarts =
        job.getInt("lanczos_restarts", opt.eigen.maxRestarts);
    if (opt.eigen.maxRestarts < 0)
      throw std::runtime_error("lanczos_restarts must be nonnegative");
  }
  if (job.has("max_memory_gb")) {
    opt.maxMemoryGb = job.getDouble("max_memory_gb", -1.0);
    if (opt.maxMemoryGb < 0.0)
      throw std::runtime_error("max_memory_gb must be nonnegative");
  }
  if (job.has("csv"))
    opt.csvPath = job.get("csv", "");
  if (job.has("nn_table"))
    opt.nnTablePath = job.get("nn_table", "");
  if (job.has("record"))
    opt.recordPath = job.get("record", "");
  opt.profile = job.flag("profile", false);
  opt.physConst = physConstFromJob(job);
  opt.jobSource = job.srcName();
  return system;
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
  std::string command = args[0];
  Options opt;
  try {
    if (command == "job") {
      JobFile job;
      const std::vector<std::string> tokens(args.begin() + 1, args.end());
      if (!job.loadCli(tokens))
        return 2;
      command = parseJob(job, opt);
    } else {
      if (command != "deuteron" && command != "triton" && command != "alpha" &&
          command != "n-alpha" && command != "a6") {
        std::cerr << "gausscode: unknown system '" << command
                  << "' (use deuteron, triton, alpha, n-alpha or a6)\n";
        return 2;
      }
      parseFlags(command, args, opt);
    }
  } catch (const std::exception &e) {
    std::cerr << "gausscode: " << e.what() << "\n";
    return 2;
  }
  if (!opt.basisPath) {
    std::cerr << "gausscode: --basis FILE is required (native basis "
                 "generation is deferred to P8)\n";
    return 2;
  }
  try {
    using clock = std::chrono::steady_clock;
    const auto t0 = clock::now();
    const Fixture fx = readFixture(*opt.basisPath);
    const auto t1 = clock::now();
    if (fx.system != command)
      throw std::runtime_error("fixture system '" + fx.system +
                               "' does not match command '" + command + "'");
    const std::vector<double> &traps = opt.hasOmega ? opt.omega : fx.traps;
    const int lev = opt.hasLevels ? opt.levels : fx.levels;
    const double cut =
        opt.hasOverlapTolerance ? opt.overlapTolerance : fx.overlapTolerance;
    if (lev < 1 || !(cut > 0.0 && cut < 1.0))
      throw std::invalid_argument(
          "Use a positive level count and an overlap tolerance between zero "
          "and one");
    // Many-body projector terms: fixture terms followed by --term / job terms.
    Interaction solveForce = fx.kernelForce;
    solveForce.terms.insert(solveForce.terms.end(), opt.cliTerms.begin(),
                            opt.cliTerms.end());
    std::shared_ptr<const NNTable> nn;
    if (opt.nnTablePath) {
      nn = std::make_shared<NNTable>(readNNTable(*opt.nnTablePath));
      solveForce.nn = nn;
    }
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
    if (nn)
      displayForce.kind += "+nn";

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
        opt.maxMemoryGb < 0.0
            ? defaultMemoryLimitBytes()
            : (opt.maxMemoryGb == 0.0
                   ? 0
                   : static_cast<std::size_t>(opt.maxMemoryGb * 1024.0 *
                                              1024.0 * 1024.0));
    enforceMemoryBudget(estimate, limit);

    SolveTimings timings;
    EigensolveInfo info;
    EigensolveInfo *infoPtr =
        opt.eigen.solver == EigenSolver::Lanczos ? &info : nullptr;
    SolveResult result;
    if (command == "n-alpha") {
      const std::string channel = opt.channelArg ? *opt.channelArg : fx.channel;
      result = solveNalpha(traps, solveForce, fx.basis, fx.alphaBasis, lev, cut,
                           channel, &timings, nullptr, opt.eigen, infoPtr,
                           opt.physConst);
    } else if (command == "a6") {
      result = solveA6(traps, solveForce, fx.basis, fx.alphaBasis, lev, cut,
                       &timings, nullptr, opt.eigen, infoPtr, opt.physConst);
    } else {
      result = solveNucleus(fx.particles, traps, solveForce, fx.basis, lev, cut,
                            fx.channel, fx.diagonalFloor, nullptr, &timings,
                            nullptr, opt.eigen, infoPtr, opt.physConst);
    }
    const auto t2 = clock::now();
    std::ostream *out = &std::cout;
    std::ofstream file;
    if (opt.csvPath) {
      file.open(*opt.csvPath, std::ios::binary);
      if (!file)
        throw std::runtime_error("cannot write " + *opt.csvPath);
      out = &file;
    }
    writeLevels(*out, result.levels, displayForce);
    const auto t3 = clock::now();
    // Run record (plan sec. 2): force and basis hashes, trap grid, solver,
    // requested roots, overlap tolerance, constants, job source, memory
    // limit and status.
    std::ostringstream record;
    record << "record: basis_sha256=" << sha256File(*opt.basisPath)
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
    record << " levels=" << lev << " overlap_tolerance=" << formatDouble(cut)
           << " diagonal_floor=" << formatDouble(fx.diagonalFloor) << " solver="
           << (opt.eigen.solver == EigenSolver::Lanczos ? "lanczos" : "dense")
           << " lanczos_tol=" << formatDouble(opt.eigen.tolerance)
           << " lanczos_restarts=" << opt.eigen.maxRestarts
           << " memory_limit_mb=" << formatDouble(limit / (1024.0 * 1024.0))
           << " nn_table_sha256=" << (nn ? nn->sha256 : "-")
           << " nn_preset=" << (nn && !nn->preset.empty() ? nn->preset : "-")
           << " nn_order=" << (nn ? nn->order : 0) << " physconst=";
    opt.physConst.dump(record);
    record << " job=" << opt.jobSource << " status=ok";
    if (opt.recordPath) {
      std::ofstream rec(*opt.recordPath);
      if (!rec)
        throw std::runtime_error("cannot write " + *opt.recordPath);
      rec << record.str() << "\n";
    }
    if (opt.profile) {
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
    if (opt.recordPath) {
      std::ofstream rec(*opt.recordPath);
      if (rec)
        rec << "status=error\n";
    }
    std::cerr << "gausscode: " << e.what() << "\n";
    return 2;
  }
  return 0;
}
