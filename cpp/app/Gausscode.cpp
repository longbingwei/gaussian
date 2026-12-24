// Native gausscode CLI entry point: parse flags or a fdv2-style job file,
// replay a basis fixture, enforce the memory preflight, dispatch to the
// A=2..6 solvers and write the CSV output, run record and optional profile.
// Basis generation is native (P8a BasisGen) with fixture replay retained as
// the legacy/reference control (CG_FewBody [eq:primitive], [eq:ritz]).
#include <algorithm>
#include <chrono>
#include <cmath>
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

#include "gausscode/BasisGen.h"
#include "gausscode/Cluster.h"
#include "gausscode/Csv.h"
#include "gausscode/Fixture.h"
#include "gausscode/Hash.h"
#include "gausscode/JobFile.h"
#include "gausscode/Memory.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"
#include "gausscode/ResponseSvm.h"
#include "gausscode/Solver.h"
#include "gausscode/Svm.h"
#include "gausscode/TableOutput.h"
#include "gausscode/Version.h"

using namespace gausscode;

namespace {

// Help text shared by --help and missing-argument diagnostics.
void usage(std::ostream &os) {
  os << "usage: gausscode <deuteron|triton|alpha|n-alpha|a6> --basis FILE\n"
        "                 [--omega0 MW ...] [--levels N]\n"
        "                 [--channel S|P|both|D|SD] (D/SD: n-alpha/a6 dense\n"
        "                 cluster L=2 / coupled S-D orbital solve)\n"
        "                 [--overlap-tolerance T] [--sector "
        "L,twoS,twoJ,twoT,parity] [--two-mt M] [--term b,kappa,g]...\n"
        "                 [--term-w1 b,kappa,g]... (force-set W1 override)\n"
        "                 [--separable-pair GS,RS,GT,RT] (direct-H0 "
        "separable singlet/triplet 2NF)\n"
        "                 explicit sector: A=3,4 spin-local L=0 or L=2; "
        "A=5,6 SU(4)\n"
        "                 cluster partners (J/parity/T labels)\n"
        "                 [--eigen dense|lanczos]\n"
        "                 [--lanczos-tol T] [--lanczos-restarts N]\n"
        "                 [--max-memory-gb X] [--csv PATH] [--record PATH]\n"
        "                 [--format csv|table] [--nn-table PATH] [--profile]\n"
        "                 [--inventory FILE] [--force-set 0|1|2]\n"
        "                 [--no-w1-3nf] [--no-w1-4nf] [--nn-table-w1 PATH]\n"
        "                 [--stop-at H0|W1|W2] [--pt-solver dense|cg]\n"
        "                 [--pt-cg-tol T] [--pt-cg-max-iterations N]\n"
        "                 [--response-svm] [--response-candidates FILE]\n"
        "                 [--pt-report PATH] [--nn-require-coverage]\n"
        "                 [--iterate-tensor] (Stage B coupled reference)\n"
        "                 --inventory FILE selects the explicit-sector\n"
        "                 perturbative driver (triton/alpha, L=0 sector)\n"
        "       gausscode basis <deuteron|triton|alpha|n-alpha|a6> "
        "--out FILE\n"
        "                 [--kind separable|local|spin-local]\n"
        "                 [--family compact|trial] [--shapes N] [--seed N]\n"
        "                 [--range FM] [--strength MEV] [--spin-strength MEV]\n"
        "                 [--alpha-shapes N] [--core-shapes N] "
        "[--relative-widths N]\n"
        "                 [--traps MW ...] [--levels N] "
        "[--overlap-tolerance T]\n"
        "                 [--add-shapes FILE [--add-directions FILE]]\n"
        "                 [--orbital-l 0|1|2] "
        "[--sector L,twoS,twoJ,twoT,parity]\n"
        "       gausscode basis import <system> --out FILE --widths FILE\n"
        "                 [--directions FILE] [--alpha-widths FILE]\n"
        "                 [--l2-widths FILE --l2-directions FILE] (v5)\n"
        "                 [--l1-widths FILE --l1-directions FILE] (v6)\n"
        "                 [--kind ...] [--sector L,twoS,twoJ,twoT,parity]\n"
        "       gausscode svm <deuteron|triton|alpha|n-alpha|a6> --basis FILE\n"
        "                 --out FILE\n"
        "                 [--shapes N] [--batch B] [--seed N] [--tolerance T]\n"
        "                 [--max-batches N] [--checkpoint PATH] [--resume]\n"
        "                 [--candidates FILE [--native-stream]] "
        "[--record PATH]\n"
        "                 [--iterate-tensor] (Stage B table-driven)\n"
        "                 [--l1-reference] (separate v6 L=1 reference SVM)\n"
        "       gausscode --version\n"
        "       gausscode job FILE [key=value ...] [--format csv|table]\n"
        "                 (job file, or stdin)\n"
        "Native dense solver on a basis fixture; `basis` generates native\n"
        "fixtures (legacy/scripts/export_basis.py fixtures remain the "
        "reference control).\n";
}

// Parse the whole token: trailing characters are an error, as in argparse.
double parseDouble(const std::string &token, const std::string &option) {
  size_t used = 0;
  const double value = std::stod(token, &used);
  if (used != token.size())
    throw std::runtime_error(option + " expects a number, got '" + token + "'");
  return value;
}

// Integer counterpart of parseDouble, also rejecting trailing characters.
int parseInt(const std::string &token, const std::string &option) {
  size_t used = 0;
  const int value = std::stoi(token, &used);
  if (used != token.size())
    throw std::runtime_error(option + " expects an integer, got '" + token +
                             "'");
  return value;
}

// Split a comma-separated term token without trimming (parseDouble/Int
// validate each field, so whitespace inside a field is rejected).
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

// Whitespace split for repeated job-file term entries.
std::vector<std::string> splitWords(const std::string &s) {
  std::istringstream ss(s);
  std::vector<std::string> words;
  std::string word;
  while (ss >> word)
    words.push_back(word);
  return words;
}

// Parse "b,kappa,g" (body rank, projector kappa, strength) and validate
// through the shared helper.
ForceTerm parseTerm(const std::string &text, const std::string &what) {
  const auto parts = splitComma(text);
  if (parts.size() != 3)
    throw std::runtime_error(what + " expects b,kappa,g");
  ForceTerm term;
  term.bodyRank = parseInt(parts[0], what);
  term.kappa = parseDouble(parts[1], what);
  term.strengthMev = parseDouble(parts[2], what);
  validateForceTerm(term);
  return term;
}

// Particle count of a system name (used to validate explicit sectors).
int particleCount(const std::string &system) {
  if (system == "deuteron")
    return 2;
  if (system == "triton")
    return 3;
  if (system == "alpha")
    return 4;
  if (system == "n-alpha")
    return 5;
  if (system == "a6")
    return 6;
  throw std::invalid_argument("unknown system '" + system + "'");
}

// Parse "L,twoS,twoJ,twoT,parity" for an explicit A=3,4 sector.
Sector parseSector(const std::string &text, int particles,
                   const std::string &what) {
  const auto parts = splitComma(text);
  if (parts.size() != 5)
    throw std::runtime_error(what + " expects L,twoS,twoJ,twoT,parity");
  Sector s;
  s.particles = particles;
  s.L = parseInt(parts[0], what);
  s.twoS = parseInt(parts[1], what);
  s.twoJ = parseInt(parts[2], what);
  s.twoT = parseInt(parts[3], what);
  s.parity = parseInt(parts[4], what);
  validateSector(s);
  return s;
}

SeparablePairForce parseSeparablePair(const std::string &token,
                                      const std::string &what) {
  const std::vector<std::string> parts = splitComma(token);
  if (parts.size() != 4)
    throw std::runtime_error(what + " expects gs,rs,gt,rt (MeV,fm,MeV,fm)");
  SeparablePairForce sep;
  sep.singletMev = parseDouble(parts[0], what);
  sep.singletRangeFm = parseDouble(parts[1], what);
  sep.tripletMev = parseDouble(parts[2], what);
  sep.tripletRangeFm = parseDouble(parts[3], what);
  validateSeparablePairForce(sep);
  return sep;
}

// Force-set selector accepted by --force-set and the job key force_set.
ForceSetId parseForceSetChoice(const std::string &choice,
                               const std::string &what) {
  if (choice == "0" || choice == "set0")
    return ForceSetId::Set0;
  if (choice == "1" || choice == "set1")
    return ForceSetId::Set1;
  if (choice == "2" || choice == "set2")
    return ForceSetId::Set2;
  throw std::runtime_error(what + " expects 0, 1 or 2");
}

// Eigensolver names accepted by --eigen and the job key eigensolver.
EigenSolver parseSolver(const std::string &choice, const std::string &what) {
  if (choice == "dense")
    return EigenSolver::Dense;
  if (choice == "lanczos")
    return EigenSolver::Lanczos;
  throw std::runtime_error(what + " expects dense or lanczos");
}

// Perturbative reduced-solve solver names accepted by --pt-solver and the
// job key pt_solver.
PerturbationSolver parsePerturbationSolver(const std::string &choice,
                                           const std::string &what) {
  if (choice == "dense")
    return PerturbationSolver::Dense;
  if (choice == "cg")
    return PerturbationSolver::ConjugateGradient;
  throw std::runtime_error(what + " expects dense or cg");
}

// Human-readable stdout format (O47): csv is the default and unchanged.
enum class OutputFormat { Csv, Table };

OutputFormat parseOutputFormat(const std::string &choice,
                               const std::string &what) {
  if (choice == "csv")
    return OutputFormat::Csv;
  if (choice == "table")
    return OutputFormat::Table;
  throw std::runtime_error(what + " expects csv or table");
}

// Parsed CLI/job options. Optional fields track whether the user supplied a
// value; fixture values fill the rest later in main. maxMemoryGb is -1 for
// the default policy (75% of physical RAM), 0 for no cap, positive in GiB.
// jobSource is the job filename, "<stdin>" for stdin job mode, or "-" in
// flag mode.
struct Options {
  std::optional<std::string> basisPath, csvPath, channelArg, recordPath;
  OutputFormat format = OutputFormat::Csv;
  std::optional<std::string> nnTablePath, inventoryPath, ptReportPath;
  bool requireCoverage = false;
  std::optional<Sector> sectorArg;
  std::optional<int> twoMT; // O50/R178: A=3,4 explicit perturbative M_T
  PerturbationStop stopAt{PerturbationStop::W2}; // R189 perturbation stop
  std::vector<double> omega;
  bool hasOmega = false, hasLevels = false, hasOverlapTolerance = false;
  bool profile = false;
  bool responseSvm = false;
  std::string responseCandidatesPath;
  int levels = 0;
  double overlapTolerance = 0.0;
  EigenOptions eigen;
  PerturbationOptions ptOptions;
  bool iterateTensor = false; // P6d-3 Stage B iterated-tensor driver
  std::optional<ForceSetId> forceSet;
  bool noW1ThreeNf = false, noW1FourNf = false;
  std::optional<std::string> nnTableW1Path;
  std::vector<ForceTerm> cliTerms, cliTermsW1;
  std::optional<SeparablePairForce> separablePair;
  double maxMemoryGb = -1.0; // -1: default (75% of physical RAM), 0: no cap
  PhysConst physConst;
  std::string jobSource = "-";
};

// Parse command-specific flags (args[0] is the system command). `value`
// consumes the next argument and reports a missing value uniformly.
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
    } else if (a == "--format") {
      opt.format = parseOutputFormat(value(), a);
    } else if (a == "--nn-table") {
      opt.nnTablePath = value();
    } else if (a == "--record") {
      opt.recordPath = value();
    } else if (a == "--inventory") {
      opt.inventoryPath = value();
    } else if (a == "--force-set") {
      opt.forceSet = parseForceSetChoice(value(), a);
    } else if (a == "--no-w1-3nf") {
      opt.noW1ThreeNf = true;
    } else if (a == "--no-w1-4nf") {
      opt.noW1FourNf = true;
    } else if (a == "--nn-table-w1") {
      opt.nnTableW1Path = value();
    } else if (a == "--pt-solver") {
      opt.ptOptions.solver = parsePerturbationSolver(value(), a);
    } else if (a == "--pt-cg-tol") {
      opt.ptOptions.cgTolerance = parseDouble(value(), a);
      if (!(opt.ptOptions.cgTolerance > 0.0))
        throw std::runtime_error("--pt-cg-tol must be positive");
    } else if (a == "--pt-cg-max-iterations") {
      opt.ptOptions.cgMaxIterations = parseInt(value(), a);
      if (opt.ptOptions.cgMaxIterations < 0)
        throw std::runtime_error("--pt-cg-max-iterations must be nonnegative");
    } else if (a == "--response-svm") {
      opt.responseSvm = true;
    } else if (a == "--response-candidates") {
      opt.responseCandidatesPath = value();
      opt.responseSvm = true;
    } else if (a == "--pt-report") {
      opt.ptReportPath = value();
    } else if (a == "--nn-require-coverage") {
      opt.requireCoverage = true;
    } else if (a == "--levels") {
      opt.levels = parseInt(value(), a);
      opt.hasLevels = true;
    } else if (a == "--overlap-tolerance") {
      opt.overlapTolerance = parseDouble(value(), a);
      opt.hasOverlapTolerance = true;
    } else if (a == "--stop-at") {
      opt.stopAt = parsePerturbationStop(value());
    } else if (a == "--two-mt") {
      opt.twoMT = parseInt(value(), a);
    } else if (a == "--sector") {
      opt.sectorArg = parseSector(value(), particleCount(command), a);
    } else if (a == "--cutoff") {
      // Keep the old name as an explicit migration error: cutoff is reserved
      // for physical momentum/energy cutoffs.
      throw std::runtime_error(
          "--cutoff was renamed --overlap-tolerance ('cutoff' is reserved "
          "for physics cutoffs)");
    } else if (a == "--omega0") {
      // Consume consecutive non-option tokens as a trap-strength list; a
      // later --omega0 replaces the previous list (last wins).
      opt.hasOmega = true;
      opt.omega.clear();
      while (i + 1 < args.size() && args[i + 1].rfind("--", 0) != 0)
        opt.omega.push_back(parseDouble(args[++i], a));
      if (opt.omega.empty())
        throw std::runtime_error("--omega0 needs at least one value");
    } else if (a == "--channel" && (command == "n-alpha" || command == "a6")) {
      // Channel selection exists for n-alpha (S/P/both plus D/SD cluster
      // orbital channels) and a6 (D/SD cluster orbital channels).
      opt.channelArg = value();
    } else if (a == "--term") {
      opt.cliTerms.push_back(parseTerm(value(), a));
    } else if (a == "--term-w1") {
      opt.cliTermsW1.push_back(parseTerm(value(), a));
    } else if (a == "--separable-pair") {
      opt.separablePair = parseSeparablePair(value(), a);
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
    } else if (a == "--iterate-tensor" || a == "--iterate_tensor" ||
               a == "--stage-b") {
      opt.iterateTensor = true;
    } else if (a == "--help" || a == "-h") {
      usage(std::cout);
      std::exit(0);
    } else {
      // Reject force/shape flags that belong to the legacy Python front-end;
      // native basis generation is the separate `basis` subcommand.
      std::cerr << "gausscode: unrecognized or unsupported option '" << a
                << "' (pass --basis FILE or run the basis subcommand to "
                   "generate one)\n";
      std::exit(2);
    }
  }
}

// Convert a loaded job into Options and return its system name. Native and
// constant keys are accepted; legacy Python-only keys warn (not used) and
// unknown keys warn without failing so job provenance is preserved.
std::string parseJob(const JobFile &job, Options &opt) {
  static const char *pythonOnly[] = {
      "force",           "range",       "strength",
      "spin_strength",   "shapes",      "seed",
      "alpha_shapes",    "core_shapes", "compact_shapes",
      "relative_widths", "threads"};
  static const char *constantKeys[] = {
      "hbarC", "mN",  "massN", "mpi",      "massPi",
      "gA",    "fpi", "massP", "r_proton", "r2_neutron"};
  static const char *nativeKeys[] = {"system",
                                     "basis",
                                     "omega0",
                                     "levels",
                                     "channel",
                                     "overlap_tolerance",
                                     "term",
                                     "term_w1",
                                     "separable_pair",
                                     "eigensolver",
                                     "lanczos_tol",
                                     "lanczos_restarts",
                                     "max_memory_gb",
                                     "csv",
                                     "record",
                                     "format",
                                     "profile",
                                     "nn_table",
                                     "sector",
                                     "two_mt",
                                     "inventory",
                                     "force_set",
                                     "no_w1_3nf",
                                     "no_w1_4nf",
                                     "nn_table_w1",
                                     "stop_at",
                                     "pt_solver",
                                     "pt_cg_tol",
                                     "pt_cg_max_iterations",
                                     "response_svm",
                                     "response_candidates",
                                     "pt_report",
                                     "nn_require_coverage",
                                     "iterate_tensor",
                                     "stage_b"};
  auto contains = [](const char *const *list, size_t n,
                     const std::string &key) {
    for (size_t k = 0; k < n; ++k)
      if (key == list[k])
        return true;
    return false;
  };
  // Warn once per unsupported/unknown key, before validating the required
  // system key so users see all typos in a single run.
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
  // System is mandatory and determines which solver and option set applies.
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
  // Channel is used by n-alpha/a6 and warns elsewhere.
  if (job.has("channel")) {
    if (system == "n-alpha" || system == "a6")
      opt.channelArg = job.get("channel", "");
    else
      std::cerr << "gausscode: warning: job key 'channel' is only used for "
                   "n-alpha and a6\n";
  }
  if (job.has("overlap_tolerance")) {
    opt.overlapTolerance = job.getDouble("overlap_tolerance", 0.0);
    opt.hasOverlapTolerance = true;
  }
  // Multiple projector terms are whitespace-separated on one job line.
  if (job.has("term"))
    for (const std::string &token : splitWords(job.get("term", "")))
      opt.cliTerms.push_back(parseTerm(token, "term"));
  if (job.has("term_w1"))
    for (const std::string &token : splitWords(job.get("term_w1", "")))
      opt.cliTermsW1.push_back(parseTerm(token, "term_w1"));
  if (job.has("separable_pair"))
    opt.separablePair =
        parseSeparablePair(job.get("separable_pair", ""), "separable_pair");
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
  if (job.has("format"))
    opt.format = parseOutputFormat(job.get("format", ""), "format");
  if (job.has("nn_table"))
    opt.nnTablePath = job.get("nn_table", "");
  if (job.has("inventory"))
    opt.inventoryPath = job.get("inventory", "");
  if (job.has("force_set"))
    opt.forceSet = parseForceSetChoice(job.get("force_set", ""), "force_set");
  opt.noW1ThreeNf = job.flag("no_w1_3nf", opt.noW1ThreeNf);
  opt.noW1FourNf = job.flag("no_w1_4nf", opt.noW1FourNf);
  if (job.has("nn_table_w1"))
    opt.nnTableW1Path = job.get("nn_table_w1", "");
  if (job.has("record"))
    opt.recordPath = job.get("record", "");
  if (job.has("pt_solver"))
    opt.ptOptions.solver =
        parsePerturbationSolver(job.get("pt_solver", ""), "pt_solver");
  if (job.has("pt_cg_tol")) {
    opt.ptOptions.cgTolerance =
        job.getDouble("pt_cg_tol", opt.ptOptions.cgTolerance);
    if (!(opt.ptOptions.cgTolerance > 0.0))
      throw std::runtime_error("pt_cg_tol must be positive");
  }
  if (job.has("pt_cg_max_iterations")) {
    opt.ptOptions.cgMaxIterations =
        job.getInt("pt_cg_max_iterations", opt.ptOptions.cgMaxIterations);
    if (opt.ptOptions.cgMaxIterations < 0)
      throw std::runtime_error("pt_cg_max_iterations must be nonnegative");
  }
  opt.responseSvm = job.flag("response_svm", false);
  if (job.has("response_candidates")) {
    opt.responseCandidatesPath = job.get("response_candidates", "");
    opt.responseSvm = true;
  }
  if (job.has("pt_report"))
    opt.ptReportPath = job.get("pt_report", "");
  opt.requireCoverage = job.flag("nn_require_coverage", false);
  opt.iterateTensor =
      job.flag("iterate_tensor", false) || job.flag("stage_b", false);
  if (job.has("sector"))
    opt.sectorArg =
        parseSector(job.get("sector", ""), particleCount(system), "sector");
  if (job.has("two_mt"))
    opt.twoMT = parseInt(job.get("two_mt", ""), "two_mt");
  if (job.has("stop_at"))
    opt.stopAt = parsePerturbationStop(job.get("stop_at", ""));
  opt.profile = job.flag("profile", false);
  opt.physConst = physConstFromJob(job);
  opt.jobSource = job.srcName();
  return system;
}

// P8a-1: native basis generation to a fixture v4 file. Supports the A=2..4
// compact SU(4) and spin-local trial families and the trapped A=5,6 families
// (n-alpha: cluster products + pair sources + compact; a6: clusterCore +
// a6Basis). The output is readable by the normal solver commands and records
// generator provenance in its fixture/run record.
struct FixtureSpec {
  std::string system;
  int particles{0};
  std::string channel{"0"};
  std::string sectorLine;
  Interaction force;       // display force ("force" line)
  Interaction kernelForce; // assembly force ("kernel_force" line)
  PhysConst physConst{};
  double overlapTolerance{1e-8};
  double diagonalFloor{0.0};
  std::vector<double> traps;
  int levels{1};
  std::vector<double> permWeights;
  std::vector<ForceTerm> terms;
  Basis basis;
  const Basis *l2Basis{nullptr};
  const Basis *l1Basis{nullptr};
  const Basis *alphaBasis{nullptr};
  bool writeV6{false};
  std::string generator;
  std::string generatorFamily;
  uint64_t generatorSeed{0};
  int generatorRequested{0};
  std::vector<std::string> comments;
};
void writeFixtureFile(const std::string &outPath, const FixtureSpec &spec);

// First `count` shapes of a basis (legacy core[:8] convention).
Basis headBasis(const Basis &src, int count) {
  Basis out;
  out.particles = src.particles;
  out.dim = src.dim;
  const int d = src.dim;
  const int n = std::min(count, src.shapes);
  out.shapes = n;
  out.widths.assign(src.widths.begin(), src.widths.begin() + (size_t)n * d * d);
  out.directions.assign(src.directions.begin(),
                        src.directions.begin() + (size_t)n * d);
  return out;
}

// Geometric grid of count values between lo and hi (count == 1 gives lo,
// matching numpy.geomspace used by the legacy n-alpha construction).
std::vector<double> geomGrid(double lo, double hi, int count) {
  std::vector<double> out((size_t)count);
  if (count == 1) {
    out[0] = lo;
    return out;
  }
  for (int k = 0; k < count; ++k)
    out[(size_t)k] = lo * std::pow(hi / lo, (double)k / (count - 1));
  return out;
}

void parseSeedFlag(const std::string &token, uint64_t &seed, bool &hasSeed) {
  size_t used = 0;
  try {
    seed = std::stoull(token, &used);
  } catch (const std::exception &) {
    throw std::runtime_error("--seed expects an unsigned integer");
  }
  if (used != token.size())
    throw std::runtime_error("--seed expects an unsigned integer");
  hasSeed = true;
}

// Plain numeric matrix file: whitespace-separated values, '#' comments.
std::vector<double> readNumbersFile(const std::string &path) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("cannot open " + path);
  std::vector<double> out;
  std::string line;
  while (std::getline(in, line)) {
    const size_t hash = line.find('#');
    if (hash != std::string::npos)
      line.erase(hash);
    std::istringstream ss(line);
    std::string token;
    while (ss >> token)
      out.push_back(parseDouble(token, path));
  }
  if (out.empty())
    throw std::runtime_error(path + ": no numbers found");
  return out;
}

// Finite, symmetric and positive-definite check for one d x d width.
void checkWidthMatrix(const std::vector<double> &B, int d,
                      const std::string &path, int shape) {
  double maxAbs = 0.0;
  for (double x : B) {
    if (!std::isfinite(x))
      throw std::runtime_error(path + ": non-finite width entry (shape " +
                               std::to_string(shape) + ")");
    maxAbs = std::max(maxAbs, std::fabs(x));
  }
  for (int i = 0; i < d; ++i)
    for (int j = i + 1; j < d; ++j)
      if (std::fabs(B[(size_t)i * d + j] - B[(size_t)j * d + i]) >
          1e-10 * std::max(1.0, maxAbs))
        throw std::runtime_error(path +
                                 ": width matrix is not symmetric (shape " +
                                 std::to_string(shape) + ")");
  std::vector<double> L((size_t)d * d, 0.0);
  for (int i = 0; i < d; ++i)
    for (int j = 0; j <= i; ++j) {
      double sum = B[(size_t)i * d + j];
      for (int k = 0; k < j; ++k)
        sum -= L[(size_t)i * d + k] * L[(size_t)j * d + k];
      if (i == j) {
        if (!(sum > 0.0))
          throw std::runtime_error(
              path + ": width matrix is not positive definite (shape " +
              std::to_string(shape) + ")");
        L[(size_t)i * d + j] = std::sqrt(sum);
      } else {
        L[(size_t)i * d + j] = sum / L[(size_t)j * d + j];
      }
    }
}

// Basis from a plain widths file: one shape per line (or flat) of d*d
// numbers; directions default to zero.
Basis basisFromWidthsFile(const std::string &path, int particlesOut) {
  const int d = particlesOut - 1;
  const std::vector<double> values = readNumbersFile(path);
  const size_t per = (size_t)d * d;
  if (values.size() % per != 0)
    throw std::runtime_error(path + ": width count is not a multiple of d*d");
  Basis basis;
  basis.particles = particlesOut;
  basis.dim = d;
  basis.shapes = (int)(values.size() / per);
  basis.widths = values;
  basis.directions.assign((size_t)basis.shapes * d, 0.0);
  for (int s = 0; s < basis.shapes; ++s) {
    const std::vector<double> B(values.begin() + (size_t)s * per,
                                values.begin() + (size_t)(s + 1) * per);
    checkWidthMatrix(B, d, path, s);
  }
  return basis;
}

void applyDirectionsFile(Basis &basis, const std::string &path) {
  const std::vector<double> values = readNumbersFile(path);
  if (values.size() != (size_t)basis.shapes * basis.dim)
    throw std::runtime_error(path + ": direction count must be shapes*dim");
  for (double v : values)
    if (!std::isfinite(v))
      throw std::runtime_error(path + ": non-finite direction entry");
  basis.directions = values;
}

int runBasisCommand(const std::vector<std::string> &args) {
  if (args.size() < 2)
    throw std::runtime_error(
        "usage: gausscode basis <deuteron|triton|alpha|n-alpha|a6> "
        "--out FILE ...");
  if (args[1] == "--help" || args[1] == "-h") {
    std::cout
        << "usage: gausscode basis <deuteron|triton|alpha|n-alpha|a6> "
           "--out FILE\n"
           "       [--kind separable|local|spin-local] "
           "[--family compact|trial]\n"
           "       [--shapes N] [--seed N] [--range FM] [--strength MEV] "
           "[--spin-strength MEV]\n"
           "       [--separable-pair GS,RS,GT,RT]\n"
           "       [--alpha-shapes N] [--core-shapes N] "
           "[--relative-widths N]\n"
           "       [--traps MW ...] [--levels N] [--overlap-tolerance T]\n"
           "       [--add-shapes FILE [--add-directions FILE]]\n"
           "       [--orbital-l 0|1|2] [--sector L,twoS,twoJ,twoT,parity]\n"
           "       gausscode basis import <system> --out FILE --widths FILE\n"
           "       [--directions FILE] [--alpha-widths FILE] [--kind ...]\n"
           "       [--sector L,twoS,twoJ,twoT,parity] [--traps MW ...]\n"
           "       [--l2-widths FILE --l2-directions FILE] (v5 Stage B L=2)\n"
           "       [--l1-widths FILE --l1-directions FILE] (v6 Stage C L=1)\n";
    return 0;
  }
  const bool importMode = args[1] == "import";
  if (importMode && args.size() < 3)
    throw std::runtime_error(
        "usage: gausscode basis import <system> --out FILE --widths FILE");
  const std::string system = importMode ? args[2] : args[1];
  const int particles = particleCount(system);
  if (particles < 2 || particles > 6)
    throw std::invalid_argument("basis command supports A=2..6");
  std::string outPath;
  std::string kind = "separable";
  std::string family;
  double range = 0.0, strength = 0.0, spinStrength = 0.0;
  bool hasRange = false, hasStrength = false, hasSpinStrength = false;
  std::optional<SeparablePairForce> sepPair;
  int shapes = -1;
  uint64_t seed = 0;
  bool hasSeed = false;
  std::vector<double> traps = {0.0};
  bool hasTraps = false;
  int levels = 1;
  double overlapTolerance = 1e-8;
  int alphaShapes = -1, coreShapes = -1, relativeWidths = -1;
  int orbitalL = 0;
  bool hasOrbitalL = false;
  std::string widthsPath, directionsPath, addShapesPath, addDirectionsPath,
      alphaWidthsPath, sectorText, l2WidthsPath, l2DirectionsPath, l1WidthsPath,
      l1DirectionsPath;
  auto value = [&](size_t &i, const std::string &opt) {
    if (i + 1 >= args.size())
      throw std::runtime_error(opt + " needs a value");
    return args[++i];
  };
  for (size_t i = importMode ? 3 : 2; i < args.size(); ++i) {
    const std::string &a = args[i];
    if (a == "--out") {
      outPath = value(i, a);
    } else if (a == "--kind") {
      kind = value(i, a);
      if (kind != "separable" && kind != "local" && kind != "spin-local")
        throw std::runtime_error(
            "--kind expects separable, local or spin-local");
    } else if (a == "--family") {
      family = value(i, a);
      if (family != "compact" && family != "trial")
        throw std::runtime_error("--family expects compact or trial");
    } else if (a == "--range") {
      range = parseDouble(value(i, a), a);
      hasRange = true;
    } else if (a == "--strength") {
      strength = parseDouble(value(i, a), a);
      hasStrength = true;
    } else if (a == "--spin-strength") {
      spinStrength = parseDouble(value(i, a), a);
      hasSpinStrength = true;
    } else if (a == "--separable-pair") {
      sepPair = parseSeparablePair(value(i, a), a);
    } else if (a == "--shapes") {
      shapes = parseInt(value(i, a), a);
    } else if (a == "--alpha-shapes") {
      alphaShapes = parseInt(value(i, a), a);
    } else if (a == "--core-shapes") {
      coreShapes = parseInt(value(i, a), a);
    } else if (a == "--relative-widths") {
      relativeWidths = parseInt(value(i, a), a);
    } else if (a == "--orbital-l") {
      orbitalL = parseInt(value(i, a), a);
      hasOrbitalL = true;
      if (orbitalL < 0 || orbitalL > 2)
        throw std::runtime_error("--orbital-l expects 0, 1 or 2");
    } else if (a == "--seed") {
      parseSeedFlag(value(i, a), seed, hasSeed);
    } else if (a == "--traps") {
      traps.clear();
      hasTraps = true;
      while (i + 1 < args.size() && args[i + 1].rfind("--", 0) != 0)
        traps.push_back(parseDouble(args[++i], a));
      if (traps.empty())
        throw std::runtime_error("--traps needs at least one value");
    } else if (a == "--levels") {
      levels = parseInt(value(i, a), a);
      if (levels < 1)
        throw std::runtime_error("--levels must be positive");
    } else if (a == "--overlap-tolerance") {
      overlapTolerance = parseDouble(value(i, a), a);
      if (!(overlapTolerance > 0.0 && overlapTolerance < 1.0))
        throw std::runtime_error(
            "--overlap-tolerance must be between zero and one");
    } else if (a == "--widths") {
      widthsPath = value(i, a);
    } else if (a == "--directions") {
      directionsPath = value(i, a);
    } else if (a == "--add-shapes") {
      addShapesPath = value(i, a);
    } else if (a == "--add-directions") {
      addDirectionsPath = value(i, a);
    } else if (a == "--alpha-widths") {
      alphaWidthsPath = value(i, a);
    } else if (a == "--sector") {
      sectorText = value(i, a);
    } else if (a == "--l2-widths") {
      l2WidthsPath = value(i, a);
    } else if (a == "--l2-directions") {
      l2DirectionsPath = value(i, a);
    } else if (a == "--l1-widths") {
      l1WidthsPath = value(i, a);
    } else if (a == "--l1-directions") {
      l1DirectionsPath = value(i, a);
    } else {
      throw std::runtime_error("unrecognized basis option '" + a + "'");
    }
  }
  if (outPath.empty())
    throw std::runtime_error("--out FILE is required");
  std::optional<Sector> sectorOpt;
  if (!sectorText.empty()) {
    if (kind != "spin-local" || particles > 4)
      throw std::runtime_error(
          "--sector is only supported for spin-local A=3,4 bases");
    sectorOpt = parseSector(sectorText, particles, "--sector");
  }
  if (importMode) {
    if (hasOrbitalL)
      throw std::runtime_error(
          "basis import takes --sector/--directions, not --orbital-l");
    if (widthsPath.empty())
      throw std::runtime_error("basis import requires --widths FILE");
    if (!family.empty() || shapes >= 0 || hasSeed)
      throw std::runtime_error(
          "basis import reads shapes from --widths (--family/--shapes/"
          "--seed are not used)");
    if (!addShapesPath.empty() || !addDirectionsPath.empty())
      throw std::runtime_error("--add-shapes is for generated bases");
    family = "import";
  } else {
    if (!widthsPath.empty() || !directionsPath.empty() ||
        !alphaWidthsPath.empty() || !l2WidthsPath.empty() ||
        !l2DirectionsPath.empty() || !l1WidthsPath.empty() ||
        !l1DirectionsPath.empty())
      throw std::runtime_error(
          "use `gausscode basis import` for --widths/--directions/"
          "--alpha-widths/--l2-widths/--l2-directions/--l1-widths/"
          "--l1-directions");
    if (!addDirectionsPath.empty() && addShapesPath.empty())
      throw std::runtime_error("--add-directions requires --add-shapes");
    if (family.empty())
      family = kind == "spin-local" ? "trial" : "compact";
    if (family == "trial" && kind != "spin-local")
      throw std::runtime_error(
          "the trial family requires --kind spin-local (X/R widths)");
    if (kind == "spin-local" && family != "trial")
      throw std::runtime_error(
          "spin-local basis generation requires --family trial");
    if (orbitalL != 0) {
      if (kind != "spin-local" || (particles != 3 && particles != 4))
        throw std::runtime_error(
            "--orbital-l > 0 requires --kind spin-local and A=3,4");
      if (family != "trial")
        throw std::runtime_error("--orbital-l > 0 requires --family trial");
      if (sectorOpt && sectorOpt->L != orbitalL)
        throw std::runtime_error("--sector L does not match --orbital-l");
    } else if (sectorOpt && sectorOpt->L > 0) {
      orbitalL = sectorOpt->L;
    }
  }
  if (kind == "spin-local" && particles != 3 && particles != 4 && !importMode)
    throw std::runtime_error(
        "spin-local basis generation supports A=3,4 (use basis import for "
        "A=5,6 physical-width spin-local fixtures)");
  if (particles > 4 && kind == "spin-local" && !importMode)
    throw std::runtime_error("trapped SU(4) basis requires separable or local");
  if (particles > 4 && !hasTraps)
    traps = {1.0};
  if (particles > 4)
    for (double t : traps)
      if (!(t > 0.0))
        throw std::runtime_error("trapped basis requires positive --traps");
  // Cluster defaults: n-alpha needs more relative widths to resolve the
  // neutron-alpha wavefunction; a6 keeps the small trap/cluster defaults.
  if (alphaShapes < 0)
    alphaShapes = particles == 5 ? 16 : 8;
  if (coreShapes < 0)
    coreShapes = particles == 5 ? 6 : 4;
  if (relativeWidths < 0)
    relativeWidths = particles == 5 ? 8 : 2;
  if (!importMode) {
    if (shapes < 0)
      shapes = family == "trial" ? 40 : 9;
    if (shapes < 1 || alphaShapes < 1 || coreShapes < 1 ||
        coreShapes > alphaShapes || relativeWidths < 1)
      throw std::runtime_error("invalid shape counts for basis generation");
    if (!hasSeed)
      seed =
          particles == 2
              ? 233
              : (particles == 3
                     ? 513
                     : (particles == 4 ? 817 : (particles == 5 ? 991 : 1669)));
  }
  Interaction baseForce = defaultInteraction(kind);
  Interaction force = makeInteraction(
      kind, hasRange ? range : baseForce.rangeFm,
      hasStrength ? strength : baseForce.strengthMev,
      hasSpinStrength ? spinStrength : baseForce.spinMev, true, true, true);
  if (sepPair)
    force.separablePair = *sepPair;
  const PhysConst pc;
  Basis basis;
  Basis alphaStore;
  Basis l2Store;
  Basis l1Store;
  const Basis *alphaPtr = nullptr;
  const Basis *l2Ptr = nullptr;
  const Basis *l1Ptr = nullptr;
  std::string sectorLine;
  if (importMode) {
    basis = basisFromWidthsFile(widthsPath, particles);
    if (!directionsPath.empty())
      applyDirectionsFile(basis, directionsPath);
    if (!l2WidthsPath.empty() || !l2DirectionsPath.empty()) {
      if (l2WidthsPath.empty() || l2DirectionsPath.empty())
        throw std::runtime_error(
            "L=2 basis import requires both --l2-widths and "
            "--l2-directions");
      if (particles != 3 && particles != 4)
        throw std::runtime_error(
            "L=2 basis import supports triton and alpha only");
      if (kind != "spin-local")
        throw std::runtime_error("L=2 basis import requires --kind spin-local");
      l2Store = basisFromWidthsFile(l2WidthsPath, particles);
      applyDirectionsFile(l2Store, l2DirectionsPath);
      for (int i = 0; i < l2Store.shapes; ++i) {
        double n2 = 0.0;
        for (int k = 0; k < l2Store.dim; ++k) {
          const double v = l2Store.directions[(size_t)i * l2Store.dim + k];
          n2 += v * v;
        }
        if (!(n2 > 0.0))
          throw std::runtime_error(
              "L=2 basis directions must be nonzero global vectors");
      }
      l2Ptr = &l2Store;
    }
    if (!l1WidthsPath.empty() || !l1DirectionsPath.empty()) {
      if (l1WidthsPath.empty() || l1DirectionsPath.empty())
        throw std::runtime_error(
            "L=1 basis import requires both --l1-widths and "
            "--l1-directions");
      if (particles != 3 && particles != 4)
        throw std::runtime_error(
            "L=1 basis import supports triton and alpha only");
      if (kind != "spin-local")
        throw std::runtime_error("L=1 basis import requires --kind spin-local");
      l1Store = basisFromWidthsFile(l1WidthsPath, particles);
      applyDirectionsFile(l1Store, l1DirectionsPath);
      for (int i = 0; i < l1Store.shapes; ++i) {
        double n2 = 0.0;
        for (int k = 0; k < l1Store.dim; ++k) {
          const double v = l1Store.directions[(size_t)i * l1Store.dim + k];
          n2 += v * v;
        }
        if (!(n2 > 0.0))
          throw std::runtime_error(
              "L=1 basis directions must be nonzero global vectors");
      }
      l1Ptr = &l1Store;
    }
    if (particles > 4) {
      if (!alphaWidthsPath.empty())
        alphaStore = basisFromWidthsFile(alphaWidthsPath, 4);
      else
        alphaStore = compactBasis(4, alphaShapes, 817, force, pc);
      alphaPtr = &alphaStore;
    } else if (!alphaWidthsPath.empty()) {
      throw std::runtime_error("--alpha-widths requires n-alpha or a6");
    }
  } else if (particles <= 4) {
    basis = family == "trial"
                ? trialShapes(particles, force, shapes, seed, pc, orbitalL)
                : compactBasis(particles, shapes, seed, force, pc);
  } else {
    alphaStore = compactBasis(4, alphaShapes, 817, force, pc);
    alphaPtr = &alphaStore;
    if (particles == 5) {
      // Legacy n-alpha construction: alpha cluster products over a relative
      // width grid, the pair-deformed source shapes, then compact A=5 shapes.
      const Basis core = clusterCore(traps, force, alphaShapes, coreShapes,
                                     overlapTolerance, false, pc);
      const double minTrap = *std::min_element(traps.begin(), traps.end());
      const double maxTrap = *std::max_element(traps.begin(), traps.end());
      const Basis relative =
          clusterBasis(core,
                       geomGrid(std::min(0.005, minTrap / 5.0),
                                std::max(60.0, 2.0 * maxTrap), relativeWidths),
                       pc);
      const std::vector<double> deformedGrid = {0.1, 0.35, 0.9,  1.8, 3.5,
                                                7.0, 14.0, 26.0, 48.0};
      const Basis deformed =
          clusterPairSources(headBasis(core, 8), deformedGrid, force, pc);
      const Basis compact = compactBasis(5, shapes, seed, force, pc);
      basis = concatBasis(concatBasis(relative, deformed), compact);
    } else {
      const Basis core = clusterCore(traps, force, alphaShapes, coreShapes,
                                     overlapTolerance, false, pc);
      basis = a6Basis(core, traps, relativeWidths, shapes, seed, force, pc);
    }
  }
  if (!importMode && !addShapesPath.empty()) {
    Basis extra = basisFromWidthsFile(addShapesPath, particles);
    if (!addDirectionsPath.empty())
      applyDirectionsFile(extra, addDirectionsPath);
    basis = concatBasis(basis, extra);
  }
  if (sectorOpt) {
    const Sector &sec = *sectorOpt;
    sectorLine = std::to_string(sec.L) + " " + std::to_string(sec.twoS) + " " +
                 std::to_string(sec.twoJ) + " " + std::to_string(sec.twoT) +
                 " " + std::to_string(sec.parity);
    if (sec.L > 0) {
      const Basis *refBasis = &basis;
      if (sec.L == 1 && l1Ptr)
        refBasis = l1Ptr;
      else if (sec.L == 2 && l2Ptr)
        refBasis = l2Ptr;
      for (int i = 0; i < refBasis->shapes; ++i) {
        double n2 = 0.0;
        for (int k = 0; k < refBasis->dim; ++k) {
          const double v = refBasis->directions[(size_t)i * refBasis->dim + k];
          n2 += v * v;
        }
        if (!(n2 > 0.0))
          throw std::runtime_error(
              "sector L>0 requires nonzero directions for every shape");
      }
    }
  }
  FixtureSpec spec;
  spec.system = system;
  spec.particles = particles;
  spec.channel = particles == 5 ? "both" : (particles == 6 ? "0+ [42]" : "0");
  spec.force = force;
  spec.kernelForce = force;
  spec.physConst = pc;
  spec.overlapTolerance = overlapTolerance;
  spec.traps = traps;
  spec.levels = levels;
  spec.sectorLine = sectorLine;
  spec.basis = basis;
  spec.l2Basis = l2Ptr;
  spec.l1Basis = l1Ptr;
  spec.alphaBasis = alphaPtr;
  spec.generator = importMode ? "native-import-v1" : "native-basisgen-v1";
  spec.generatorFamily = family;
  spec.generatorSeed = seed;
  spec.generatorRequested = importMode ? basis.shapes : shapes;
  writeFixtureFile(outPath, spec);
  std::cout << "wrote " << outPath << " (" << basis.shapes << " shapes)\n";
  return 0;
}

// Write a schema-v4 fixture from a FixtureSpec (shared by basis, import and
// svm so force/channel/terms/floor provenance is carried faithfully).
void writeFixtureFile(const std::string &outPath, const FixtureSpec &spec) {
  std::ofstream out(outPath, std::ios::binary);
  if (!out)
    throw std::runtime_error("cannot write " + outPath);
  out << ((spec.l1Basis || spec.writeV6)
              ? "# fewbody-cg basis fixture v6\n"
              : (spec.l2Basis ? "# fewbody-cg basis fixture v5\n"
                              : "# fewbody-cg basis fixture v4\n"))
      << "# gausscode " << codeVersion() << " commit " << codeCommit() << "\n";
  for (const std::string &comment : spec.comments)
    out << comment << "\n";
  out << "system " << spec.system << "\n"
      << "A " << spec.particles << "\n"
      << "channel " << spec.channel << "\n";
  if (!spec.sectorLine.empty())
    out << "sector " << spec.sectorLine << "\n";
  auto writeForce = [&](const char *key, const Interaction &f) {
    out << key << " " << f.kind << " " << formatDouble(f.rangeFm) << " "
        << formatDouble(f.strengthMev) << " " << formatDouble(f.spinMev)
        << "\n";
  };
  writeForce("force", spec.force);
  writeForce("kernel_force", spec.kernelForce);
  const std::optional<SeparablePairForce> &sepPair =
      spec.kernelForce.separablePair ? spec.kernelForce.separablePair
                                     : spec.force.separablePair;
  if (sepPair)
    out << "separable_pair " << formatDouble(sepPair->singletMev) << " "
        << formatDouble(sepPair->singletRangeFm) << " "
        << formatDouble(sepPair->tripletMev) << " "
        << formatDouble(sepPair->tripletRangeFm) << "\n";
  for (const ForceTerm &t : spec.terms)
    out << "term " << t.bodyRank << " " << formatDouble(t.kappa) << " "
        << formatDouble(t.strengthMev) << "\n";
  const PhysConst &pc = spec.physConst;
  out << "physconst hbarC=" << formatDouble(pc.hbarC)
      << " mN=" << formatDouble(pc.massN) << " mpi=" << formatDouble(pc.massPi)
      << " gA=" << formatDouble(pc.gA) << " fpi=" << formatDouble(pc.fpi)
      << " massP=" << formatDouble(pc.massP)
      << " r_proton=" << formatDouble(pc.protonChargeRadiusFm)
      << " r2_neutron=" << formatDouble(pc.neutronChargeRadiusSqFm2) << "\n"
      << "overlap_tolerance " << formatDouble(spec.overlapTolerance) << "\n"
      << "diagonal_floor " << formatDouble(spec.diagonalFloor) << "\n"
      << "traps";
  for (double t : spec.traps)
    out << " " << formatDouble(t);
  out << "\nlevels " << spec.levels << "\nshapes " << spec.basis.shapes << "\n";
  if (!spec.permWeights.empty()) {
    out << "perm_weights";
    for (double w : spec.permWeights)
      out << " " << formatDouble(w);
    out << "\n";
  }
  if (!spec.generator.empty()) {
    out << "generator " << spec.generator << "\n"
        << "generator_family " << spec.generatorFamily << "\n"
        << "generator_seed " << spec.generatorSeed << "\n"
        << "generator_requested " << spec.generatorRequested << "\n";
  }
  out << "basis_hash "
      << fixtureBasisHash(spec.basis, spec.l2Basis, spec.l1Basis) << "\n";
  out << "widths\n";
  const Basis &basis = spec.basis;
  const int d = basis.dim;
  for (int i = 0; i < basis.shapes; ++i) {
    for (int k = 0; k < d * d; ++k) {
      if (k)
        out << ' ';
      out << formatDouble(basis.widths[(size_t)i * d * d + k]);
    }
    out << "\n";
  }
  out << "directions\n";
  for (int i = 0; i < basis.shapes; ++i) {
    for (int k = 0; k < d; ++k) {
      if (k)
        out << ' ';
      out << formatDouble(basis.directions[(size_t)i * d + k]);
    }
    out << "\n";
  }
  if (spec.l2Basis) {
    const Basis &l2 = *spec.l2Basis;
    const int ld = l2.dim;
    out << "l2_shapes " << l2.shapes << "\nl2_widths\n";
    for (int i = 0; i < l2.shapes; ++i) {
      for (int k = 0; k < ld * ld; ++k) {
        if (k)
          out << ' ';
        out << formatDouble(l2.widths[(size_t)i * ld * ld + k]);
      }
      out << "\n";
    }
    out << "l2_directions\n";
    for (int i = 0; i < l2.shapes; ++i) {
      for (int k = 0; k < ld; ++k) {
        if (k)
          out << ' ';
        out << formatDouble(l2.directions[(size_t)i * ld + k]);
      }
      out << "\n";
    }
  }
  if (spec.l1Basis) {
    const Basis &l1 = *spec.l1Basis;
    const int ld = l1.dim;
    out << "l1_shapes " << l1.shapes << "\nl1_widths\n";
    for (int i = 0; i < l1.shapes; ++i) {
      for (int k = 0; k < ld * ld; ++k) {
        if (k)
          out << ' ';
        out << formatDouble(l1.widths[(size_t)i * ld * ld + k]);
      }
      out << "\n";
    }
    out << "l1_directions\n";
    for (int i = 0; i < l1.shapes; ++i) {
      for (int k = 0; k < ld; ++k) {
        if (k)
          out << ' ';
        out << formatDouble(l1.directions[(size_t)i * ld + k]);
      }
      out << "\n";
    }
  }
  if (spec.alphaBasis) {
    const Basis &alpha = *spec.alphaBasis;
    out << "alpha_shapes " << alpha.shapes << "\nalpha_widths\n";
    const int ad = alpha.dim;
    for (int i = 0; i < alpha.shapes; ++i) {
      for (int k = 0; k < ad * ad; ++k) {
        if (k)
          out << ' ';
        out << formatDouble(alpha.widths[(size_t)i * ad * ad + k]);
      }
      out << "\n";
    }
    out << "alpha_directions\n";
    for (int i = 0; i < alpha.shapes; ++i) {
      for (int k = 0; k < ad; ++k) {
        if (k)
          out << ' ';
        out << formatDouble(alpha.directions[(size_t)i * ad + k]);
      }
      out << "\n";
    }
  }
  out << "expected 0\n";
  if (!out)
    throw std::runtime_error("failed while writing " + outPath);
}

// P8a-2: reference-state SVM CLI. Reads an initial fixture, generates native
// candidate batches, writes the accepted fixture and optional SVM record.
int runSvmCommand(const std::vector<std::string> &args) {
  if (args.size() < 2)
    throw std::runtime_error("usage: gausscode svm <deuteron|triton|alpha> "
                             "--basis FILE --out FILE ...");
  if (args[1] == "--help" || args[1] == "-h") {
    std::cout
        << "usage: gausscode svm <deuteron|triton|alpha|n-alpha|a6> "
           "--basis FILE --out FILE\n"
           "       [--shapes N] [--batch B] [--seed N] "
           "[--tolerance T]\n"
           "       [--observable-tolerance T] [--seeds S1,S2,...]\n"
           "       [--level K] (excited-state subspace objective, default 0)\n"
           "       [--channel S|P|D|SD] (n-alpha; D/SD cluster L=2)\n"
           "       [--channel D|SD] (a6 cluster L=2)\n"
           "       [--separable-pair GS,RS,GT,RT] (direct-H0 separable "
           "2NF)\n"
           "       [--max-batches N] [--checkpoint PATH] [--resume]\n"
           "       [--inventory FILE] (table-driven H0 table, triton/"
           "alpha)\n"
           "       [--nn-table FILE] (SU(4) L=0 NN table, no inventory)\n"
           "       [--iterate-tensor] (Stage B coupled reference SVM)\n"
           "       [--l1-reference] (separate v6 L=1 linear reference SVM)\n"
           "       [--candidates FILE [--native-stream]] "
           "[--record PATH]\n";
    return 0;
  }
  const std::string system = args[1];
  const int particles = particleCount(system);
  if (particles < 2 || particles > 6)
    throw std::invalid_argument("svm command supports A=2..6 systems");
  std::string basisPath, outPath, recordPath, checkpointPath, candidatesPath;
  std::string inventoryPath, nnTablePath;
  std::optional<SeparablePairForce> svmSepPair;
  std::optional<PerturbativeSectorSpec> svmSpec;
  std::shared_ptr<const TablePotentialSet> svmTables;
  std::shared_ptr<const NNTable> svmNN;
  std::string svmConsumed = "none", svmIgnored = "none";
  std::string nnConsumed = "none", nnIgnored = "none";
  std::string svmChannel = particles == 5 ? "S" : "";
  int shapes = -1, batchSize = 4, maxBatches = 0;
  uint64_t seed = 0;
  bool hasSeed = false, resume = false;
  bool nativeStream = false, hasNativeStream = false;
  double tolerance = 1e-8, observableTolerance = 0.0;
  int targetLevel = 0;
  bool iterateTensor = false;
  bool l1Reference = false;
  std::vector<uint64_t> seedList;
  auto value = [&](size_t &i, const std::string &opt) {
    if (i + 1 >= args.size())
      throw std::runtime_error(opt + " needs a value");
    return args[++i];
  };
  for (size_t i = 2; i < args.size(); ++i) {
    const std::string &a = args[i];
    if (a == "--basis")
      basisPath = value(i, a);
    else if (a == "--out")
      outPath = value(i, a);
    else if (a == "--record")
      recordPath = value(i, a);
    else if (a == "--checkpoint")
      checkpointPath = value(i, a);
    else if (a == "--resume")
      resume = true;
    else if (a == "--shapes")
      shapes = parseInt(value(i, a), a);
    else if (a == "--batch")
      batchSize = parseInt(value(i, a), a);
    else if (a == "--max-batches")
      maxBatches = parseInt(value(i, a), a);
    else if (a == "--tolerance")
      tolerance = parseDouble(value(i, a), a);
    else if (a == "--level") {
      targetLevel = parseInt(value(i, a), a);
      if (targetLevel < 0)
        throw std::runtime_error("--level must be nonnegative");
    } else if (a == "--observable-tolerance") {
      observableTolerance = parseDouble(value(i, a), a);
      if (observableTolerance < 0.0)
        throw std::runtime_error("--observable-tolerance must be nonnegative");
    } else if (a == "--seeds") {
      const std::string list = value(i, a);
      seedList.clear();
      size_t start = 0;
      while (start <= list.size()) {
        const size_t comma = list.find(',', start);
        const std::string item =
            list.substr(start, comma == std::string::npos ? std::string::npos
                                                          : comma - start);
        if (item.empty())
          throw std::runtime_error("--seeds expects a comma-separated list");
        uint64_t v = 0;
        bool has = false;
        parseSeedFlag(item, v, has);
        seedList.push_back(v);
        if (comma == std::string::npos)
          break;
        start = comma + 1;
      }
    } else if (a == "--channel" && (particles == 5 || particles == 6)) {
      svmChannel = value(i, a);
      if (particles == 5) {
        if (svmChannel != "S" && svmChannel != "P" && svmChannel != "D" &&
            svmChannel != "SD")
          throw std::runtime_error("--channel expects S, P, D or SD");
      } else if (svmChannel != "D" && svmChannel != "SD") {
        throw std::runtime_error("a6 svm --channel expects D or SD");
      }
    } else if (a == "--candidates")
      candidatesPath = value(i, a);
    else if (a == "--inventory")
      inventoryPath = value(i, a);
    else if (a == "--nn-table")
      nnTablePath = value(i, a);
    else if (a == "--native-stream") {
      nativeStream = true;
      hasNativeStream = true;
    } else if (a == "--seed") {
      parseSeedFlag(value(i, a), seed, hasSeed);
    } else if (a == "--iterate-tensor" || a == "--iterate_tensor" ||
               a == "--stage-b") {
      iterateTensor = true;
    } else if (a == "--separable-pair") {
      svmSepPair = parseSeparablePair(value(i, a), a);
    } else if (a == "--l1-reference" || a == "--l1_reference") {
      l1Reference = true;
    } else {
      throw std::runtime_error("unrecognized svm option '" + a + "'");
    }
  }
  if (basisPath.empty() || outPath.empty())
    throw std::runtime_error("--basis FILE and --out FILE are required");
  if (batchSize < 1)
    throw std::runtime_error("--batch must be positive");
  if (maxBatches < 0)
    throw std::runtime_error("--max-batches must be nonnegative");
  if (!seedList.empty() && hasSeed)
    throw std::runtime_error("use either --seed or --seeds");
  if (seedList.size() > 1 && (!checkpointPath.empty() || resume))
    throw std::runtime_error(
        "--seeds cannot be combined with --checkpoint/--resume");
  if (!(tolerance > 0.0))
    throw std::runtime_error("--tolerance must be positive");
  const Fixture fx = readFixture(basisPath);
  if (fx.system != system)
    throw std::runtime_error("fixture system '" + fx.system +
                             "' does not match command '" + system + "'");
  if (fx.kernelForce.nn || !fx.kernelForce.nnTable.empty())
    throw std::runtime_error("SVM does not support NN tables yet");
  Interaction force = fx.kernelForce;
  if (svmSepPair)
    force.separablePair = *svmSepPair;
  const bool spinLocal = force.kind == "spin-local";
  const bool stageB = iterateTensor;
  const bool clusterL2Svm =
      spinLocal && particles >= 5 && (svmChannel == "D" || svmChannel == "SD");
  if (!spinLocal && (svmChannel == "D" || svmChannel == "SD"))
    throw std::runtime_error("cluster D/SD SVM requires a spin-local fixture");
  if (clusterL2Svm && stageB && svmChannel != "SD")
    throw std::runtime_error("cluster Stage B SVM requires --channel SD");
  if (stageB && inventoryPath.empty())
    throw std::runtime_error(
        "Stage B SVM requires --inventory (table-driven tables)");
  if (l1Reference) {
    if (particles != 3 && particles != 4)
      throw std::runtime_error(
          "svm --l1-reference supports triton and alpha only");
    if (!spinLocal)
      throw std::runtime_error(
          "svm --l1-reference requires a spin-local fixture");
    if (stageB)
      throw std::runtime_error(
          "--l1-reference is not used with --iterate-tensor");
    if (!fx.hasL1Basis)
      throw std::runtime_error(
          "svm --l1-reference requires a v6 fixture with an L=1 basis "
          "(l1_shapes/l1_widths/l1_directions)");
  }
  if (!nnTablePath.empty()) {
    if (!inventoryPath.empty())
      throw std::runtime_error(
          "--nn-table is not used with --inventory (use table-driven "
          "inventory terms)");
    if (stageB)
      throw std::runtime_error(
          "--nn-table is not used with --iterate-tensor (Stage B takes tables "
          "from --inventory)");
    if (spinLocal && particles <= 4)
      throw std::runtime_error(
          "svm --nn-table requires an SU(4) fixture for A<=4 (separable or "
          "local)");
    if (!spinLocal && particles == 5 && svmChannel == "P")
      throw std::runtime_error(
          "svm --nn-table supports only the L=0 pair channel (--channel S)");
    svmNN = std::make_shared<NNTable>(readNNTable(nnTablePath));
    if (spinLocal) {
      if (clusterL2Svm) {
        if (svmNN->p.empty())
          throw std::runtime_error("svm --nn-table: empty spin-local table");
      } else if (svmNN->s1s0.empty() && svmNN->s3s1.empty()) {
        throw std::runtime_error(
            "svm --nn-table: spin-local table needs a 1S0 or 3S1 L=0 block");
      }
    } else if (svmNN->s3s1.empty()) {
      throw std::runtime_error("svm --nn-table: table has no 3S1 S-S block");
    }
    force.nn = svmNN;
    auto joinNN = [](const std::vector<std::string> &items) {
      if (items.empty())
        return std::string("none");
      std::string out = items.front();
      for (size_t k = 1; k < items.size(); ++k)
        out += "," + items[k];
      return out;
    };
    const TableCoverage cov = tableCoverage(*svmNN);
    std::vector<std::string> cons, ign;
    for (const TableBlockInfo &b : cov.blocks) {
      const bool consumed =
          spinLocal ? (clusterL2Svm ? b.consumed
                                    : (b.name == "1S0" || b.name == "3S1"))
                    : (b.name == "3S1");
      if (consumed) {
        cons.push_back(b.name);
      } else {
        ign.push_back(b.name);
        if (b.maxAbs > 0.0)
          std::cerr << "gausscode: warning: SVM NN table has non-zero "
                       "ignored block "
                    << b.name << " (max |V| = " << formatDouble(b.maxAbs)
                    << ")\n";
      }
    }
    nnConsumed = joinNN(cons);
    nnIgnored = joinNN(ign);
  }
  if (particles > 4 && !spinLocal) {
    if (!fx.hasAlphaBasis)
      throw std::runtime_error(
          "trapped SVM requires a fixture with an alpha reference basis");
  }
  const Basis initial = l1Reference ? fx.l1Basis : fx.basis;
  const Basis l2Initial =
      clusterL2Svm ? (fx.hasL2Basis ? fx.l2Basis : fx.basis) : Basis{};
  const PhysConst pc = fx.physConst;
  const double trap = fx.traps.empty() ? 0.0 : fx.traps[0];
  Sector sector{};
  std::string sectorLine;
  if (spinLocal) {
    if (particles <= 4) {
      if (fx.hasSector) {
        sector = fx.sector;
        if (sector.L != 0 && !(l1Reference && sector.L == 1))
          throw std::runtime_error(
              "spin-local SVM requires an L=0 fixture sector");
      } else {
        sector.particles = particles;
        sector.L = 0;
        sector.twoS = particles == 3 ? 1 : 0;
        sector.twoJ = sector.twoS;
        sector.twoT = particles == 3 ? 1 : 0;
        sector.parity = 1;
      }
      sectorLine =
          std::to_string(sector.L) + " " + std::to_string(sector.twoS) + " " +
          std::to_string(sector.twoJ) + " " + std::to_string(sector.twoT) +
          " " + std::to_string(sector.parity);
    } else {
      // A=5,6 spin-local cluster SVM is not selected by an A=3/4 explicit
      // (S,T,J) sector line; options.ell selects S/P for A=5.
      sector = Sector{};
      sector.particles = particles;
      sectorLine.clear();
    }
  }
  if (!inventoryPath.empty()) {
    // P6d-2 (R59): the reference SVM against a table-driven H0 (Stage A:
    // the H0 table's L=0 S-wave pair operator is the reference H0; R96:
    // A=5,6 cluster Stage B coupled L=0/L=2 reference group).
    const bool clusterInventory = particles == 5 || particles == 6;
    if (clusterInventory &&
        !(stageB && (svmChannel == "SD" || svmChannel.empty()))) {
      throw std::runtime_error(
          "svm --inventory for A=5,6 cluster requires --iterate-tensor "
          "--channel SD");
    }
    if (!spinLocal)
      throw std::runtime_error("svm --inventory requires a spin-local fixture");
    if (svmSepPair || force.separablePair)
      throw std::runtime_error(
          "svm --separable-pair is a direct-H0 option; --inventory defines "
          "the H0 force separately");
    if (!clusterInventory && sector.L != 0 && !(l1Reference && sector.L == 1))
      throw std::runtime_error(
          "svm --inventory requires the L=0 explicit fixture sector");
    const OperatorInventory inventory = readOperatorInventory(inventoryPath);
    if (inventory.prescription != OrderingPrescription::TableDriven)
      throw std::runtime_error(
          "svm --inventory supports table-driven inventories only (H0 "
          "table)");
    Interaction basisForce = makeInteraction(
        "spin-local", fx.kernelForce.rangeFm, 0.0, 0.0, true, true, true);
    basisForce.terms = fx.kernelForce.terms;
    force = basisForce;
    PerturbativeSectorSpec baseSpec;
    baseSpec.particles = particles;
    baseSpec.basis0 = initial;
    baseSpec.basis2 = fx.hasL2Basis ? fx.l2Basis : fx.basis;
    baseSpec.force = force;
    if (clusterInventory) {
      baseSpec.clusterChannel = "SD";
      baseSpec.clusterComponent = 0;
      baseSpec.twoS = 0;
      baseSpec.twoT = 0;
    } else {
      baseSpec.twoS = sector.twoS;
      baseSpec.twoT = sector.twoT;
    }
    baseSpec.h0Mev = trap;
    baseSpec.overlapTolerance = fx.overlapTolerance;
    baseSpec.physConst = pc;
    baseSpec.ptOptions.overlapTolerance = fx.overlapTolerance;
    svmSpec = sectorSpecFromInventory(inventory, baseSpec);
    svmSpec->iterateTensor = stageB;
    svmTables = svmSpec->tables;
    const TableCoverage cov =
        tableCoverage(*svmTables->table[0], l1Reference ? 1 : 0);
    std::vector<std::string> cons, ign;
    for (const TableBlockInfo &b : cov.blocks) {
      if (b.consumed) {
        cons.push_back(b.name);
      } else {
        ign.push_back(b.name);
        if (b.maxAbs > 0.0)
          std::cerr << "gausscode: warning: SVM H0 table '"
                    << (svmTables->label[0].empty() ? "nn-h0"
                                                    : svmTables->label[0])
                    << "' has non-zero ignored block " << b.name
                    << " (max |V| = " << formatDouble(b.maxAbs) << ")\n";
      }
    }
    auto join = [](const std::vector<std::string> &items) {
      if (items.empty())
        return std::string("none");
      std::string out = items.front();
      for (size_t k = 1; k < items.size(); ++k)
        out += "," + items[k];
      return out;
    };
    svmConsumed = join(cons);
    svmIgnored = join(ign);
  }
  Basis pool, l2Pool;
  bool hasL2Pool = false;
  if (!candidatesPath.empty()) {
    std::ifstream probe(candidatesPath);
    if (!probe)
      throw std::runtime_error("cannot open candidates " + candidatesPath);
    std::string first;
    std::getline(probe, first);
    if (first.rfind("# fewbody-cg basis fixture", 0) == 0) {
      const Fixture cf = readFixture(candidatesPath);
      if (cf.particles != particles || cf.basis.dim != particles - 1 ||
          cf.basis.shapes < 1)
        throw std::runtime_error("candidates fixture does not match " + system);
      if (l1Reference) {
        if (!cf.hasL1Basis)
          throw std::runtime_error(
              "l1-reference candidates fixture requires a v6 L=1 basis");
        pool = cf.l1Basis;
      } else {
        pool = cf.basis;
      }
      if (cf.hasL2Basis) {
        l2Pool = cf.l2Basis;
        hasL2Pool = true;
      }
    } else {
      pool = basisFromWidthsFile(candidatesPath, particles);
    }
  }
  if ((stageB || clusterL2Svm) && hasL2Pool && l2Pool.shapes != pool.shapes)
    throw std::runtime_error(
        "candidates fixture L=2 basis shape count must match its L=0 basis");
  if (!hasNativeStream)
    nativeStream = candidatesPath.empty();
  const std::string family = spinLocal ? "trial" : "compact";
  const std::string outFamily =
      candidatesPath.empty()
          ? family
          : (nativeStream ? family + "+import" : std::string("import"));
  if (!hasSeed)
    seed =
        fx.hasGeneratorSeed
            ? fx.generatorSeed
            : (particles == 2
                   ? 233
                   : (particles == 3
                          ? 513
                          : (particles == 4 ? 817
                                            : (particles == 5 ? 991 : 1669))));
  int initialMaxShapes = initial.shapes;
  if ((stageB || clusterL2Svm) && fx.hasL2Basis)
    initialMaxShapes = std::max(initialMaxShapes, fx.l2Basis.shapes);
  if (shapes < 0)
    shapes = candidatesPath.empty() ? initialMaxShapes + 4 * batchSize
                                    : initialMaxShapes + pool.shapes +
                                          (nativeStream ? 4 * batchSize : 0);
  if (shapes < initialMaxShapes)
    throw std::runtime_error(
        "--shapes cannot be below the initial shape count (including L=2)");
  if (particles > 4 && !(trap > 0.0))
    throw std::runtime_error(
        "trapped SVM requires a positive fixture trap (traps)");
  const int poolBatches = (pool.shapes + batchSize - 1) / batchSize;
  auto makeGenerator = [&](uint64_t runSeed) -> SvmBasisGenerator {
    return [initial, force, particles, pc, batchSize, runSeed, shapes,
            spinLocal, pool, poolBatches,
            nativeStream](int batch, uint64_t) -> Basis {
      const int d = particles - 1;
      if (batch < poolBatches) {
        Basis out;
        out.particles = particles;
        out.dim = d;
        out.shapes = 0;
        const int first = batch * batchSize;
        for (int k = 0; k < batchSize && first + k < pool.shapes; ++k) {
          const int idx = first + k;
          out.widths.insert(out.widths.end(),
                            pool.widths.begin() + (size_t)idx * d * d,
                            pool.widths.begin() + (size_t)(idx + 1) * d * d);
          out.directions.insert(
              out.directions.end(), pool.directions.begin() + (size_t)idx * d,
              pool.directions.begin() + (size_t)(idx + 1) * d);
          ++out.shapes;
        }
        return out;
      }
      if (!nativeStream)
        return Basis{};
      const int nb = batch - poolBatches;
      const int fullCount =
          std::min(shapes, (int)initial.shapes + (nb + 1) * batchSize);
      const Basis full =
          spinLocal ? trialShapes(particles, force, fullCount, runSeed, pc)
                    : compactBasis(particles, fullCount, runSeed, force, pc);
      const int first = initial.shapes + nb * batchSize;
      Basis out;
      out.particles = particles;
      out.dim = d;
      out.shapes = 0;
      for (int k = 0;
           k < batchSize && first + k < full.shapes && first + k < shapes;
           ++k) {
        const int idx = first + k;
        out.widths.insert(out.widths.end(),
                          full.widths.begin() + (size_t)idx * d * d,
                          full.widths.begin() + (size_t)(idx + 1) * d * d);
        out.directions.insert(out.directions.end(),
                              full.directions.begin() + (size_t)idx * d,
                              full.directions.begin() + (size_t)(idx + 1) * d);
        ++out.shapes;
      }
      return out;
    };
  };
  const int l2PoolBatches = (l2Pool.shapes + batchSize - 1) / batchSize;
  auto makeL2Generator = [&]() -> SvmBasisGenerator {
    return [l2Pool, l2PoolBatches, batchSize, particles](int batch,
                                                         uint64_t) -> Basis {
      const int d = particles - 1;
      if (batch >= l2PoolBatches)
        return Basis{};
      Basis out;
      out.particles = particles;
      out.dim = d;
      out.shapes = 0;
      const int first = batch * batchSize;
      for (int k = 0; k < batchSize && first + k < l2Pool.shapes; ++k) {
        const int idx = first + k;
        out.widths.insert(out.widths.end(),
                          l2Pool.widths.begin() + (size_t)idx * d * d,
                          l2Pool.widths.begin() + (size_t)(idx + 1) * d * d);
        if ((int)l2Pool.directions.size() == l2Pool.shapes * d)
          out.directions.insert(
              out.directions.end(), l2Pool.directions.begin() + (size_t)idx * d,
              l2Pool.directions.begin() + (size_t)(idx + 1) * d);
        ++out.shapes;
      }
      return out;
    };
  };
  const SvmBasisGenerator l2Generator = ((stageB || clusterL2Svm) && hasL2Pool)
                                            ? makeL2Generator()
                                            : SvmBasisGenerator();
  SvmOptions opt;
  opt.maxShapes = shapes;
  opt.batchSize = batchSize;
  opt.maxBatches = maxBatches;
  opt.energyTolerance = tolerance;
  opt.overlapTolerance = fx.overlapTolerance;
  opt.diagonalFloor = fx.diagonalFloor;
  opt.trapMev = trap;
  opt.ell = (particles == 5 && svmChannel == "P") ? 1 : 0;
  opt.clusterChannel = clusterL2Svm
                           ? (stageB && svmChannel.empty() ? "SD" : svmChannel)
                           : std::string();
  opt.l2Basis = l2Initial;
  opt.referenceOrbitalL = l1Reference ? 1 : 0;
  opt.seed = seed;
  opt.checkpointPath = checkpointPath;
  opt.resumeCheckpoint = resume;
  opt.observableTolerance = observableTolerance;
  opt.targetLevel = targetLevel;
  opt.physConst = pc;
  std::vector<uint64_t> runSeeds =
      seedList.empty() ? std::vector<uint64_t>{seed} : seedList;
  SvmResult res;
  uint64_t chosenSeed = runSeeds[0];
  double bestEnergy = 0.0, minSeedE = 0.0, maxSeedE = 0.0;
  bool haveBest = false;
  std::string seedSummary;
  for (size_t k = 0; k < runSeeds.size(); ++k) {
    const uint64_t runSeed = runSeeds[k];
    opt.seed = runSeed;
    const SvmBasisGenerator generator = makeGenerator(runSeed);
    SvmResult r =
        svmSpec
            ? explicitReferenceSvm(*svmSpec, initial, generator, opt,
                                   l2Generator)
            : (spinLocal
                   ? explicitReferenceSvm(particles, force, initial, generator,
                                          particles <= 4 ? sector.twoS : 0,
                                          particles <= 4 ? sector.twoT : 0, opt,
                                          l2Generator)
                   : referenceSvm(particles, force, initial, generator, opt));
    if (!seedSummary.empty())
      seedSummary += ",";
    seedSummary += std::to_string(runSeed) + ":" + formatDouble(r.finalEnergy) +
                   ":" + std::to_string(r.basis.shapes);
    if (k == 0) {
      minSeedE = maxSeedE = r.finalEnergy;
    } else {
      minSeedE = std::min(minSeedE, r.finalEnergy);
      maxSeedE = std::max(maxSeedE, r.finalEnergy);
    }
    if (!haveBest || r.finalEnergy < bestEnergy) {
      haveBest = true;
      bestEnergy = r.finalEnergy;
      chosenSeed = runSeed;
      res = std::move(r);
    }
  }
  FixtureSpec spec;
  spec.system = system;
  spec.particles = particles;
  spec.channel = fx.channel;
  spec.sectorLine = sectorLine;
  spec.force = svmSpec ? force : fx.force;
  spec.kernelForce = force;
  spec.physConst = pc;
  spec.overlapTolerance = fx.overlapTolerance;
  spec.diagonalFloor = fx.diagonalFloor;
  spec.traps = fx.traps;
  spec.levels = fx.levels;
  spec.permWeights = fx.permWeights;
  spec.terms = fx.terms;
  spec.basis = l1Reference ? fx.basis : res.basis;
  spec.l2Basis = (stageB || clusterL2Svm)
                     ? &res.l2Basis
                     : (fx.hasL2Basis ? &fx.l2Basis : nullptr);
  spec.l1Basis =
      l1Reference ? &res.basis : (fx.hasL1Basis ? &fx.l1Basis : nullptr);
  spec.writeV6 = fx.schemaVersion >= 6 || l1Reference;
  spec.alphaBasis = fx.hasAlphaBasis ? &fx.alphaBasis : nullptr;
  spec.generator = "native-svm-v1";
  spec.generatorFamily = outFamily;
  spec.generatorSeed = chosenSeed;
  spec.generatorRequested = shapes;
  writeFixtureFile(outPath, spec);
  const std::string outBasisHash =
      fixtureBasisHash(spec.basis, spec.l2Basis, spec.l1Basis);
  std::ostringstream record;
  record << "record: mode=svm basis_sha256=" << sha256File(basisPath)
         << " basis_hash=" << outBasisHash
         << " input_basis_hash=" << (fx.basisHash.empty() ? "-" : fx.basisHash)
         << " generator=native-svm-v1 generator_family=" << outFamily
         << " generator_seed=" << chosenSeed << " max_shapes=" << shapes
         << " status=" << svmStatusName(res.status)
         << " shapes=" << res.basis.shapes << " rank=" << res.map.rank
         << " accepted=" << res.accepted << " rejected=" << res.rejected
         << " batches=" << res.batches << " span_changes=" << res.spanChanges
         << " initial_energy=" << formatDouble(res.initialEnergy)
         << " final_energy=" << formatDouble(res.finalEnergy);
  if (spinLocal && particles <= 4)
    record << " sector=" << sector.L << ',' << sector.twoS << ',' << sector.twoJ
           << ',' << sector.twoT << ',' << sector.parity;
  if (particles == 5)
    record << " svm_channel=" << svmChannel;
  else if (clusterL2Svm)
    record << " svm_channel=" << svmChannel;
  if (!checkpointPath.empty())
    record << " checkpoint=" << checkpointPath;
  if (!candidatesPath.empty()) {
    record << " candidate_pool=" << pool.shapes
           << " native_stream=" << (nativeStream ? "on" : "off");
    if (stageB && hasL2Pool)
      record << " candidate_l2_pool=" << l2Pool.shapes;
  }
  if (svmSpec) {
    record << " h0=table h0_table_sha256="
           << (svmTables->table[0]->sha256.empty()
                   ? tableContentDigest(*svmTables->table[0])
                   : svmTables->table[0]->sha256)
           << " nn_parameters_h0="
           << (svmTables->table[0]->parametersSha256.empty()
                   ? "-"
                   : svmTables->table[0]->parametersSha256)
           << " pieces=" << tablePiecesName(svmTables->pieces)
           << " consumed_blocks=" << svmConsumed
           << " ignored_blocks=" << svmIgnored
           << " l2_shapes=" << (stageB ? res.l2Basis.shapes : 0);
    if (stageB)
      record << " l2_rank=" << res.l2Rank << " tensor_mode=iterated"
             << " d_wave_probability="
             << formatDouble(res.finalDWaveProbability)
             << " reference_blocks=" << res.referenceBlocks;
  }
  if (svmNN) {
    record << " h0=nn_table nn_table_sha256="
           << (svmNN->sha256.empty() ? tableContentDigest(*svmNN)
                                     : svmNN->sha256)
           << " nn_preset=" << (svmNN->preset.empty() ? "-" : svmNN->preset)
           << " nn_parameters="
           << (svmNN->parametersSha256.empty() ? "-" : svmNN->parametersSha256)
           << " nn_consumed_blocks=" << nnConsumed
           << " nn_ignored_blocks=" << nnIgnored;
  }
  if (clusterL2Svm)
    record << " cluster_channel=" << svmChannel
           << " l2_shapes=" << res.l2Basis.shapes << " l2_rank=" << res.l2Rank;
  if (l1Reference)
    record << " reference_orbital_l=1 l1_shapes=" << res.basis.shapes
           << " l1_rank=" << res.map.rank;
  else if (svmSpec)
    record << " l1_shapes=" << (fx.hasL1Basis ? fx.l1Basis.shapes : 0);
  else if (fx.hasL1Basis)
    record << " l1_shapes=" << fx.l1Basis.shapes;
  record << " observable_tolerance=" << formatDouble(observableTolerance)
         << " observable_converged=" << (res.observableConverged ? "on" : "off")
         << " matter_radius_fm=" << formatDouble(res.finalMatterRadius)
         << " target_level=" << opt.targetLevel
         << " subspace_energy=" << formatDouble(res.finalObjective);
  if (runSeeds.size() > 1)
    record << " seed_repeats=" << seedSummary
           << " seed_spread=" << formatDouble(maxSeedE - minSeedE);
  record << " code_version=" << codeVersion()
         << " code_commit=" << codeCommit();
  record << "\n";
  if (!recordPath.empty()) {
    std::ofstream rec(recordPath);
    if (!rec)
      throw std::runtime_error("cannot write " + recordPath);
    rec << record.str();
  }
  std::cout << "svm " << system << ": status=" << svmStatusName(res.status)
            << " shapes=" << res.basis.shapes << " rank=" << res.map.rank
            << " accepted=" << res.accepted << " rejected=" << res.rejected
            << " E " << formatDouble(res.initialEnergy) << " -> "
            << formatDouble(res.finalEnergy) << "\n";
  return 0;
}

// Peak resident set size in MiB; ru_maxrss is bytes on macOS and KiB on
// Linux, hence the platform-specific divisor.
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

// P6d-2 (R58): plain-text perturbation report (--pt-report PATH). Writes
// the table provenance and coverage, the H0/W1/W2 definitions and, per
// trap, the placement-resolved energies, radii, source splits and diagnostics.
void writePerturbativeReport(
    std::ostream &os, const std::string &command, const std::string &sectorText,
    const std::string &basisPath, const std::string &basisHash,
    const std::string &inventoryPath, const OperatorInventory &inventory,
    const OrderingSummary &ordering,
    const std::shared_ptr<const TablePotentialSet> &tables,
    const std::shared_ptr<const TableW1Source> &w1Table,
    const std::string &consumed, const std::string &ignored,
    const std::vector<PerturbativeRow> &rows,
    const std::vector<PerturbativeLevel> &levels) {
  os << "gausscode perturbative report\n";
  os << "system=" << command << " sector=" << sectorText << "\n";
  os << "basis_sha256=" << sha256File(basisPath)
     << " basis_hash=" << (basisHash.empty() ? "-" : basisHash) << "\n";
  if (!ordering.forceSet.empty()) {
    os << "force_set=" << ordering.forceSet << " h0_model=" << ordering.h0Model
       << " parameter_set=" << inventory.parameterSet
       << " ordering=" << ordering.compact() << "\n";
  } else {
    os << "prescription=" << ordering.prescription
       << " ordering=" << ordering.compact() << "\n";
  }
  os << "inventory_sha256=" << sha256File(inventoryPath)
     << " inventory_tables=" << inventoryTableManifest(inventory)
     << " inventory_tables_sha256=" << inventoryTableHash(inventory) << "\n";
  os << "code_version=" << codeVersion() << " code_commit=" << codeCommit()
     << "\n";
  auto writeTable = [&](const char *slot, const std::string &label,
                        const NNTable &t, const TableCoverage &cov) {
    os << "table " << slot << " label=" << (label.empty() ? "-" : label)
       << " preset=" << (t.preset.empty() ? "-" : t.preset)
       << " sha256=" << (t.sha256.empty() ? "-" : t.sha256)
       << " parameters_sha256="
       << (t.parametersSha256.empty() ? "-" : t.parametersSha256)
       << " regulator=" << (t.regulator.empty() ? "-" : t.regulator)
       << " gaussian_power=" << t.gaussianPower << " nz=" << t.nz
       << " lambda_reg=" << formatDouble(t.lambdaRegMev)
       << " channels=" << (t.channels.empty() ? "-" : t.channels) << "\n";
    os << "  producer=" << (t.producer.empty() ? "-" : t.producer)
       << " job=" << (t.job.empty() ? "-" : t.job)
       << " code_version=" << (t.codeVersion.empty() ? "-" : t.codeVersion)
       << " code_commit=" << (t.codeCommit.empty() ? "-" : t.codeCommit)
       << "\n";
    for (const TableBlockInfo &b : cov.blocks)
      os << "  block " << b.name << " " << (b.consumed ? "consumed" : "ignored")
         << " max_abs=" << formatDouble(b.maxAbs) << "\n";
  };
  if (tables) {
    os << "pieces=" << tablePiecesName(tables->pieces) << "\n";
    const char *names[3] = {"H0", "W1", "W2"};
    for (int k = 0; k < 3; ++k) {
      if (!tables->table[k])
        continue;
      const NNTable &t = *tables->table[k];
      writeTable(names[k], tables->label[k], t, tableCoverage(t));
    }
    os << "consumed_blocks=" << consumed << " ignored_blocks=" << ignored
       << "\n";
  } else if (w1Table && w1Table->table) {
    os << "pieces=" << tablePiecesName(w1Table->pieces) << "\n";
    writeTable("W1", w1Table->label, *w1Table->table, w1Table->coverage);
    os << "consumed_blocks=" << consumed << " ignored_blocks=" << ignored
       << "\n";
  } else if (!ordering.forceSet.empty()) {
    os << "tables=none (force_set " << ordering.forceSet << ")\n";
  } else {
    os << "tables=none (prescription " << ordering.prescription << ")\n";
  }
  if (!rows.empty())
    os << "tensor_mode=" << rows.front().tensorMode
       << " d_wave_probability=" << formatDouble(rows.front().dWaveProbability)
       << " reference_blocks=" << rows.front().referenceBlocks
       << " l2_reference_blocks="
       << (rows.front().referenceBlocks > 1 ? rows.front().referenceBlocks - 1
                                            : 0)
       << "\n";
  for (size_t k = 0; k < rows.size() && k < levels.size(); ++k) {
    const PerturbativeRow &r = rows[k];
    const PerturbativeLevel &lv = levels[k];
    os << "level h0_mev=" << formatDouble(r.h0Mev) << " shapes=" << r.shapes
       << " reference_rank=" << r.referenceRank << " total_rank=" << r.totalRank
       << " response_dimension=" << r.responseDimension << "\n";
    os << "  e_h0_mev=" << formatDouble(r.eH0Mev)
       << " e_w1_mev=" << formatDouble(r.eW1Mev)
       << " e_w2_mev=" << formatDouble(r.eW2Mev)
       << " delta_e_w1_mev=" << formatDouble(r.deltaW1Mev)
       << " delta_e_w2_mev=" << formatDouble(r.deltaW2Mev)
       << " e2_direct_mev=" << formatDouble(r.e2DirectMev)
       << " e2_iter_mev=" << formatDouble(r.e2IterMev) << "\n";
    os << "  matter_radius_fm=" << formatDouble(r.matterRadiusFm)
       << " delta_matter_radius_fm=" << formatDouble(r.deltaMatterRadiusFm);
    if (r.pointProtonRadiusFm)
      os << " point_proton_radius_fm=" << formatDouble(*r.pointProtonRadiusFm)
         << " delta_point_proton_radius_fm="
         << formatDouble(*r.deltaPointProtonRadiusFm);
    if (r.chargeRadiusFm)
      os << " charge_radius_fm=" << formatDouble(*r.chargeRadiusFm)
         << " delta_charge_radius_fm=" << formatDouble(*r.deltaChargeRadiusFm);
    os << "\n";
    os << "  has_w2=" << (r.hasW2 ? "true" : "false")
       << " w2_deferred_terms=" << r.w2DeferredTerms
       << " response_svm=" << r.responseSvm
       << " response_svm_kets=" << r.responseSvmKets << "\n";
    const size_t n = lv.sourceNames.size();
    os << "  e1_split:";
    if (n == 0)
      os << " none";
    for (size_t a = 0; a < n && a < lv.pt.e1Split.size(); ++a)
      os << " " << lv.sourceNames[a] << "=" << formatDouble(lv.pt.e1Split[a]);
    os << "\n";
    os << "  w2_direct_split:";
    if (lv.w2SourceNames.empty())
      os << " none";
    for (size_t a = 0; a < lv.w2SourceNames.size(); ++a)
      os << " " << lv.w2SourceNames[a] << "="
         << formatDouble(lv.w2DirectSplit[a]);
    os << "\n";
    os << "  e2_iter_split (rows a, cols b; T_ab = s_a^T x_b):\n";
    for (size_t a = 0; a < n; ++a) {
      os << "    " << lv.sourceNames[a] << ":";
      for (size_t b = 0; b < n; ++b)
        os << " " << formatDouble(lv.sourceSplit[a * n + b]);
      os << "\n";
    }
    os << "  diagnostics: reference_residual="
       << formatDouble(lv.referenceResidual)
       << " solve_residual=" << formatDouble(lv.solveResidual)
       << " min_gap=" << formatDouble(lv.minGap)
       << " certified_gap=" << formatDouble(lv.certifiedGap)
       << " insufficient_basis=" << (lv.pt.insufficientBasis ? "true" : "false")
       << "\n";
  }
}

int main(int argc, char **argv) {
  const std::vector<std::string> args(argv + 1, argv + argc);
  // Handle help before any parsing so no basis/solve attempt is required.
  if (args.empty()) {
    usage(std::cerr);
    return 2;
  }
  if (args[0] == "-h" || args[0] == "--help") {
    usage(std::cout);
    return 0;
  }
  std::string command = args[0];
  if (command == "--version" || command == "version") {
    std::cout << "gausscode " << codeVersion() << " (commit " << codeCommit()
              << ")\n";
    return 0;
  }
  if (command == "basis") {
    try {
      return runBasisCommand(args);
    } catch (const std::exception &e) {
      std::cerr << "gausscode basis: " << e.what() << "\n";
      return 2;
    }
  }
  if (command == "svm") {
    try {
      return runSvmCommand(args);
    } catch (const std::exception &e) {
      std::cerr << "gausscode svm: " << e.what() << "\n";
      return 2;
    }
  }
  Options opt;
  try {
    // Job mode: load FILE (or stdin) plus command-line overrides, then map
    // the job keys onto the same Options struct used by flag mode.
    if (command == "job") {
      JobFile job;
      const std::vector<std::string> tokens(args.begin() + 1, args.end());
      // Accept --format in job mode as well (it overrides the job key and
      // key=value overrides, matching CLI-over-job precedence).
      std::optional<OutputFormat> cliFormat;
      std::vector<std::string> jobTokens;
      for (size_t i = 0; i < tokens.size(); ++i) {
        const std::string &token = tokens[i];
        if (token == "--format") {
          if (i + 1 >= tokens.size())
            throw std::runtime_error("--format needs a value");
          cliFormat = parseOutputFormat(tokens[++i], "--format");
        } else if (token.rfind("--format=", 0) == 0) {
          cliFormat = parseOutputFormat(token.substr(9), "--format");
        } else if (token == "--help" || token == "-h") {
          usage(std::cout);
          return 0;
        } else if (token.rfind("--", 0) == 0) {
          throw std::runtime_error("unrecognized option '" + token + "'");
        } else {
          jobTokens.push_back(token);
        }
      }
      if (!job.loadCli(jobTokens))
        return 2;
      command = parseJob(job, opt);
      if (cliFormat)
        opt.format = *cliFormat;
    } else {
      // Flag mode: validate the system name before parsing its options.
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
  // A fixture path is the one mandatory input in both modes.
  if (!opt.basisPath) {
    std::cerr << "gausscode: --basis FILE is required (use the basis "
                 "subcommand to generate a fixture)\n";
    return 2;
  }
  try {
    using clock = std::chrono::steady_clock;
    const auto t0 = clock::now();
    // Load the replay fixture and check that it matches the requested system
    // before resolving option precedence: CLI/job overrides fixture defaults,
    // which override solver defaults.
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
    const bool perturbative = opt.inventoryPath.has_value();
    if (opt.twoMT && !perturbative)
      throw std::invalid_argument(
          "--two-mt/two_mt is only supported for A=3,4 perturbative "
          "explicit-sector runs");
    if (opt.iterateTensor && !perturbative)
      throw std::invalid_argument(
          "--iterate-tensor requires --inventory (perturbative runs)");
    if (opt.stopAt != PerturbationStop::W2 && !perturbative)
      throw std::invalid_argument(
          "--stop-at/stop_at is only supported for perturbative runs");
    if (opt.stopAt != PerturbationStop::W2 && opt.responseSvm)
      throw std::invalid_argument(
          "--stop-at H0|W1 cannot be combined with --response-svm/"
          "--response-candidates (response selection uses E2)");
    if (!perturbative && !opt.cliTermsW1.empty())
      throw std::invalid_argument(
          "--term-w1 requires --inventory (force-set perturbative runs)");
    if (perturbative && command != "deuteron" && command != "triton" &&
        command != "alpha" && command != "n-alpha" && command != "a6")
      throw std::invalid_argument(
          "perturbative runs support deuteron, triton, alpha, n-alpha and a6 "
          "(--inventory)");
    if (opt.responseSvm && !perturbative)
      throw std::invalid_argument(
          "--response-svm is only supported with --inventory "
          "(perturbative runs)");
    if ((opt.separablePair || fx.kernelForce.separablePair) && perturbative)
      throw std::invalid_argument(
          "--separable-pair is a direct-H0 option; PPI inventories define "
          "the separable H0 through --inventory");
    // Build the assembly force: fixture terms followed by --term/job terms
    // (all validated earlier); attach the optional momentum-space NN table.
    Interaction solveForce = fx.kernelForce;
    solveForce.terms.insert(solveForce.terms.end(), opt.cliTerms.begin(),
                            opt.cliTerms.end());
    if (opt.separablePair)
      solveForce.separablePair = *opt.separablePair;
    std::shared_ptr<const NNTable> nn;
    if (opt.nnTablePath) {
      if (perturbative)
        throw std::invalid_argument(
            "perturbative runs take their operator tables from --inventory; "
            "--nn-table is not used");
      nn = std::make_shared<NNTable>(readNNTable(*opt.nnTablePath));
      solveForce.nn = nn;
    }
    // Explicit sector selection (CLI overrides fixture): A=3,4 spin-local
    // orbital/spin-isospin sectors, and A=5,6 SU(4) cluster partners
    // (resolved J/parity/T labels; the SU(4) solve is unchanged).
    std::optional<Sector> sector = opt.sectorArg;
    if (!sector && fx.hasSector)
      sector = fx.sector;
    const bool clusterSectorMode =
        sector && (command == "n-alpha" || command == "a6");
    if (sector) {
      if (sector->particles != fx.particles)
        throw std::runtime_error(
            "sector particle count does not match fixture A");
      if (perturbative) {
        // Validated by the explicit-sector perturbation dispatch below
        // (A=5,6 explicit --sector is rejected there; R186).
      } else if (clusterSectorMode) {
        if (!isClusterSector(*sector))
          throw std::runtime_error(
              "sector is not an allowed A=5 [41] or A=6 [42] cluster "
              "partner");
        if (command == "n-alpha" && opt.channelArg) {
          const std::string need = sector->L == 0 ? "S" : "P";
          if (*opt.channelArg != "both" && *opt.channelArg != need)
            throw std::runtime_error(
                "channel conflicts with the sector orbital angular "
                "momentum");
        }
        if (command == "a6" && opt.channelArg)
          throw std::runtime_error(
              "a6 --channel D|SD conflicts with a fixture/--sector cluster "
              "label");
      } else {
        if (nn || !solveForce.terms.empty())
          throw std::runtime_error(
              "explicit sector solve supports the spin-local Gaussian force "
              "only");
        if (opt.eigen.solver == EigenSolver::Lanczos)
          throw std::runtime_error(
              "explicit sector solve uses dense diagonalization only");
      }
    }

    // Explicit A=3,4 sector solves use the separate L=1/L=2 basis from a
    // v6/v5 fixture when it is present (legacy v3/v4 fixtures carry the
    // sector basis in the primary block).
    const Basis *solveBasis = &fx.basis;
    if (!perturbative && !clusterSectorMode && sector) {
      if (sector->L == 1 && fx.hasL1Basis)
        solveBasis = &fx.l1Basis;
      else if (sector->L == 2 && fx.hasL2Basis)
        solveBasis = &fx.l2Basis;
    }

    // Build the CSV/record display label without changing the underlying
    // force kind: append sorted active body ranks (+2b, +3b, ...) and +nn.
    Interaction displayForce = fx.force;
    if (!perturbative) {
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
      if (solveForce.separablePair)
        displayForce.kind += "+sep";
      if (nn)
        displayForce.kind += "+nn";
    }

    // Memory preflight (plan sec. 4 P2): estimate and enforce the budget
    // before any large allocation. n-alpha and a6 also solve an alpha
    // reference basis; take the larger of the two estimates. For a6 the
    // trap-matched alpha widths appended by solveA6 are included in shapes.
    MemoryEstimate estimate;
    Basis responseCandidateBasis;
    Basis perturbativeBasis2;
    bool haveResponseCandidates = false;
    bool perturbativeStageB = false;
    if (perturbative) {
      perturbativeBasis2 = fx.hasL2Basis ? fx.l2Basis : fx.basis;
      perturbativeStageB = opt.iterateTensor;
      if ((fx.particles == 5 || fx.particles == 6) &&
          !opt.responseCandidatesPath.empty())
        throw std::runtime_error(
            "--response-candidates is not used with A=5,6 cluster "
            "perturbation (O30)");
      if (!opt.responseCandidatesPath.empty()) {
        const Fixture cf = readFixture(opt.responseCandidatesPath);
        if (cf.particles != fx.particles || cf.basis.dim != fx.basis.dim ||
            cf.basis.shapes < 1)
          throw std::runtime_error(
              "--response-candidates fixture does not match the sector");
        responseCandidateBasis = cf.hasL2Basis ? cf.l2Basis : cf.basis;
        haveResponseCandidates = true;
      }
      if (fx.kernelForce.kind == "spin-local" &&
          (fx.particles == 2 ||
           (sector && (fx.particles == 3 || fx.particles == 4)))) {
        const Basis estimateBasis2 =
            haveResponseCandidates
                ? concatBasis(perturbativeBasis2, responseCandidateBasis)
                : perturbativeBasis2;
        estimate = estimatePerturbativeMemory(
            fx.particles, fx.basis, estimateBasis2, solveForce,
            fx.particles == 2 ? 0 : sector->twoS,
            fx.particles == 2 ? 2 : sector->twoT, perturbativeStageB);
      } else {
        Interaction estimateForce = solveForce;
        estimateForce.terms.clear();
        estimate = estimateMemory(fx.particles, fx.basis, estimateForce);
      }
    } else if (command == "n-alpha" || command == "a6") {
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
      estimate = estimateMemory(fx.particles, *solveBasis, solveForce);
    }
    // Convert the GiB option to bytes: negative means default (75% of RAM),
    // exactly zero disables the cap, positive is an explicit budget.
    const std::size_t limit =
        opt.maxMemoryGb < 0.0
            ? defaultMemoryLimitBytes()
            : (opt.maxMemoryGb == 0.0
                   ? 0
                   : static_cast<std::size_t>(opt.maxMemoryGb * 1024.0 *
                                              1024.0 * 1024.0));
    enforceMemoryBudget(estimate, limit);

    // Dispatch by system. Lanczos statistics are collected only for the
    // iterative path; dense solves leave infoPtr null.
    SolveTimings timings;
    EigensolveInfo info;
    EigensolveInfo *infoPtr =
        opt.eigen.solver == EigenSolver::Lanczos ? &info : nullptr;
    SolveResult result;
    std::optional<OrderingSummary> ordering;
    std::optional<std::string> inventoryManifest, inventoryTablesHash;
    std::vector<std::string> responseSvmStatus, responseSvmKets,
        responseSvmCandidates, responseShapeStatus, responseShapeSelected,
        responseShapeCandidates;
    std::vector<PerturbativeRow> ptRows;
    std::vector<PerturbativeLevel> ptLevels;
    std::shared_ptr<const TablePotentialSet> tableSet;
    std::shared_ptr<const TableW1Source> w1TableSource;
    std::string tableConsumed = "none", tableIgnored = "none";
    bool forceSetMode = false;
    std::string forceSetParameterSet;
    std::string pairH0Record = "none", pairW1Record = "none";
    if (perturbative) {
      const bool clusterPt = fx.particles == 5 || fx.particles == 6;
      if (!clusterPt && fx.particles != 2 && fx.particles != 3 &&
          fx.particles != 4)
        throw std::invalid_argument(
            "perturbative runs support A=2..6 explicit/channel/cluster "
            "sectors");
      if (opt.twoMT) {
        if (fx.particles != 3 && fx.particles != 4)
          throw std::invalid_argument(
              "--two-mt/two_mt is only supported for A=3,4 explicit "
              "perturbative runs");
        if (perturbativeStageB)
          throw std::invalid_argument(
              "two_mt supports the Stage A explicit path only");
      }
      if (clusterPt && opt.sectorArg)
        throw std::invalid_argument(
            "perturbative A=5,6 cluster runs do not take --sector/sector "
            "(use --channel S|P|SD; a fixture sector line stays SU(4) "
            "metadata only)");
      int ptOrbitalL = 0;
      std::string clusterChannel;
      if (clusterPt) {
        if (fx.kernelForce.kind != "spin-local")
          throw std::invalid_argument(
              "A=5,6 perturbative runs require a spin-local basis fixture");
        if (fx.particles == 5) {
          const std::string ch = opt.channelArg ? *opt.channelArg : "S";
          if (ch == "S") {
            ptOrbitalL = 0;
          } else if (ch == "P") {
            ptOrbitalL = 1;
          } else if (ch == "SD") {
            clusterChannel = "SD";
          } else if (ch == "D") {
            throw std::invalid_argument(
                "A=5 cluster perturbative L=2 support uses --channel SD "
                "(coupled L=0/L=2 response); --channel D is the dense solver "
                "without --inventory");
          } else {
            throw std::invalid_argument(
                "A=5 cluster perturbative runs use --channel S, P or SD");
          }
        } else if (opt.channelArg) {
          if (*opt.channelArg == "SD")
            clusterChannel = "SD";
          else if (*opt.channelArg == "D")
            throw std::invalid_argument(
                "A=6 cluster perturbative L=2 support uses --channel SD "
                "(coupled L=0/L=2 response); --channel D is the dense solver "
                "without --inventory");
          else
            throw std::invalid_argument(
                "A=6 cluster perturbative runs use default L=0 or --channel "
                "SD");
        }
        if (perturbativeStageB) {
          if (clusterChannel.empty())
            clusterChannel = "SD";
          if (clusterChannel != "SD")
            throw std::invalid_argument(
                "A=5,6 cluster Stage B requires --channel SD");
        }
        if (fx.particles == 5 && ptOrbitalL == 1 && fx.hasSector &&
            fx.sector.L > 0) {
          // The cluster sector line is SU(4) metadata; --channel controls
          // the spin-local A=5 S/P reference.
        }
      } else if (fx.particles == 2) {
        if (sector)
          throw std::invalid_argument(
              "deuteron perturbative runs use the channel-resolved A=2 path "
              "and do not take --sector");
        if (perturbativeStageB)
          throw std::invalid_argument(
              "--iterate-tensor is not supported for A=2 (no L=2 Stage B)");
        if (opt.responseSvm || !opt.responseCandidatesPath.empty())
          throw std::invalid_argument(
              "response SVM is not supported for the A=2 channel path");
      } else {
        if (!sector)
          throw std::invalid_argument(
              "perturbative runs require an explicit L=0 sector (--sector "
              "L,twoS,twoJ,twoT,parity or fixture sector)");
        if (sector->L != 0)
          throw std::invalid_argument(
              "perturbative runs use the L=0 reference sector (--sector)");
      }
      if (lev != 1)
        throw std::invalid_argument(
            "perturbative runs compute the ground-state level only (levels "
            "must be 1)");
      if (!clusterPt && fx.kernelForce.kind != "spin-local")
        throw std::invalid_argument(
            "perturbative runs require a spin-local basis fixture");
      if (opt.eigen.solver == EigenSolver::Lanczos)
        throw std::invalid_argument(
            "perturbative runs use the perturbation driver, not the Lanczos "
            "eigensolver");
      InventoryReadOptions invOptions;
      invOptions.forceSet = opt.forceSet;
      invOptions.noW1ThreeNf = opt.noW1ThreeNf;
      invOptions.noW1FourNf = opt.noW1FourNf;
      invOptions.nnTableW1Path = opt.nnTableW1Path;
      if (!opt.cliTerms.empty())
        invOptions.h0ManyBodyTerms = opt.cliTerms;
      if (!opt.cliTermsW1.empty())
        invOptions.w1ManyBodyTerms = opt.cliTermsW1;
      const OperatorInventory inventory =
          readOperatorInventory(*opt.inventoryPath, invOptions);
      forceSetMode = inventory.forceSet.has_value();
      if (fx.particles == 2 && !forceSetMode)
        throw std::invalid_argument(
            "deuteron perturbative runs require a force_set inventory "
            "(Set 0/1/2 channel path)");
      if (forceSetMode) {
        forceSetParameterSet = inventory.parameterSet;
        pairH0Record = pairForceRecord(inventory, InventoryPlacement::H0);
        pairW1Record = pairForceRecord(inventory, InventoryPlacement::W1);
        if (*inventory.forceSet == ForceSetId::Set1) {
          auto w1Source = std::make_shared<TableW1Source>(
              tableW1SourceFromInventory(inventory));
          const bool l0Only =
              fx.particles == 2 || ((fx.particles == 5 || fx.particles == 6) &&
                                    clusterChannel.empty() &&
                                    !(fx.particles == 5 && ptOrbitalL == 1));
          const TableCoverage cov = l0Only ? tableCoverage(*w1Source->table, 1)
                                           : tableCoverage(*w1Source->table, 0);
          w1Source->coverage = cov;
          tableConsumed = cov.consumedText();
          tableIgnored = cov.ignoredText();
          w1TableSource = w1Source;
        }
      }
      if (perturbativeStageB && forceSetMode)
        throw std::invalid_argument(
            "--iterate-tensor (Stage B) is not supported with force-set "
            "inventories (legacy table-driven only)");
      if (perturbativeStageB &&
          inventory.prescription != OrderingPrescription::TableDriven)
        throw std::runtime_error("Stage B (--iterate-tensor) requires a "
                                 "table-driven inventory");
      ordering = orderingSummary(inventory);
      inventoryManifest = inventoryTableManifest(inventory);
      inventoryTablesHash = inventoryTableHash(inventory);
      if (inventory.prescription == OrderingPrescription::TableDriven) {
        // P6d-2: validate the designated set and report partial-wave
        // coverage (ignored non-zero blocks warn; strict mode fails).
        tableSet = std::make_shared<TablePotentialSet>(
            tablePotentialSetFromInventory(inventory));
        std::vector<std::string> consumed, ignored;
        auto addUnique = [](std::vector<std::string> &v, const std::string &s) {
          if (std::find(v.begin(), v.end(), s) == v.end())
            v.push_back(s);
        };
        for (int k = 0; k < 3; ++k) {
          if (!tableSet->table[k])
            continue;
          const NNTable &t = *tableSet->table[k];
          const TableCoverage cov = tableCoverage(t);
          double ignoredMax = 0.0;
          std::string ignoredNames;
          for (const TableBlockInfo &b : cov.blocks) {
            const bool clusterCoupledL2 = clusterPt && !clusterChannel.empty();
            const bool clusterL0Only = clusterPt && !clusterCoupledL2 &&
                                       !(fx.particles == 5 && ptOrbitalL == 1);
            const bool clusterConsumed =
                clusterPt &&
                (clusterCoupledL2
                     ? b.consumed
                     : (clusterL0Only ? (b.name == "1S0" || b.name == "3S1")
                                      : b.consumed));
            const bool taken = clusterPt ? clusterConsumed : b.consumed;
            if (taken) {
              addUnique(consumed, b.name);
            } else {
              addUnique(ignored, b.name);
              if (b.maxAbs > 0.0) {
                if (!ignoredNames.empty())
                  ignoredNames += ",";
                ignoredNames += b.name + "(max=" + formatDouble(b.maxAbs) + ")";
                ignoredMax = std::max(ignoredMax, b.maxAbs);
              }
            }
          }
          if (ignoredMax > 0.0) {
            const std::string label =
                tableSet->label[k].empty()
                    ? (k == 0
                           ? std::string("H0")
                           : (k == 1 ? std::string("W1") : std::string("W2")))
                    : tableSet->label[k];
            const std::string msg =
                "NN table '" + label +
                "' has non-zero ignored blocks: " + ignoredNames;
            if (opt.requireCoverage)
              throw std::runtime_error("coverage check failed: " + msg +
                                       " (nn_require_coverage=yes)");
            std::cerr << "gausscode: warning: " << msg << "\n";
          }
        }
        auto joinList = [](const std::vector<std::string> &v) {
          if (v.empty())
            return std::string("none");
          std::string s = v.front();
          for (size_t i = 1; i < v.size(); ++i)
            s += "," + v[i];
          return s;
        };
        tableConsumed = joinList(consumed);
        tableIgnored = joinList(ignored);
      }
      if (inventory.forceSet) {
        // New force-set inventories are authoritative for the H0 pair force
        // and many-body terms (Set 0/1 map NNCommon to the common separable
        // H0 force, Set 2 supplies the H0 SeparablePair). The fixture
        // supplies the zero-strength spin-local basis scale.
        Interaction basisForce = makeInteraction(
            "spin-local", fx.kernelForce.rangeFm, 0.0, 0.0, true, true, true);
        basisForce.terms.clear();
        for (const InventoryTerm &term : inventory.terms) {
          if (!isIterated(term))
            continue;
          if (term.kind == InventoryKind::Scalar3NF)
            basisForce.terms.push_back({3, term.kappaFm2, term.strength});
          else if (term.kind == InventoryKind::Model4NF)
            basisForce.terms.push_back({4, term.kappaFm2, term.strength});
        }
        solveForce = basisForce;
      } else if (inventory.prescription == OrderingPrescription::PPIInspired ||
                 inventory.prescription == OrderingPrescription::TableDriven) {
        // The PPI-inspired and table-driven H0 NN forces come from the
        // inventory (separable terms / designated tables); the fixture
        // supplies only the basis scale R (X/R widths) and any explicit
        // many-body force terms.
        Interaction basisForce = makeInteraction(
            "spin-local", fx.kernelForce.rangeFm, 0.0, 0.0, true, true, true);
        basisForce.terms = solveForce.terms;
        solveForce = basisForce;
      }
      displayForce = fx.force;
      displayForce.kind = forceSetMode
                              ? "perturbative:set" + ordering->forceSet
                              : "perturbative:" + ordering->prescription;
      const auto ptStart = clock::now();
      const std::string ptSectorText =
          fx.particles == 2
              ? std::string("A=2 channels")
              : (clusterPt ? (fx.particles == 5
                                  ? (clusterChannel.empty()
                                         ? (ptOrbitalL == 0 ? "A=5 cluster S"
                                                            : "A=5 cluster P")
                                         : "A=5 cluster " + clusterChannel)
                                  : (clusterChannel.empty()
                                         ? "A=6 cluster L=0"
                                         : "A=6 cluster " + clusterChannel))
                           : sectorLabel(*sector));
      for (double trap : traps) {
        struct ChannelCase {
          int twoS;
          int twoT;
          std::string label;
        };
        std::vector<ChannelCase> cases;
        if (fx.particles == 2) {
          cases = {{0, 2, "1S0"}, {2, 0, "3S1"}};
        } else {
          cases = {{clusterPt ? 0 : sector->twoS, clusterPt ? 0 : sector->twoT,
                    ptSectorText}};
        }
        for (const ChannelCase &cc : cases) {
          PerturbativeSectorSpec spec;
          spec.particles = fx.particles;
          spec.basis0 = fx.basis;
          spec.basis2 = perturbativeBasis2;
          spec.force = solveForce;
          spec.twoS = cc.twoS;
          spec.twoT = cc.twoT;
          spec.orbitalL = clusterPt ? ptOrbitalL : 0;
          spec.clusterChannel = clusterChannel;
          spec.clusterComponent = 0;
          spec.twoMT = opt.twoMT;
          spec.stop = opt.stopAt;
          spec.h0Mev = trap;
          spec.overlapTolerance = cut;
          spec.physConst = opt.physConst;
          spec.ptOptions = opt.ptOptions;
          spec.ptOptions.overlapTolerance = cut;
          PerturbativeSectorSpec enriched =
              sectorSpecFromInventory(inventory, spec);
          enriched.iterateTensor = perturbativeStageB;
          PerturbativeSystem system = buildPerturbativeSystem(enriched);
          PerturbativeLevel lv;
          PerturbativeRow row;
          if (haveResponseCandidates) {
            ResponseShapeSvmOptions sopt;
            const ResponseShapeSvmResult sres =
                selectResponseShapes(enriched, responseCandidateBasis, sopt);
            system = sres.system;
            lv = sres.level;
            const ResponseSvmResult &sel = sres.ketSelection;
            if (sel.responseKets == 0 && lv.pt.insufficientBasis)
              throw std::runtime_error(
                  "response SVM selected no response kets while the source is "
                  "not symmetry zero (h0=" +
                  formatDouble(trap) + ")");
            row.responseSvm = svmStatusName(sel.status);
            row.responseSvmKets = sel.responseKets;
            const std::string tag = formatDouble(trap) + ":";
            responseSvmStatus.push_back(tag + svmStatusName(sel.status));
            responseSvmKets.push_back(tag + std::to_string(sel.responseKets));
            responseSvmCandidates.push_back(
                tag + std::to_string(sel.fullResponseKets));
            responseShapeStatus.push_back(tag + svmStatusName(sres.status));
            responseShapeSelected.push_back(
                tag + std::to_string(sres.selected.size()));
            responseShapeCandidates.push_back(
                tag + std::to_string(responseCandidateBasis.shapes));
          } else if (opt.responseSvm) {
            ResponseSvmOptions ropt;
            const ResponseSvmResult sel = selectResponseSvm(system, ropt);
            lv = solvePerturbativeSystemWithResponse(system, sel.response,
                                                     sel.responseKets);
            if (sel.responseKets == 0 && lv.pt.insufficientBasis)
              throw std::runtime_error(
                  "response SVM selected no response kets while the source is "
                  "not symmetry zero (h0=" +
                  formatDouble(trap) + ")");
            row.responseSvm = svmStatusName(sel.status);
            row.responseSvmKets = sel.responseKets;
            const std::string tag = formatDouble(trap) + ":";
            responseSvmStatus.push_back(tag + svmStatusName(sel.status));
            responseSvmKets.push_back(tag + std::to_string(sel.responseKets));
            responseSvmCandidates.push_back(
                tag + std::to_string(sel.fullResponseKets));
          } else {
            lv = solvePerturbativeSystem(system);
          }
          row.system = command;
          row.channel = cc.label;
          row.h0Mev = trap;
          row.index = 0;
          row.shapes = fx.basis.shapes;
          row.referenceRank = system.referenceStates.rank;
          row.totalRank = system.space.dim;
          row.responseDimension = lv.responseDimension;
          row.e0Mev = lv.e0;
          row.e1Mev = lv.e1;
          row.e2DirectMev = lv.e2Direct;
          row.e2IterMev = lv.e2Iter;
          row.e2Mev = lv.e2;
          row.cumulativeMev = lv.cumulative;
          row.matterRadiusFm = lv.matterRadius.r;
          row.deltaMatterRadiusFm = lv.matterRadius.delta;
          if (lv.pointProtonRadius) {
            row.pointProtonRadiusFm = lv.pointProtonRadius->r;
            row.deltaPointProtonRadiusFm = lv.pointProtonRadius->delta;
          }
          if (lv.chargeRadius) {
            row.chargeRadiusFm = lv.chargeRadius->r;
            row.deltaChargeRadiusFm = lv.chargeRadius->delta;
          }
          row.hasW2 = lv.hasW2;
          row.w2DeferredTerms = lv.w2DeferredTerms;
          row.prescription = ordering->prescription;
          row.fourNf = ordering->fourNf;
          row.iteration = ordering->iteration;
          if (forceSetMode) {
            row.forceSet = ordering->forceSet;
            row.h0Model = ordering->h0Model;
            row.parameterSet = inventory.parameterSet;
            row.threeNf = ordering->threeNf;
            row.pairH0 = pairForceRecord(inventory, InventoryPlacement::H0);
            row.pairW1 = pairForceRecord(inventory, InventoryPlacement::W1);
          }
          row.eH0Mev = lv.e0;
          row.eW1Mev = lv.e0 + lv.e1;
          row.eW2Mev = lv.cumulative;
          row.deltaW1Mev = lv.e1;
          row.deltaW2Mev = lv.e2;
          row.dWaveProbability = lv.dWaveProbability;
          row.tensorMode = system.tensorMode;
          row.pieces =
              tableSet ? tablePiecesName(tableSet->pieces)
                       : (w1TableSource ? tablePiecesName(w1TableSource->pieces)
                                        : "");
          row.h0TableSha256 =
              tableSet && tableSet->table[0] ? tableSet->table[0]->sha256 : "";
          if (tableSet) {
            row.w1TableSha256 =
                tableSet->table[1] ? tableSet->table[1]->sha256 : "";
            row.w2TableSha256 =
                tableSet->table[2] ? tableSet->table[2]->sha256 : "";
          } else if (w1TableSource && w1TableSource->table) {
            row.w1TableSha256 = w1TableSource->table->sha256.empty()
                                    ? tableContentDigest(*w1TableSource->table)
                                    : w1TableSource->table->sha256;
          }
          row.consumedBlocks =
              (tableSet || w1TableSource) ? tableConsumed : "none";
          row.ignoredBlocks =
              (tableSet || w1TableSource) ? tableIgnored : "none";
          row.referenceBlocks = lv.referenceBlocks;
          ptRows.push_back(std::move(row));
          ptLevels.push_back(lv);
        }
      }
      if (opt.ptReportPath) {
        std::ofstream rep(*opt.ptReportPath);
        if (!rep)
          throw std::runtime_error("cannot write " + *opt.ptReportPath);
        writePerturbativeReport(rep, command, ptSectorText, *opt.basisPath,
                                fx.basisHash, *opt.inventoryPath, inventory,
                                *ordering, tableSet, w1TableSource,
                                tableConsumed, tableIgnored, ptRows, ptLevels);
      }
      timings.solveMs =
          std::chrono::duration<double, std::milli>(clock::now() - ptStart)
              .count();
    } else if (clusterSectorMode) {
      if (command == "n-alpha") {
        const std::string name = sector->L == 0 ? "S" : "P";
        result = solveNalpha(traps, solveForce, fx.basis, fx.alphaBasis, lev,
                             cut, name, &timings, nullptr, opt.eigen, infoPtr,
                             opt.physConst);
      } else {
        result = solveA6(traps, solveForce, fx.basis, fx.alphaBasis, lev, cut,
                         &timings, nullptr, opt.eigen, infoPtr, opt.physConst);
      }
      // The SU(4) matrices are J- and M-independent: the sector validates
      // the cluster partner and labels the rows.
      for (LevelRow &row : result.levels)
        row.channel = sectorLabel(*sector);
    } else if (sector) {
      result = solveExplicitSector(fx.particles, *solveBasis, solveForce, traps,
                                   lev, cut, *sector, &timings, opt.physConst);
    } else if (command == "n-alpha" || command == "a6") {
      const std::string channel =
          opt.channelArg ? *opt.channelArg : (command == "n-alpha" ? "S" : "");
      if (command == "a6" && opt.channelArg && channel != "D" &&
          channel != "SD")
        throw std::runtime_error("a6 --channel expects D or SD");
      if (channel == "D" || channel == "SD") {
        if (solveForce.kind != "spin-local")
          throw std::runtime_error(
              "cluster D/SD channels require a spin-local fixture");
        if (sector)
          throw std::runtime_error(
              "--channel D|SD cannot be combined with --sector");
        const Basis &l2 = fx.hasL2Basis ? fx.l2Basis : fx.basis;
        result = solveClusterOrbital(
            fx.particles, traps, solveForce, fx.basis, l2, fx.alphaBasis, lev,
            cut, channel, &timings, nullptr, opt.eigen, infoPtr, opt.physConst);
      } else if (command == "n-alpha") {
        const std::string ch = opt.channelArg ? *opt.channelArg : fx.channel;
        result = solveNalpha(traps, solveForce, fx.basis, fx.alphaBasis, lev,
                             cut, ch, &timings, nullptr, opt.eigen, infoPtr,
                             opt.physConst);
      } else {
        result = solveA6(traps, solveForce, fx.basis, fx.alphaBasis, lev, cut,
                         &timings, nullptr, opt.eigen, infoPtr, opt.physConst);
      }
    } else {
      result = solveNucleus(fx.particles, traps, solveForce, fx.basis, lev, cut,
                            fx.channel, fx.diagonalFloor, nullptr, &timings,
                            nullptr, opt.eigen, infoPtr, opt.physConst);
    }
    // CSV goes to stdout unless --csv PATH was given (binary mode keeps the
    // CRLF line endings emitted by writeLevels/writePerturbativeLevels).
    // --format table writes the human-readable table to stdout instead; with
    // --csv PATH the file still receives CSV (O47).
    const auto t2 = clock::now();
    std::ofstream file;
    if (opt.csvPath) {
      file.open(*opt.csvPath, std::ios::binary);
      if (!file)
        throw std::runtime_error("cannot write " + *opt.csvPath);
      if (perturbative)
        writePerturbativeLevels(file, ptRows);
      else
        writeLevels(file, result.levels, displayForce);
    }
    if (opt.format == OutputFormat::Table) {
      if (perturbative)
        writePerturbativeTable(std::cout, ptRows);
      else
        writeLevelTable(std::cout, result.levels, displayForce);
    } else if (!opt.csvPath) {
      if (perturbative)
        writePerturbativeLevels(std::cout, ptRows);
      else
        writeLevels(std::cout, result.levels, displayForce);
    }
    const auto t3 = clock::now();
    // Run record (plan sec. 2): force and basis hashes, trap grid, solver,
    // requested roots, overlap tolerance, constants, job source, memory
    // limit and status.
    std::ostringstream record;
    record << "record: basis_sha256=" << sha256File(*opt.basisPath)
           << " basis_hash=" << (fx.basisHash.empty() ? "-" : fx.basisHash);
    // Force provenance hash covers the resolved solveForce parameters and
    // every many-body term so any change is recorded.
    std::string forceText =
        "kind=" + solveForce.kind +
        ";range=" + formatDouble(solveForce.rangeFm) +
        ";strength=" + formatDouble(solveForce.strengthMev) +
        ";spin=" + formatDouble(solveForce.spinMev);
    if (solveForce.separablePair) {
      const SeparablePairForce &sp = *solveForce.separablePair;
      forceText += ";separable_pair=" + formatDouble(sp.singletMev) + ":" +
                   formatDouble(sp.singletRangeFm) + ":" +
                   formatDouble(sp.tripletMev) + ":" +
                   formatDouble(sp.tripletRangeFm);
    }
    for (const ForceTerm &t : solveForce.terms)
      forceText += ";term=" + std::to_string(t.bodyRank) + ":" +
                   formatDouble(t.kappa) + ":" + formatDouble(t.strengthMev);
    // Record format: one line `record: ...` with basis/force hashes, traps,
    // solver settings, limits, NN provenance, constants, job source, status.
    record << " force_sha256=" << sha256Hex(forceText)
           << " force=" << displayForce.kind << " traps=";
    for (size_t k = 0; k < traps.size(); ++k) {
      if (k > 0)
        record << ',';
      record << formatDouble(traps[k]);
    }
    record << " levels=" << lev;
    if (sector)
      record << " sector=" << sector->L << ',' << sector->twoS << ','
             << sector->twoJ << ',' << sector->twoT << ',' << sector->parity;
    if (!fx.generator.empty())
      record << " generator=" << fx.generator
             << " generator_family=" << fx.generatorFamily
             << " generator_seed=" << fx.generatorSeed
             << " generator_requested=" << fx.generatorRequested;
    record << " overlap_tolerance=" << formatDouble(cut)
           << " diagonal_floor=" << formatDouble(fx.diagonalFloor);
    if (perturbative) {
      record << " mode=perturbative inventory_sha256="
             << sha256File(*opt.inventoryPath)
             << " inventory_tables=" << *inventoryManifest
             << " inventory_tables_sha256=" << *inventoryTablesHash
             << " stop_at=" << perturbationStopName(opt.stopAt);
      if (opt.twoMT)
        record << " two_mt=" << *opt.twoMT;
      if (forceSetMode) {
        record << " force_set=" << ordering->forceSet
               << " h0_model=" << ordering->h0Model
               << " parameter_set=" << forceSetParameterSet
               << " iterated=" << ordering->iterated << " w1=" << ordering->w1
               << " w2=" << ordering->w2 << " three_nf=" << ordering->threeNf
               << " four_nf=" << ordering->fourNf << " pair_h0=" << pairH0Record
               << " pair_w1=" << pairW1Record
               << " iteration=" << ordering->iteration
               << " ordering=" << ordering->compact();
      } else {
        record << " prescription=" << ordering->prescription
               << " iterated=" << ordering->iterated << " w1=" << ordering->w1
               << " w2=" << ordering->w2 << " 4nf=" << ordering->fourNf
               << " iteration=" << ordering->iteration
               << " ordering=" << ordering->compact();
      }
      record << " pt_solver="
             << (opt.ptOptions.solver == PerturbationSolver::ConjugateGradient
                     ? "cg"
                     : "dense")
             << " pt_cg_tol=" << formatDouble(opt.ptOptions.cgTolerance)
             << " pt_cg_max_iterations=" << opt.ptOptions.cgMaxIterations
             << " response_svm=" << (opt.responseSvm ? "on" : "off");
      if (opt.responseSvm) {
        auto join = [](const std::vector<std::string> &items) {
          std::string out;
          for (size_t k = 0; k < items.size(); ++k) {
            if (k)
              out += ",";
            out += items[k];
          }
          return out;
        };
        record << " response_svm_status=" << join(responseSvmStatus)
               << " response_svm_kets=" << join(responseSvmKets)
               << " response_svm_candidates=" << join(responseSvmCandidates);
        if (!responseShapeStatus.empty())
          record << " response_shapes_status=" << join(responseShapeStatus)
                 << " response_shapes_selected=" << join(responseShapeSelected)
                 << " response_shapes_candidates="
                 << join(responseShapeCandidates);
      }
      if (tableSet) {
        auto shaOrDash = [](const std::shared_ptr<const NNTable> &t) {
          return t && !t->sha256.empty() ? t->sha256 : std::string("-");
        };
        auto paramOrDash = [](const std::shared_ptr<const NNTable> &t) {
          return t && !t->parametersSha256.empty() ? t->parametersSha256
                                                   : std::string("-");
        };
        record << " pieces=" << tablePiecesName(tableSet->pieces)
               << " tensor_mode="
               << (ptRows.empty() ? "none" : ptRows.front().tensorMode)
               << " d_wave_probability="
               << formatDouble(ptRows.empty() ? 0.0
                                              : ptRows.front().dWaveProbability)
               << " nn_tables=h0:" << shaOrDash(tableSet->table[0])
               << ",w1:" << shaOrDash(tableSet->table[1])
               << ",w2:" << shaOrDash(tableSet->table[2])
               << " nn_parameters=h0:" << paramOrDash(tableSet->table[0])
               << ",w1:" << paramOrDash(tableSet->table[1])
               << ",w2:" << paramOrDash(tableSet->table[2])
               << " consumed_blocks=" << tableConsumed
               << " ignored_blocks=" << tableIgnored << " reference_blocks="
               << (ptRows.empty() ? 1 : ptRows.front().referenceBlocks);
        if (perturbativeStageB || fx.hasL2Basis)
          record << " l2_shapes=" << perturbativeBasis2.shapes
                 << " l2_reference_blocks="
                 << (ptRows.empty() ? 0 : ptRows.front().referenceBlocks - 1);
        if (fx.hasL1Basis)
          record << " l1_shapes=" << fx.l1Basis.shapes;
      } else if (w1TableSource) {
        auto tableSha = [](const std::shared_ptr<const NNTable> &t) {
          if (!t)
            return std::string("-");
          return t->sha256.empty() ? tableContentDigest(*t) : t->sha256;
        };
        record << " pieces=" << tablePiecesName(w1TableSource->pieces)
               << " tensor_mode="
               << (ptRows.empty() ? "none" : ptRows.front().tensorMode)
               << " d_wave_probability="
               << formatDouble(ptRows.empty() ? 0.0
                                              : ptRows.front().dWaveProbability)
               << " nn_tables=w1:" << tableSha(w1TableSource->table)
               << " w1_table_sha256=" << tableSha(w1TableSource->table)
               << " h0_table_sha256="
               << " consumed_blocks=" << tableConsumed
               << " ignored_blocks=" << tableIgnored << " reference_blocks="
               << (ptRows.empty() ? 1 : ptRows.front().referenceBlocks);
        if (perturbativeStageB || fx.hasL2Basis)
          record << " l2_shapes=" << perturbativeBasis2.shapes
                 << " l2_reference_blocks="
                 << (ptRows.empty() ? 0 : ptRows.front().referenceBlocks - 1);
        if (fx.hasL1Basis)
          record << " l1_shapes=" << fx.l1Basis.shapes;
      }
    } else {
      record << " solver="
             << (opt.eigen.solver == EigenSolver::Lanczos ? "lanczos" : "dense")
             << " lanczos_tol=" << formatDouble(opt.eigen.tolerance)
             << " lanczos_restarts=" << opt.eigen.maxRestarts;
    }
    record << " memory_limit_mb=" << formatDouble(limit / (1024.0 * 1024.0))
           << " nn_table_sha256=" << (nn ? nn->sha256 : "-")
           << " nn_preset=" << (nn && !nn->preset.empty() ? nn->preset : "-")
           << " physconst=";
    opt.physConst.dump(record);
    record << " job=" << opt.jobSource << " status=ok"
           << " code_version=" << codeVersion()
           << " code_commit=" << codeCommit();
    // Write the record only after a successful solve; the catch block writes
    // a minimal status=error record instead.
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
    // Best-effort error record plus a diagnostic on stderr; exit code 2 marks
    // usage/input/runtime failures for scripts and CTest.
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
