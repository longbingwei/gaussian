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

#include "gausscode/BasisCli.h"
#include "gausscode/BasisGen.h"
#include "gausscode/Cli.h"
#include "gausscode/Cluster.h"
#include "gausscode/GausscodeInternal.h"
#include "gausscode/GausscodeMain.h"
#include "gausscode/FixtureIo.h"
#include "gausscode/JobSchema.h"
#include "gausscode/SvmCli.h"
#include "gausscode/Csv.h"
#include "gausscode/Fixture.h"
#include "gausscode/Hash.h"
#include "gausscode/JobFile.h"
#include "gausscode/Memory.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Solver.h"
#include "gausscode/TableOutput.h"
#include "gausscode/Version.h"
#include "gausscode/extended/TableForce.h"

using namespace gausscode;

namespace {

// Help text shared by --help and missing-argument diagnostics.
void usage(std::ostream &os, const std::string &program = "gausscode") {
  std::ostringstream out;
  out << "usage: gausscode <deuteron|triton|alpha|n-alpha|a6> --basis FILE\n"
         "                 [--omega0 MW ...] [--levels N]\n"
         "                 [--channel S|P|both|D|SD] (D/SD: n-alpha/a6 dense\n"
         "                 cluster L=2 / coupled S-D orbital solve)\n"
         "                 [--overlap-tolerance T] [--sector L,twoS,twoJ,"
         "twoT,parity\n"
         "                 or L=0,S=1/2,J=1/2,T=1/2,parity=+] [--two-mt M] "
         "[--term b,kappa,g]...\n"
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
         "                 [--range FM] [--strength MEV] [--spin-strength "
         "MEV]\n"
         "                 [--alpha-shapes N] [--core-shapes N] "
         "[--relative-widths N]\n"
         "                 [--traps MW ...] [--levels N] "
         "[--overlap-tolerance T]\n"
         "                 [--add-shapes FILE [--add-directions FILE]]\n"
         "                 [--orbital-l 0|1|2] "
         "[--sector L,twoS,twoJ,twoT,parity or named]\n"
         "       gausscode basis import <system> --out FILE --widths FILE\n"
         "                 [--directions FILE] [--alpha-widths FILE]\n"
         "                 [--l2-widths FILE --l2-directions FILE] (v5)\n"
         "                 [--l1-widths FILE --l1-directions FILE] (v6)\n"
         "                 [--kind ...] [--sector L,twoS,twoJ,twoT,parity or "
         "named]\n"
         "       gausscode svm <deuteron|triton|alpha|n-alpha|a6> --basis "
         "FILE\n"
         "                 --out FILE\n"
         "                 [--shapes N] [--batch B] [--seed N] [--tolerance "
         "T]\n"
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
  std::string text = out.str();
  const std::string needle = "gausscode";
  size_t pos = 0;
  while ((pos = text.find(needle, pos)) != std::string::npos) {
    text.replace(pos, needle.size(), program);
    pos += program.size();
  }
  os << text;
}

// Parse command-specific flags (args[0] is the system command). `value`
// consumes the next argument and reports a missing value uniformly.
void parseFlags(const std::string &command,
                const std::vector<std::string> &args, Options &opt,
                const std::string &program) {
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
      usage(std::cout, program);
      std::exit(0);
    } else {
      // Reject force/shape flags that belong to the legacy Python front-end;
      // native basis generation is the separate `basis` subcommand.
      std::cerr << program << ": unrecognized or unsupported option '" << a
                << "' (pass --basis FILE or run the basis subcommand to "
                   "generate one)\n";
      std::exit(2);
    }
  }
}

// Convert a loaded job into Options and return its system name. Native and
// constant keys are accepted; legacy Python-only keys warn (not used) and
// unknown keys warn without failing so job provenance is preserved.
std::string parseJob(const JobFile &job, Options &opt,
                     const std::string &program) {
  // Per-front-end cgv1 policy: native/constant keys are accepted, legacy
  // Python-only keys warn as unused, everything else warns as unknown while
  // preserving provenance. Shared key metadata lives in JobSchema.
  for (const auto &kv : job.all()) {
    const std::string &key = kv.first;
    if (isCgv1NativeJobKey(key) || isPhysConstJobKey(key))
      continue;
    if (isCgv1PythonOnlyJobKey(key))
      std::cerr << program << ": warning: job key '" << key
                << "' is not used by the native front-end\n";
    else
      std::cerr << program << ": warning: unknown job key '" << key << "'\n";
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
      std::cerr << program
                << ": warning: job key 'channel' is only used for "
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

namespace gausscode {

namespace {

// Lightweight schema sniff for routing: cgv1 force-set inventories carry a
// top-level `force_set =` line (and no legacy `prescription =` line). The
// full inventory parser still validates the file.
bool inventoryIsForceSetSchema(const std::string &path) {
  std::ifstream in(path);
  if (!in)
    return false;
  bool hasForceSet = false, hasPrescription = false;
  std::string line;
  while (std::getline(in, line)) {
    const size_t hash = line.find('#');
    if (hash != std::string::npos)
      line.erase(hash);
    std::stringstream ss(line);
    std::string key;
    ss >> key;
    if (key == "force_set")
      hasForceSet = true;
    else if (key == "prescription")
      hasPrescription = true;
  }
  return hasForceSet && !hasPrescription;
}

} // namespace

int runGausscodeMain(const std::vector<std::string> &args, GausscodeMode mode,
                     const std::string &programName) {
  // Handle help before any parsing so no basis/solve attempt is required.
  if (args.empty()) {
    usage(std::cerr, programName);
    return 2;
  }
  if (args[0] == "-h" || args[0] == "--help") {
    usage(std::cout, programName);
    return 0;
  }
  std::string command = args[0];
  if (command == "--version" || command == "version") {
    std::cout << programName << " " << codeVersion() << " (commit "
              << codeCommit() << ")\n";
    return 0;
  }
  if (command == "basis") {
    if (mode != GausscodeMode::Facade) {
      std::cerr << programName
                << ": use gausscode-basis for basis generation/import\n";
      return 2;
    }
    try {
      return runBasisCommand(args);
    } catch (const std::exception &e) {
      std::cerr << programName << " basis: " << e.what() << "\n";
      return 2;
    }
  }
  if (command == "svm") {
    if (mode != GausscodeMode::Facade) {
      std::cerr << programName << ": use gausscode-svm for SVM runs\n";
      return 2;
    }
    try {
      return runSvmCommand(args);
    } catch (const std::exception &e) {
      std::cerr << programName << " svm: " << e.what() << "\n";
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
          usage(std::cout, programName);
          return 0;
        } else if (token.rfind("--", 0) == 0) {
          throw std::runtime_error("unrecognized option '" + token + "'");
        } else {
          jobTokens.push_back(token);
        }
      }
      if (!job.loadCli(jobTokens))
        return 2;
      command = parseJob(job, opt, programName);
      if (cliFormat)
        opt.format = *cliFormat;
    } else {
      // Flag mode: validate the system name before parsing its options.
      if (command != "deuteron" && command != "triton" && command != "alpha" &&
          command != "n-alpha" && command != "a6") {
        std::cerr << programName << ": unknown system '" << command
                  << "' (use deuteron, triton, alpha, n-alpha or a6)\n";
        return 2;
      }
      parseFlags(command, args, opt, programName);
    }
  } catch (const std::exception &e) {
    std::cerr << programName << ": " << e.what() << "\n";
    return 2;
  }
  // Mode routing runs before the mandatory-basis check so app-specific
  // routing errors are reported first.
  try {
    if (mode == GausscodeMode::Direct && opt.inventoryPath)
      throw std::runtime_error(
          "gausscode-direct handles direct-Hamiltonian solves only; use "
          "gausscode-cgv2 for force-set jobs or gausscode-legacy for legacy "
          "perturbative jobs");
    if (mode == GausscodeMode::Legacy && !opt.inventoryPath)
      throw std::runtime_error(
          "gausscode-legacy handles legacy perturbative jobs only; use "
          "gausscode-direct for direct-Hamiltonian solves or gausscode-cgv2 "
          "for force-set jobs");
    if (mode == GausscodeMode::Legacy &&
        (opt.forceSet || inventoryIsForceSetSchema(*opt.inventoryPath)))
      throw std::runtime_error(
          "gausscode-legacy handles legacy prescription/table-driven jobs; "
          "force-set jobs use gausscode-cgv2");
  } catch (const std::exception &e) {
    std::cerr << programName << ": " << e.what() << "\n";
    return 2;
  }
  // A fixture path is the one mandatory input in both modes.
  if (!opt.basisPath) {
    std::cerr << programName
              << ": --basis FILE is required (use the basis "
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
    std::shared_ptr<const TableForce> tableForce;
    if (opt.nnTablePath) {
      if (perturbative)
        throw std::invalid_argument(
            "perturbative runs take their operator tables from --inventory; "
            "--nn-table is not used");
      tableForce =
          std::make_shared<TableForce>(loadTableForce(*opt.nnTablePath));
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
        if (tableForce || !solveForce.terms.empty())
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

    SolveInput solveInput{opt,
                          command,
                          fx,
                          traps,
                          lev,
                          cut,
                          tableForce,
                          solveForce,
                          solveBasis,
                          sector,
                          clusterSectorMode};
    DirectSolveResult directRes;
    PerturbativeSolveResult ptRes;
    if (perturbative)
      ptRes = runPerturbativeSolve(solveInput);
    else
      directRes = runDirectSolve(solveInput);
    const SolveTimings &timings =
        perturbative ? ptRes.timings : directRes.timings;
    const MemoryEstimate &estimate =
        perturbative ? ptRes.estimate : directRes.estimate;
    const std::size_t &limit = perturbative ? ptRes.limit : directRes.limit;
    const Interaction &displayForce =
        perturbative ? ptRes.displayForce : directRes.displayForce;
    const Interaction &recordForce =
        perturbative ? ptRes.solveForce : solveForce;
    const EigensolveInfo *infoPtr =
        (!perturbative && opt.eigen.solver == EigenSolver::Lanczos)
            ? &directRes.info
            : nullptr;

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
        writePerturbativeLevels(file, ptRes.rows);
      else
        writeLevels(file, directRes.result.levels, displayForce);
    }
    if (opt.format == OutputFormat::Table) {
      if (perturbative)
        writePerturbativeTable(std::cout, ptRes.rows);
      else
        writeLevelTable(std::cout, directRes.result.levels, displayForce);
    } else if (!opt.csvPath) {
      if (perturbative)
        writePerturbativeLevels(std::cout, ptRes.rows);
      else
        writeLevels(std::cout, directRes.result.levels, displayForce);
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
        "kind=" + recordForce.kind +
        ";range=" + formatDouble(recordForce.rangeFm) +
        ";strength=" + formatDouble(recordForce.strengthMev) +
        ";spin=" + formatDouble(recordForce.spinMev);
    if (recordForce.separablePair) {
      const SeparablePairForce &sp = *recordForce.separablePair;
      forceText += ";separable_pair=" + formatDouble(sp.singletMev) + ":" +
                   formatDouble(sp.singletRangeFm) + ":" +
                   formatDouble(sp.tripletMev) + ":" +
                   formatDouble(sp.tripletRangeFm);
    }
    for (const ForceTerm &t : recordForce.terms)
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
             << " inventory_tables=" << *ptRes.inventoryManifest
             << " inventory_tables_sha256=" << *ptRes.inventoryTablesHash
             << " stop_at=" << perturbationStopName(opt.stopAt);
      if (opt.twoMT)
        record << " two_mt=" << *opt.twoMT;
      if (ptRes.forceSetMode) {
        record << " force_set=" << ptRes.ordering->forceSet
               << " h0_model=" << ptRes.ordering->h0Model
               << " parameter_set=" << ptRes.forceSetParameterSet
               << " iterated=" << ptRes.ordering->iterated
               << " w1=" << ptRes.ordering->w1 << " w2=" << ptRes.ordering->w2
               << " three_nf=" << ptRes.ordering->threeNf
               << " four_nf=" << ptRes.ordering->fourNf
               << " pair_h0=" << ptRes.pairH0Record
               << " pair_w1=" << ptRes.pairW1Record
               << " iteration=" << ptRes.ordering->iteration
               << " ordering=" << ptRes.ordering->compact();
      } else {
        record << " prescription=" << ptRes.ordering->prescription
               << " iterated=" << ptRes.ordering->iterated
               << " w1=" << ptRes.ordering->w1 << " w2=" << ptRes.ordering->w2
               << " 4nf=" << ptRes.ordering->fourNf
               << " iteration=" << ptRes.ordering->iteration
               << " ordering=" << ptRes.ordering->compact();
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
        record << " response_svm_status=" << join(ptRes.responseSvmStatus)
               << " response_svm_kets=" << join(ptRes.responseSvmKets)
               << " response_svm_candidates="
               << join(ptRes.responseSvmCandidates);
        if (!ptRes.responseShapeStatus.empty())
          record << " response_shapes_status="
                 << join(ptRes.responseShapeStatus)
                 << " response_shapes_selected="
                 << join(ptRes.responseShapeSelected)
                 << " response_shapes_candidates="
                 << join(ptRes.responseShapeCandidates);
      }
      if (ptRes.tableSet) {
        auto shaOrDash = [](const std::shared_ptr<const NNTable> &t) {
          return t && !t->sha256.empty() ? t->sha256 : std::string("-");
        };
        auto paramOrDash = [](const std::shared_ptr<const NNTable> &t) {
          return t && !t->parametersSha256.empty() ? t->parametersSha256
                                                   : std::string("-");
        };
        record << " pieces=" << tablePiecesName(ptRes.tableSet->pieces)
               << " tensor_mode="
               << (ptRes.rows.empty() ? "none" : ptRes.rows.front().tensorMode)
               << " d_wave_probability="
               << formatDouble(ptRes.rows.empty()
                                   ? 0.0
                                   : ptRes.rows.front().dWaveProbability)
               << " nn_tables=h0:" << shaOrDash(ptRes.tableSet->table[0])
               << ",w1:" << shaOrDash(ptRes.tableSet->table[1])
               << ",w2:" << shaOrDash(ptRes.tableSet->table[2])
               << " nn_parameters=h0:" << paramOrDash(ptRes.tableSet->table[0])
               << ",w1:" << paramOrDash(ptRes.tableSet->table[1])
               << ",w2:" << paramOrDash(ptRes.tableSet->table[2])
               << " consumed_blocks=" << ptRes.tableConsumed
               << " ignored_blocks=" << ptRes.tableIgnored
               << " reference_blocks="
               << (ptRes.rows.empty() ? 1 : ptRes.rows.front().referenceBlocks);
        if (ptRes.perturbativeStageB || fx.hasL2Basis)
          record << " l2_shapes=" << ptRes.perturbativeBasis2.shapes
                 << " l2_reference_blocks="
                 << (ptRes.rows.empty()
                         ? 0
                         : ptRes.rows.front().referenceBlocks - 1);
        if (fx.hasL1Basis)
          record << " l1_shapes=" << fx.l1Basis.shapes;
      } else if (ptRes.w1TableSource) {
        auto tableSha = [](const std::shared_ptr<const NNTable> &t) {
          if (!t)
            return std::string("-");
          return t->sha256.empty() ? tableContentDigest(*t) : t->sha256;
        };
        record << " pieces=" << tablePiecesName(ptRes.w1TableSource->pieces)
               << " tensor_mode="
               << (ptRes.rows.empty() ? "none" : ptRes.rows.front().tensorMode)
               << " d_wave_probability="
               << formatDouble(ptRes.rows.empty()
                                   ? 0.0
                                   : ptRes.rows.front().dWaveProbability)
               << " nn_tables=w1:" << tableSha(ptRes.w1TableSource->table)
               << " w1_table_sha256=" << tableSha(ptRes.w1TableSource->table)
               << " h0_table_sha256="
               << " consumed_blocks=" << ptRes.tableConsumed
               << " ignored_blocks=" << ptRes.tableIgnored
               << " reference_blocks="
               << (ptRes.rows.empty() ? 1 : ptRes.rows.front().referenceBlocks);
        if (ptRes.perturbativeStageB || fx.hasL2Basis)
          record << " l2_shapes=" << ptRes.perturbativeBasis2.shapes
                 << " l2_reference_blocks="
                 << (ptRes.rows.empty()
                         ? 0
                         : ptRes.rows.front().referenceBlocks - 1);
        if (fx.hasL1Basis)
          record << " l1_shapes=" << fx.l1Basis.shapes;
      }
    } else {
      record << " solver="
             << (opt.eigen.solver == EigenSolver::Lanczos ? "lanczos" : "dense")
             << " lanczos_tol=" << formatDouble(opt.eigen.tolerance)
             << " lanczos_restarts=" << opt.eigen.maxRestarts;
    }
    const NNTable *nnTable =
        tableForce && tableForce->table ? tableForce->table.get() : nullptr;
    record << " memory_limit_mb=" << formatDouble(limit / (1024.0 * 1024.0))
           << " nn_table_sha256="
           << (nnTable && !nnTable->sha256.empty() ? nnTable->sha256 : "-")
           << " nn_preset="
           << (nnTable && !nnTable->preset.empty() ? nnTable->preset : "-")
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
        for (double r : infoPtr->residuals)
          maxResidual = std::max(maxResidual, r);
        std::cerr << "profile lanczos: " << infoPtr->products << " products, "
                  << infoPtr->restarts << " restarts, "
                  << (infoPtr->fellBackToDense
                          ? "fell back to dense"
                          : (infoPtr->converged ? "converged"
                                                : "not converged"))
                  << ", " << infoPtr->msPerProduct()
                  << " ms/product, max residual " << maxResidual << "\n";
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
    std::cerr << programName << ": " << e.what() << "\n";
    return 2;
  }
  return 0;
}

} // namespace gausscode
