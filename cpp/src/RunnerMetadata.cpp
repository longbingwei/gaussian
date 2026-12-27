// R254: metadata-driven command/flag/job-key table for the two-runner
// structure. One parser, applicability checker and usage generator serve
// both gausscode-easy and gausscode-expert.
#include "gausscode/RunnerMetadata.h"

#include <sstream>
#include <stdexcept>

#include "gausscode/Cli.h"
#include "gausscode/FixtureIo.h"

namespace gausscode {
namespace {

RunnerFlagSpec flag(const char *name, const char *alias, const char *valueName,
                    const char *help, bool takesValue, RunnerValueType type,
                    const char *defaultValue, const char *allowedValues,
                    const char *commands, const char *conflicts = nullptr,
                    const char *requiresFlags = nullptr,
                    bool repeatable = false, bool multiValue = false) {
  return RunnerFlagSpec{name,       alias,     valueName,     help,
                        takesValue, type,      defaultValue,  allowedValues,
                        commands,   conflicts, requiresFlags, repeatable,
                        multiValue};
}

const char *kEasyOptionList =
    "system,basis,inventory,force-set,omega0,levels,sector,two-mt,"
    "component,channel,stop-at,overlap-tolerance,format,csv,record,"
    "reference-svm,svm-max-shapes,"
    "svm-batch-size,svm-max-batches,svm-tolerance,svm-seed,svm-checkpoint,"
    "svm-resume,response-svm,response-svm-max-kets,"
    "response-svm-gain-tolerance,response-svm-pivot-tolerance,"
    "response-candidates,check,explain";
const char *kExpertOptionList =
    "basis,pair-h0,pair-w1,derivative-pair,term,term-w1,sector,two-mt,"
    "component,channel,"
    "omega0,levels,stop-at,"
    "overlap-tolerance,format,csv,record,reference-svm,svm-max-shapes,"
    "svm-batch-size,svm-max-batches,svm-tolerance,svm-seed,svm-checkpoint,"
    "svm-resume,response-svm,response-svm-max-kets,"
    "response-svm-gain-tolerance,response-svm-pivot-tolerance,"
    "response-candidates,check,explain";
const char *kExpertBasisOptionList =
    "out,kind,family,range,strength,spin-strength,separable-pair,shapes,"
    "alpha-shapes,core-shapes,relative-widths,orbital-l,seed,traps,levels,"
    "overlap-tolerance,widths,directions,add-shapes,add-directions,"
    "alpha-widths,sector,l2-widths,l2-directions,l1-widths,l1-directions";

const std::vector<RunnerCommandSpec> kEasyCommands = {
    {"job", "run a Set-0 core job file", kEasyOptionList,
     "system,basis,inventory"},
    {"run", "run a Set-0 core job from flags", kEasyOptionList,
     "basis,inventory"},
    {"capabilities", "report supported Set-0 core capability",
     "inventory,basis,force-set,particles", "inventory"},
};

const std::vector<RunnerCommandSpec> kExpertCommands = {
    {"solve", "solve an explicit analytic Hamiltonian", kExpertOptionList,
     "basis,pair-h0"},
    {"perturb", "run analytic perturbation theory", kExpertOptionList,
     "basis,pair-h0"},
    {"basis", "generate or import a basis fixture", kExpertBasisOptionList,
     "out; import also widths (+ directions/l1-*/l2-*)"},
};

const std::vector<JobKeyInfo> kEasyJobKeys = {
    {"system", "deuteron|triton|alpha|a5|a6",
     "job system (must match fixture; legacy n-alpha fixtures map to a5)",
     JobKeyType::String, nullptr, "deuteron,triton,alpha,a5,a6"},
    {"basis", "PATH", "basis fixture path", JobKeyType::Path, nullptr, nullptr},
    {"inventory", "PATH", "Set-0 core force-set inventory path",
     JobKeyType::Path, nullptr, nullptr},
    {"force_set", "0", "force-set selector (core profile accepts 0)",
     JobKeyType::Choice, "0", "0,1,2,set0,set1,set2"},
    {"omega0", "MEV", "trap hbar*omega0 in MeV (single value)",
     JobKeyType::Double, nullptr, nullptr},
    {"levels", "1", "number of levels (cgv2-style drivers support 1)",
     JobKeyType::Int, "1", "1"},
    {"sector", "L,twoS,twoJ,twoT,parity", "A=3,4 reference sector",
     JobKeyType::String, nullptr, nullptr},
    {"two_mt", "INTEGER", "physical twice-M_T projection for A=3,4",
     JobKeyType::Int, nullptr, nullptr},
    {"component", "INTEGER",
     "A=5,6 cluster internal component index (A=5 0..3, A=6 0..5)",
     JobKeyType::Int, nullptr, nullptr},
    {"channel", "P|S",
     "A=5 cluster channel (default P; A=6 first slice uses L=0)",
     JobKeyType::Choice, "P", "P,S"},
    {"stop_at", "H0|W1|W2", "perturbation stop level (default W2)",
     JobKeyType::Choice, "W2", "H0,W1,W2"},
    {"overlap_tolerance", "T", "overlap eigenvalue tolerance",
     JobKeyType::Double, nullptr, nullptr},
    {"format", "csv|table", "stdout format (default csv)", JobKeyType::Choice,
     "csv", "csv,table"},
    {"csv", "PATH", "CSV output path", JobKeyType::Path, nullptr, nullptr},
    {"record", "PATH", "run record output path", JobKeyType::Path, nullptr,
     nullptr},
    {"reference_svm", "yes|no", "enable reference-state SVM (A=3,4)",
     JobKeyType::Bool, "no", "yes,no"},
    {"svm_max_shapes", "INTEGER",
     "reference SVM shape cap (0: initial+4*batch; set explicitly for "
     "realistic bases)",
     JobKeyType::Int, "0", nullptr},
    {"svm_batch_size", "INTEGER", "reference SVM candidate batch size",
     JobKeyType::Int, "4", nullptr},
    {"svm_max_batches", "INTEGER", "reference SVM max batches (0: unlimited)",
     JobKeyType::Int, "0", nullptr},
    {"svm_tolerance", "T", "reference SVM energy tolerance", JobKeyType::Double,
     "1e-8", nullptr},
    {"svm_seed", "UINTEGER", "reference SVM candidate-stream seed",
     JobKeyType::UInt64, nullptr, nullptr},
    {"svm_checkpoint", "PATH", "reference SVM checkpoint path",
     JobKeyType::Path, nullptr, nullptr},
    {"svm_resume", "yes|no", "resume reference SVM checkpoint",
     JobKeyType::Bool, "no", "yes,no"},
    {"response_svm", "yes|no", "enable retained response-ket SVM (A=3,4)",
     JobKeyType::Bool, "no", "yes,no"},
    {"response_svm_max_kets", "INTEGER",
     "response SVM max selected kets (0: until gain tolerance; set explicitly "
     "for realistic bases)",
     JobKeyType::Int, "0", nullptr},
    {"response_svm_gain_tolerance", "T", "response SVM gain tolerance",
     JobKeyType::Double, "1e-10", nullptr},
    {"response_svm_pivot_tolerance", "T", "response SVM pivot tolerance",
     JobKeyType::Double, "1e-12", nullptr},
    {"response_candidates", "PATH",
     "response candidate-shape SVM source (boundary)", JobKeyType::Path,
     nullptr, nullptr},
};

const std::vector<JobKeyInfo> kExpertJobKeys = {};

const std::vector<RunnerFlagSpec> kEasyFlags = {
    flag("system", nullptr, "SYSTEM", "job system", true,
         RunnerValueType::String, nullptr, "deuteron,triton,alpha,a5,a6",
         "job,run"),
    flag("basis", nullptr, "PATH", "basis fixture path", true,
         RunnerValueType::Path, nullptr, nullptr, "capabilities,job,run"),
    flag("inventory", nullptr, "PATH", "Set-0 core force-set inventory path",
         true, RunnerValueType::Path, nullptr, nullptr, "capabilities,job,run"),
    flag("force-set", "force_set", "0", "force-set selector", true,
         RunnerValueType::Choice, "0", "0,1,2,set0,set1,set2",
         "capabilities,job,run"),
    flag("particles", nullptr, "A",
         "particle-count context for capability checks", true,
         RunnerValueType::Int, nullptr, nullptr, "capabilities"),
    flag("omega0", nullptr, "MEV", "trap hbar*omega0 in MeV", true,
         RunnerValueType::Double, nullptr, nullptr, "job,run"),
    flag("levels", nullptr, "1", "number of levels", true, RunnerValueType::Int,
         "1", "1", "job,run"),
    flag("sector", nullptr, "L,twoS,twoJ,twoT,parity", "A=3,4 reference sector",
         true, RunnerValueType::String, nullptr, nullptr, "job,run"),
    flag("two-mt", "two_mt", "INTEGER", "physical twice-M_T projection", true,
         RunnerValueType::Int, nullptr, nullptr, "job,run"),
    flag("component", nullptr, "INTEGER",
         "A=5,6 cluster internal component index (A=5 0..3, A=6 0..5)", true,
         RunnerValueType::Int, nullptr, nullptr, "job,run"),
    flag("channel", nullptr, "P|S",
         "A=5 cluster channel (default P; A=6 first slice uses L=0)", true,
         RunnerValueType::Choice, "P", "P,S", "job,run"),
    flag("stop-at", "stop_at", "H0|W1|W2", "perturbation stop level", true,
         RunnerValueType::Choice, "W2", "H0,W1,W2", "job,run"),
    flag("overlap-tolerance", "overlap_tolerance", "T", "overlap tolerance",
         true, RunnerValueType::Double, nullptr, nullptr, "job,run"),
    flag("format", nullptr, "csv|table", "stdout format", true,
         RunnerValueType::Choice, "csv", "csv,table", "job,run"),
    flag("csv", nullptr, "PATH", "CSV output path", true, RunnerValueType::Path,
         nullptr, nullptr, "job,run"),
    flag("record", nullptr, "PATH", "run record path", true,
         RunnerValueType::Path, nullptr, nullptr, "job,run"),
    flag("reference-svm", "reference_svm", "", "enable reference-state SVM",
         false, RunnerValueType::Bool, "no", "yes,no", "job,run"),
    flag("svm-max-shapes", "svm_max_shapes", "INTEGER",
         "reference SVM shape cap (0: initial+4*batch; set explicitly for "
         "realistic bases)",
         true, RunnerValueType::Int, "0", nullptr, "job,run", nullptr,
         "reference-svm"),
    flag("svm-batch-size", "svm_batch_size", "INTEGER",
         "reference SVM candidate batch size", true, RunnerValueType::Int, "4",
         nullptr, "job,run", nullptr, "reference-svm"),
    flag("svm-max-batches", "svm_max_batches", "INTEGER",
         "reference SVM max batches (0: unlimited)", true, RunnerValueType::Int,
         "0", nullptr, "job,run", nullptr, "reference-svm"),
    flag("svm-tolerance", "svm_tolerance", "T",
         "reference SVM energy tolerance", true, RunnerValueType::Double,
         "1e-8", nullptr, "job,run", nullptr, "reference-svm"),
    flag("svm-seed", "svm_seed", "UINTEGER", "reference SVM seed", true,
         RunnerValueType::UInt64, nullptr, nullptr, "job,run", nullptr,
         "reference-svm"),
    flag("svm-checkpoint", "svm_checkpoint", "PATH",
         "reference SVM checkpoint path", true, RunnerValueType::Path, nullptr,
         nullptr, "job,run", nullptr, "reference-svm"),
    flag("svm-resume", "svm_resume", "", "resume reference SVM checkpoint",
         false, RunnerValueType::Bool, "no", "yes,no", "job,run", nullptr,
         "reference-svm,svm-checkpoint"),
    flag("response-svm", "response_svm", "", "enable retained response-ket SVM",
         false, RunnerValueType::Bool, "no", "yes,no", "job,run"),
    flag("response-svm-max-kets", "response_svm_max_kets", "INTEGER",
         "response SVM max selected kets (0: until gain tolerance; set "
         "explicitly for realistic bases)",
         true, RunnerValueType::Int, "0", nullptr, "job,run", nullptr,
         "response-svm"),
    flag("response-svm-gain-tolerance", "response_svm_gain_tolerance", "T",
         "response SVM gain tolerance", true, RunnerValueType::Double, "1e-10",
         nullptr, "job,run", nullptr, "response-svm"),
    flag("response-svm-pivot-tolerance", "response_svm_pivot_tolerance", "T",
         "response SVM pivot tolerance", true, RunnerValueType::Double, "1e-12",
         nullptr, "job,run", nullptr, "response-svm"),
    flag("response-candidates", "response_candidates", "PATH",
         "response candidate-shape SVM source (boundary)", true,
         RunnerValueType::Path, nullptr, nullptr, "job,run", nullptr,
         "response-svm"),
    flag("check", nullptr, "", "validate without solving", false,
         RunnerValueType::Bool, nullptr, nullptr, "job,run", "explain"),
    flag("explain", nullptr, "", "print resolved inputs without solving", false,
         RunnerValueType::Bool, nullptr, nullptr, "job,run", "check"),
};

const std::vector<RunnerFlagSpec> kExpertFlags = {
    flag("basis", nullptr, "PATH", "basis fixture path", true,
         RunnerValueType::Path, nullptr, nullptr, "solve,perturb"),
    flag("pair-h0", "pair_h0", "GS,RS,GT,RT", "H0 separable pair force", true,
         RunnerValueType::List, nullptr, nullptr, "solve,perturb"),
    flag("pair-w1", "pair_w1", "GS,RS,GT,RT", "W1 separable pair force", true,
         RunnerValueType::List, nullptr, nullptr, "solve,perturb"),
    flag("derivative-pair", nullptr, "C2S,C2T,R",
         "W1 S-wave derivative pair force", true, RunnerValueType::List,
         nullptr, nullptr, "solve,perturb"),
    flag("term", nullptr, "b,kappa,g", "H0 scalar many-body term (repeatable)",
         true, RunnerValueType::List, nullptr, nullptr, "solve,perturb",
         nullptr, nullptr, true),
    flag("term-w1", "term_w1", "b,kappa,g",
         "W1 scalar many-body term (repeatable)", true, RunnerValueType::List,
         nullptr, nullptr, "solve,perturb", nullptr, nullptr, true),
    flag("sector", nullptr, "L,twoS,twoJ,twoT,parity", "A=3,4 reference sector",
         true, RunnerValueType::String, nullptr, nullptr,
         "solve,perturb,basis"),
    flag("two-mt", "two_mt", "INTEGER", "physical twice-M_T projection", true,
         RunnerValueType::Int, nullptr, nullptr, "solve,perturb"),
    flag("component", nullptr, "INTEGER",
         "A=5,6 cluster internal component index (A=5 0..3, A=6 0..5)", true,
         RunnerValueType::Int, nullptr, nullptr, "solve,perturb"),
    flag("channel", nullptr, "P|S",
         "A=5 cluster channel (default P; A=6 first slice uses L=0)", true,
         RunnerValueType::Choice, "P", "P,S", "solve,perturb"),
    flag("omega0", nullptr, "MEV", "trap hbar*omega0 in MeV", true,
         RunnerValueType::Double, nullptr, nullptr, "solve,perturb"),
    flag("levels", nullptr, "1", "number of levels", true, RunnerValueType::Int,
         "1", nullptr, "solve,perturb,basis"),
    flag("stop-at", "stop_at", "H0|W1|W2", "perturbation stop level", true,
         RunnerValueType::Choice, nullptr, "H0,W1,W2", "solve,perturb"),
    flag("overlap-tolerance", "overlap_tolerance", "T", "overlap tolerance",
         true, RunnerValueType::Double, nullptr, nullptr,
         "solve,perturb,basis"),
    flag("format", nullptr, "csv|table", "stdout format", true,
         RunnerValueType::Choice, "csv", "csv,table", "solve,perturb"),
    flag("csv", nullptr, "PATH", "CSV output path", true, RunnerValueType::Path,
         nullptr, nullptr, "solve,perturb"),
    flag("record", nullptr, "PATH", "run record path", true,
         RunnerValueType::Path, nullptr, nullptr, "solve,perturb"),
    flag("reference-svm", "reference_svm", "", "enable reference-state SVM",
         false, RunnerValueType::Bool, "no", "yes,no", "solve,perturb"),
    flag("svm-max-shapes", "svm_max_shapes", "INTEGER",
         "reference SVM shape cap (0: initial+4*batch; set explicitly for "
         "realistic bases)",
         true, RunnerValueType::Int, "0", nullptr, "solve,perturb", nullptr,
         "reference-svm"),
    flag("svm-batch-size", "svm_batch_size", "INTEGER",
         "reference SVM candidate batch size", true, RunnerValueType::Int, "4",
         nullptr, "solve,perturb", nullptr, "reference-svm"),
    flag("svm-max-batches", "svm_max_batches", "INTEGER",
         "reference SVM max batches (0: unlimited)", true, RunnerValueType::Int,
         "0", nullptr, "solve,perturb", nullptr, "reference-svm"),
    flag("svm-tolerance", "svm_tolerance", "T",
         "reference SVM energy tolerance", true, RunnerValueType::Double,
         "1e-8", nullptr, "solve,perturb", nullptr, "reference-svm"),
    flag("svm-seed", "svm_seed", "UINTEGER", "reference SVM seed", true,
         RunnerValueType::UInt64, nullptr, nullptr, "solve,perturb", nullptr,
         "reference-svm"),
    flag("svm-checkpoint", "svm_checkpoint", "PATH",
         "reference SVM checkpoint path", true, RunnerValueType::Path, nullptr,
         nullptr, "solve,perturb", nullptr, "reference-svm"),
    flag("svm-resume", "svm_resume", "", "resume reference SVM checkpoint",
         false, RunnerValueType::Bool, "no", "yes,no", "solve,perturb", nullptr,
         "reference-svm,svm-checkpoint"),
    flag("response-svm", "response_svm", "", "enable retained response-ket SVM",
         false, RunnerValueType::Bool, "no", "yes,no", "solve,perturb"),
    flag("response-svm-max-kets", "response_svm_max_kets", "INTEGER",
         "response SVM max selected kets (0: until gain tolerance; set "
         "explicitly for realistic bases)",
         true, RunnerValueType::Int, "0", nullptr, "solve,perturb", nullptr,
         "response-svm"),
    flag("response-svm-gain-tolerance", "response_svm_gain_tolerance", "T",
         "response SVM gain tolerance", true, RunnerValueType::Double, "1e-10",
         nullptr, "solve,perturb", nullptr, "response-svm"),
    flag("response-svm-pivot-tolerance", "response_svm_pivot_tolerance", "T",
         "response SVM pivot tolerance", true, RunnerValueType::Double, "1e-12",
         nullptr, "solve,perturb", nullptr, "response-svm"),
    flag("response-candidates", "response_candidates", "PATH",
         "response candidate-shape SVM source (boundary)", true,
         RunnerValueType::Path, nullptr, nullptr, "solve,perturb", nullptr,
         "response-svm"),
    flag("check", nullptr, "", "validate without solving", false,
         RunnerValueType::Bool, nullptr, nullptr, "solve,perturb", "explain"),
    flag("explain", nullptr, "", "print resolved inputs without solving", false,
         RunnerValueType::Bool, nullptr, nullptr, "solve,perturb", "check"),
    flag("out", nullptr, "PATH", "output basis fixture path", true,
         RunnerValueType::Path, nullptr, nullptr, "basis"),
    flag("kind", nullptr, "KIND",
         "basis interaction kind (separable|local|spin-local)", true,
         RunnerValueType::Choice, nullptr, "separable,local,spin-local",
         "basis"),
    flag("family", nullptr, "FAMILY", "basis family (compact|trial)", true,
         RunnerValueType::Choice, nullptr, "compact,trial", "basis"),
    flag("range", nullptr, "FM", "basis interaction range", true,
         RunnerValueType::Double, nullptr, nullptr, "basis"),
    flag("strength", nullptr, "MEV", "basis interaction strength", true,
         RunnerValueType::Double, nullptr, nullptr, "basis"),
    flag("spin-strength", nullptr, "MEV", "basis spin-spin strength", true,
         RunnerValueType::Double, nullptr, nullptr, "basis"),
    flag("separable-pair", nullptr, "GS,RS,GT,RT", "basis separable pair force",
         true, RunnerValueType::List, nullptr, nullptr, "basis"),
    flag("shapes", nullptr, "N", "basis shape count", true,
         RunnerValueType::Int, nullptr, nullptr, "basis"),
    flag("alpha-shapes", nullptr, "N", "alpha reference shape count", true,
         RunnerValueType::Int, nullptr, nullptr, "basis"),
    flag("core-shapes", nullptr, "N", "cluster core shape count", true,
         RunnerValueType::Int, nullptr, nullptr, "basis"),
    flag("relative-widths", nullptr, "N", "cluster relative width count", true,
         RunnerValueType::Int, nullptr, nullptr, "basis"),
    flag("orbital-l", nullptr, "0|1|2", "basis orbital angular momentum", true,
         RunnerValueType::Choice, nullptr, "0,1,2", "basis"),
    flag("seed", nullptr, "UINTEGER", "basis generator seed", true,
         RunnerValueType::UInt64, nullptr, nullptr, "basis"),
    flag("traps", nullptr, "MW ...", "trap frequencies in MeV", true,
         RunnerValueType::List, nullptr, nullptr, "basis", nullptr, nullptr,
         false, true),
    flag("widths", nullptr, "PATH", "basis widths file (import)", true,
         RunnerValueType::Path, nullptr, nullptr, "basis"),
    flag("directions", nullptr, "PATH", "basis directions file (import)", true,
         RunnerValueType::Path, nullptr, nullptr, "basis"),
    flag("add-shapes", nullptr, "PATH", "additional shapes widths file", true,
         RunnerValueType::Path, nullptr, nullptr, "basis"),
    flag("add-directions", nullptr, "PATH", "additional shapes directions file",
         true, RunnerValueType::Path, nullptr, nullptr, "basis"),
    flag("alpha-widths", nullptr, "PATH", "alpha reference widths file", true,
         RunnerValueType::Path, nullptr, nullptr, "basis"),
    flag("l2-widths", nullptr, "PATH", "L=2 basis widths file (import)", true,
         RunnerValueType::Path, nullptr, nullptr, "basis"),
    flag("l2-directions", nullptr, "PATH", "L=2 basis directions file", true,
         RunnerValueType::Path, nullptr, nullptr, "basis"),
    flag("l1-widths", nullptr, "PATH", "L=1 basis widths file (import)", true,
         RunnerValueType::Path, nullptr, nullptr, "basis"),
    flag("l1-directions", nullptr, "PATH", "L=1 basis directions file", true,
         RunnerValueType::Path, nullptr, nullptr, "basis"),
};

std::vector<std::string> splitList(const char *text) {
  std::vector<std::string> out;
  if (!text || !*text)
    return out;
  std::istringstream in(text);
  std::string item;
  while (std::getline(in, item, ','))
    if (!item.empty())
      out.push_back(item);
  return out;
}

bool contains(const std::vector<std::string> &items, const std::string &value) {
  for (const std::string &item : items)
    if (item == value)
      return true;
  return false;
}

const RunnerFlagSpec *findCanonicalFlag(RunnerProfile profile,
                                        const std::string &name) {
  for (const RunnerFlagSpec &spec : runnerFlagSpecs(profile))
    if (name == spec.name)
      return &spec;
  return nullptr;
}

const RunnerCommandSpec *findCommand(RunnerProfile profile,
                                     const std::string &command) {
  for (const RunnerCommandSpec &spec : runnerCommandSpecs(profile))
    if (command == spec.name)
      return &spec;
  return nullptr;
}

void validateChoice(const RunnerFlagSpec &spec, const std::string &value) {
  if (spec.type != RunnerValueType::Choice || !spec.allowedValues)
    return;
  const std::vector<std::string> allowed = splitList(spec.allowedValues);
  if (!contains(allowed, value))
    throw std::runtime_error("--" + std::string(spec.name) +
                             " expects one of " + spec.allowedValues +
                             " (got '" + value + "')");
}

} // namespace

const std::vector<RunnerCommandSpec> &
runnerCommandSpecs(RunnerProfile profile) {
  return profile == RunnerProfile::Easy ? kEasyCommands : kExpertCommands;
}

const std::vector<JobKeyInfo> &runnerJobKeyInfos(RunnerProfile profile) {
  return profile == RunnerProfile::Easy ? kEasyJobKeys : kExpertJobKeys;
}

const std::vector<RunnerFlagSpec> &runnerFlagSpecs(RunnerProfile profile) {
  return profile == RunnerProfile::Easy ? kEasyFlags : kExpertFlags;
}

std::string runnerProfileName(RunnerProfile profile) {
  return profile == RunnerProfile::Easy ? "easy" : "expert";
}

std::string runnerValueTypeName(RunnerValueType type) {
  switch (type) {
  case RunnerValueType::Bool:
    return "bool";
  case RunnerValueType::String:
    return "string";
  case RunnerValueType::Path:
    return "path";
  case RunnerValueType::Double:
    return "double";
  case RunnerValueType::Int:
    return "int";
  case RunnerValueType::UInt64:
    return "uint64";
  case RunnerValueType::Choice:
    return "choice";
  case RunnerValueType::List:
    return "list";
  }
  throw std::logic_error("runnerValueTypeName: invalid type");
}

const RunnerFlagSpec *findRunnerFlag(RunnerProfile profile,
                                     const std::string &nameOrAlias) {
  for (const RunnerFlagSpec &spec : runnerFlagSpecs(profile)) {
    if (nameOrAlias == spec.name)
      return &spec;
    if (spec.alias && nameOrAlias == spec.alias)
      return &spec;
  }
  return nullptr;
}

bool runnerFlagApplicable(RunnerProfile profile, const RunnerFlagSpec &flag,
                          const std::string &command) {
  if (command.empty())
    return true;
  if (!findCommand(profile, command))
    return false;
  return contains(splitList(flag.commands), command);
}

std::string runnerFlagToJobKey(const std::string &flagName) {
  std::string out = flagName;
  for (char &c : out)
    if (c == '-')
      c = '_';
  return out;
}

bool isRunnerJobKey(RunnerProfile profile, const std::string &key) {
  for (const JobKeyInfo &info : runnerJobKeyInfos(profile))
    if (key == info.name)
      return true;
  return false;
}

std::string runnerJobKeyNamesText(RunnerProfile profile) {
  std::string out;
  for (const JobKeyInfo &info : runnerJobKeyInfos(profile)) {
    if (!out.empty())
      out += ", ";
    out += info.name;
  }
  return out;
}

std::string runnerCommandOptionsHelp(RunnerProfile profile,
                                     const std::string &command) {
  if (!findCommand(profile, command))
    throw std::runtime_error("unknown command '" + command + "'");
  std::ostringstream os;
  os << "options:\n";
  for (const RunnerFlagSpec &flag : runnerFlagSpecs(profile)) {
    if (!runnerFlagApplicable(profile, flag, command))
      continue;
    os << "  --" << flag.name;
    if (flag.takesValue && flag.valueName && *flag.valueName)
      os << " " << flag.valueName;
    os << "  " << flag.help;
    if (flag.alias)
      os << " (alias --" << flag.alias << ")";
    if (flag.defaultValue)
      os << " [default: " << flag.defaultValue << "]";
    if (flag.allowedValues)
      os << " [choices: " << flag.allowedValues << "]";
    if (flag.repeatable)
      os << " [repeatable]";
    if (flag.multiValue)
      os << " [multi-value]";
    os << "\n";
  }
  return os.str();
}

std::string runnerUsage(RunnerProfile profile, const std::string &program,
                        const std::string &command) {
  std::ostringstream os;
  if (command.empty()) {
    os << "usage: " << program << " <command> [options]\n";
    os << "commands:\n";
    for (const RunnerCommandSpec &cmd : runnerCommandSpecs(profile))
      os << "  " << cmd.name << "  " << cmd.summary << "\n";
    os << "options: run '" << program
       << " <command> --help' for command-specific options\n";
    return os.str();
  }
  const RunnerCommandSpec *cmd = findCommand(profile, command);
  if (!cmd)
    throw std::runtime_error("unknown command '" + command + "'");
  os << "usage: " << program << " " << cmd->name << " [options]\n";
  os << "summary: " << cmd->summary << "\n";
  if (cmd->required && *cmd->required)
    os << "required: " << cmd->required << "\n";
  os << runnerCommandOptionsHelp(profile, command);
  if (profile == RunnerProfile::Easy && command == "job" &&
      !runnerJobKeyInfos(profile).empty()) {
    os << "job keys: " << runnerJobKeyNamesText(profile) << "\n";
  }
  return os.str();
}

bool RunnerParsedArgs::has(const std::string &name) const {
  return values.find(name) != values.end();
}

std::string RunnerParsedArgs::last(const std::string &name,
                                   const std::string &fallback) const {
  const auto it = values.find(name);
  if (it == values.end() || it->second.empty())
    return fallback;
  return it->second.back();
}

RunnerParsedArgs parseRunnerArgs(RunnerProfile profile,
                                 const std::vector<std::string> &args,
                                 const std::string &command) {
  if (!command.empty() && !findCommand(profile, command))
    throw std::runtime_error("unknown command '" + command + "'");
  RunnerParsedArgs out;
  for (size_t i = 0; i < args.size(); ++i) {
    const std::string &arg = args[i];
    if (arg.rfind("--", 0) != 0) {
      out.positional.push_back(arg);
      continue;
    }
    std::string name = arg.substr(2);
    std::string inlineValue;
    bool hasInline = false;
    const size_t eq = name.find('=');
    if (eq != std::string::npos) {
      inlineValue = name.substr(eq + 1);
      name = name.substr(0, eq);
      hasInline = true;
    }
    const RunnerFlagSpec *spec = findRunnerFlag(profile, name);
    if (!spec)
      throw std::runtime_error("unrecognized option '--" + name + "'");
    if (!runnerFlagApplicable(profile, *spec, command))
      throw std::runtime_error("option '--" + std::string(spec->name) +
                               "' is not valid for command '" + command + "'");
    if (!spec->repeatable && out.has(spec->name))
      throw std::runtime_error("option '--" + std::string(spec->name) +
                               "' may only be given once");
    if (!spec->takesValue) {
      if (hasInline)
        throw std::runtime_error("option '--" + std::string(spec->name) +
                                 "' does not take a value");
      out.values[spec->name].push_back("yes");
      continue;
    }
    auto validateValue = [&](const std::string &value) {
      validateChoice(*spec, value);
      if (spec->type == RunnerValueType::Double)
        (void)parseDouble(value, "--" + std::string(spec->name));
      else if (spec->type == RunnerValueType::Int)
        (void)parseInt(value, "--" + std::string(spec->name));
      else if (spec->type == RunnerValueType::UInt64) {
        uint64_t parsed = 0;
        bool hasSeed = false;
        try {
          parseSeedFlag(value, parsed, hasSeed);
        } catch (const std::exception &) {
          throw std::runtime_error("--" + std::string(spec->name) +
                                   " expects an unsigned integer");
        }
      }
    };
    if (spec->multiValue) {
      if (hasInline) {
        validateValue(inlineValue);
        out.values[spec->name].push_back(inlineValue);
        continue;
      }
      size_t count = 0;
      while (i + 1 < args.size() && args[i + 1].rfind("--", 0) != 0) {
        const std::string token = args[++i];
        validateValue(token);
        out.values[spec->name].push_back(token);
        ++count;
      }
      if (count == 0)
        throw std::runtime_error("--" + std::string(spec->name) +
                                 " needs at least one value");
      continue;
    }
    std::string value;
    if (hasInline) {
      value = inlineValue;
    } else {
      if (i + 1 >= args.size() || args[i + 1].rfind("--", 0) == 0)
        throw std::runtime_error("--" + std::string(spec->name) +
                                 " needs a value");
      value = args[++i];
    }
    validateValue(value);
    out.values[spec->name].push_back(value);
  }
  for (const auto &kv : out.values) {
    const RunnerFlagSpec *spec = findCanonicalFlag(profile, kv.first);
    if (!spec)
      continue;
    for (const std::string &conflict : splitList(spec->conflicts)) {
      if (!out.has(conflict))
        continue;
      throw std::runtime_error("options --" + std::string(spec->name) +
                               " and --" + conflict + " cannot be combined");
    }
    for (const std::string &required : splitList(spec->requiresFlags)) {
      if (!out.has(required))
        throw std::runtime_error("option --" + std::string(spec->name) +
                                 " requires --" + required);
    }
  }
  return out;
}

} // namespace gausscode
