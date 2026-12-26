// R253: metadata-driven command/flag/job-key table for the two-runner
// structure. One parser and one usage generator serve both profiles.
#include "gausscode/RunnerMetadata.h"

#include <sstream>
#include <stdexcept>

namespace gausscode {
namespace {

const std::vector<RunnerCommandSpec> kEasyCommands = {
    {"job", "run a Set-0 core job file"},
    {"run", "run a Set-0 core job from flags"},
    {"capabilities", "report supported Set-0 core capability"},
};

const std::vector<RunnerCommandSpec> kExpertCommands = {
    {"solve", "solve an explicit analytic Hamiltonian"},
    {"perturb", "run analytic perturbation theory"},
};

const std::vector<JobKeyInfo> kEasyJobKeys = {
    {"system", "deuteron|triton|alpha", "job system (must match fixture)"},
    {"basis", "PATH", "basis fixture path"},
    {"inventory", "PATH", "Set-0 core force-set inventory path"},
    {"force_set", "0", "force-set selector (core profile accepts 0)"},
    {"omega0", "MEV", "trap hbar*omega0 in MeV (single value)"},
    {"levels", "1", "number of levels (cgv2-style drivers support 1)"},
    {"sector", "L,twoS,twoJ,twoT,parity", "A=3,4 reference sector"},
    {"two_mt", "INTEGER", "physical twice-M_T projection for A=3,4"},
    {"stop_at", "H0|W1|W2", "perturbation stop level (default W2)"},
    {"overlap_tolerance", "T", "overlap eigenvalue tolerance"},
    {"format", "csv|table", "stdout format (default csv)"},
    {"csv", "PATH", "CSV output path"},
    {"record", "PATH", "run record output path"},
};

const std::vector<JobKeyInfo> kExpertJobKeys = {
    {"system", "deuteron|triton|alpha", "job system (must match fixture)"},
    {"basis", "PATH", "basis fixture path"},
    {"pair_h0", "GS,RS,GT,RT", "H0 separable pair force"},
    {"pair_w1", "GS,RS,GT,RT", "W1 separable pair force"},
    {"term", "b,kappa,g", "H0 scalar many-body terms"},
    {"term_w1", "b,kappa,g", "W1 scalar many-body terms"},
    {"sector", "L,twoS,twoJ,twoT,parity", "A=3,4 reference sector"},
    {"two_mt", "INTEGER", "physical twice-M_T projection for A=3,4"},
    {"omega0", "MEV", "trap hbar*omega0 in MeV"},
    {"levels", "1", "number of levels"},
    {"stop_at", "H0|W1|W2", "perturbation stop level"},
    {"overlap_tolerance", "T", "overlap eigenvalue tolerance"},
    {"format", "csv|table", "stdout format"},
    {"csv", "PATH", "CSV output path"},
    {"record", "PATH", "run record output path"},
};

const std::vector<RunnerFlagSpec> kEasyFlags = {
    {"system", "SYSTEM", "job system", true},
    {"basis", "PATH", "basis fixture path", true},
    {"inventory", "PATH", "Set-0 core force-set inventory path", true},
    {"force_set", "0", "force-set selector", true},
    {"omega0", "MEV", "trap hbar*omega0 in MeV", true},
    {"levels", "1", "number of levels", true},
    {"sector", "L,twoS,twoJ,twoT,parity", "A=3,4 reference sector", true},
    {"two_mt", "INTEGER", "physical twice-M_T projection", true},
    {"stop_at", "H0|W1|W2", "perturbation stop level", true},
    {"overlap_tolerance", "T", "overlap tolerance", true},
    {"format", "csv|table", "stdout format", true},
    {"csv", "PATH", "CSV output path", true},
    {"record", "PATH", "run record path", true},
    {"check", "", "validate without solving", false},
    {"explain", "", "print resolved inputs without solving", false},
};

const std::vector<RunnerFlagSpec> kExpertFlags = {
    {"basis", "PATH", "basis fixture path", true},
    {"pair_h0", "GS,RS,GT,RT", "H0 separable pair force", true},
    {"pair_w1", "GS,RS,GT,RT", "W1 separable pair force", true},
    {"term", "b,kappa,g", "H0 scalar many-body term (repeatable)", true},
    {"term_w1", "b,kappa,g", "W1 scalar many-body term (repeatable)", true},
    {"sector", "L,twoS,twoJ,twoT,parity", "A=3,4 reference sector", true},
    {"two_mt", "INTEGER", "physical twice-M_T projection", true},
    {"omega0", "MEV", "trap hbar*omega0 in MeV", true},
    {"levels", "1", "number of levels", true},
    {"stop_at", "H0|W1|W2", "perturbation stop level", true},
    {"overlap_tolerance", "T", "overlap tolerance", true},
    {"format", "csv|table", "stdout format", true},
    {"csv", "PATH", "CSV output path", true},
    {"record", "PATH", "run record path", true},
    {"check", "", "validate without solving", false},
    {"explain", "", "print resolved inputs without solving", false},
};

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

std::string runnerUsage(RunnerProfile profile, const std::string &program) {
  std::ostringstream os;
  os << "usage: " << program << " <command> [options]\n";
  os << "commands:\n";
  for (const RunnerCommandSpec &cmd : runnerCommandSpecs(profile))
    os << "  " << cmd.name << "  " << cmd.summary << "\n";
  os << "options:\n";
  for (const RunnerFlagSpec &flag : runnerFlagSpecs(profile)) {
    os << "  --" << flag.name;
    if (flag.takesValue && flag.valueName && *flag.valueName)
      os << " " << flag.valueName;
    os << "  " << flag.help << "\n";
  }
  os << "job keys: " << runnerJobKeyNamesText(profile) << "\n";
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
                                 const std::vector<std::string> &args) {
  const auto &specs = runnerFlagSpecs(profile);
  auto answer = [&](const std::string &name) -> const RunnerFlagSpec * {
    for (const RunnerFlagSpec &spec : specs)
      if (name == spec.name)
        return &spec;
    return nullptr;
  };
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
    const RunnerFlagSpec *spec = answer(name);
    if (!spec)
      throw std::runtime_error("unrecognized option '--" + name + "'");
    if (!spec->takesValue) {
      out.values[name].push_back(hasInline ? inlineValue : "yes");
      continue;
    }
    if (hasInline) {
      out.values[name].push_back(inlineValue);
    } else {
      if (i + 1 >= args.size())
        throw std::runtime_error("--" + name + " needs a value");
      out.values[name].push_back(args[++i]);
    }
  }
  return out;
}

} // namespace gausscode
