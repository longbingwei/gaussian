// R254: metadata-driven two-runner CLI slice tests (gausscode high-level
// Set-0 core + minimal gausscode-expert explicit analytic commands).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <unistd.h>

#include "gausscode/BasisService.h"
#include "gausscode/CoreForceSet.h"
#include "gausscode/Fixture.h"
#include "gausscode/RunnerMetadata.h"
#include "gausscode/RunnerServices.h"
#include "gausscode/SeparableScattering.h"

namespace fs = std::filesystem;
using namespace gausscode;

namespace {

int failures = 0;
void check(bool cond, const char *expr, int line) {
  if (!cond) {
    std::printf("FAIL %s:%d: %s\n", __FILE__, line, expr);
    ++failures;
  }
}
void checkClose(double got, double want, double tol, const char *expr,
                int line) {
  if (!(std::fabs(got - want) <= tol * std::max(1.0, std::fabs(want)))) {
    std::printf("FAIL %s:%d: %s: got %.12g want %.12g\n", __FILE__, line, expr,
                got, want);
    ++failures;
  }
}
#define CHECK(expr) check((expr), #expr, __LINE__)
#define CHECK_CLOSE(got, want, tol)                                            \
  checkClose((got), (want), (tol), #got, __LINE__)

std::string readAll(const fs::path &path) {
  std::ifstream in(path, std::ios::binary);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

void writeText(const fs::path &path, const std::string &text) {
  std::ofstream out(path);
  out << text;
}

std::vector<std::vector<std::string>> readCsv(const fs::path &path) {
  std::vector<std::vector<std::string>> rows;
  std::ifstream in(path);
  std::string line;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    std::vector<std::string> fields;
    std::string field;
    bool quoted = false;
    for (size_t i = 0; i < line.size(); ++i) {
      const char c = line[i];
      if (quoted) {
        if (c == '"') {
          if (i + 1 < line.size() && line[i + 1] == '"') {
            field += '"';
            ++i;
          } else {
            quoted = false;
          }
        } else {
          field += c;
        }
      } else if (c == '"') {
        quoted = true;
      } else if (c == ',') {
        fields.push_back(field);
        field.clear();
      } else {
        field += c;
      }
    }
    fields.push_back(field);
    rows.push_back(fields);
  }
  return rows;
}

int runCapture(const std::string &binary, const std::string &args,
               const fs::path &out, const fs::path &err,
               const fs::path &cwd = fs::path()) {
  const std::string bin = std::string("\"") + binary + "\"";
  std::string cmd = bin + " " + args;
  if (!cwd.empty())
    cmd = "cd \"" + cwd.string() + "\" && " + cmd;
  cmd += " > \"" + out.string() + "\" 2> \"" + err.string() + "\"";
  return std::system(cmd.c_str());
}

std::string recordField(const std::string &record, const std::string &key) {
  std::istringstream in(record);
  std::string token;
  const std::string prefix = key + "=";
  while (in >> token)
    if (token.rfind(prefix, 0) == 0)
      return token.substr(prefix.size());
  return "";
}

bool hasCommand(RunnerProfile profile, const std::string &name) {
  for (const RunnerCommandSpec &cmd : runnerCommandSpecs(profile))
    if (name == cmd.name)
      return true;
  return false;
}

bool listContains(const char *list, const std::string &item) {
  if (!list)
    return false;
  std::istringstream in(list);
  std::string token;
  while (std::getline(in, token, ','))
    if (token == item)
      return true;
  return false;
}

struct GoldenRow {
  std::string system;
  std::string channel;
  int referenceRank{0};
  int totalRank{0};
  int responseDimension{0};
  double e0{0.0};
  double e1{0.0};
  double e2{0.0};
  double cumulative{0.0};
};

std::vector<GoldenRow> readGolden(const fs::path &path) {
  std::vector<GoldenRow> rows;
  std::ifstream in(path);
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    std::istringstream ss(line);
    std::vector<std::string> tokens;
    std::string token;
    while (ss >> token)
      tokens.push_back(token);
    if (tokens.size() < 9)
      continue;
    GoldenRow row;
    const size_t base = tokens.size() - 7;
    row.system = tokens[0];
    for (size_t i = 1; i < base; ++i) {
      if (!row.channel.empty())
        row.channel += " ";
      row.channel += tokens[i];
    }
    row.referenceRank = std::stoi(tokens[base + 0]);
    row.totalRank = std::stoi(tokens[base + 1]);
    row.responseDimension = std::stoi(tokens[base + 2]);
    row.e0 = std::stod(tokens[base + 3]);
    row.e1 = std::stod(tokens[base + 4]);
    row.e2 = std::stod(tokens[base + 5]);
    row.cumulative = std::stod(tokens[base + 6]);
    rows.push_back(row);
  }
  return rows;
}

std::string validFlagValue(const RunnerFlagSpec &flag) {
  switch (flag.type) {
  case RunnerValueType::Bool:
    return {};
  case RunnerValueType::Double:
    return "1.0";
  case RunnerValueType::Int:
  case RunnerValueType::UInt64:
    return "1";
  case RunnerValueType::Choice:
    if (flag.allowedValues) {
      std::istringstream in(flag.allowedValues);
      std::string first;
      std::getline(in, first, ',');
      return first;
    }
    return "value";
  case RunnerValueType::String:
  case RunnerValueType::Path:
  case RunnerValueType::List:
    return "value";
  }
  return "value";
}

void appendRequiredArgs(RunnerProfile profile, const RunnerFlagSpec &flag,
                        std::vector<std::string> &args) {
  if (!flag.requiresFlags)
    return;
  std::istringstream in(flag.requiresFlags);
  std::string name;
  while (std::getline(in, name, ',')) {
    const RunnerFlagSpec *required = findRunnerFlag(profile, name);
    CHECK(required != nullptr);
    if (!required)
      continue;
    args.push_back("--" + std::string(required->name));
    if (required->takesValue)
      args.push_back(validFlagValue(*required));
  }
}

void checkMetadata() {
  for (RunnerProfile profile : {RunnerProfile::Easy, RunnerProfile::Expert}) {
    const auto &commands = runnerCommandSpecs(profile);
    const auto &flags = runnerFlagSpecs(profile);
    const auto &keys = runnerJobKeyInfos(profile);
    CHECK(!commands.empty());
    CHECK(!flags.empty());
    if (profile == RunnerProfile::Easy)
      CHECK(!keys.empty());
    else
      CHECK(keys.empty());
    CHECK(!runnerProfileName(profile).empty());
    const std::string top = runnerUsage(
        profile, profile == RunnerProfile::Easy ? "easy" : "expert");
    CHECK(top.find("usage:") != std::string::npos);
    CHECK(top.find("options: run '") != std::string::npos);
    for (const RunnerCommandSpec &cmd : commands) {
      CHECK(cmd.name && *cmd.name);
      CHECK(cmd.summary && *cmd.summary);
      CHECK(cmd.options && *cmd.options);
      CHECK(cmd.required && *cmd.required);
      CHECK(top.find(cmd.name) != std::string::npos);
      const std::string usage = runnerUsage(
          profile,
          std::string(profile == RunnerProfile::Easy ? "easy" : "expert") +
              " " + cmd.name,
          cmd.name);
      CHECK(usage.find("usage: ") != std::string::npos);
      CHECK(usage.find(cmd.name) != std::string::npos);
      CHECK(usage.find("--") != std::string::npos);
      for (const RunnerFlagSpec &flag : flags) {
        const bool applicable = runnerFlagApplicable(profile, flag, cmd.name);
        CHECK(applicable == listContains(cmd.options, flag.name));
        CHECK(applicable == listContains(flag.commands, cmd.name));
      }
    }
    for (const RunnerFlagSpec &flag : flags) {
      CHECK(flag.name && *flag.name);
      CHECK(std::string(flag.name).find('_') == std::string::npos);
      CHECK(flag.help && *flag.help);
      CHECK(flag.commands && *flag.commands);
      CHECK(flag.takesValue == (flag.type != RunnerValueType::Bool));
      if (flag.takesValue)
        CHECK(flag.valueName && *flag.valueName);
      if (flag.type == RunnerValueType::Choice)
        CHECK(flag.allowedValues && *flag.allowedValues);
      CHECK(!runnerValueTypeName(flag.type).empty());
      const RunnerFlagSpec *byName = findRunnerFlag(profile, flag.name);
      CHECK(byName && std::string(byName->name) == flag.name);
      if (flag.alias) {
        CHECK(flag.name != flag.alias);
        const RunnerFlagSpec *byAlias = findRunnerFlag(profile, flag.alias);
        CHECK(byAlias && std::string(byAlias->name) == flag.name);
      }
      for (const RunnerCommandSpec &cmd : commands) {
        const bool applicable = runnerFlagApplicable(profile, flag, cmd.name);
        std::vector<std::string> args;
        appendRequiredArgs(profile, flag, args);
        args.push_back("--" + std::string(flag.name));
        const std::string value = validFlagValue(flag);
        if (flag.takesValue)
          args.push_back(value);
        if (applicable) {
          const RunnerParsedArgs parsed =
              parseRunnerArgs(profile, args, cmd.name);
          CHECK(parsed.has(flag.name));
          if (flag.takesValue)
            CHECK(parsed.last(flag.name) == value);
          if (flag.alias) {
            std::vector<std::string> aliasArgs;
            appendRequiredArgs(profile, flag, aliasArgs);
            aliasArgs.push_back("--" + std::string(flag.alias));
            if (flag.takesValue)
              aliasArgs.push_back(value);
            const RunnerParsedArgs aliasParsed =
                parseRunnerArgs(profile, aliasArgs, cmd.name);
            CHECK(aliasParsed.has(flag.name));
          }
        } else {
          bool threw = false;
          try {
            (void)parseRunnerArgs(profile, args, cmd.name);
          } catch (const std::exception &) {
            threw = true;
          }
          CHECK(threw);
        }
      }
    }
    for (const JobKeyInfo &key : keys) {
      CHECK(key.name && *key.name);
      CHECK(key.value && *key.value);
      CHECK(key.help && *key.help);
      CHECK(isRunnerJobKey(profile, key.name));
      CHECK(runnerJobKeyNamesText(profile).find(key.name) != std::string::npos);
    }
    bool threw = false;
    try {
      (void)parseRunnerArgs(profile, {"--not-a-runner-option"});
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)parseRunnerArgs(profile, {"--basis"});
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)parseRunnerArgs(profile, {"--check=yes"});
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
  }
  CHECK(runnerProfileName(RunnerProfile::Easy) == "easy");
  CHECK(runnerProfileName(RunnerProfile::Expert) == "expert");
  CHECK(hasCommand(RunnerProfile::Easy, "job"));
  CHECK(hasCommand(RunnerProfile::Easy, "run"));
  CHECK(hasCommand(RunnerProfile::Easy, "capabilities"));
  CHECK(!hasCommand(RunnerProfile::Easy, "solve"));
  CHECK(hasCommand(RunnerProfile::Expert, "solve"));
  CHECK(hasCommand(RunnerProfile::Expert, "perturb"));
  CHECK(hasCommand(RunnerProfile::Expert, "basis"));
  CHECK(!hasCommand(RunnerProfile::Expert, "job"));
  CHECK(runnerJobKeyNamesText(RunnerProfile::Easy).find("inventory") !=
        std::string::npos);
  CHECK(isRunnerJobKey(RunnerProfile::Easy, "component"));
  CHECK(isRunnerJobKey(RunnerProfile::Easy, "channel"));
  CHECK(runnerJobKeyNamesText(RunnerProfile::Easy).find("component") !=
        std::string::npos);
  CHECK(runnerJobKeyNamesText(RunnerProfile::Easy).find("channel") !=
        std::string::npos);
  const RunnerFlagSpec *systemFlag =
      findRunnerFlag(RunnerProfile::Easy, "system");
  CHECK(systemFlag != nullptr && listContains(systemFlag->allowedValues, "a5"));
  CHECK(systemFlag != nullptr && listContains(systemFlag->allowedValues, "a6"));
  CHECK(runnerJobKeyNamesText(RunnerProfile::Expert).empty());

  // R263: A=5/6 cluster option metadata.
  {
    const RunnerParsedArgs cluster = parseRunnerArgs(
        RunnerProfile::Easy, {"--component", "2", "--channel", "S"}, "run");
    CHECK(cluster.last("component") == "2");
    CHECK(cluster.last("channel") == "S");
    bool threw = false;
    try {
      (void)parseRunnerArgs(RunnerProfile::Easy, {"--channel", "SD"}, "run");
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    const std::string easyJobHelp =
        runnerUsage(RunnerProfile::Easy, "gausscode job", "job");
    CHECK(easyJobHelp.find("--component") != std::string::npos);
    CHECK(easyJobHelp.find("--channel") != std::string::npos);
    CHECK(easyJobHelp.find("component") != std::string::npos);
    CHECK(easyJobHelp.find("channel") != std::string::npos);
  }

  // Conflict and choice policy enforcement.
  {
    bool threw = false;
    try {
      (void)parseRunnerArgs(RunnerProfile::Easy, {"--check", "--explain"},
                            "run");
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)parseRunnerArgs(RunnerProfile::Easy, {"--format", "wide"}, "run");
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)parseRunnerArgs(RunnerProfile::Easy, {"--omega0", "nope"}, "run");
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)parseRunnerArgs(RunnerProfile::Easy, {"--svm-max-shapes", "4"},
                            "run");
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)parseRunnerArgs(RunnerProfile::Easy,
                            {"--reference-svm", "--svm-resume"}, "run");
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)parseRunnerArgs(RunnerProfile::Easy,
                            {"--svm-resume", "--svm-checkpoint", "x"}, "run");
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)parseRunnerArgs(RunnerProfile::Easy, {"--response-candidates", "x"},
                            "run");
    } catch (const std::exception &) {
      threw = true;
    }
    CHECK(threw);
    const RunnerParsedArgs svmResume = parseRunnerArgs(
        RunnerProfile::Easy,
        {"--reference-svm", "--svm-checkpoint", "x", "--svm-resume"}, "run");
    CHECK(svmResume.has("reference-svm") && svmResume.has("svm-resume"));
    const RunnerParsedArgs responseBoundary = parseRunnerArgs(
        RunnerProfile::Easy, {"--response-svm", "--response-candidates", "x"},
        "run");
    CHECK(responseBoundary.has("response-svm"));
    const RunnerParsedArgs traps =
        parseRunnerArgs(RunnerProfile::Expert, {"--traps", "0", "2"}, "basis");
    CHECK(traps.has("traps") && traps.values.at("traps").size() == 2);
    CHECK(runnerUsage(RunnerProfile::Expert, "gausscode-expert basis", "basis")
              .find("import also widths") != std::string::npos);
  }
}

} // namespace

int main() {
  const fs::path root = fs::path(GAUSSCODE_SOURCE_DIR);
  const fs::path base = root / "examples" / "force-sets";
  const fs::path set0 = base / "set0";
  const fs::path toys = base / "toy-bases";
  const fs::path dir =
      fs::temp_directory_path() /
      ("gausscode_two_runner_" + std::to_string((long long)getpid()));
  fs::remove_all(dir);
  fs::create_directories(dir);
  const fs::path out = dir / "out.txt";
  const fs::path err = dir / "err.txt";
  const fs::path csv = dir / "out.csv";
  const fs::path rec = dir / "out.rec";
  const std::string easy = GAUSSCODE_BINARY;
  const std::string expert = GAUSSCODE_EXPERT_BINARY;
  const std::string invCore = (set0 / "set0-core.inv").string();
  const std::string invFull = (set0 / "set0.inv").string();
  const std::string invDeuteron = (set0 / "deuteron-core.inv").string();
  const std::string invTriton = (set0 / "triton-core.inv").string();
  const std::string invAlpha = (set0 / "alpha-core.inv").string();
  const std::string invA5 = (set0 / "a5-core.inv").string();
  const std::string invA6 = (set0 / "a6-core.inv").string();

  checkMetadata();

  // 1. Help, usage, unknown command and per-command help filtering.
  {
    CHECK(runCapture(easy, "--help", out, err) == 0);
    const std::string help = readAll(out);
    CHECK(help.find("gausscode <command>") != std::string::npos);
    CHECK(help.find("job") != std::string::npos);
    CHECK(help.find("capabilities") != std::string::npos);
    CHECK(runCapture(expert, "--help", out, err) == 0);
    const std::string helpExpert = readAll(out);
    CHECK(helpExpert.find("gausscode-expert <command>") != std::string::npos);
    CHECK(helpExpert.find("solve") != std::string::npos);
    CHECK(helpExpert.find("perturb") != std::string::npos);
    CHECK(runCapture(easy, "not-a-command", out, err) != 0);
    CHECK(runCapture(easy, "--version", out, err) == 0);
    CHECK(readAll(out).find("gausscode ") != std::string::npos);
    CHECK(runCapture(easy, "job --help", out, err) == 0);
    const std::string jobHelp = readAll(out);
    CHECK(jobHelp.find("usage: gausscode job") != std::string::npos);
    CHECK(jobHelp.find("--omega0") != std::string::npos);
    CHECK(runCapture(easy, "capabilities --help", out, err) == 0);
    const std::string capHelp = readAll(out);
    CHECK(capHelp.find("usage: gausscode capabilities") != std::string::npos);
    CHECK(capHelp.find("--inventory") != std::string::npos);
    CHECK(capHelp.find("--particles") != std::string::npos);
    CHECK(capHelp.find("--omega0") == std::string::npos);
    CHECK(runCapture(easy,
                     "job \"" + (set0 / "deuteron-core.job").string() +
                         "\" --help",
                     out, err, root) == 0);
    CHECK(readAll(out).find("usage: gausscode job") != std::string::npos);
    CHECK(runCapture(easy, "job --check", out, err) != 0);
    CHECK(readAll(err).find("job requires a FILE") != std::string::npos);
    CHECK(runCapture(expert, "solver --help", out, err) != 0);
  }

  // 2. Capabilities: core profile accepted; standard/contact, non-Set-0 and
  // unsupported particle-count contexts rejected through typed engine caps.
  {
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + invCore + "\" --basis \"" +
                         (toys / "deuteron.txt").string() + "\"",
                     out, err) == 0);
    const std::string text = readAll(out);
    CHECK(text.find("engine: analytic-set0-core\n") != std::string::npos);
    CHECK(text.find("profile: core\n") != std::string::npos);
    CHECK(text.find("radii: not-computed\n") != std::string::npos);
    CHECK(text.find("capability: ok\n") != std::string::npos);
    CHECK(text.find("operators: pair.separable\n") != std::string::npos);
    CHECK(text.find("many_body_ranks") == std::string::npos);
    CHECK(text.find("reference_svm: unsupported (A=2)\n") != std::string::npos);
    CHECK(text.find("response_svm: unsupported (A=2)\n") != std::string::npos);
    CHECK(text.find("response_candidate_svm: unsupported (boundary only)\n") !=
          std::string::npos);
    CHECK(text.find("cluster: A=5..6\n") != std::string::npos);
    CHECK(text.find("max_particles: 6\n") != std::string::npos);
    // Legacy snake_case alias still resolves for one release.
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + invCore + "\" --basis \"" +
                         (toys / "deuteron.txt").string() + "\" --force_set 0",
                     out, err) == 0);
    CHECK(
        runCapture(easy,
                   "capabilities --inventory \"" + invCore + "\" --force_set 1",
                   out, err) != 0);
    CHECK(runCapture(easy, "capabilities --inventory \"" + invFull + "\"", out,
                     err) != 0);
    CHECK(readAll(err).find("profile=core") != std::string::npos);
    // R264: A=5/6 contexts are served by the cluster engine.
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + invCore + "\" --basis \"" +
                         (toys / "nalpha.txt").string() + "\"",
                     out, err) == 0);
    const std::string a5CoreText = readAll(out);
    CHECK(a5CoreText.find("particles: 5\n") != std::string::npos);
    CHECK(a5CoreText.find("operators: pair.separable,manybody.scalar\n") !=
          std::string::npos);
    CHECK(a5CoreText.find("cluster: A=5..6\n") != std::string::npos);
    CHECK(a5CoreText.find("capability: ok\n") != std::string::npos);
    CHECK(
        runCapture(easy,
                   "capabilities --inventory \"" + invCore + "\" --particles 7",
                   out, err) != 0);
    CHECK(readAll(err).find("set0-core engine supports A=2..6") !=
          std::string::npos);

    // Per-system core inventories and explicit particle context.
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + invDeuteron +
                         "\" --basis \"" + (toys / "deuteron.txt").string() +
                         "\"",
                     out, err) == 0);
    const std::string deuText = readAll(out);
    CHECK(deuText.find("particles: 2\n") != std::string::npos);
    CHECK(deuText.find("operators: pair.separable\n") != std::string::npos);
    CHECK(deuText.find("many_body_ranks") == std::string::npos);
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + invDeuteron +
                         "\" --particles 2",
                     out, err) == 0);
    const std::string deuNoBasis = readAll(out);
    CHECK(deuNoBasis.find("particles: 2\n") != std::string::npos);
    CHECK(deuNoBasis.find("operators: pair.separable\n") != std::string::npos);
    CHECK(runCapture(easy, "capabilities --inventory \"" + invDeuteron + "\"",
                     out, err) != 0);
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + invDeuteron +
                         "\" --basis \"" + (toys / "deuteron.txt").string() +
                         "\" --particles 3",
                     out, err) != 0);
    CHECK(readAll(err).find("does not match fixture particles") !=
          std::string::npos);
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + invTriton +
                         "\" --basis \"" + (toys / "triton.txt").string() +
                         "\"",
                     out, err) == 0);
    CHECK(readAll(out).find("operators: pair.separable,manybody.scalar\n") !=
          std::string::npos);
    CHECK(readAll(out).find("many_body_ranks: 3..4\n") != std::string::npos);
    CHECK(readAll(out).find("reference_svm: A=3..4\n") != std::string::npos);
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + invAlpha +
                         "\" --basis \"" + (toys / "alpha.txt").string() + "\"",
                     out, err) == 0);
    CHECK(readAll(out).find("operators: pair.separable,manybody.scalar\n") !=
          std::string::npos);
    CHECK(readAll(out).find("reference_svm: A=3..4\n") != std::string::npos);

    // R264 derivative-free A=5/6 core inventories: capabilities succeed
    // through the cluster capable engine.
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + invA5 + "\" --basis \"" +
                         (toys / "nalpha.txt").string() + "\"",
                     out, err) == 0);
    const std::string a5Text = readAll(out);
    CHECK(a5Text.find("system: a5\n") != std::string::npos);
    CHECK(a5Text.find("particles: 5\n") != std::string::npos);
    CHECK(a5Text.find("operators: pair.separable,manybody.scalar\n") !=
          std::string::npos);
    CHECK(a5Text.find("many_body_ranks: 3..4\n") != std::string::npos);
    CHECK(a5Text.find("max_particles: 6\n") != std::string::npos);
    CHECK(a5Text.find("reference_svm: unsupported (A=5)\n") !=
          std::string::npos);
    CHECK(a5Text.find("cluster: A=5..6\n") != std::string::npos);
    CHECK(a5Text.find("capability: ok\n") != std::string::npos);
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + invA5 + "\" --particles 5",
                     out, err) == 0);
    CHECK(readAll(out).find("particles: 5\n") != std::string::npos);
    CHECK(readAll(out).find("cluster: A=5..6\n") != std::string::npos);
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + invA6 + "\" --basis \"" +
                         (toys / "a6.txt").string() + "\"",
                     out, err) == 0);
    const std::string a6Text = readAll(out);
    CHECK(a6Text.find("system: a6\n") != std::string::npos);
    CHECK(a6Text.find("particles: 6\n") != std::string::npos);
    CHECK(a6Text.find("operators: pair.separable,manybody.scalar\n") !=
          std::string::npos);
    CHECK(a6Text.find("cluster: A=5..6\n") != std::string::npos);
    CHECK(a6Text.find("capability: ok\n") != std::string::npos);
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + invA6 + "\" --particles 6",
                     out, err) == 0);
    CHECK(readAll(out).find("particles: 6\n") != std::string::npos);
    CHECK(readAll(out).find("cluster: A=5..6\n") != std::string::npos);
  }

  // 2b. R264 A=5/6 cluster runs: component/channel validation, real
  // solve/record output, and golden rows.
  {
    const std::string a5Toy = (toys / "nalpha.txt").string();
    const std::string a6Toy = (toys / "a6.txt").string();
    CHECK(runCapture(easy,
                     "run --system a5 --basis \"" + a5Toy +
                         "\" --inventory \"" + invA5 +
                         "\" --force-set 0 --omega0 20.0",
                     out, err) != 0);
    CHECK(readAll(err).find("A=5,6 cluster runs require component") !=
          std::string::npos);
    CHECK(runCapture(easy,
                     "run --system a5 --basis \"" + a5Toy +
                         "\" --inventory \"" + invA5 +
                         "\" --force-set 0 --component 4",
                     out, err) != 0);
    CHECK(readAll(err).find("component must be 0..3") != std::string::npos);
    CHECK(runCapture(easy,
                     "run --system a6 --basis \"" + a6Toy +
                         "\" --inventory \"" + invA6 +
                         "\" --force-set 0 --component 6",
                     out, err) != 0);
    CHECK(readAll(err).find("component must be 0..5") != std::string::npos);
    // A=5 defaults to P; explicit P/S runs succeed.
    CHECK(runCapture(easy,
                     "run --system a5 --basis \"" + a5Toy +
                         "\" --inventory \"" + invA5 +
                         "\" --force-set 0 --omega0 20 --component 1 --check",
                     out, err) == 0);
    CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
    CHECK(runCapture(easy,
                     "run --system a5 --basis \"" + a5Toy +
                         "\" --inventory \"" + invA5 +
                         "\" --force-set 0 --omega0 20 --component 1 "
                         "--channel S --check",
                     out, err) == 0);
    // A=6 first slice is L=0 only; any channel is rejected.
    CHECK(runCapture(easy,
                     "run --system a6 --basis \"" + a6Toy +
                         "\" --inventory \"" + invA6 +
                         "\" --force-set 0 --omega0 20 --component 0 --check",
                     out, err) == 0);
    CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
    CHECK(runCapture(easy,
                     "run --system a6 --basis \"" + a6Toy +
                         "\" --inventory \"" + invA6 +
                         "\" --force-set 0 --component 0 --channel S",
                     out, err) != 0);
    CHECK(readAll(err).find("A=6 cluster runs use L=0") != std::string::npos);
    // SD is not a CLI choice yet; job files report it as deferred.
    CHECK(runCapture(easy,
                     "run --system a5 --basis \"" + a5Toy +
                         "\" --inventory \"" + invA5 +
                         "\" --force-set 0 --component 0 --channel SD",
                     out, err) != 0);
    CHECK(readAll(err).find("--channel expects one of P,S") !=
          std::string::npos);
    const fs::path sdJob = dir / "a5-sd.job";
    writeText(sdJob, "system = a5\nbasis = " + a5Toy +
                         "\ninventory = " + invA5 +
                         "\nforce_set = 0\nomega0 = 20.0\ncomponent = 0\n"
                         "channel = SD\n");
    CHECK(runCapture(easy, "job \"" + sdJob.string() + "\" --check", out,
                     err) != 0);
    CHECK(readAll(err).find("SD is deferred") != std::string::npos);
    // component/channel are A=5/6 only.
    CHECK(runCapture(easy,
                     "run --system triton --basis \"" +
                         (toys / "triton.txt").string() + "\" --inventory \"" +
                         invTriton + "\" --force-set 0 --component 0 --check",
                     out, err) != 0);
    CHECK(readAll(err).find("component is only valid for A=5,6") !=
          std::string::npos);
    CHECK(runCapture(easy,
                     "run --system triton --basis \"" +
                         (toys / "triton.txt").string() + "\" --inventory \"" +
                         invTriton + "\" --force-set 0 --channel S --check",
                     out, err) != 0);
    CHECK(readAll(err).find("channel is only valid for A=5,6") !=
          std::string::npos);
    // Committed core jobs parse their cluster keys and check successfully.
    CHECK(runCapture(easy,
                     "job \"" + (set0 / "a5-core.job").string() + "\" --check",
                     out, err, root) == 0);
    CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
    CHECK(runCapture(easy,
                     "job \"" + (set0 / "a6-core.job").string() + "\" --check",
                     out, err, root) == 0);
    CHECK(readAll(out).find("capability: ok\n") != std::string::npos);

    // Service defaults and record fields.
    std::map<std::string, std::string> a5Values = {{"system", "a5"},
                                                   {"component", "2"}};
    const PreparedCoreRun a5Prep = prepareCoreRun(invA5, a5Toy, a5Values, true);
    CHECK(a5Prep.system == "a5");
    CHECK(a5Prep.request.clusterComponent == 2);
    CHECK(a5Prep.request.clusterChannel == "P");
    CHECK(a5Prep.request.cases.size() == 1 &&
          a5Prep.request.cases[0].channel == "A=5 cluster P");
    std::map<std::string, std::string> legacyValues = {
        {"system", "n-alpha"}, {"component", "0"}, {"channel", "S"}};
    bool legacyThrew = false;
    try {
      (void)prepareCoreRun(invA5, a5Toy, legacyValues, true);
    } catch (const std::exception &error) {
      legacyThrew = std::string(error.what()).find("canonical name 'a5'") !=
                    std::string::npos;
    }
    CHECK(legacyThrew);
    const fs::path a5Rec = dir / "a5_cluster.rec";
    writeRunnerRecord(a5Rec.string(), RunnerProfile::Easy, "run", "gausscode",
                      a5Prep.request, a5Toy, a5Prep.basisHash, invA5, "<cli>",
                      nullptr);
    const std::string a5Record = readAll(a5Rec);
    CHECK(recordField(a5Record, "system") == "a5");
    CHECK(recordField(a5Record, "channel") == "P");
    CHECK(recordField(a5Record, "component") == "2");
    CHECK(recordField(a5Record, "status") == "ok");
    CHECK(recordField(a5Record, "diagonal_floor") == "0.0");
    RunRequest floorReq = a5Prep.request;
    floorReq.diagonalFloor = 1e-11;
    const fs::path floorRec = dir / "a5_floor.rec";
    writeRunnerRecord(floorRec.string(), RunnerProfile::Easy, "run",
                      "gausscode", floorReq, a5Toy, a5Prep.basisHash, invA5,
                      "<cli>", nullptr);
    CHECK(recordField(readAll(floorRec), "diagonal_floor") == "1e-11");
    RunRequest emptyA5Channel = a5Prep.request;
    emptyA5Channel.clusterChannel.clear();
    const fs::path a5RecNorm = dir / "a5_cluster_norm.rec";
    writeRunnerRecord(a5RecNorm.string(), RunnerProfile::Easy, "run",
                      "gausscode", emptyA5Channel, a5Toy, a5Prep.basisHash,
                      invA5, "<cli>", nullptr);
    CHECK(recordField(readAll(a5RecNorm), "channel") == "P");
    std::map<std::string, std::string> a6Values = {{"system", "a6"},
                                                   {"component", "5"}};
    const PreparedCoreRun a6Prep = prepareCoreRun(invA6, a6Toy, a6Values, true);
    CHECK(a6Prep.request.clusterComponent == 5);
    CHECK(a6Prep.request.clusterChannel.empty());
    CHECK(a6Prep.request.cases.size() == 1 &&
          a6Prep.request.cases[0].channel == "A=6 cluster L=0");
    const fs::path a6Rec = dir / "a6_cluster.rec";
    writeRunnerRecord(a6Rec.string(), RunnerProfile::Easy, "run", "gausscode",
                      a6Prep.request, a6Toy, a6Prep.basisHash, invA6, "<cli>",
                      nullptr);
    const std::string a6Record = readAll(a6Rec);
    CHECK(recordField(a6Record, "system") == "a6");
    CHECK(recordField(a6Record, "channel") == "L0");
    CHECK(recordField(a6Record, "component") == "5");
  }

  // 2c. R264 derivative-free A=5/6 cluster golden rows via easy CLI.
  {
    const std::vector<GoldenRow> goldens =
        readGolden(set0 / "a5a6-core-golden.txt");
    CHECK(goldens.size() == 3);
    struct ClusterGoldenRun {
      const char *system;
      const char *basis;
      const char *inventory;
      const char *component;
      const char *channel;
    };
    const ClusterGoldenRun runs[] = {
        {"a5", "nalpha.txt", "a5-core.inv", "0", "P"},
        {"a5", "nalpha.txt", "a5-core.inv", "1", "S"},
        {"a6", "a6.txt", "a6-core.inv", "0", nullptr},
    };
    for (size_t i = 0; i < goldens.size(); ++i) {
      const ClusterGoldenRun &run = runs[i];
      const fs::path runCsv = dir / ("cluster_" + std::string(run.system) +
                                     "_" + std::string(run.component) + ".csv");
      const fs::path runRec = dir / ("cluster_" + std::string(run.system) +
                                     "_" + std::string(run.component) + ".rec");
      std::string args = "run --system " + std::string(run.system) +
                         " --basis \"" + (toys / run.basis).string() +
                         "\" --inventory \"" + (set0 / run.inventory).string() +
                         "\" --force-set 0 --omega0 20.0 --component " +
                         run.component;
      if (run.channel)
        args += std::string(" --channel ") + run.channel;
      args += " --csv \"" + runCsv.string() + "\" --record \"" +
              runRec.string() + "\"";
      CHECK(runCapture(easy, args, out, err) == 0);
      const auto rows = readCsv(runCsv);
      CHECK(rows.size() == 2);
      if (rows.size() != 2 || rows[1].size() != 47)
        continue;
      const GoldenRow &g = goldens[i];
      CHECK(rows[1][0] == g.system);
      CHECK(rows[1][1] == g.channel);
      CHECK(std::stoi(rows[1][5]) == g.referenceRank);
      CHECK(std::stoi(rows[1][6]) == g.totalRank);
      CHECK(std::stoi(rows[1][7]) == g.responseDimension);
      CHECK_CLOSE(std::stod(rows[1][8]), g.e0, 1e-9);
      CHECK_CLOSE(std::stod(rows[1][9]), g.e1, 1e-9);
      CHECK_CLOSE(std::stod(rows[1][12]), g.e2, 1e-9);
      CHECK_CLOSE(std::stod(rows[1][13]), g.cumulative, 1e-9);
      for (int col = 14; col <= 19; ++col)
        CHECK(rows[1][col] == "n/a");
      CHECK(rows[1][25] == "off");
      CHECK(rows[1][26] == "0");
      const std::string expectedParam =
          std::string("example-set0-core-") + run.system;
      CHECK(rows[1][43] == expectedParam);
      const std::string recText = readAll(runRec);
      CHECK(recordField(recText, "system") == run.system);
      CHECK(recordField(recText, "channel") ==
            (run.channel ? std::string(run.channel) : std::string("L0")));
      CHECK(recordField(recText, "component") == run.component);
      CHECK(recordField(recText, "status") == "ok");
    }
    // Default A=5 job uses P component 0 and matches the P golden row.
    const fs::path jobCsv = dir / "a5_job.csv";
    CHECK(runCapture(easy,
                     "job \"" + (set0 / "a5-core.job").string() + "\" csv=\"" +
                         jobCsv.string() + "\"",
                     out, err, root) == 0);
    const auto rows = readCsv(jobCsv);
    CHECK(rows.size() == 2 && rows[1].size() == 47);
    if (rows.size() == 2 && rows[1].size() == 47)
      CHECK_CLOSE(std::stod(rows[1][8]), goldens[0].e0, 1e-9);
    const fs::path a6JobCsv = dir / "a6_job.csv";
    CHECK(runCapture(easy,
                     "job \"" + (set0 / "a6-core.job").string() + "\" csv=\"" +
                         a6JobCsv.string() + "\"",
                     out, err, root) == 0);
    const auto rows6 = readCsv(a6JobCsv);
    CHECK(rows6.size() == 2 && rows6[1].size() == 47);
    if (rows6.size() == 2 && rows6[1].size() == 47)
      CHECK_CLOSE(std::stod(rows6[1][8]), goldens[2].e0, 1e-9);
    // Expert A=5 cluster parity with the easy P golden row.
    const fs::path expertCsv = dir / "cluster_expert_a5.csv";
    const fs::path expertRec = dir / "cluster_expert_a5.rec";
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "nalpha.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 "
                         "--pair-w1 -12,1.7,-6,1.7 "
                         "--term-w1 3,2.0,-4.0 --term-w1 4,1.2,1.5 "
                         "--component 0 --channel P --omega0 20.0 "
                         "--csv \"" +
                         expertCsv.string() + "\" --record \"" +
                         expertRec.string() + "\"",
                     out, err) == 0);
    const auto expertRows = readCsv(expertCsv);
    CHECK(expertRows.size() == 2 && expertRows[1].size() == 47);
    if (expertRows.size() == 2 && expertRows[1].size() == 47) {
      CHECK(expertRows[1][0] == "a5");
      CHECK(expertRows[1][1] == "A=5 cluster P");
      CHECK_CLOSE(std::stod(expertRows[1][8]), goldens[0].e0, 1e-9);
      CHECK_CLOSE(std::stod(expertRows[1][9]), goldens[0].e1, 1e-9);
      CHECK_CLOSE(std::stod(expertRows[1][12]), goldens[0].e2, 1e-9);
    }
    const std::string expertRecText = readAll(expertRec);
    CHECK(recordField(expertRecText, "profile") == "explicit");
    CHECK(recordField(expertRecText, "channel") == "P");
    CHECK(recordField(expertRecText, "component") == "0");
    // Expert A=5 S and A=6 L=0 parity with the golden rows.
    const fs::path expertSCsv = dir / "cluster_expert_a5_s.csv";
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "nalpha.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 "
                         "--pair-w1 -12,1.7,-6,1.7 "
                         "--term-w1 3,2.0,-4.0 --term-w1 4,1.2,1.5 "
                         "--component 1 --channel S --omega0 20.0 --csv \"" +
                         expertSCsv.string() + "\"",
                     out, err) == 0);
    const auto expertSRows = readCsv(expertSCsv);
    CHECK(expertSRows.size() == 2 && expertSRows[1].size() == 47);
    if (expertSRows.size() == 2 && expertSRows[1].size() == 47) {
      CHECK(expertSRows[1][1] == "A=5 cluster S");
      CHECK_CLOSE(std::stod(expertSRows[1][8]), goldens[1].e0, 1e-9);
      CHECK_CLOSE(std::stod(expertSRows[1][9]), goldens[1].e1, 1e-9);
      CHECK_CLOSE(std::stod(expertSRows[1][12]), goldens[1].e2, 1e-9);
    }
    const fs::path expertA6Csv = dir / "cluster_expert_a6.csv";
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "a6.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 "
                         "--pair-w1 -12,1.7,-6,1.7 "
                         "--term-w1 3,2.0,-4.0 --term-w1 4,1.2,1.5 "
                         "--component 0 --omega0 20.0 --csv \"" +
                         expertA6Csv.string() + "\"",
                     out, err) == 0);
    const auto expertA6Rows = readCsv(expertA6Csv);
    CHECK(expertA6Rows.size() == 2 && expertA6Rows[1].size() == 47);
    if (expertA6Rows.size() == 2 && expertA6Rows[1].size() == 47) {
      CHECK(expertA6Rows[1][1] == "A=6 cluster L=0");
      CHECK_CLOSE(std::stod(expertA6Rows[1][8]), goldens[2].e0, 1e-9);
      CHECK_CLOSE(std::stod(expertA6Rows[1][9]), goldens[2].e1, 1e-9);
      CHECK_CLOSE(std::stod(expertA6Rows[1][12]), goldens[2].e2, 1e-9);
    }
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "a6.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 --component 6 --check",
                     out, err) != 0);
    CHECK(readAll(err).find("component must be 0..5") != std::string::npos);
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "a6.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 --component 0 "
                         "--channel S --check",
                     out, err) != 0);
    CHECK(readAll(err).find("A=6 cluster runs use L=0") != std::string::npos);
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "a6.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 --component 0 "
                         "--omega0 0 --check",
                     out, err) != 0);
    CHECK(readAll(err).find("positive trap") != std::string::npos);
  }

  // 3. Set-0 core golden rows for A=2,3,4 via job files: numeric baseline,
  // explicit n/a radii, contact-free target labels.
  const std::vector<GoldenRow> goldens = readGolden(set0 / "core-golden.txt");
  CHECK(goldens.size() == 4);
  const char *systems[] = {"deuteron", "triton", "alpha"};
  size_t goldenIndex = 0;
  for (const char *system : systems) {
    const fs::path job = set0 / (std::string(system) + "-core.job");
    const fs::path outCsv = dir / (std::string(system) + ".csv");
    CHECK(runCapture(easy,
                     "job \"" + job.string() + "\" csv=\"" + outCsv.string() +
                         "\"",
                     out, err, root) == 0);
    const auto rows = readCsv(outCsv);
    const int expectedRows = std::string(system) == "deuteron" ? 2 : 1;
    CHECK((int)rows.size() == expectedRows + 1);
    if ((int)rows.size() != expectedRows + 1)
      continue;
    for (int r = 1; r <= expectedRows; ++r) {
      CHECK(rows[r].size() == 47);
      if (rows[r].size() != 47)
        continue;
      const GoldenRow &g = goldens.at(goldenIndex++);
      CHECK(rows[r][0] == g.system);
      CHECK(rows[r][1] == g.channel);
      CHECK(std::stoi(rows[r][5]) == g.referenceRank);
      CHECK(std::stoi(rows[r][6]) == g.totalRank);
      CHECK(std::stoi(rows[r][7]) == g.responseDimension);
      CHECK_CLOSE(std::stod(rows[r][8]), g.e0, 1e-9);
      CHECK_CLOSE(std::stod(rows[r][9]), g.e1, 1e-9);
      CHECK_CLOSE(std::stod(rows[r][12]), g.e2, 1e-9);
      CHECK_CLOSE(std::stod(rows[r][13]), g.cumulative, 1e-9);
      for (int col = 14; col <= 19; ++col)
        CHECK(rows[r][col] == "n/a");
      CHECK(rows[r][20] == "false");
      CHECK(rows[r][25] == "off");
      CHECK(rows[r][26] == "0");
      const std::string expectedParam =
          std::string("example-set0-core-") + system;
      CHECK(rows[r][43] == expectedParam);
      if (std::string(system) == "deuteron") {
        CHECK(rows[r][23] == "none");
        CHECK(rows[r][44] == "none");
      } else {
        CHECK(rows[r][23] == "W1");
        CHECK(rows[r][44] == "H0,W1");
      }
      for (const std::string &field : rows[r]) {
        CHECK(field.find("c1s0-w1") == std::string::npos);
        CHECK(field.find("c3s1-w1") == std::string::npos);
      }
    }
  }
  CHECK(goldenIndex == goldens.size());

  // 4. High-level `run` with table output, explicit n/a radii, record
  // metadata, preflight validation and job-mode flag overrides.
  {
    CHECK(runCapture(easy,
                     "run --system alpha --basis \"" +
                         (toys / "alpha.txt").string() + "\" --inventory \"" +
                         invAlpha +
                         "\" --force-set 0 --omega0 0.0 --format table "
                         "--record \"" +
                         rec.string() + "\"",
                     out, err) == 0);
    const std::string table = readAll(out);
    CHECK(table.find("system: alpha\n") != std::string::npos);
    CHECK(table.find("force set: 0 (su4-common, example-set0-core-alpha)\n") !=
          std::string::npos);
    CHECK(table.find("r_m") != std::string::npos);
    CHECK(table.find("n/a") != std::string::npos);
    CHECK(table.find("r_ch") != std::string::npos);
    const std::string record = readAll(rec);
    CHECK(record.rfind("record: mode=two-runner-easy ", 0) == 0);
    CHECK(record.find("; ") == std::string::npos);
    CHECK(recordField(record, "program") == "gausscode");
    CHECK(recordField(record, "command") == "run");
    CHECK(recordField(record, "system") == "alpha");
    CHECK(recordField(record, "profile") == "core");
    CHECK(recordField(record, "force_set") == "0");
    CHECK(recordField(record, "radii") == "not-computed");
    CHECK(recordField(record, "status") == "ok");
    CHECK(!recordField(record, "code_version").empty());

    CHECK(runCapture(easy,
                     "job \"" + (set0 / "deuteron-core.job").string() +
                         "\" --check",
                     out, err, root) == 0);
    CHECK(readAll(out).find("engine: analytic-set0-core\n") !=
          std::string::npos);
    CHECK(readAll(out).find("radii: not-computed\n") != std::string::npos);
    CHECK(runCapture(easy,
                     "job \"" + (set0 / "deuteron-core.job").string() +
                         "\" --omega0 0.5 --check",
                     out, err, root) == 0);
    CHECK(runCapture(easy,
                     "job \"" + (set0 / "deuteron-core.job").string() +
                         "\" --explain",
                     out, err, root) == 0);
    const std::string explain = readAll(out);
    CHECK(explain.find("cases: 2\n") != std::string::npos);
    CHECK(explain.find("radii: not-computed\n") != std::string::npos);

    // Job-mode CLI flags override file keys across the full option set.
    const fs::path jobCsv = dir / "job_flags.csv";
    const fs::path jobRec = dir / "job_flags.rec";
    CHECK(runCapture(easy,
                     "job \"" + (set0 / "triton-core.job").string() +
                         "\" --basis \"" + (toys / "triton.txt").string() +
                         "\" --inventory \"" + invTriton +
                         "\" --system triton --force-set 0 --omega0 0.0 "
                         "--levels 1 --sector 0,1,1,1,1 --two-mt 1 "
                         "--stop-at W1 --overlap-tolerance 1e-8 "
                         "--format csv --csv \"" +
                         jobCsv.string() + "\" --record \"" + jobRec.string() +
                         "\"",
                     out, err, root) == 0);
    CHECK(readCsv(jobCsv).size() == 2);
    const std::string jobRecord = readAll(jobRec);
    CHECK(recordField(jobRecord, "program") == "gausscode");
    CHECK(recordField(jobRecord, "command") == "job");
    CHECK(recordField(jobRecord, "system") == "triton");
    CHECK(recordField(jobRecord, "force_set") == "0");
    CHECK(recordField(jobRecord, "orbital_l") == "0");
    CHECK(recordField(jobRecord, "two_mt") == "1");
    CHECK(recordField(jobRecord, "two_j") == "1");
    CHECK(recordField(jobRecord, "stop_at") == "W1");
    CHECK(recordField(jobRecord, "radii") == "not-computed");
    CHECK(recordField(jobRecord, "status") == "ok");
    CHECK(recordField(jobRecord, "job").find("triton-core.job") !=
          std::string::npos);
  }

  // 5. Radius-dependent options/job keys and standard/table inventories are
  // rejected by the core profile; conflict policy is enforced.
  {
    CHECK(runCapture(easy,
                     "run --system deuteron --basis \"" +
                         (toys / "deuteron.txt").string() +
                         "\" --inventory \"" + invCore +
                         "\" --force-set 0 --matter-radius",
                     out, err) != 0);
    CHECK(readAll(err).find("unrecognized option") != std::string::npos);
    const fs::path radiusJob = dir / "radius.job";
    writeText(radiusJob, "system = deuteron\nbasis = \"" +
                             (toys / "deuteron.txt").string() +
                             "\"\ninventory = \"" + invCore +
                             "\"\nforce_set = 0\nmatter_radius = 1.0\n");
    CHECK(runCapture(easy, "job \"" + radiusJob.string() + "\"", out, err) !=
          0);
    CHECK(readAll(err).find("unknown job key 'matter_radius'") !=
          std::string::npos);
    CHECK(runCapture(easy,
                     "run --system deuteron --basis \"" +
                         (toys / "deuteron.txt").string() +
                         "\" --inventory \"" + invFull + "\" --force-set 0",
                     out, err) != 0);
    CHECK(readAll(err).find("profile=core") != std::string::npos);
    const std::string invSet1 = (base / "set1" / "set1.inv").string();
    CHECK(runCapture(easy,
                     "run --system triton --basis \"" +
                         (toys / "triton.txt").string() + "\" --inventory \"" +
                         invSet1 + "\" --force-set 1",
                     out, err) != 0);
    CHECK(readAll(err).find("profile=core") != std::string::npos);
    CHECK(runCapture(easy,
                     "run --system deuteron --basis \"" +
                         (toys / "deuteron.txt").string() +
                         "\" --inventory \"" + invCore + "\" --check --explain",
                     out, err) != 0);
    CHECK(readAll(err).find("cannot be combined") != std::string::npos);
    // R265 gausscode-owned core reader rejects contacts/tables and
    // non-Set-0 profile=core inventories.
    const fs::path coreContact = dir / "core-contact.inv";
    writeText(coreContact,
              readAll(invCore) +
                  "term label=c1s0-w1 kind=DerivativeContact channel=1S0 "
                  "placement=W1 strength=0.0 regulator=none source=test\n");
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + coreContact.string() +
                         "\" --particles 2",
                     out, err) != 0);
    CHECK(
        readAll(err).find("profile=core does not support DerivativeContact") !=
        std::string::npos);
    const fs::path coreSet1 = dir / "core-set1.inv";
    std::string coreSet1Text = readAll(invCore);
    const size_t forceSetPos = coreSet1Text.find("force_set = 0");
    if (forceSetPos != std::string::npos)
      coreSet1Text.replace(forceSetPos, std::string("force_set = 0").size(),
                           "force_set = 1");
    writeText(coreSet1, coreSet1Text);
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + coreSet1.string() +
                         "\" --particles 5",
                     out, err) != 0);
    CHECK(readAll(err).find("profile=core Set-0") != std::string::npos);
    // R266 CoreForceSet compatibility: vc/vsigma W1 pair and common H0
    // scattering targets match the cgv2 core-profile schema subset.
    std::string vcText = readAll(invCore);
    const std::string oldPair =
        "term label=pair-w1 kind=SeparablePair placement=W1 "
        "singlet_strength=-12.0 triplet_strength=-6.0 range_fm=1.7 "
        "regulator=separable source=example";
    const std::string newPair =
        "term label=pair-w1 kind=SeparablePair placement=W1 vc=-7.5 "
        "vsigma=1.5 range_fm=1.7 regulator=separable source=example";
    const size_t pairPos = vcText.find(oldPair);
    CHECK(pairPos != std::string::npos);
    if (pairPos != std::string::npos)
      vcText.replace(pairPos, oldPair.size(), newPair);
    const fs::path coreVC = dir / "core-vc.inv";
    writeText(coreVC, vcText);
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + coreVC.string() +
                         "\" --particles 2",
                     out, err) == 0);
    const CoreForceSet vcSet = readCoreForceSetInventory(coreVC.string());
    CHECK_CLOSE(vcSet.w1Pair.singletMev, -12.0, 1e-12);
    CHECK_CLOSE(vcSet.w1Pair.tripletMev, -6.0, 1e-12);
    std::string targetText = readAll(invCore);
    const std::string oldH0 =
        "term label=nn-h0 kind=NNCommon placement=H0 strength=-17.0 "
        "range_fm=2.0 regulator=none source=example";
    const std::string newH0 =
        "term label=nn-h0 kind=NNCommon placement=H0 "
        "a_fm=-10.886322436605914 range_fm=1.7 regulator=none source=example";
    const size_t h0Pos = targetText.find(oldH0);
    CHECK(h0Pos != std::string::npos);
    if (h0Pos != std::string::npos)
      targetText.replace(h0Pos, oldH0.size(), newH0);
    const fs::path coreTarget = dir / "core-target.inv";
    writeText(coreTarget, targetText);
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + coreTarget.string() +
                         "\" --particles 2",
                     out, err) == 0);
    const CoreForceSet targetSet =
        readCoreForceSetInventory(coreTarget.string());
    SeparableScatteringTarget expectedTarget;
    expectedTarget.aFm = -10.886322436605914;
    expectedTarget.rangeFm = 1.7;
    const SeparablePairSolution expectedSol =
        resolveSeparableTargets(expectedTarget, separableK(PhysConst{}));
    CHECK_CLOSE(targetSet.h0Pair.singletMev, expectedSol.strengthMev, 1e-12);
    CHECK_CLOSE(targetSet.h0Pair.singletRangeFm, 1.7, 1e-12);
    const std::string mixedH0 =
        "term label=nn-h0 kind=NNCommon placement=H0 a_fm=-10.886322436605914 "
        "strength=-17.0 range_fm=2.0 regulator=none source=example";
    std::string mixedText = readAll(invCore);
    const size_t mixPos = mixedText.find(oldH0);
    if (mixPos != std::string::npos)
      mixedText.replace(mixPos, oldH0.size(), mixedH0);
    const fs::path coreMixed = dir / "core-mixed.inv";
    writeText(coreMixed, mixedText);
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + coreMixed.string() +
                         "\" --particles 2",
                     out, err) != 0);
    CHECK(readAll(err).find("NNCommon mixes targets with strength=") !=
          std::string::npos);
    // Per-channel target/range fields and unsupported SeparablePair target
    // fields produce explicit profile=core errors.
    auto writeReplaced = [&](const fs::path &path, const std::string &oldText,
                             const std::string &newText) {
      std::string text = readAll(invCore);
      const size_t pos = text.find(oldText);
      CHECK(pos != std::string::npos);
      if (pos != std::string::npos)
        text.replace(pos, oldText.size(), newText);
      writeText(path, text);
    };
    const fs::path corePerChannelH0 = dir / "core-per-channel-h0.inv";
    writeReplaced(
        corePerChannelH0, oldH0,
        "term label=nn-h0 kind=NNCommon placement=H0 singlet_a_fm=-10.0 "
        "range_fm=1.7 regulator=none source=example");
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + corePerChannelH0.string() +
                         "\" --particles 2",
                     out, err) != 0);
    CHECK(readAll(err).find(
              "profile=core does not support term field 'singlet_a_fm'") !=
          std::string::npos);
    const fs::path corePerChannelW1 = dir / "core-per-channel-w1.inv";
    writeReplaced(corePerChannelW1, oldPair,
                  "term label=pair-w1 kind=SeparablePair placement=W1 "
                  "singlet_a_fm=-12.0 triplet_a_fm=-6.0 range_fm=1.7 "
                  "regulator=separable source=example");
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + corePerChannelW1.string() +
                         "\" --particles 2",
                     out, err) != 0);
    CHECK(readAll(err).find(
              "profile=core does not support term field 'singlet_a_fm'") !=
          std::string::npos);
    const fs::path coreW1Target = dir / "core-w1-target.inv";
    writeReplaced(coreW1Target, oldPair,
                  "term label=pair-w1 kind=SeparablePair placement=W1 "
                  "a_fm=-10.886322436605914 range_fm=1.7 "
                  "regulator=separable source=example");
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + coreW1Target.string() +
                         "\" --particles 2",
                     out, err) != 0);
    CHECK(readAll(err).find("SeparablePair does not take a_fm/re_fm") !=
          std::string::npos);
    std::string vcMixText = readAll(invCore);
    const size_t vcMixPos = vcMixText.find(oldPair);
    if (vcMixPos != std::string::npos)
      vcMixText.replace(
          vcMixPos, oldPair.size(),
          "term label=pair-w1 kind=SeparablePair placement=W1 vc=-7.5 "
          "vsigma=1.5 singlet_strength=-12.0 triplet_strength=-6.0 "
          "range_fm=1.7 regulator=separable source=example");
    const fs::path coreVCMix = dir / "core-vc-mix.inv";
    writeText(coreVCMix, vcMixText);
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + coreVCMix.string() +
                         "\" --particles 2",
                     out, err) != 0);
    CHECK(readAll(err).find("mixes singlet/triplet and vc/vsigma") !=
          std::string::npos);
    // pieces=incremental is part of the supported core schema subset.
    const fs::path corePieces = dir / "core-pieces.inv";
    writeText(corePieces, readAll(invCore) + "pieces = incremental\n");
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + corePieces.string() +
                         "\" --particles 2",
                     out, err) == 0);
    const fs::path coreBadPieces = dir / "core-bad-pieces.inv";
    writeText(coreBadPieces, readAll(invCore) + "pieces = cumulative\n");
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + coreBadPieces.string() +
                         "\" --particles 2",
                     out, err) != 0);
    CHECK(readAll(err).find("pieces = incremental") != std::string::npos);
    CHECK(
        runCapture(easy,
                   "capabilities --inventory \"" + invSet1 + "\" --force-set 0",
                   out, err) != 0);
    CHECK(readAll(err).find("expected force_set 0, file has 1") !=
          std::string::npos);
  }

  // 5b. Remaining high-level run options parsed and handled.
  {
    CHECK(runCapture(easy,
                     "run --system triton --basis \"" +
                         (toys / "triton.txt").string() + "\" --inventory \"" +
                         invCore +
                         "\" --force-set 0 --omega0 0.0 --levels 1 "
                         "--sector 0,1,1,1,1 --two-mt 1 --stop-at W1 "
                         "--overlap-tolerance 1e-8 --format csv",
                     out, err) == 0);
    CHECK(readAll(out).find("triton,") != std::string::npos);
    CHECK(readAll(out).find(",false,") != std::string::npos);
  }

  // 5c. R269 analytic W1 S-wave DerivativePair parsing, warnings and
  // expert flag.
  {
    const std::string derivLine =
        "term label=c2-w1 kind=DerivativePair placement=W1 "
        "derivative_singlet_strength=0.08 derivative_triplet_strength=-0.03 "
        "range_fm=1.7 regulator=separable source=example\n";
    const fs::path coreDeriv = dir / "core-deriv.inv";
    writeText(coreDeriv, readAll(invCore) + derivLine);
    const CoreForceSet derivSet = readCoreForceSetInventory(coreDeriv.string());
    CHECK(derivSet.w1Derivative.has_value());
    if (derivSet.w1Derivative) {
      CHECK(derivSet.w1Derivative->label == "c2-w1");
      CHECK_CLOSE(derivSet.w1Derivative->singletC2MevFm2, 0.08, 1e-12);
      CHECK_CLOSE(derivSet.w1Derivative->tripletC2MevFm2, -0.03, 1e-12);
      CHECK_CLOSE(derivSet.w1Derivative->rangeFm, 1.7, 1e-12);
    }
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + coreDeriv.string() +
                         "\" --particles 2",
                     out, err) == 0);
    CHECK(readAll(out).find("operators: pair.separable,pair.derivative\n") !=
          std::string::npos);
    CHECK(readAll(err).find("W1 SeparablePair range differs from H0 pair "
                            "range") != std::string::npos);
    CHECK(readAll(err).find("DerivativePair range differs") ==
          std::string::npos);
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + coreDeriv.string() +
                         "\" --basis \"" + (toys / "triton.txt").string() +
                         "\"",
                     out, err) == 0);
    CHECK(readAll(out).find(
              "operators: pair.separable,pair.derivative,manybody.scalar\n") !=
          std::string::npos);
    const fs::path derivRec = dir / "deriv.rec";
    CHECK(runCapture(easy,
                     "run --system triton --basis \"" +
                         (toys / "triton.txt").string() + "\" --inventory \"" +
                         coreDeriv.string() +
                         "\" --force-set 0 --omega0 0.0 --record \"" +
                         derivRec.string() + "\"",
                     out, err) == 0);
    CHECK(recordField(readAll(derivRec), "range_warnings") == "w1_h0");

    const fs::path coreDerivMismatch = dir / "core-deriv-mismatch.inv";
    writeText(coreDerivMismatch,
              readAll(invCore) +
                  "term label=c2-w1 kind=DerivativePair placement=W1 "
                  "derivative_singlet_strength=0.08 "
                  "derivative_triplet_strength=-0.03 range_fm=2.0 "
                  "regulator=separable source=example\n");
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" +
                         coreDerivMismatch.string() + "\" --particles 2",
                     out, err) == 0);
    CHECK(readAll(err).find("DerivativePair range differs from W1 "
                            "SeparablePair range") != std::string::npos);
    CHECK(readAll(err).find("W1 SeparablePair range differs from H0 pair "
                            "range") != std::string::npos);

    const fs::path expertDerivCsv = dir / "expert_deriv.csv";
    const fs::path expertDerivRec = dir / "expert_deriv.rec";
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "nalpha.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 "
                         "--pair-w1 -12,1.7,-6,1.7 "
                         "--derivative-pair 0.08,-0.03,1.7 "
                         "--component 0 --channel P --omega0 20.0 "
                         "--csv \"" +
                         expertDerivCsv.string() + "\" --record \"" +
                         expertDerivRec.string() + "\"",
                     out, err) == 0);
    const auto expertDerivRows = readCsv(expertDerivCsv);
    CHECK(expertDerivRows.size() == 2 && expertDerivRows[1].size() == 47);
    CHECK(recordField(readAll(expertDerivRec), "range_warnings") == "w1_h0");
    CHECK(readAll(err).find("W1 SeparablePair range differs from H0 pair "
                            "range") != std::string::npos);
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "nalpha.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 "
                         "--derivative-pair 0.08,1.7 --check",
                     out, err) != 0);
    CHECK(readAll(err).find("expects c2s,c2t,range") != std::string::npos);
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "deuteron.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 "
                         "--derivative-pair 0.08,-0.03,1.7 "
                         "--derivative-pair 0.04,-0.03,1.7 --check",
                     out, err) != 0);
    CHECK(runCapture(expert,
                     "solve --basis \"" + (toys / "deuteron.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 "
                         "--derivative-pair 0.08,-0.03,1.7 --csv \"" +
                         expertDerivCsv.string() + "\"",
                     out, err) == 0);
    CHECK(readCsv(expertDerivCsv).size() == 3);

    const fs::path coreDerivLegacy = dir / "core-deriv-legacy.inv";
    writeText(coreDerivLegacy,
              readAll(invCore) +
                  "term label=c2-w1 kind=DerivativePair placement=W1 "
                  "derivative_singlet_strength=0.08 "
                  "derivative_triplet_strength=-0.03 range_fm=1.7 "
                  "strength=-0.5 regulator=separable source=example\n");
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + coreDerivLegacy.string() +
                         "\" --particles 2",
                     out, err) != 0);
    CHECK(readAll(err).find("DerivativePair does not take 'strength'") !=
          std::string::npos);
    const fs::path coreDerivH0 = dir / "core-deriv-h0.inv";
    writeText(coreDerivH0,
              readAll(invCore) +
                  "term label=c2-w1 kind=DerivativePair placement=H0 "
                  "derivative_singlet_strength=0.08 "
                  "derivative_triplet_strength=-0.03 range_fm=1.7 "
                  "regulator=separable source=example\n");
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + coreDerivH0.string() +
                         "\" --particles 2",
                     out, err) != 0);
    CHECK(readAll(err).find("DerivativePair must be placed in W1") !=
          std::string::npos);
    const fs::path coreDerivRange = dir / "core-deriv-range.inv";
    writeText(coreDerivRange,
              readAll(invCore) +
                  "term label=c2-w1 kind=DerivativePair placement=W1 "
                  "derivative_singlet_strength=0.08 "
                  "derivative_triplet_strength=-0.03 range_fm=0 "
                  "regulator=separable source=example\n");
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + coreDerivRange.string() +
                         "\" --particles 2",
                     out, err) != 0);
    CHECK(readAll(err).find("range_fm > 0") != std::string::npos);
    const fs::path coreDerivDup = dir / "core-deriv-dup.inv";
    writeText(coreDerivDup,
              readAll(invCore) + derivLine +
                  "term label=c2b-w1 kind=DerivativePair placement=W1 "
                  "derivative_singlet_strength=0.04 "
                  "derivative_triplet_strength=-0.03 range_fm=1.7 "
                  "regulator=separable source=example\n");
    CHECK(runCapture(easy,
                     "capabilities --inventory \"" + coreDerivDup.string() +
                         "\" --particles 2",
                     out, err) != 0);
    CHECK(readAll(err).find("only one W1 DerivativePair") != std::string::npos);
  }

  // 5d. R269 dedicated Set-0 core DerivativePair inventories and golden
  // rows.
  {
    const std::vector<GoldenRow> goldens =
        readGolden(set0 / "core-c2-golden.txt");
    CHECK(goldens.size() == 7);
    struct C2Run {
      const char *system;
      const char *basis;
      const char *inventory;
      const char *component;
      const char *channel;
      const char *omega0;
      int rowOffset;
      int rows;
    };
    const C2Run runs[] = {
        {"deuteron", "deuteron.txt", "deuteron-core-c2.inv", nullptr, nullptr,
         "0.5", 0, 2},
        {"triton", "triton.txt", "triton-core-c2.inv", nullptr, nullptr, "0.0",
         2, 1},
        {"alpha", "alpha.txt", "alpha-core-c2.inv", nullptr, nullptr, "0.0", 3,
         1},
        {"a5", "nalpha.txt", "a5-core-c2.inv", "0", "P", "20.0", 4, 1},
        {"a5", "nalpha.txt", "a5-core-c2.inv", "1", "S", "20.0", 5, 1},
        {"a6", "a6.txt", "a6-core-c2.inv", "0", nullptr, "20.0", 6, 1},
    };
    for (const C2Run &run : runs) {
      const fs::path runCsv = dir / ("c2_" + std::string(run.system) + "_" +
                                     std::to_string(run.rowOffset) + ".csv");
      const fs::path runRec = dir / ("c2_" + std::string(run.system) + "_" +
                                     std::to_string(run.rowOffset) + ".rec");
      std::string args = "run --system " + std::string(run.system) +
                         " --basis \"" + (toys / run.basis).string() +
                         "\" --inventory \"" + (set0 / run.inventory).string() +
                         "\" --force-set 0 --omega0 " + run.omega0;
      if (run.component)
        args += std::string(" --component ") + run.component;
      if (run.channel)
        args += std::string(" --channel ") + run.channel;
      args += " --csv \"" + runCsv.string() + "\" --record \"" +
              runRec.string() + "\"";
      CHECK(runCapture(easy, args, out, err) == 0);
      CHECK(readAll(err).find("warning") == std::string::npos);
      const auto rows = readCsv(runCsv);
      CHECK((int)rows.size() == run.rows + 1);
      if ((int)rows.size() != run.rows + 1)
        continue;
      for (int r = 0; r < run.rows; ++r) {
        const auto &csvRow = rows[(size_t)r + 1];
        if (csvRow.size() != 47)
          continue;
        const GoldenRow &g = goldens[(size_t)run.rowOffset + (size_t)r];
        CHECK(csvRow[0] == g.system);
        CHECK(csvRow[1] == g.channel);
        CHECK(std::stoi(csvRow[5]) == g.referenceRank);
        CHECK(std::stoi(csvRow[6]) == g.totalRank);
        CHECK(std::stoi(csvRow[7]) == g.responseDimension);
        CHECK_CLOSE(std::stod(csvRow[8]), g.e0, 1e-9);
        CHECK_CLOSE(std::stod(csvRow[9]), g.e1, 1e-9);
        CHECK_CLOSE(std::stod(csvRow[12]), g.e2, 1e-9);
        CHECK_CLOSE(std::stod(csvRow[13]), g.cumulative, 1e-9);
        const std::string expectedParam =
            std::string("example-set0-core-") + run.system + "-c2";
        CHECK(csvRow[43] == expectedParam);
      }
      const std::string recText = readAll(runRec);
      CHECK(recordField(recText, "status") == "ok");
      CHECK(recText.find("range_warnings=") == std::string::npos);
    }
  }

  // 6. Low-level expert explicit analytic `perturb`: parity with high-level
  // Set-0 core triton (energies/ranks/response/n/a radii) plus record.
  {
    const fs::path expertCsv = dir / "expert_triton.csv";
    const fs::path expertRec = dir / "expert_triton.rec";
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "triton.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 "
                         "--pair-w1 -12,1.7,-6,1.7 "
                         "--term 3,1.0,12.1012896718457 "
                         "--term-w1 3,2.0,-4.0 --term-w1 4,1.2,1.5 "
                         "--sector 0,1,1,1,1 --omega0 0.0 --csv \"" +
                         expertCsv.string() + "\" --record \"" +
                         expertRec.string() + "\"",
                     out, err) == 0);
    const auto expertRows = readCsv(expertCsv);
    CHECK(expertRows.size() == 2);
    const fs::path coreCsv = dir / "core_triton.csv";
    CHECK(runCapture(easy,
                     "run --system triton --basis \"" +
                         (toys / "triton.txt").string() + "\" --inventory \"" +
                         invTriton + "\" --force-set 0 --omega0 0.0 --csv \"" +
                         coreCsv.string() + "\"",
                     out, err) == 0);
    const auto coreRows = readCsv(coreCsv);
    CHECK(expertRows.size() == 2 && coreRows.size() == 2);
    if (expertRows.size() == 2 && coreRows.size() == 2 &&
        expertRows[1].size() == 47 && coreRows[1].size() == 47) {
      for (int col = 2; col <= 13; ++col)
        CHECK(expertRows[1][col] == coreRows[1][col]);
      for (int col = 14; col <= 19; ++col) {
        CHECK(expertRows[1][col] == "n/a");
        CHECK(coreRows[1][col] == "n/a");
      }
    }
    const std::string record = readAll(expertRec);
    CHECK(record.rfind("record: mode=two-runner-expert ", 0) == 0);
    CHECK(recordField(record, "program") == "gausscode-expert");
    CHECK(recordField(record, "command") == "perturb");
    CHECK(recordField(record, "profile") == "explicit");
    CHECK(recordField(record, "force_set") == "-");
    CHECK(recordField(record, "orbital_l") == "0");
    CHECK(recordField(record, "two_j") == "1");
    CHECK(recordField(record, "radii") == "not-computed");
    CHECK(recordField(record, "inventory_sha256") == "-");
    CHECK(recordField(record, "status") == "ok");

    // R279: A=3 explicit L=1 sector parses and selects the direction-bearing
    // fixture basis through RunnerServices (validate only).
    const fs::path triL1 = base / "bases" / "triton_l1_320.txt";
    CHECK(runCapture(expert,
                     "perturb --basis \"" + triL1.string() +
                         "\" --pair-h0 -17,2,-17,2 --pair-w1 -12,1.7,-6,1.7 "
                         "--term 3,1.0,12.1012896718457 --term-w1 3,2.0,-4.0 "
                         "--sector 1,1,3,3,-1 --two-mt -3 --omega0 5.0 --check",
                     out, err) == 0);
    const std::string l1Check = readAll(out);
    CHECK(l1Check.find("profile: explicit\n") != std::string::npos);
    CHECK(l1Check.find("particles: 3\n") != std::string::npos);

    // R283: end-to-end record provenance for explicit L=1/2 and optional
    // two_mt, plus explicit rejection of L=2 reference SVM.
    const fs::path tinyL1 = dir / "tiny_triton_l1.txt";
    CHECK(runCapture(expert,
                     "basis triton --kind spin-local --family trial "
                     "--shapes 2 --seed 11 --range 2.0 --strength 0 "
                     "--spin-strength 0 --traps 5.0 --orbital-l 1 "
                     "--sector 1,1,3,3,-1 --out \"" +
                         tinyL1.string() + "\"",
                     out, err) == 0);
    const fs::path l1Rec = dir / "tiny_triton_l1.rec";
    CHECK(runCapture(expert,
                     "solve --basis \"" + tinyL1.string() +
                         "\" --pair-h0 -17,2,-17,2 --sector 1,1,3,3,-1 "
                         "--two-mt -3 --omega0 5.0 --record \"" +
                         l1Rec.string() + "\"",
                     out, err) == 0);
    const std::string l1Record = readAll(l1Rec);
    CHECK(recordField(l1Record, "orbital_l") == "1");
    CHECK(recordField(l1Record, "two_mt") == "-3");
    CHECK(recordField(l1Record, "two_j") == "3");

    const fs::path tinyL2 = dir / "tiny_triton_l2.txt";
    CHECK(runCapture(expert,
                     "basis triton --kind spin-local --family trial "
                     "--shapes 2 --seed 11 --range 2.0 --strength 0 "
                     "--spin-strength 0 --traps 5.0 --orbital-l 2 "
                     "--sector 2,1,3,3,1 --out \"" +
                         tinyL2.string() + "\"",
                     out, err) == 0);
    const fs::path l2Rec = dir / "tiny_triton_l2.rec";
    CHECK(runCapture(expert,
                     "solve --basis \"" + tinyL2.string() +
                         "\" --pair-h0 -17,2,-17,2 --sector 2,1,3,3,1 "
                         "--omega0 5.0 --record \"" +
                         l2Rec.string() + "\"",
                     out, err) == 0);
    const std::string l2Record = readAll(l2Rec);
    CHECK(recordField(l2Record, "orbital_l") == "2");
    CHECK(recordField(l2Record, "two_mt").empty());
    CHECK(recordField(l2Record, "two_j") == "3");
    CHECK(runCapture(expert,
                     "perturb --basis \"" + tinyL2.string() +
                         "\" --pair-h0 -17,2,-17,2 --sector 2,1,3,3,1 "
                         "--reference-svm --check",
                     out, err) != 0);
    CHECK(readAll(err).find("reference SVM supports explicit L=0/1 only") !=
          std::string::npos);
  }

  // 7. Expert `solve` defaults to H0; check/explain validate engine support;
  // legacy aliases, A=2 many-body and body-rank 2 rejection.
  {
    const fs::path solveCsv = dir / "expert_solve.csv";
    CHECK(runCapture(expert,
                     "solve --basis \"" + (toys / "deuteron.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 --csv \"" +
                         solveCsv.string() + "\"",
                     out, err) == 0);
    const auto rows = readCsv(solveCsv);
    CHECK(rows.size() == 3);
    if (rows.size() == 3 && rows[1].size() == 47) {
      CHECK_CLOSE(std::stod(rows[1][8]), -1.7320140142485791, 1e-9);
      CHECK_CLOSE(std::stod(rows[1][9]), 0.0, 1e-12);
      CHECK_CLOSE(std::stod(rows[1][12]), 0.0, 1e-12);
      CHECK_CLOSE(std::stod(rows[1][13]), std::stod(rows[1][8]), 1e-12);
      CHECK(rows[1][7] == "0");
      CHECK(rows[1][20] == "false");
    }
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "deuteron.txt").string() +
                         "\" --pair_h0 -17,2,-17,2 --check",
                     out, err) == 0);
    CHECK(readAll(out).find("engine: analytic-set0-core\n") !=
          std::string::npos);
    CHECK(readAll(out).find("radii: not-computed\n") != std::string::npos);
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "deuteron.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 --explain",
                     out, err) == 0);
    CHECK(readAll(out).find("profile: explicit\n") != std::string::npos);
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "deuteron.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 "
                         "--term 3,1.0,1.0 --check",
                     out, err) != 0);
    CHECK(readAll(err).find("A=2 has no 3NF/4NF") != std::string::npos);
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "triton.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 "
                         "--term 2,1.0,1.0 --check",
                     out, err) != 0);
    CHECK(readAll(err).find("bodyRank must be 3 or 4") != std::string::npos);
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "triton.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 --pair-w1 -12,1.7,-6,1.7 "
                         "--term 3,1.0,12.1012896718457 --term-w1 3,2.0,-4.0 "
                         "--term-w1 4,1.2,1.5 --sector 0,1,1,1,1 "
                         "--two-mt 1 --omega0 0.0 --levels 1 "
                         "--overlap-tolerance 1e-8 --stop-at W1 "
                         "--format table",
                     out, err) == 0);
    CHECK(readAll(out).find("stop level: W1\n") != std::string::npos);
    // Legacy snake_case aliases work through the actual expert command.
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "triton.txt").string() +
                         "\" --pair_h0 -17,2,-17,2 --pair_w1 -12,1.7,-6,1.7 "
                         "--term 3,1.0,12.1012896718457 --term_w1 3,2.0,-4.0 "
                         "--term_w1 4,1.2,1.5 --sector 0,1,1,1,1 "
                         "--two_mt 1 --omega0 0.0 --stop_at W1 "
                         "--overlap_tolerance 1e-8 --format table",
                     out, err) == 0);
    CHECK(readAll(out).find("stop level: W1\n") != std::string::npos);
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "nalpha.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 --check",
                     out, err) != 0);
    CHECK(readAll(err).find("A=5,6 cluster runs require component") !=
          std::string::npos);
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "nalpha.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 --component 1 "
                         "--channel P --check",
                     out, err) == 0);
    CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
    CHECK(readAll(out).find("cluster: A=5..6\n") != std::string::npos);
    CHECK(runCapture(easy,
                     "run --basis \"" + (toys / "nalpha.txt").string() +
                         "\" --inventory \"" + invCore +
                         "\" --force-set 0 --component 0 --check",
                     out, err) == 0);
    CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
  }

  // 8. R257 reference SVM end-to-end, response-SVM boundary and A=2
  // rejection.
  {
    const fs::path svmCsv = dir / "svm_easy.csv";
    const fs::path svmRec = dir / "svm_easy.rec";
    const fs::path svmCkpt = dir / "svm checkpoint.ckpt";
    CHECK(runCapture(easy,
                     "run --system triton --basis \"" +
                         (toys / "triton.txt").string() + "\" --inventory \"" +
                         invTriton +
                         "\" --force-set 0 --omega0 0.0 --reference-svm "
                         "--svm-max-shapes 4 --svm-batch-size 1 "
                         "--svm-max-batches 1 --svm-tolerance 1e-8 "
                         "--svm-seed 123 --svm-checkpoint \"" +
                         svmCkpt.string() + "\" --csv \"" + svmCsv.string() +
                         "\" --record \"" + svmRec.string() + "\"",
                     out, err) == 0);
    const auto svmRows = readCsv(svmCsv);
    CHECK(svmRows.size() == 2 && svmRows[1].size() == 47);
    int svmShapes = 0;
    if (svmRows.size() == 2 && svmRows[1].size() == 47) {
      svmShapes = std::stoi(svmRows[1][4]);
      CHECK(svmShapes >= 2 && svmShapes <= 4);
    }
    const std::string svmRecord = readAll(svmRec);
    CHECK(recordField(svmRecord, "reference_svm") == "on");
    CHECK(!recordField(svmRecord, "reference_svm_status").empty());
    CHECK(recordField(svmRecord, "reference_svm_seed") == "123");
    CHECK(recordField(svmRecord, "reference_svm_cases") == "1");
    CHECK(recordField(svmRecord, "reference_svm_shapes").find("2->") == 0);
    CHECK(!recordField(svmRecord, "reference_svm_initial_mev").empty());
    CHECK(!recordField(svmRecord, "reference_svm_final_mev").empty());
    CHECK(recordField(svmRecord, "reference_svm_checkpoint") ==
          (dir / "svm%20checkpoint.ckpt").string());
    CHECK(recordField(svmRecord, "response_svm") == "off");
    CHECK(fs::exists(svmCkpt));

    const fs::path resumeRec = dir / "svm_resume.rec";
    CHECK(runCapture(easy,
                     "run --system triton --basis \"" +
                         (toys / "triton.txt").string() + "\" --inventory \"" +
                         invTriton +
                         "\" --force-set 0 --omega0 0.0 --reference-svm "
                         "--svm-max-shapes 4 --svm-batch-size 1 "
                         "--svm-max-batches 1 --svm-tolerance 1e-8 "
                         "--svm-seed 123 --svm-checkpoint \"" +
                         svmCkpt.string() + "\" --svm-resume --record \"" +
                         resumeRec.string() + "\"",
                     out, err) == 0);
    CHECK(recordField(readAll(resumeRec), "reference_svm_resumed") == "yes");
    // Resume with changed shape cap must reject the checkpoint mismatch.
    CHECK(runCapture(easy,
                     "run --system triton --basis \"" +
                         (toys / "triton.txt").string() + "\" --inventory \"" +
                         invTriton +
                         "\" --force-set 0 --omega0 0.0 --reference-svm "
                         "--svm-max-shapes 5 --svm-batch-size 1 "
                         "--svm-max-batches 1 --svm-tolerance 1e-8 "
                         "--svm-seed 123 --svm-checkpoint \"" +
                         svmCkpt.string() + "\" --svm-resume",
                     out, err) != 0);
    CHECK(readAll(err).find("checkpoint does not match") != std::string::npos);
    // A missing checkpoint does not claim checkpointResumed.
    const fs::path missingRec = dir / "svm_missing.rec";
    CHECK(runCapture(easy,
                     "run --system triton --basis \"" +
                         (toys / "triton.txt").string() + "\" --inventory \"" +
                         invTriton +
                         "\" --force-set 0 --omega0 0.0 --reference-svm "
                         "--svm-max-shapes 4 --svm-batch-size 1 "
                         "--svm-max-batches 1 --svm-tolerance 1e-8 "
                         "--svm-seed 123 --svm-checkpoint \"" +
                         (dir / "missing.ckpt").string() +
                         "\" --svm-resume --record \"" + missingRec.string() +
                         "\"",
                     out, err) == 0);
    CHECK(recordField(readAll(missingRec), "reference_svm_resumed").empty());

    const fs::path jobSvmCsv = dir / "job_svm.csv";
    const fs::path jobSvmRec = dir / "job_svm.rec";
    CHECK(runCapture(easy,
                     "job \"" + (set0 / "triton-core.job").string() +
                         "\" reference_svm=yes svm_max_shapes=4 "
                         "svm_batch_size=1 svm_max_batches=1 svm_seed=123 "
                         "--csv \"" +
                         jobSvmCsv.string() + "\" --record \"" +
                         jobSvmRec.string() + "\"",
                     out, err, root) == 0);
    const auto jobSvmRows = readCsv(jobSvmCsv);
    CHECK(jobSvmRows.size() == 2 && jobSvmRows[1].size() == 47);
    if (jobSvmRows.size() == 2 && jobSvmRows[1].size() == 47)
      CHECK(std::stoi(jobSvmRows[1][4]) == svmShapes);
    CHECK(recordField(readAll(jobSvmRec), "reference_svm") == "on");
    // Default-valued svm job keys are tolerated while reference SVM is off.
    CHECK(runCapture(easy,
                     "job \"" + (set0 / "triton-core.job").string() +
                         "\" reference_svm=no svm_max_shapes=0 "
                         "svm_batch_size=4 svm_max_batches=0 "
                         "svm_tolerance=1e-8 svm_resume=no --check",
                     out, err, root) == 0);

    const fs::path expertSvmCsv = dir / "svm_expert.csv";
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "triton.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 --pair-w1 -12,1.7,-6,1.7 "
                         "--term 3,1.0,12.1012896718457 --term-w1 3,2.0,-4.0 "
                         "--term-w1 4,1.2,1.5 --sector 0,1,1,1,1 --omega0 0.0 "
                         "--reference-svm --svm-max-shapes 4 "
                         "--svm-batch-size 1 --svm-max-batches 1 "
                         "--svm-tolerance 1e-8 --svm-seed 123 --csv \"" +
                         expertSvmCsv.string() + "\"",
                     out, err) == 0);
    const auto expertSvmRows = readCsv(expertSvmCsv);
    CHECK(expertSvmRows.size() == 2 && svmRows.size() == 2);
    if (expertSvmRows.size() == 2 && svmRows.size() == 2 &&
        expertSvmRows[1].size() == 47 && svmRows[1].size() == 47) {
      for (int col = 2; col <= 13; ++col)
        CHECK(expertSvmRows[1][col] == svmRows[1][col]);
    }

    CHECK(runCapture(easy,
                     "run --system deuteron --basis \"" +
                         (toys / "deuteron.txt").string() +
                         "\" --inventory \"" + invDeuteron +
                         "\" --force-set 0 --reference-svm",
                     out, err) != 0);
    CHECK(readAll(err).find("reference SVM supports A=3/4") !=
          std::string::npos);
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "deuteron.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 --reference-svm --check",
                     out, err) != 0);
    CHECK(readAll(err).find("reference SVM supports A=3/4") !=
          std::string::npos);
    CHECK(runCapture(easy, "capabilities --inventory \"" + invTriton + "\"",
                     out, err) == 0);
    CHECK(readAll(out).find("reference_svm: A=3..4\n") != std::string::npos);
    CHECK(readAll(out).find("response_svm: A=3..4\n") != std::string::npos);
    CHECK(readAll(out).find(
              "response_candidate_svm: unsupported (boundary only)\n") !=
          std::string::npos);

    // R259 retained response-ket SVM.
    const fs::path responseCsv = dir / "response_easy.csv";
    const fs::path responseRec = dir / "response_easy.rec";
    CHECK(runCapture(
              easy,
              "run --system triton --basis \"" +
                  (toys / "triton.txt").string() + "\" --inventory \"" +
                  invTriton +
                  "\" --force-set 0 --omega0 0.0 --response-svm "
                  "--response-svm-max-kets 3 --response-svm-gain-tolerance "
                  "1e-10 --response-svm-pivot-tolerance 1e-12 "
                  "--csv \"" +
                  responseCsv.string() + "\" --record \"" +
                  responseRec.string() + "\"",
              out, err) == 0);
    const auto responseRows = readCsv(responseCsv);
    CHECK(responseRows.size() == 2 && responseRows[1].size() == 47);
    if (responseRows.size() == 2 && responseRows[1].size() == 47) {
      CHECK(responseRows[1][25] != "off");
      CHECK(std::stoi(responseRows[1][26]) <= 3);
      CHECK(responseRows[1][7] == responseRows[1][26]);
    }
    const std::string responseRecord = readAll(responseRec);
    CHECK(recordField(responseRecord, "response_svm") == "on");
    CHECK(!recordField(responseRecord, "response_svm_status").empty());
    CHECK(!recordField(responseRecord, "response_svm_kets").empty());
    CHECK(recordField(responseRecord, "response_svm_cases") == "1");

    const fs::path jobResponseCsv = dir / "response_job.csv";
    const fs::path jobResponseRec = dir / "response_job.rec";
    CHECK(runCapture(easy,
                     "job \"" + (set0 / "triton-core.job").string() +
                         "\" response_svm=yes response_svm_max_kets=3 "
                         "--csv \"" +
                         jobResponseCsv.string() + "\" --record \"" +
                         jobResponseRec.string() + "\"",
                     out, err, root) == 0);
    const auto jobResponseRows = readCsv(jobResponseCsv);
    CHECK(jobResponseRows.size() == 2 && jobResponseRows[1].size() == 47);
    if (jobResponseRows.size() == 2 && jobResponseRows[1].size() == 47) {
      CHECK(jobResponseRows[1][25] != "off");
      CHECK(std::stoi(jobResponseRows[1][26]) <= 3);
    }
    CHECK(recordField(readAll(jobResponseRec), "response_svm") == "on");

    const fs::path bothCsv = dir / "both_svm.csv";
    const fs::path bothRec = dir / "both_svm.rec";
    CHECK(runCapture(easy,
                     "run --system triton --basis \"" +
                         (toys / "triton.txt").string() + "\" --inventory \"" +
                         invTriton +
                         "\" --force-set 0 --omega0 0.0 --reference-svm "
                         "--svm-max-shapes 4 --svm-batch-size 1 "
                         "--svm-max-batches 1 --svm-seed 123 --response-svm "
                         "--response-svm-max-kets 3 --csv \"" +
                         bothCsv.string() + "\" --record \"" +
                         bothRec.string() + "\"",
                     out, err) == 0);
    const std::string bothRecord = readAll(bothRec);
    CHECK(recordField(bothRecord, "reference_svm") == "on");
    CHECK(recordField(bothRecord, "response_svm") == "on");

    CHECK(runCapture(easy,
                     "job \"" + (set0 / "triton-core.job").string() +
                         "\" response_svm=no response_svm_max_kets=0 "
                         "response_svm_gain_tolerance=0.0000000001 "
                         "response_svm_pivot_tolerance=0.000000000001 "
                         "--check",
                     out, err, root) == 0);

    const fs::path noW1ResponseCsv = dir / "response_now1.csv";
    const fs::path noW1ResponseRec = dir / "response_now1.rec";
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "triton.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 --sector 0,1,1,1,1 "
                         "--omega0 0.0 --response-svm --csv \"" +
                         noW1ResponseCsv.string() + "\" --record \"" +
                         noW1ResponseRec.string() + "\"",
                     out, err) == 0);
    const auto noW1Rows = readCsv(noW1ResponseCsv);
    CHECK(noW1Rows.size() == 2 && noW1Rows[1].size() == 47);
    if (noW1Rows.size() == 2 && noW1Rows[1].size() == 47) {
      CHECK(noW1Rows[1][25] != "off");
      CHECK(noW1Rows[1][26] == "0");
    }
    const std::string noW1Record = readAll(noW1ResponseRec);
    CHECK(recordField(noW1Record, "response_svm") == "on");
    CHECK(recordField(noW1Record, "response_svm_kets") == "0");

    const fs::path expertResponseCsv = dir / "response_expert.csv";
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "triton.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 --pair-w1 -12,1.7,-6,1.7 "
                         "--term 3,1.0,12.1012896718457 --term-w1 3,2.0,-4.0 "
                         "--term-w1 4,1.2,1.5 --sector 0,1,1,1,1 --omega0 0.0 "
                         "--response-svm --response-svm-max-kets 3 --csv \"" +
                         expertResponseCsv.string() + "\"",
                     out, err) == 0);
    const auto expertResponseRows = readCsv(expertResponseCsv);
    CHECK(expertResponseRows.size() == 2 && responseRows.size() == 2);
    if (expertResponseRows.size() == 2 && responseRows.size() == 2 &&
        expertResponseRows[1].size() == 47 && responseRows[1].size() == 47) {
      for (int col = 2; col <= 13; ++col)
        CHECK(expertResponseRows[1][col] == responseRows[1][col]);
      for (int col = 25; col <= 26; ++col)
        CHECK(expertResponseRows[1][col] == responseRows[1][col]);
    }
    CHECK(runCapture(easy,
                     "run --system triton --basis \"" +
                         (toys / "triton.txt").string() + "\" --inventory \"" +
                         invTriton +
                         "\" --force-set 0 --response-svm --stop-at W1",
                     out, err) != 0);
    CHECK(readAll(err).find("response SVM requires stop_at W2") !=
          std::string::npos);
    CHECK(runCapture(easy,
                     "run --system deuteron --basis \"" +
                         (toys / "deuteron.txt").string() +
                         "\" --inventory \"" + invDeuteron +
                         "\" --force-set 0 --response-svm",
                     out, err) != 0);
    CHECK(readAll(err).find("response SVM supports A=3/4") !=
          std::string::npos);
    CHECK(runCapture(easy,
                     "run --system triton --basis \"" +
                         (toys / "triton.txt").string() + "\" --inventory \"" +
                         invTriton +
                         "\" --force-set 0 --response-svm "
                         "--response-candidates candidates.fixture",
                     out, err) != 0);
    CHECK(
        readAll(err).find("response candidate-shape SVM is not implemented") !=
        std::string::npos);
    CHECK(runCapture(expert,
                     "perturb --basis \"" + (toys / "triton.txt").string() +
                         "\" --pair-h0 -17,2,-17,2 --response-svm "
                         "--response-candidates candidates.fixture --check",
                     out, err) != 0);
    CHECK(
        readAll(err).find("response candidate-shape SVM is not implemented") !=
        std::string::npos);
  }

  // 9. R261 expert basis command (shared BasisService; L=0/1/2).
  {
    CHECK(runCapture(expert, "basis --help", out, err) == 0);
    const std::string basisHelp = readAll(out);
    CHECK(basisHelp.find("usage: gausscode-expert basis ") !=
          std::string::npos);
    CHECK(basisHelp.find("--orbital-l 0|1|2") != std::string::npos);
    CHECK(basisHelp.find("--l1-widths") != std::string::npos);

    const fs::path basisL0 = dir / "expert_basis_l0.txt";
    CHECK(runCapture(expert,
                     "basis triton --kind spin-local --family trial "
                     "--shapes 4 --seed 7 --range 2.0 --strength 0 "
                     "--spin-strength 0 --traps 0 --out \"" +
                         basisL0.string() + "\"",
                     out, err) == 0);
    const Fixture fx0 = readFixture(basisL0.string());
    CHECK(fx0.particles == 3 && fx0.basis.dim == 2 && fx0.basis.shapes == 4);

#ifdef GAUSSCODE_LEGACY_BASIS_BINARY
    // Legacy gausscode-basis parity, only when the opt-in legacy build is
    // configured; the default surface tests gausscode-expert basis above.
    const fs::path cliL0 = dir / "cli_basis_l0.txt";
    CHECK(runCapture(GAUSSCODE_LEGACY_BASIS_BINARY,
                     "triton --kind spin-local --family trial "
                     "--shapes 4 --seed 7 --range 2.0 --strength 0 "
                     "--spin-strength 0 --traps 0 --out \"" +
                         cliL0.string() + "\"",
                     out, err) == 0);
    CHECK(readAll(cliL0) == readAll(basisL0));
#endif

    BasisRequest typed;
    typed.system = "triton";
    typed.outPath = (dir / "service_basis_l0.txt").string();
    typed.kind = "spin-local";
    typed.family = "trial";
    typed.shapes = 2;
    typed.seed = 7;
    typed.hasSeed = true;
    typed.hasTraps = true;
    typed.traps = {0.0};
    const BasisResult typedResult = executeBasisService(typed);
    CHECK(typedResult.shapes == 2 && fs::exists(typedResult.outputPath));
    CHECK(readFixture(typedResult.outputPath).basis.shapes == 2);

    const fs::path basisL1 = dir / "expert_basis_l1.txt";
    CHECK(runCapture(expert,
                     "basis triton --kind spin-local --family trial "
                     "--shapes 3 --seed 11 --range 2.0 --strength 0 "
                     "--spin-strength 0 --traps 0 --orbital-l 1 "
                     "--sector 1,1,3,3,-1 --out \"" +
                         basisL1.string() + "\"",
                     out, err) == 0);
    const Fixture fx1 = readFixture(basisL1.string());
    CHECK(fx1.particles == 3 && fx1.basis.shapes == 3);
    CHECK(fx1.hasSector && fx1.sector.L == 1);
    CHECK((int)fx1.basis.directions.size() == 3 * 2);
    // R279/R280: L=1/2 explicit sectors are accepted and validate with
    // direction-bearing bases; L=1 DerivativePair is enabled.
    CHECK(runCapture(expert,
                     "perturb --basis \"" + basisL1.string() +
                         "\" --pair-h0 -17,2,-17,2 "
                         "--derivative-pair 0.1,-0.05,1.7 "
                         "--sector 1,1,3,3,-1 --check",
                     out, err) == 0);
    CHECK(readAll(out).find("particles: 3\n") != std::string::npos);
    CHECK(runCapture(expert,
                     "perturb --basis \"" + basisL1.string() +
                         "\" --pair-h0 -17,2,-17,2 --check",
                     out, err) == 0);
    CHECK(runCapture(easy,
                     "run --system triton --basis \"" + basisL1.string() +
                         "\" --inventory \"" + invTriton +
                         "\" --force-set 0 --check",
                     out, err) == 0);

    const fs::path basisL2 = dir / "expert_basis_l2.txt";
    CHECK(runCapture(expert,
                     "basis triton --kind spin-local --family trial "
                     "--shapes 3 --seed 13 --range 2.0 --strength 0 "
                     "--spin-strength 0 --traps 0 --orbital-l 2 "
                     "--sector 2,1,3,1,1 --out \"" +
                         basisL2.string() + "\"",
                     out, err) == 0);
    const Fixture fx2 = readFixture(basisL2.string());
    CHECK(fx2.particles == 3 && fx2.basis.shapes == 3);
    CHECK(fx2.hasSector && fx2.sector.L == 2);
    CHECK(runCapture(expert,
                     "perturb --basis \"" + basisL2.string() +
                         "\" --pair-h0 -17,2,-17,2 --check",
                     out, err) == 0);

    const fs::path widths = dir / "l1_widths.txt";
    const fs::path directions = dir / "l1_directions.txt";
    writeText(widths, "1 0 0 1\n1 0 0 1\n");
    writeText(directions, "1 0\n0 1\n");
    const fs::path basisImport = dir / "expert_basis_import.txt";
    CHECK(runCapture(expert,
                     "basis import triton --out \"" + basisImport.string() +
                         "\" --widths \"" + widths.string() +
                         "\" --directions \"" + directions.string() +
                         "\" --kind spin-local --l1-widths \"" +
                         widths.string() + "\" --l1-directions \"" +
                         directions.string() + "\"",
                     out, err) == 0);
    const Fixture fxi = readFixture(basisImport.string());
    CHECK(fxi.particles == 3 && fxi.hasL1Basis);
    if (fxi.hasL1Basis)
      CHECK(fxi.l1Basis.shapes == 2 && fxi.l1Basis.dim == 2);

    const fs::path basisImportL2 = dir / "expert_basis_import_l2.txt";
    CHECK(runCapture(expert,
                     "basis import triton --out \"" + basisImportL2.string() +
                         "\" --widths \"" + widths.string() +
                         "\" --directions \"" + directions.string() +
                         "\" --kind spin-local --l2-widths \"" +
                         widths.string() + "\" --l2-directions \"" +
                         directions.string() + "\" --overlap_tolerance 1e-8",
                     out, err) == 0);
    const Fixture fxl2 = readFixture(basisImportL2.string());
    CHECK(fxl2.particles == 3 && fxl2.hasL2Basis);
    if (fxl2.hasL2Basis)
      CHECK(fxl2.l2Basis.shapes == 2 && fxl2.l2Basis.dim == 2);
  }

  fs::remove_all(dir);
  if (failures == 0)
    std::printf("TestTwoRunnerCli: ok (0 failures)\n");
  else
    std::printf("TestTwoRunnerCli: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
