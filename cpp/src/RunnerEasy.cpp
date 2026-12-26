// R253: high-level gausscode-easy command modules (Set-0 core profile).
#include "gausscode/RunnerCommands.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "cgv2/ForceSet.h"
#include "gausscode/Cli.h"
#include "gausscode/Engine.h"
#include "gausscode/Fixture.h"
#include "gausscode/JobFile.h"
#include "gausscode/JobSchema.h"
#include "gausscode/RunnerMetadata.h"
#include "gausscode/RunnerServices.h"
#include "gausscode/TableOutput.h"

namespace gausscode {
namespace {

double parseSingleDouble(const std::string &text, const std::string &what) {
  std::istringstream in(text);
  std::vector<std::string> tokens;
  std::string token;
  while (in >> token)
    tokens.push_back(token);
  if (tokens.size() != 1)
    throw std::runtime_error(what + " expects one value");
  return parseDouble(tokens.front(), what);
}

int parseSingleInt(const std::string &text, const std::string &what) {
  std::istringstream in(text);
  std::vector<std::string> tokens;
  std::string token;
  while (in >> token)
    tokens.push_back(token);
  if (tokens.size() != 1)
    throw std::runtime_error(what + " expects one value");
  return parseInt(tokens.front(), what);
}

std::optional<cgv2::ForceSet>
parseExpectedSet(const std::map<std::string, std::string> &values) {
  const auto it = values.find("force_set");
  if (it == values.end())
    return std::nullopt;
  const std::string &v = it->second;
  if (v == "0" || v == "set0")
    return cgv2::ForceSet::Set0;
  if (v == "1" || v == "set1")
    return cgv2::ForceSet::Set1;
  if (v == "2" || v == "set2")
    return cgv2::ForceSet::Set2;
  throw std::runtime_error("force_set expects 0, 1 or 2 (got '" + v + "')");
}

PerturbativeSummaryContext makeSummaryContext(const cgv2::ResolvedForceSet &fs,
                                              const RunRequest &request,
                                              const Fixture &fixture) {
  PerturbativeSummaryContext ctx;
  ctx.stopLevel = runStopName(request.stop);
  ctx.pairObservables = cgv2::pairObservablesRecord(fs, fixture.physConst);
  auto add = [&](const char *placement, const cgv2::ManyBodyTerm *term) {
    if (!term)
      return;
    PerturbativeSummaryManyBody item;
    item.placement = placement;
    item.bodyRank = term->bodyRank;
    item.label = term->label;
    item.kappaFm2 = term->kappaFm2;
    item.strengthMev = term->strength;
    item.source = term->source;
    ctx.manyBody.push_back(item);
  };
  add("H0", fs.h0ThreeNf ? &*fs.h0ThreeNf : nullptr);
  add("H0", fs.h0FourNf ? &*fs.h0FourNf : nullptr);
  add("W1", fs.w1ThreeNf ? &*fs.w1ThreeNf : nullptr);
  add("W1", fs.w1FourNf ? &*fs.w1FourNf : nullptr);
  return ctx;
}

void printCapability(const cgv2::ResolvedForceSet &fs, const Fixture *fixture) {
  std::cout << "force_set: " << cgv2::forceSetName(fs.set) << "\n";
  std::cout << "profile: core\n";
  std::cout << "h0_model: " << cgv2::h0ModelName(fs.h0Model) << "\n";
  if (fixture)
    std::cout << "system: " << fixture->system << "\n";
  std::cout << "operators: pair.separable,manybody.scalar\n";
  std::cout << "radii: not-computed\n";
  std::cout << "capability: ok\n";
}

int runCapabilities(const std::vector<std::string> &args) {
  const RunnerParsedArgs parsed = parseRunnerArgs(RunnerProfile::Easy, args);
  if (!parsed.positional.empty())
    throw std::runtime_error("capabilities takes no positional arguments");
  for (const auto &kv : parsed.values)
    if (kv.first != "inventory" && kv.first != "basis" &&
        kv.first != "force_set")
      throw std::runtime_error("capabilities does not accept --" + kv.first);
  const std::string inventory = parsed.last("inventory");
  if (inventory.empty())
    throw std::runtime_error("--inventory FILE is required");
  std::optional<Fixture> fixture;
  const std::string basis = parsed.last("basis");
  if (!basis.empty())
    fixture = readFixture(basis);
  std::map<std::string, std::string> values;
  for (const auto &kv : parsed.values)
    if (!kv.second.empty())
      values[kv.first] = kv.second.back();
  const std::optional<cgv2::ForceSet> expected = parseExpectedSet(values);
  cgv2::ReadOptions read;
  read.expectedSet = expected;
  if (fixture) {
    read.physConst = fixture->physConst;
    if (fixture->particles == 2) {
      read.disableH0ThreeNf = true;
      read.disableH0FourNf = true;
      read.disableW1ThreeNf = true;
      read.disableW1FourNf = true;
    }
  }
  const cgv2::ResolvedForceSet fs =
      cgv2::readForceSetInventory(inventory, read);
  if (!fs.coreProfile)
    throw std::runtime_error(
        "gausscode-easy requires a profile=core force-set inventory");
  printCapability(fs, fixture ? &*fixture : nullptr);
  return 0;
}

int runSet0Core(const std::map<std::string, std::string> &values,
                const std::string &command, const std::string &program,
                bool check, bool explain, const std::string &jobSource) {
  const auto require = [&](const char *key) -> const std::string & {
    const auto it = values.find(key);
    if (it == values.end() || it->second.empty())
      throw std::runtime_error(std::string("missing required key '") + key +
                               "'");
    return it->second;
  };
  const auto opt = [&](const char *key) -> std::string {
    const auto it = values.find(key);
    return it == values.end() ? std::string() : it->second;
  };
  const std::string inventory = require("inventory");
  const std::string basis = require("basis");
  const Fixture fixture = readFixture(basis);
  std::string system = fixture.system;
  if (values.count("system")) {
    if (values.at("system") != system)
      throw std::runtime_error("system '" + values.at("system") +
                               "' does not match fixture system '" + system +
                               "'");
  } else if (command == "job") {
    throw std::runtime_error("job requires key 'system'");
  }
  const std::optional<cgv2::ForceSet> expected = parseExpectedSet(values);
  cgv2::ReadOptions read;
  read.expectedSet = expected;
  read.physConst = fixture.physConst;
  if (fixture.particles == 2) {
    read.disableH0ThreeNf = true;
    read.disableH0FourNf = true;
    read.disableW1ThreeNf = true;
    read.disableW1FourNf = true;
  }
  const cgv2::ResolvedForceSet fs =
      cgv2::readForceSetInventory(inventory, read);
  if (!fs.coreProfile)
    throw std::runtime_error(
        "gausscode-easy initial slice requires a profile=core inventory");
  if (fs.set != cgv2::ForceSet::Set0)
    throw std::runtime_error("gausscode-easy initial slice supports Set 0");

  double h0 = fixture.traps.empty() ? 0.0 : fixture.traps.front();
  if (values.count("omega0"))
    h0 = parseSingleDouble(values.at("omega0"), "omega0");
  if (!std::isfinite(h0) || h0 < 0.0)
    throw std::runtime_error("omega0 must be nonnegative and finite");
  if (values.count("levels")) {
    const int levels = parseSingleInt(values.at("levels"), "levels");
    if (levels != 1)
      throw std::runtime_error("levels must be 1 in the high-level runner");
  }
  double tol = fixture.overlapTolerance;
  if (values.count("overlap_tolerance")) {
    tol = parseDouble(values.at("overlap_tolerance"), "overlap_tolerance");
    if (!(tol > 0.0 && tol < 1.0))
      throw std::runtime_error("overlap_tolerance must be between 0 and 1");
  }
  const std::string format = opt("format").empty() ? "csv" : opt("format");
  if (format != "csv" && format != "table")
    throw std::runtime_error("format expects csv or table");
  const RunStop stop = values.count("stop_at")
                           ? parseRunStop(values.at("stop_at"))
                           : RunStop::W2;
  std::optional<int> twoMT;
  if (values.count("two_mt"))
    twoMT = parseSingleInt(values.at("two_mt"), "two_mt");
  const std::vector<RunCase> cases =
      makeRunCases(fixture.particles, opt("sector"), fixture, twoMT);
  const OperatorSet operators = operatorSetFromForceSet(fs);
  const RunRequest request =
      makeRunRequest(fixture, system, operators, cases, h0, tol, stop,
                     fs.parameterSet, "0", cgv2::h0ModelName(fs.h0Model));
  if (check) {
    printCapability(fs, &fixture);
    return 0;
  }
  if (explain) {
    std::cout << "system: " << system << "\n";
    std::cout << "basis: " << basis << "\n";
    std::cout << "inventory: " << inventory << "\n";
    std::cout << "force_set: " << cgv2::forceSetName(fs.set) << "\n";
    std::cout << "profile: core\n";
    std::cout << "h0_model: " << cgv2::h0ModelName(fs.h0Model) << "\n";
    std::cout << "parameter_set: " << fs.parameterSet << "\n";
    std::cout << "omega0: " << formatDouble(h0) << " MeV\n";
    std::cout << "stop_at: " << runStopName(stop) << "\n";
    std::cout << "overlap_tolerance: " << formatDouble(tol) << "\n";
    std::cout << "cases: " << request.cases.size() << "\n";
    std::cout << "radii: not-computed\n";
    std::cout << "capability: ok\n";
    return 0;
  }
  const std::unique_ptr<Engine> engine = makeAnalyticEngine();
  const RunResult result = engine->solve(request);
  const PerturbativeSummaryContext summary =
      makeSummaryContext(fs, request, fixture);
  writeRunnerOutput(format, opt("csv"), result, summary);
  if (!opt("record").empty())
    writeRunnerRecord(opt("record"), RunnerProfile::Easy, command, program,
                      request, fixture, basis, inventory, jobSource);
  return 0;
}

} // namespace

int runEasyCommand(const std::string &command,
                   const std::vector<std::string> &args,
                   const std::string &program) {
  if (command == "capabilities")
    return runCapabilities(args);
  std::map<std::string, std::string> values;
  bool check = false, explain = false;
  std::string jobSource = "<cli>";
  if (command == "job") {
    std::vector<std::string> jobTokens;
    std::optional<std::string> cliFormat;
    for (size_t i = 0; i < args.size(); ++i) {
      const std::string &arg = args[i];
      if (arg == "--check") {
        check = true;
      } else if (arg == "--explain") {
        explain = true;
      } else if (arg == "--format") {
        if (i + 1 >= args.size())
          throw std::runtime_error("--format needs a value");
        cliFormat = args[++i];
      } else if (arg.rfind("--format=", 0) == 0) {
        cliFormat = arg.substr(9);
      } else if (arg.rfind("--", 0) == 0) {
        throw std::runtime_error("unrecognized option '" + arg + "'");
      } else {
        jobTokens.push_back(arg);
      }
    }
    JobFile job;
    if (!job.loadCli(jobTokens))
      return 2;
    values = job.all();
    if (cliFormat)
      values["format"] = *cliFormat;
    for (const auto &kv : values) {
      if (!isRunnerJobKey(RunnerProfile::Easy, kv.first)) {
        const std::string suggestion =
            suggestJobKey(kv.first, runnerJobKeyInfos(RunnerProfile::Easy));
        std::string message = "unknown job key '" + kv.first + "'";
        if (!suggestion.empty())
          message += " (did you mean '" + suggestion + "'?)";
        message +=
            " (known keys: " + runnerJobKeyNamesText(RunnerProfile::Easy) + ")";
        throw std::runtime_error(message);
      }
    }
    jobSource = job.srcName();
  } else if (command == "run") {
    const RunnerParsedArgs parsed = parseRunnerArgs(RunnerProfile::Easy, args);
    if (!parsed.positional.empty())
      throw std::runtime_error("run takes no positional arguments");
    for (const auto &kv : parsed.values)
      if (!kv.second.empty())
        values[kv.first] = kv.second.back();
    check = parsed.has("check");
    explain = parsed.has("explain");
  } else {
    throw std::runtime_error("unsupported easy command '" + command + "'");
  }
  return runSet0Core(values, command, program, check, explain, jobSource);
}

} // namespace gausscode
