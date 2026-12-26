// R254: high-level gausscode-easy command modules (Set-0 core profile).
#include "gausscode/RunnerCommands.h"

#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Engine.h"
#include "gausscode/JobFile.h"
#include "gausscode/JobSchema.h"
#include "gausscode/RunnerMetadata.h"
#include "gausscode/RunnerServices.h"

namespace gausscode {
namespace {

std::map<std::string, std::string>
runnerValuesFromParsed(const RunnerParsedArgs &parsed) {
  std::map<std::string, std::string> values;
  for (const auto &kv : parsed.values) {
    if (kv.first == "check" || kv.first == "explain" || kv.second.empty())
      continue;
    values[runnerFlagToJobKey(kv.first)] = kv.second.back();
  }
  return values;
}

void printCapability(const Engine &engine, const std::string &forceSetName,
                     const std::string &h0ModelName, const std::string &system,
                     int particles, bool haveFixture,
                     const OperatorSet &operators, bool supported = true) {
  const EngineCapabilities caps = engine.capabilities();
  std::cout << "engine: " << engine.name() << "\n";
  std::cout << "force_set: " << forceSetName << "\n";
  std::cout << "profile: core\n";
  std::cout << "h0_model: " << h0ModelName << "\n";
  if (haveFixture)
    std::cout << "system: " << system << "\n";
  if (haveFixture || particles != 0)
    std::cout << "particles: " << particles << "\n";
  bool hasManyBody = false;
  for (const OperatorTerm &term : operators.terms)
    if (term.family == OperatorFamily::ManyBodyScalar)
      hasManyBody = true;
  std::vector<std::string> families;
  if (caps.pairSeparable)
    families.push_back("pair.separable");
  if (caps.manyBodyScalar && particles != 2 && hasManyBody)
    families.push_back("manybody.scalar");
  std::cout << "operators: ";
  for (size_t i = 0; i < families.size(); ++i) {
    if (i)
      std::cout << ",";
    std::cout << families[i];
  }
  std::cout << "\n";
  std::cout << "max_particles: " << caps.maxParticles << "\n";
  if (caps.manyBodyScalar && particles != 2)
    std::cout << "many_body_ranks: " << caps.minManyBodyRank << ".."
              << caps.maxManyBodyRank << "\n";
  std::cout << "radii: " << (caps.radii ? "computed" : "not-computed") << "\n";
  std::cout << "reference_svm: "
            << runnerReferenceSvmCapability(caps, particles) << "\n";
  std::cout << "response_svm: " << runnerResponseSvmCapability(caps, particles)
            << "\n";
  std::cout << "response_candidate_svm: "
            << runnerResponseShapeSvmCapability(caps) << "\n";
  std::cout << "cluster: " << runnerClusterCapability(caps, particles) << "\n";
  if (supported)
    std::cout << "capability: ok\n";
  else
    std::cout << "capability: unsupported (A=" << particles
              << " Set-0 cluster engine is not implemented in this slice)\n";
}

int runCapabilities(const std::vector<std::string> &args) {
  const RunnerParsedArgs parsed =
      parseRunnerArgs(RunnerProfile::Easy, args, "capabilities");
  if (!parsed.positional.empty())
    throw std::runtime_error("capabilities takes no positional arguments");
  const std::string inventory = parsed.last("inventory");
  if (inventory.empty())
    throw std::runtime_error("--inventory FILE is required");
  const std::string basis = parsed.last("basis");
  const std::map<std::string, std::string> values =
      runnerValuesFromParsed(parsed);
  const CoreForceSetView view = loadCoreForceSetView(inventory, basis, values);
  const std::unique_ptr<Engine> engine = makeAnalyticEngine();
  engine->validateSupport(view.particles, view.operators);
  const EngineCapabilities caps = engine->capabilities();
  const bool supported =
      !((view.particles == 5 || view.particles == 6) && !caps.cluster);
  printCapability(*engine, view.forceSetName, view.h0ModelName, view.system,
                  view.particles, view.haveFixture, view.operators, supported);
  return supported ? 0 : 2;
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
  const std::string format = opt("format").empty() ? "csv" : opt("format");
  if (format != "csv" && format != "table")
    throw std::runtime_error("format expects csv or table");
  const PreparedCoreRun prep =
      prepareCoreRun(inventory, basis, values, command == "job");
  const std::unique_ptr<Engine> engine = makeAnalyticEngine();
  engine->validate(prep.request);
  if (check) {
    printCapability(*engine, prep.forceSetName, prep.h0ModelName, prep.system,
                    prep.particles, true, prep.request.operators);
    return 0;
  }
  if (explain) {
    std::cout << "engine: " << engine->name() << "\n";
    std::cout << "system: " << prep.system << "\n";
    std::cout << "basis: " << basis << "\n";
    std::cout << "inventory: " << inventory << "\n";
    std::cout << "force_set: " << prep.forceSetName << "\n";
    std::cout << "profile: core\n";
    std::cout << "h0_model: " << prep.h0ModelName << "\n";
    std::cout << "parameter_set: " << prep.parameterSet << "\n";
    if (prep.particles == 5 || prep.particles == 6) {
      std::cout << "channel: "
                << (prep.request.clusterChannel.empty()
                        ? "L0"
                        : prep.request.clusterChannel)
                << "\n";
      std::cout << "component: " << prep.request.clusterComponent << "\n";
    }
    std::cout << "omega0: " << formatDouble(prep.request.h0Mev) << " MeV\n";
    std::cout << "stop_at: " << runStopName(prep.request.stop) << "\n";
    std::cout << "overlap_tolerance: "
              << formatDouble(prep.request.overlapTolerance) << "\n";
    std::cout << "cases: " << prep.request.cases.size() << "\n";
    std::cout << "radii: "
              << (engine->capabilities().radii ? "computed" : "not-computed")
              << "\n";
    std::cout << "reference_svm: "
              << runnerReferenceSvmCapability(engine->capabilities(),
                                              prep.particles)
              << "\n";
    std::cout << "response_svm: "
              << runnerResponseSvmCapability(engine->capabilities(),
                                             prep.particles)
              << "\n";
    std::cout << "response_candidate_svm: "
              << runnerResponseShapeSvmCapability(engine->capabilities())
              << "\n";
    std::cout << "capability: ok\n";
    return 0;
  }
  const RunResult result = engine->solve(prep.request);
  writeRunnerOutput(format, opt("csv"), result, prep.summary);
  if (!opt("record").empty())
    writeRunnerRecord(opt("record"), RunnerProfile::Easy, command, program,
                      prep.request, basis, prep.basisHash, inventory, jobSource,
                      &result);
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
    const RunnerParsedArgs parsed =
        parseRunnerArgs(RunnerProfile::Easy, args, "job");
    bool hasJobFile = false;
    for (const std::string &token : parsed.positional)
      if (token.find('=') == std::string::npos) {
        hasJobFile = true;
        break;
      }
    if (!hasJobFile)
      throw std::runtime_error("job requires a FILE");
    JobFile job;
    if (!job.loadCli(parsed.positional))
      return 2;
    values = job.all();
    for (const auto &kv : parsed.values) {
      if (kv.first == "check" || kv.first == "explain" || kv.second.empty())
        continue;
      values[runnerFlagToJobKey(kv.first)] = kv.second.back();
    }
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
    check = parsed.has("check");
    explain = parsed.has("explain");
    jobSource = job.srcName();
  } else if (command == "run") {
    const RunnerParsedArgs parsed =
        parseRunnerArgs(RunnerProfile::Easy, args, "run");
    if (!parsed.positional.empty())
      throw std::runtime_error("run takes no positional arguments");
    values = runnerValuesFromParsed(parsed);
    check = parsed.has("check");
    explain = parsed.has("explain");
  } else {
    throw std::runtime_error("unsupported easy command '" + command + "'");
  }
  return runSet0Core(values, command, program, check, explain, jobSource);
}

} // namespace gausscode
