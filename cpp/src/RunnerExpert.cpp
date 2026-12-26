// R254: low-level gausscode-expert analytic command modules.
#include "gausscode/RunnerCommands.h"

#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/BasisCli.h"
#include "gausscode/Cli.h"
#include "gausscode/Engine.h"
#include "gausscode/Interaction.h"
#include "gausscode/RunnerMetadata.h"
#include "gausscode/RunnerServices.h"

namespace gausscode {

int runExpertCommand(const std::string &command,
                     const std::vector<std::string> &args,
                     const std::string &program) {
  if (command == "basis") {
    std::vector<std::string> basisArgs;
    basisArgs.push_back("basis");
    basisArgs.insert(basisArgs.end(), args.begin(), args.end());
    return runBasisCommand(basisArgs, program + " basis");
  }
  if (command != "solve" && command != "perturb")
    throw std::runtime_error("unsupported expert command '" + command + "'");
  const RunnerParsedArgs parsed =
      parseRunnerArgs(RunnerProfile::Expert, args, command);
  if (!parsed.positional.empty())
    throw std::runtime_error(command + " takes no positional arguments");
  const std::string basis = parsed.last("basis");
  if (basis.empty())
    throw std::runtime_error("--basis FILE is required");
  const std::string pairH0Text = parsed.last("pair-h0");
  if (pairH0Text.empty())
    throw std::runtime_error("--pair-h0 GS,RS,GT,RT is required");
  const SeparablePairForce h0Pair = parseSeparablePair(pairH0Text, "--pair-h0");
  OperatorSet operators;
  operators.terms.push_back(makePairSeparableTerm(
      OperatorPlacement::H0, "pair-h0", h0Pair.singletMev, h0Pair.tripletMev,
      h0Pair.singletRangeFm, h0Pair.tripletRangeFm));
  const std::string pairW1Text = parsed.last("pair-w1");
  if (!pairW1Text.empty()) {
    const SeparablePairForce w1Pair =
        parseSeparablePair(pairW1Text, "--pair-w1");
    operators.terms.push_back(makePairSeparableTerm(
        OperatorPlacement::W1, "pair-w1", w1Pair.singletMev, w1Pair.tripletMev,
        w1Pair.singletRangeFm, w1Pair.tripletRangeFm));
  }
  int h0Index = 0, w1Index = 0;
  const auto termIt = parsed.values.find("term");
  if (termIt != parsed.values.end())
    for (const std::string &text : termIt->second) {
      const ForceTerm ft = parseTerm(text, "--term");
      operators.terms.push_back(makeManyBodyScalarTerm(
          OperatorPlacement::H0, "manybody-h0-" + std::to_string(++h0Index),
          ft.bodyRank, ft.kappa, ft.strengthMev));
    }
  const auto termW1It = parsed.values.find("term-w1");
  if (termW1It != parsed.values.end())
    for (const std::string &text : termW1It->second) {
      const ForceTerm ft = parseTerm(text, "--term-w1");
      operators.terms.push_back(makeManyBodyScalarTerm(
          OperatorPlacement::W1, "manybody-w1-" + std::to_string(++w1Index),
          ft.bodyRank, ft.kappa, ft.strengthMev));
    }
  if (parsed.has("levels") &&
      runnerParseSingleInt(parsed.last("levels"), "levels") != 1)
    throw std::runtime_error("levels must be 1");
  std::optional<double> omega0Override;
  if (parsed.has("omega0"))
    omega0Override = runnerParseSingleDouble(parsed.last("omega0"), "omega0");
  std::optional<double> overlapToleranceOverride;
  if (parsed.has("overlap-tolerance"))
    overlapToleranceOverride =
        parseDouble(parsed.last("overlap-tolerance"), "overlap_tolerance");
  const std::string format =
      parsed.has("format") ? parsed.last("format") : "csv";
  if (format != "csv" && format != "table")
    throw std::runtime_error("format expects csv or table");
  const RunStop stop = parsed.has("stop-at")
                           ? parseRunStop(parsed.last("stop-at"))
                           : (command == "solve" ? RunStop::H0 : RunStop::W2);
  std::optional<int> twoMT;
  if (parsed.has("two-mt"))
    twoMT = runnerParseSingleInt(parsed.last("two-mt"), "two_mt");
  PreparedExplicitRun prep =
      prepareExplicitRun(basis, operators, parsed.last("sector"), twoMT,
                         omega0Override, overlapToleranceOverride, stop);
  std::map<std::string, std::string> optionValues;
  for (const auto &kv : parsed.values) {
    if (kv.first == "check" || kv.first == "explain" || kv.second.empty())
      continue;
    optionValues[runnerFlagToJobKey(kv.first)] = kv.second.back();
  }
  applySvmOptionsFromValues(optionValues, prep.request);
  const std::unique_ptr<Engine> engine = makeAnalyticEngine();
  engine->validate(prep.request);
  if (parsed.has("check")) {
    std::cout << "engine: " << engine->name() << "\n";
    std::cout << "system: " << prep.system << "\n";
    std::cout << "particles: " << prep.particles << "\n";
    std::cout << "profile: explicit\n";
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
    std::cout << "cluster: "
              << runnerClusterCapability(engine->capabilities(), prep.particles)
              << "\n";
    std::cout << "capability: ok\n";
    return 0;
  }
  if (parsed.has("explain")) {
    std::cout << "engine: " << engine->name() << "\n";
    std::cout << "system: " << prep.system << "\n";
    std::cout << "basis: " << basis << "\n";
    std::cout << "profile: explicit\n";
    std::cout << "omega0: " << formatDouble(prep.request.h0Mev) << " MeV\n";
    std::cout << "stop_at: " << runStopName(prep.request.stop) << "\n";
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
    std::cout << "cluster: "
              << runnerClusterCapability(engine->capabilities(), prep.particles)
              << "\n";
    std::cout << "capability: ok\n";
    return 0;
  }
  const RunResult result = engine->solve(prep.request);
  PerturbativeSummaryContext summary;
  summary.stopLevel = runStopName(prep.request.stop);
  writeRunnerOutput(format, parsed.last("csv"), result, summary);
  const std::string record = parsed.last("record");
  if (!record.empty())
    writeRunnerRecord(record, RunnerProfile::Expert, command, program,
                      prep.request, basis, prep.basisHash, "-", "<cli>",
                      &result);
  return 0;
}

} // namespace gausscode
