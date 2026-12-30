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
  const std::string derivativeText = parsed.last("derivative-pair");
  if (!derivativeText.empty()) {
    const DerivativePairForce derivative =
        parseDerivativePair(derivativeText, "--derivative-pair");
    operators.terms.push_back(makeDerivativePairTerm(
        OperatorPlacement::W1, "derivative-w1", derivative.singletC2MevFm2,
        derivative.tripletC2MevFm2, derivative.rangeFm));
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
  int levels = 1;
  if (parsed.has("levels")) {
    levels = runnerParseSingleInt(parsed.last("levels"), "levels");
    if (levels < 1)
      throw std::runtime_error("levels must be at least 1");
  }
  int referenceLevel = 0;
  if (parsed.has("reference-level")) {
    referenceLevel = runnerParseSingleInt(parsed.last("reference-level"),
                                          "reference_level");
  }
  if (referenceLevel < 0 || referenceLevel >= levels)
    throw std::runtime_error(
        "reference_level must satisfy 0 <= reference_level < levels");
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
  prep.request.levels = levels;
  prep.request.referenceLevel = referenceLevel;
  std::map<std::string, std::string> optionValues;
  for (const auto &kv : parsed.values) {
    if (kv.first == "check" || kv.first == "explain" || kv.second.empty())
      continue;
    optionValues[runnerFlagToJobKey(kv.first)] = kv.second.back();
  }
  applyClusterOptionsFromValues(prep.particles, optionValues, prep.request);
  emitRunnerRangeWarnings(prep.request.rangeWarnings);
  const std::unique_ptr<Engine> engine = makeSet0CoreEngine();
  engine->validate(prep.request);
  if (parsed.has("check")) {
    std::cout << "engine: " << engine->name() << "\n";
    std::cout << "system: " << prep.system << "\n";
    std::cout << "particles: " << prep.particles << "\n";
    std::cout << "profile: explicit\n";
    printRunnerCapability(std::cout, engine->capabilities(), prep.particles);
    return 0;
  }
  if (parsed.has("explain")) {
    std::cout << "engine: " << engine->name() << "\n";
    std::cout << "system: " << prep.system << "\n";
    std::cout << "basis: " << basis << "\n";
    std::cout << "profile: explicit\n";
    if (prep.particles == 5 || prep.particles == 6) {
      std::cout << "channel: " << runnerClusterChannelToken(prep.request)
                << "\n";
      std::cout << "component: " << prep.request.clusterComponent << "\n";
    }
    std::cout << "omega0: " << formatDouble(prep.request.h0Mev) << " MeV\n";
    std::cout << "levels: " << prep.request.levels << "\n";
    std::cout << "reference_level: " << prep.request.referenceLevel << "\n";
    std::cout << "stop_at: " << runStopName(prep.request.stop) << "\n";
    printRunnerCapability(std::cout, engine->capabilities(), prep.particles);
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
