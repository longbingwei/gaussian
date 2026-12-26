// R253: low-level gausscode-expert analytic command modules.
#include "gausscode/RunnerCommands.h"

#include <cmath>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Cli.h"
#include "gausscode/Engine.h"
#include "gausscode/Fixture.h"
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

OperatorTerm pairTerm(OperatorPlacement placement, const std::string &label,
                      const SeparablePairForce &pair) {
  OperatorTerm term;
  term.family = OperatorFamily::PairSeparable;
  term.placement = placement;
  term.label = label;
  PairSeparableOperator p;
  p.singletMev = pair.singletMev;
  p.tripletMev = pair.tripletMev;
  p.singletRangeFm = pair.singletRangeFm;
  p.tripletRangeFm = pair.tripletRangeFm;
  term.pairSeparable = p;
  return term;
}

OperatorTerm manyBodyTerm(OperatorPlacement placement, const std::string &label,
                          const ForceTerm &body) {
  OperatorTerm term;
  term.family = OperatorFamily::ManyBodyScalar;
  term.placement = placement;
  term.label = label;
  term.manyBody = ManyBodyOperator{body.bodyRank, body.kappa, body.strengthMev};
  return term;
}

} // namespace

int runExpertCommand(const std::string &command,
                     const std::vector<std::string> &args,
                     const std::string &program) {
  if (command != "solve" && command != "perturb")
    throw std::runtime_error("unsupported expert command '" + command + "'");
  const RunnerParsedArgs parsed = parseRunnerArgs(RunnerProfile::Expert, args);
  if (!parsed.positional.empty())
    throw std::runtime_error(command + " takes no positional arguments");
  const std::string basis = parsed.last("basis");
  if (basis.empty())
    throw std::runtime_error("--basis FILE is required");
  const std::string pairH0Text = parsed.last("pair_h0");
  if (pairH0Text.empty())
    throw std::runtime_error("--pair_h0 GS,RS,GT,RT is required");
  const Fixture fixture = readFixture(basis);
  OperatorSet operators;
  operators.terms.push_back(
      pairTerm(OperatorPlacement::H0, "pair-h0",
               parseSeparablePair(pairH0Text, "--pair_h0")));
  const std::string pairW1Text = parsed.last("pair_w1");
  if (!pairW1Text.empty())
    operators.terms.push_back(
        pairTerm(OperatorPlacement::W1, "pair-w1",
                 parseSeparablePair(pairW1Text, "--pair_w1")));
  int h0Index = 0, w1Index = 0;
  const auto termIt = parsed.values.find("term");
  if (termIt != parsed.values.end())
    for (const std::string &text : termIt->second) {
      const ForceTerm ft = parseTerm(text, "--term");
      operators.terms.push_back(
          manyBodyTerm(OperatorPlacement::H0,
                       "manybody-h0-" + std::to_string(++h0Index), ft));
    }
  const auto termW1It = parsed.values.find("term_w1");
  if (termW1It != parsed.values.end())
    for (const std::string &text : termW1It->second) {
      const ForceTerm ft = parseTerm(text, "--term_w1");
      operators.terms.push_back(
          manyBodyTerm(OperatorPlacement::W1,
                       "manybody-w1-" + std::to_string(++w1Index), ft));
    }
  double h0 = fixture.traps.empty() ? 0.0 : fixture.traps.front();
  if (parsed.has("omega0"))
    h0 = parseSingleDouble(parsed.last("omega0"), "omega0");
  if (!std::isfinite(h0) || h0 < 0.0)
    throw std::runtime_error("omega0 must be nonnegative and finite");
  if (parsed.has("levels") &&
      parseSingleInt(parsed.last("levels"), "levels") != 1)
    throw std::runtime_error("levels must be 1");
  double tol = fixture.overlapTolerance;
  if (parsed.has("overlap_tolerance")) {
    tol = parseDouble(parsed.last("overlap_tolerance"), "overlap_tolerance");
    if (!(tol > 0.0 && tol < 1.0))
      throw std::runtime_error("overlap_tolerance must be between 0 and 1");
  }
  const std::string format =
      parsed.has("format") ? parsed.last("format") : "csv";
  if (format != "csv" && format != "table")
    throw std::runtime_error("format expects csv or table");
  const RunStop stop = parsed.has("stop_at")
                           ? parseRunStop(parsed.last("stop_at"))
                           : (command == "solve" ? RunStop::H0 : RunStop::W2);
  std::optional<int> twoMT;
  if (parsed.has("two_mt"))
    twoMT = parseSingleInt(parsed.last("two_mt"), "two_mt");
  const std::vector<RunCase> cases =
      makeRunCases(fixture.particles, parsed.last("sector"), fixture, twoMT);
  const RunRequest request =
      makeRunRequest(fixture, fixture.system, operators, cases, h0, tol, stop,
                     "expert", "", "explicit");
  if (parsed.has("check")) {
    std::cout << "system: " << fixture.system << "\n";
    std::cout << "profile: explicit\n";
    std::cout << "radii: not-computed\n";
    std::cout << "capability: ok\n";
    return 0;
  }
  if (parsed.has("explain")) {
    std::cout << "system: " << fixture.system << "\n";
    std::cout << "basis: " << basis << "\n";
    std::cout << "profile: explicit\n";
    std::cout << "omega0: " << formatDouble(h0) << " MeV\n";
    std::cout << "stop_at: " << runStopName(stop) << "\n";
    std::cout << "radii: not-computed\n";
    std::cout << "capability: ok\n";
    return 0;
  }
  const std::unique_ptr<Engine> engine = makeAnalyticEngine();
  const RunResult result = engine->solve(request);
  PerturbativeSummaryContext summary;
  summary.stopLevel = runStopName(stop);
  writeRunnerOutput(format, parsed.last("csv"), result, summary);
  const std::string record = parsed.last("record");
  if (!record.empty())
    writeRunnerRecord(record, RunnerProfile::Expert, command, program, request,
                      fixture, basis, "-", "<cli>");
  return 0;
}

} // namespace gausscode
