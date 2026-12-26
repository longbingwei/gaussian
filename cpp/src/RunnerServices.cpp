// R253: shared services for the two-runner structure.
#include "gausscode/RunnerServices.h"

#include <fstream>
#include <iostream>
#include <stdexcept>

#include "gausscode/Cli.h"
#include "gausscode/Csv.h"
#include "gausscode/Hash.h"
#include "gausscode/TableOutput.h"
#include "gausscode/Version.h"

namespace gausscode {
namespace {

OperatorTerm pairTerm(OperatorPlacement placement, const std::string &label,
                      const cgv2::PairTerm &pair) {
  OperatorTerm term;
  term.family = OperatorFamily::PairSeparable;
  term.placement = placement;
  term.label = label;
  PairSeparableOperator p;
  p.singletMev = pair.value.singlet;
  p.tripletMev = pair.value.triplet;
  p.singletRangeFm = pair.value.singletRangeFm;
  p.tripletRangeFm = pair.value.tripletRangeFm;
  term.pairSeparable = p;
  return term;
}

OperatorTerm manyBodyTerm(OperatorPlacement placement, const std::string &label,
                          const cgv2::ManyBodyTerm &body) {
  OperatorTerm term;
  term.family = OperatorFamily::ManyBodyScalar;
  term.placement = placement;
  term.label = label;
  term.manyBody = ManyBodyOperator{body.bodyRank, body.kappaFm2, body.strength};
  return term;
}

} // namespace

OperatorSet operatorSetFromForceSet(const cgv2::ResolvedForceSet &forceSet) {
  if (!forceSet.coreProfile)
    throw std::invalid_argument(
        "two-runner initial engine requires a profile=core force-set "
        "inventory");
  if (!forceSet.contacts.empty() || forceSet.w1Table)
    throw std::invalid_argument(
        "two-runner core profile does not support contacts or W1 tables");
  OperatorSet out;
  out.terms.push_back(
      pairTerm(OperatorPlacement::H0, forceSet.h0Pair.label, forceSet.h0Pair));
  if (forceSet.h0ThreeNf)
    out.terms.push_back(manyBodyTerm(
        OperatorPlacement::H0, forceSet.h0ThreeNf->label, *forceSet.h0ThreeNf));
  if (forceSet.h0FourNf)
    out.terms.push_back(manyBodyTerm(
        OperatorPlacement::H0, forceSet.h0FourNf->label, *forceSet.h0FourNf));
  out.terms.push_back(
      pairTerm(OperatorPlacement::W1, forceSet.w1Pair.label, forceSet.w1Pair));
  if (forceSet.w1ThreeNf)
    out.terms.push_back(manyBodyTerm(
        OperatorPlacement::W1, forceSet.w1ThreeNf->label, *forceSet.w1ThreeNf));
  if (forceSet.w1FourNf)
    out.terms.push_back(manyBodyTerm(
        OperatorPlacement::W1, forceSet.w1FourNf->label, *forceSet.w1FourNf));
  return out;
}

RunStop parseRunStop(const std::string &text) {
  if (text == "H0")
    return RunStop::H0;
  if (text == "W1")
    return RunStop::W1;
  if (text == "W2")
    return RunStop::W2;
  throw std::runtime_error("stop_at expects H0, W1 or W2 (got '" + text + "')");
}

std::string runStopName(RunStop stop) {
  switch (stop) {
  case RunStop::H0:
    return "H0";
  case RunStop::W1:
    return "W1";
  case RunStop::W2:
    return "W2";
  }
  throw std::logic_error("runStopName: invalid stop");
}

std::vector<RunCase> makeRunCases(int particles, const std::string &sectorText,
                                  const Fixture &fixture,
                                  std::optional<int> twoMT) {
  if (particles < 2 || particles > 4)
    throw std::runtime_error("high-level runner supports A=2..4");
  if (particles == 2) {
    if (!sectorText.empty())
      throw std::runtime_error(
          "A=2 runs use the 1S0/3S1 channels and do not take sector");
    if (fixture.hasSector)
      throw std::runtime_error(
          "A=2 fixture should not carry an explicit sector");
    if (twoMT)
      throw std::runtime_error("two_mt is only supported for A=3,4");
    return {RunCase{0, 2, std::nullopt, "1S0"},
            RunCase{2, 0, std::nullopt, "3S1"}};
  }
  Sector sector;
  if (!sectorText.empty()) {
    sector = parseSector(sectorText, particles, "--sector");
  } else if (fixture.hasSector) {
    sector = fixture.sector;
    if (sector.particles == 0)
      sector.particles = particles;
  } else {
    throw std::runtime_error(
        "A=3,4 runs require a fixture sector or sector job key");
  }
  validateSector(sector);
  return {RunCase{sector.twoS, sector.twoT, twoMT, sectorLabel(sector)}};
}

RunRequest makeRunRequest(const Fixture &fixture, const std::string &system,
                          const OperatorSet &operators,
                          const std::vector<RunCase> &cases, double h0Mev,
                          double overlapTolerance, RunStop stop,
                          const std::string &parameterSet,
                          const std::string &forceSet,
                          const std::string &h0Model) {
  if (fixture.kernelForce.kind != "spin-local")
    throw std::runtime_error(
        "two-runner core engines require a spin-local basis fixture");
  if (fixture.kernelForce.strengthMev != 0.0 ||
      fixture.kernelForce.spinMev != 0.0)
    throw std::runtime_error(
        "two-runner core basis fixture must carry the zero-strength "
        "spin-local basis force");
  if (!(fixture.kernelForce.rangeFm > 0.0))
    throw std::runtime_error("two-runner basis fixture has invalid range");
  RunRequest request;
  request.particles = fixture.particles;
  request.system = system;
  request.basis0 = fixture.basis;
  request.cases = cases;
  request.h0Mev = h0Mev;
  request.overlapTolerance = overlapTolerance;
  request.basisRangeFm = fixture.kernelForce.rangeFm;
  request.physConst = fixture.physConst;
  request.operators = operators;
  request.stop = stop;
  request.parameterSet = parameterSet;
  request.forceSet = forceSet;
  request.h0Model = h0Model;
  return request;
}

void writeRunnerRecord(const std::string &path, RunnerProfile profile,
                       const std::string &command, const std::string &program,
                       const RunRequest &request, const Fixture &fixture,
                       const std::string &basisPath,
                       const std::string &inventoryPath,
                       const std::string &jobSource) {
  std::ofstream out(path);
  if (!out)
    throw std::runtime_error("cannot write record " + path);
  out << "record: mode=two-runner-" << runnerProfileName(profile)
      << " program=" << program << " command=" << command
      << " system=" << request.system
      << " profile=" << (request.forceSet.empty() ? "explicit" : "core")
      << " basis_sha256=" << sha256File(basisPath)
      << " basis_hash=" << (fixture.basisHash.empty() ? "-" : fixture.basisHash)
      << " inventory_sha256="
      << (inventoryPath.empty() || inventoryPath == "-"
              ? std::string("-")
              : sha256File(inventoryPath))
      << " force_set=" << request.forceSet << " h0_model=" << request.h0Model
      << " parameter_set=" << request.parameterSet
      << " traps=" << formatDouble(request.h0Mev)
      << " levels=1 stop_at=" << runStopName(request.stop)
      << " overlap_tolerance=" << formatDouble(request.overlapTolerance)
      << " radii=not-computed job=" << jobSource << " status=ok"
      << " code_version=" << codeVersion() << " code_commit=" << codeCommit()
      << "\n";
  out.flush();
  if (!out)
    throw std::runtime_error("write failed for " + path);
}

void writeRunnerOutput(const std::string &format, const std::string &csvPath,
                       const RunResult &result,
                       const PerturbativeSummaryContext &summary) {
  if (format != "csv" && format != "table")
    throw std::runtime_error("format expects csv or table (got '" + format +
                             "')");
  if (!csvPath.empty()) {
    std::ofstream file(csvPath, std::ios::binary);
    if (!file)
      throw std::runtime_error("cannot write " + csvPath);
    writePerturbativeLevels(file, result.rows);
    if (!file)
      throw std::runtime_error("write failed for " + csvPath);
  }
  if (format == "table") {
    writePerturbativeSummary(std::cout, result.rows, summary);
  } else if (csvPath.empty()) {
    writePerturbativeLevels(std::cout, result.rows);
  }
}

} // namespace gausscode
