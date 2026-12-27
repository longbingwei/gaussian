// R254/R265: shared runner services and input adapters. The core force-set
// and fixture details stay in this service layer behind a gausscode-owned
// profile=core reader; both command profiles consume only OperatorSet/
// RunRequest and the prepared outputs below.
#include "gausscode/RunnerServices.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>

#include "gausscode/Cli.h"
#include "gausscode/CoreForceSet.h"
#include "gausscode/Csv.h"
#include "gausscode/Fixture.h"
#include "gausscode/FixtureIo.h"
#include "gausscode/Hash.h"
#include "gausscode/TableOutput.h"
#include "gausscode/Version.h"

namespace gausscode {
namespace {

OperatorTerm corePairTerm(OperatorPlacement placement, const std::string &label,
                          const CorePairForce &pair) {
  return makePairSeparableTerm(placement, label, pair.singletMev,
                               pair.tripletMev, pair.singletRangeFm,
                               pair.tripletRangeFm);
}

OperatorTerm coreDerivativePairTerm(const CoreDerivativePair &pair) {
  return makeDerivativePairTerm(OperatorPlacement::W1, pair.label,
                                pair.singletC2MevFm2, pair.tripletC2MevFm2,
                                pair.rangeFm);
}

OperatorTerm coreManyBodyTerm(OperatorPlacement placement,
                              const std::string &label,
                              const CoreManyBodyForce &body) {
  return makeManyBodyScalarTerm(placement, label, body.bodyRank, body.kappaFm2,
                                body.strengthMev);
}

OperatorSet operatorSetFromForceSet(const CoreForceSet &forceSet) {
  OperatorSet out;
  out.terms.push_back(corePairTerm(OperatorPlacement::H0, forceSet.h0Pair.label,
                                   forceSet.h0Pair));
  if (forceSet.h0ThreeNf)
    out.terms.push_back(coreManyBodyTerm(
        OperatorPlacement::H0, forceSet.h0ThreeNf->label, *forceSet.h0ThreeNf));
  if (forceSet.h0FourNf)
    out.terms.push_back(coreManyBodyTerm(
        OperatorPlacement::H0, forceSet.h0FourNf->label, *forceSet.h0FourNf));
  out.terms.push_back(corePairTerm(OperatorPlacement::W1, forceSet.w1Pair.label,
                                   forceSet.w1Pair));
  if (forceSet.w1Derivative)
    out.terms.push_back(coreDerivativePairTerm(*forceSet.w1Derivative));
  if (forceSet.w1ThreeNf)
    out.terms.push_back(coreManyBodyTerm(
        OperatorPlacement::W1, forceSet.w1ThreeNf->label, *forceSet.w1ThreeNf));
  if (forceSet.w1FourNf)
    out.terms.push_back(coreManyBodyTerm(
        OperatorPlacement::W1, forceSet.w1FourNf->label, *forceSet.w1FourNf));
  return out;
}

bool parseBoolOption(const std::string &text, const std::string &what) {
  if (text == "yes" || text == "true" || text == "on" || text == "1")
    return true;
  if (text == "no" || text == "false" || text == "off" || text == "0")
    return false;
  throw std::runtime_error(what + " expects yes or no (got '" + text + "')");
}

bool isDefaultResponseSvmOptionValue(const std::string &key,
                                     const std::string &value) {
  if (key == "response_svm_max_kets")
    return value == "0";
  if (key == "response_svm_gain_tolerance") {
    try {
      return parseDouble(value, "response_svm_gain_tolerance") == 1e-10;
    } catch (const std::exception &) {
      return false;
    }
  }
  if (key == "response_svm_pivot_tolerance") {
    try {
      return parseDouble(value, "response_svm_pivot_tolerance") == 1e-12;
    } catch (const std::exception &) {
      return false;
    }
  }
  return false;
}

bool isDefaultSvmOptionValue(const std::string &key, const std::string &value) {
  if (key == "svm_max_shapes")
    return value == "0";
  if (key == "svm_batch_size")
    return value == "4";
  if (key == "svm_max_batches")
    return value == "0";
  if (key == "svm_tolerance") {
    try {
      return parseDouble(value, "svm_tolerance") == 1e-8;
    } catch (const std::exception &) {
      return false;
    }
  }
  if (key == "svm_resume") {
    try {
      return !parseBoolOption(value, "svm_resume");
    } catch (const std::exception &) {
      return false;
    }
  }
  return false;
}

// R263: canonical two-runner system naming. The legacy fixture/path names
// (`n-alpha`) map to `a5`; A=5 P-wave is the default cluster channel.
std::string canonicalCoreSystem(const std::string &system) {
  if (system == "n-alpha" || system == "nalpha" || system == "a5")
    return "a5";
  return system;
}

struct CoreClusterContext {
  int component{0};
  std::string channel; // A=5: "P" or "S"; A=6: empty (L=0).
};

CoreClusterContext
parseClusterContext(int particles,
                    const std::map<std::string, std::string> &values) {
  CoreClusterContext out;
  if (particles != 5 && particles != 6) {
    if (values.count("component"))
      throw std::runtime_error(
          "component is only valid for A=5,6 cluster runs");
    if (values.count("channel"))
      throw std::runtime_error("channel is only valid for A=5,6 cluster runs");
    return out;
  }
  const auto componentIt = values.find("component");
  if (componentIt == values.end() || componentIt->second.empty())
    throw std::runtime_error("A=5,6 cluster runs require component");
  out.component = runnerParseSingleInt(componentIt->second, "component");
  const int maxComponent = particles == 5 ? 3 : 5;
  if (out.component < 0 || out.component > maxComponent)
    throw std::runtime_error("component must be 0.." +
                             std::to_string(maxComponent) +
                             " for A=" + std::to_string(particles));
  const auto channelIt = values.find("channel");
  const std::string channel =
      channelIt == values.end() ? std::string() : channelIt->second;
  if (particles == 5) {
    if (channel.empty() || channel == "P")
      out.channel = "P";
    else if (channel == "S")
      out.channel = "S";
    else if (channel == "SD" || channel == "D")
      throw std::runtime_error(
          "A=5 cluster channel SD is deferred; this slice supports P "
          "(default) and S");
    else
      throw std::runtime_error("A=5 cluster channel expects P or S (got '" +
                               channel + "')");
  } else {
    if (!channel.empty()) {
      if (channel == "SD" || channel == "D")
        throw std::runtime_error(
            "A=6 cluster channel SD is deferred; this slice uses L=0 only");
      throw std::runtime_error(
          "A=6 cluster runs use L=0 and do not take channel (got '" + channel +
          "')");
    }
    out.channel.clear();
  }
  return out;
}

std::string encodeRecordToken(const std::string &text) {
  static const char *hex = "0123456789ABCDEF";
  std::string out;
  out.reserve(text.size());
  for (unsigned char c : text) {
    if (c <= 0x20 || c == '%') {
      out += '%';
      out += hex[(c >> 4) & 0xF];
      out += hex[c & 0xF];
    } else {
      out += static_cast<char>(c);
    }
  }
  return out;
}

std::optional<int>
parseExpectedForceSet(const std::map<std::string, std::string> &values) {
  const auto it = values.find("force_set");
  if (it == values.end())
    return std::nullopt;
  const std::string &v = it->second;
  if (v == "0" || v == "set0")
    return 0;
  if (v == "1" || v == "set1")
    return 1;
  if (v == "2" || v == "set2")
    return 2;
  throw std::runtime_error("force_set expects 0, 1 or 2 (got '" + v + "')");
}

struct CoreLoaded {
  bool haveFixture{false};
  Fixture fixture;
  int particleContext{0};
  CoreForceSet forceSet;
  OperatorSet operators;
};

CoreLoaded loadCoreInputs(const std::string &inventoryPath,
                          const std::string &basisPath,
                          const std::map<std::string, std::string> &values) {
  if (inventoryPath.empty())
    throw std::runtime_error("missing required key 'inventory'");
  CoreLoaded out;
  if (!basisPath.empty()) {
    out.fixture = readFixture(basisPath);
    out.haveFixture = true;
    out.particleContext = out.fixture.particles;
  }
  if (values.count("particles")) {
    const int particles =
        runnerParseSingleInt(values.at("particles"), "particles");
    if (out.haveFixture && particles != out.fixture.particles)
      throw std::runtime_error("particles '" + std::to_string(particles) +
                               "' does not match fixture particles '" +
                               std::to_string(out.fixture.particles) + "'");
    out.particleContext = particles;
  }
  const std::optional<int> expected = parseExpectedForceSet(values);
  CoreForceSetReadOptions read;
  read.expectedSet = expected;
  if (out.haveFixture)
    read.physConst = out.fixture.physConst;
  if (out.particleContext == 2) {
    read.disableH0ThreeNf = true;
    read.disableH0FourNf = true;
    read.disableW1ThreeNf = true;
    read.disableW1FourNf = true;
  }
  out.forceSet = readCoreForceSetInventory(inventoryPath, read);
  if (!out.forceSet.coreProfile)
    throw std::runtime_error(
        "gausscode-easy requires a profile=core force-set inventory");
  if (out.forceSet.forceSetName != "0")
    throw std::runtime_error("gausscode-easy initial slice supports Set 0");
  out.operators = operatorSetFromForceSet(out.forceSet);
  return out;
}

PerturbativeSummaryContext makeSummaryContext(const CoreForceSet &fs,
                                              const RunRequest &request,
                                              const Fixture *fixture) {
  PerturbativeSummaryContext ctx;
  ctx.stopLevel = runStopName(request.stop);
  ctx.pairObservables =
      corePairObservablesRecord(fs, fixture ? fixture->physConst : PhysConst{});
  auto add = [&](const char *placement, const CoreManyBodyForce *term) {
    if (!term)
      return;
    PerturbativeSummaryManyBody item;
    item.placement = placement;
    item.bodyRank = term->bodyRank;
    item.label = term->label;
    item.kappaFm2 = term->kappaFm2;
    item.strengthMev = term->strengthMev;
    item.source = term->source;
    ctx.manyBody.push_back(item);
  };
  add("H0", fs.h0ThreeNf ? &*fs.h0ThreeNf : nullptr);
  add("H0", fs.h0FourNf ? &*fs.h0FourNf : nullptr);
  add("W1", fs.w1ThreeNf ? &*fs.w1ThreeNf : nullptr);
  add("W1", fs.w1FourNf ? &*fs.w1FourNf : nullptr);
  return ctx;
}

const Basis *selectReferenceBasis(const Fixture &fixture, int orbitalL) {
  if ((fixture.particles == 3 || fixture.particles == 4) && orbitalL == 1 &&
      fixture.hasL1Basis)
    return &fixture.l1Basis;
  if ((fixture.particles == 3 || fixture.particles == 4) && orbitalL == 2 &&
      fixture.hasL2Basis)
    return &fixture.l2Basis;
  return &fixture.basis;
}

void validateReferenceBasisDirections(const Basis &basis, int orbitalL,
                                      int particles) {
  if (orbitalL <= 0)
    return;
  if (particles != 3 && particles != 4)
    throw std::runtime_error(
        "explicit orbital L>0 is only supported for A=3,4");
  const int d = basis.dim;
  if ((int)basis.directions.size() != basis.shapes * d)
    throw std::runtime_error(
        "A=3,4 L>0 reference basis requires direction vectors");
  for (int i = 0; i < basis.shapes; ++i) {
    double norm2 = 0.0;
    for (int k = 0; k < d; ++k) {
      const double v = basis.directions[(size_t)i * d + k];
      if (!std::isfinite(v))
        throw std::runtime_error(
            "A=3,4 L>0 reference basis directions must be finite");
      norm2 += v * v;
    }
    if (!(std::isfinite(norm2) && norm2 > 0.0))
      throw std::runtime_error(
          "A=3,4 L>0 reference basis requires nonzero directions");
  }
}

std::vector<RunCase> makeRunCases(int particles, const std::string &sectorText,
                                  const std::string &clusterChannel,
                                  const Fixture &fixture,
                                  std::optional<int> twoMT) {
  if (particles < 2 || particles > 6)
    throw std::runtime_error("high-level runner supports A=2..6");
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
  if (particles == 5 || particles == 6) {
    if (!sectorText.empty())
      throw std::runtime_error(
          "A=5,6 cluster runs use component/channel, not sector");
    if (twoMT)
      throw std::runtime_error("two_mt is only supported for A=3,4");
    std::string label;
    if (particles == 5) {
      const std::string channel =
          clusterChannel.empty() ? std::string("P") : clusterChannel;
      if (channel != "P" && channel != "S")
        throw std::runtime_error("A=5 cluster channel expects P or S (got '" +
                                 channel + "')");
      label = "A=5 cluster " + channel;
    } else {
      if (!clusterChannel.empty())
        throw std::runtime_error(
            "A=6 cluster runs use L=0 and do not take channel (got '" +
            clusterChannel + "')");
      label = "A=6 cluster L=0";
    }
    return {RunCase{0, 0, std::nullopt, label}};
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
  if (sector.L < 0 || sector.L > 2)
    throw std::runtime_error(
        "two-runner core engines support A=3,4 explicit L=0,1,2 only (got " +
        std::to_string(sector.L) + ")");
  if (twoMT) {
    if (std::abs(*twoMT) > sector.twoT || ((sector.twoT - *twoMT) % 2) != 0)
      throw std::runtime_error(
          "two_mt is invalid for the selected A=3,4 isospin sector");
  }
  return {RunCase{sector.twoS, sector.twoT, twoMT, sectorLabel(sector),
                  sector.L, sector.twoJ}};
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
  int orbitalL = 0;
  if (fixture.particles == 3 || fixture.particles == 4) {
    if (cases.empty())
      throw std::runtime_error("A=3,4 run requires at least one case");
    orbitalL = cases.front().orbitalL;
    for (const RunCase &runCase : cases)
      if (runCase.orbitalL != orbitalL)
        throw std::runtime_error(
            "A=3,4 mixed orbital L within one RunRequest is not supported");
  }
  const Basis *referenceBasis = selectReferenceBasis(fixture, orbitalL);
  validateReferenceBasisDirections(*referenceBasis, orbitalL,
                                   fixture.particles);
  RunRequest request;
  request.particles = fixture.particles;
  request.system = system;
  request.basis0 = *referenceBasis;
  request.cases = cases;
  request.clusterChannel = fixture.particles == 5 ? "P" : "";
  request.h0Mev = h0Mev;
  request.overlapTolerance = overlapTolerance;
  request.diagonalFloor = fixture.diagonalFloor;
  request.basisRangeFm = fixture.kernelForce.rangeFm;
  request.physConst = fixture.physConst;
  request.operators = operators;
  request.stop = stop;
  request.parameterSet = parameterSet;
  request.forceSet = forceSet;
  request.h0Model = h0Model;
  request.rangeWarnings = runnerDerivativeRangeWarnings(operators);
  return request;
}

} // namespace

double runnerParseSingleDouble(const std::string &text,
                               const std::string &what) {
  std::istringstream in(text);
  std::vector<std::string> tokens;
  std::string token;
  while (in >> token)
    tokens.push_back(token);
  if (tokens.size() != 1)
    throw std::runtime_error(what + " expects one value");
  return parseDouble(tokens.front(), what);
}

int runnerParseSingleInt(const std::string &text, const std::string &what) {
  std::istringstream in(text);
  std::vector<std::string> tokens;
  std::string token;
  while (in >> token)
    tokens.push_back(token);
  if (tokens.size() != 1)
    throw std::runtime_error(what + " expects one value");
  return parseInt(tokens.front(), what);
}

OperatorTerm makePairSeparableTerm(OperatorPlacement placement,
                                   const std::string &label, double singletMev,
                                   double tripletMev, double singletRangeFm,
                                   double tripletRangeFm) {
  OperatorTerm term;
  term.family = OperatorFamily::PairSeparable;
  term.placement = placement;
  term.label = label;
  PairSeparableOperator pair;
  pair.singletMev = singletMev;
  pair.tripletMev = tripletMev;
  pair.singletRangeFm = singletRangeFm;
  pair.tripletRangeFm = tripletRangeFm;
  term.pairSeparable = pair;
  return term;
}

OperatorTerm makeDerivativePairTerm(OperatorPlacement placement,
                                    const std::string &label,
                                    double singletC2MevFm2,
                                    double tripletC2MevFm2, double rangeFm) {
  OperatorTerm term;
  term.family = OperatorFamily::DerivativePair;
  term.placement = placement;
  term.label = label;
  DerivativePairOperator derivative;
  derivative.singletC2MevFm2 = singletC2MevFm2;
  derivative.tripletC2MevFm2 = tripletC2MevFm2;
  derivative.rangeFm = rangeFm;
  term.derivativePair = derivative;
  return term;
}

OperatorTerm makeManyBodyScalarTerm(OperatorPlacement placement,
                                    const std::string &label, int bodyRank,
                                    double kappaFm2, double strengthMev) {
  OperatorTerm term;
  term.family = OperatorFamily::ManyBodyScalar;
  term.placement = placement;
  term.label = label;
  term.manyBody = ManyBodyOperator{bodyRank, kappaFm2, strengthMev};
  return term;
}

namespace {

bool sameRange(double a, double b) {
  return std::fabs(a - b) <=
         1e-12 * std::max({1.0, std::fabs(a), std::fabs(b)});
}

} // namespace

std::vector<std::string>
runnerDerivativeRangeWarnings(const OperatorSet &operators) {
  const OperatorTerm *h0Pair = nullptr, *w1Pair = nullptr,
                     *derivative = nullptr;
  for (const OperatorTerm &term : operators.terms) {
    if (term.placement == OperatorPlacement::H0 &&
        term.family == OperatorFamily::PairSeparable && term.pairSeparable)
      h0Pair = &term;
    else if (term.placement == OperatorPlacement::W1 &&
             term.family == OperatorFamily::PairSeparable && term.pairSeparable)
      w1Pair = &term;
    else if (term.placement == OperatorPlacement::W1 &&
             term.family == OperatorFamily::DerivativePair &&
             term.derivativePair)
      derivative = &term;
  }
  std::vector<std::string> warnings;
  if (!derivative)
    return warnings;
  const double range = derivative->derivativePair->rangeFm;
  auto pairDiffers = [&](const PairSeparableOperator &pair, double r) {
    bool differs = false;
    bool active = false;
    if (pair.singletMev != 0.0) {
      active = true;
      differs = differs || !sameRange(r, pair.singletRangeFm);
    }
    if (pair.tripletMev != 0.0) {
      active = true;
      differs = differs || !sameRange(r, pair.tripletRangeFm);
    }
    return active && differs;
  };
  if (w1Pair && pairDiffers(*w1Pair->pairSeparable, range))
    warnings.push_back("derivative_w1");
  if (w1Pair && h0Pair) {
    const PairSeparableOperator &w1 = *w1Pair->pairSeparable;
    const PairSeparableOperator &h0 = *h0Pair->pairSeparable;
    bool differ = false;
    bool active = false;
    if (w1.singletMev != 0.0) {
      active = true;
      differ = differ || !sameRange(w1.singletRangeFm, h0.singletRangeFm);
    }
    if (w1.tripletMev != 0.0) {
      active = true;
      differ = differ || !sameRange(w1.tripletRangeFm, h0.tripletRangeFm);
    }
    if (active && differ)
      warnings.push_back("w1_h0");
  }
  return warnings;
}

void emitRunnerRangeWarnings(const std::vector<std::string> &warnings) {
  for (const std::string &token : warnings) {
    if (token == "derivative_w1")
      std::cerr << "gausscode: warning: DerivativePair range differs from "
                   "W1 SeparablePair range\n";
    else if (token == "w1_h0")
      std::cerr << "gausscode: warning: W1 SeparablePair range differs from "
                   "H0 pair range\n";
    else
      std::cerr << "gausscode: warning: " << token << "\n";
  }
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

void applySvmOptionsFromValues(const std::map<std::string, std::string> &values,
                               RunRequest &request) {
  const bool referenceEnabled =
      values.count("reference_svm")
          ? parseBoolOption(values.at("reference_svm"), "reference_svm")
          : false;
  const bool responseEnabled =
      values.count("response_svm")
          ? parseBoolOption(values.at("response_svm"), "response_svm")
          : false;
  for (const char *key :
       {"svm_max_shapes", "svm_batch_size", "svm_max_batches", "svm_tolerance",
        "svm_seed", "svm_checkpoint", "svm_resume"}) {
    if (!values.count(key))
      continue;
    if (!referenceEnabled && isDefaultSvmOptionValue(key, values.at(key)))
      continue;
    if (!referenceEnabled)
      throw std::runtime_error(std::string(key) +
                               " requires reference_svm = yes");
  }
  for (const char *key :
       {"response_svm_max_kets", "response_svm_gain_tolerance",
        "response_svm_pivot_tolerance", "response_candidates"}) {
    if (!values.count(key))
      continue;
    if (!responseEnabled &&
        isDefaultResponseSvmOptionValue(key, values.at(key)))
      continue;
    if (!responseEnabled)
      throw std::runtime_error(std::string(key) +
                               " requires response_svm = yes");
  }
  ReferenceSvmRunOptions reference;
  reference.enabled = referenceEnabled;
  if (values.count("svm_max_shapes"))
    reference.maxShapes =
        runnerParseSingleInt(values.at("svm_max_shapes"), "svm_max_shapes");
  if (values.count("svm_batch_size"))
    reference.batchSize =
        runnerParseSingleInt(values.at("svm_batch_size"), "svm_batch_size");
  if (values.count("svm_max_batches"))
    reference.maxBatches =
        runnerParseSingleInt(values.at("svm_max_batches"), "svm_max_batches");
  if (values.count("svm_tolerance"))
    reference.tolerance =
        parseDouble(values.at("svm_tolerance"), "svm_tolerance");
  if (values.count("svm_seed")) {
    uint64_t seed = 0;
    bool hasSeed = false;
    try {
      parseSeedFlag(values.at("svm_seed"), seed, hasSeed);
    } catch (const std::exception &) {
      throw std::runtime_error("svm_seed expects an unsigned integer");
    }
    reference.seed = seed;
  }
  if (values.count("svm_checkpoint"))
    reference.checkpointPath = values.at("svm_checkpoint");
  if (values.count("svm_resume"))
    reference.resume = parseBoolOption(values.at("svm_resume"), "svm_resume");
  if (reference.resume && reference.checkpointPath.empty())
    throw std::runtime_error("svm_resume requires svm_checkpoint = PATH");
  if (!reference.enabled && reference.resume)
    throw std::runtime_error("svm_resume requires reference_svm = yes");
  ResponseSvmRunOptions response;
  response.enabled = responseEnabled;
  if (values.count("response_svm_max_kets"))
    response.maxKets = runnerParseSingleInt(values.at("response_svm_max_kets"),
                                            "response_svm_max_kets");
  if (values.count("response_svm_gain_tolerance"))
    response.gainTolerance =
        parseDouble(values.at("response_svm_gain_tolerance"),
                    "response_svm_gain_tolerance");
  if (values.count("response_svm_pivot_tolerance"))
    response.pivotTolerance =
        parseDouble(values.at("response_svm_pivot_tolerance"),
                    "response_svm_pivot_tolerance");
  if (values.count("response_candidates"))
    response.candidatesPath = values.at("response_candidates");
  request.referenceSvm = reference;
  request.responseSvm = response;
}

std::string runnerReferenceSvmCapability(const EngineCapabilities &caps,
                                         int particles) {
  if (!caps.referenceSvm)
    return "unsupported";
  const std::string range =
      "A=" + std::to_string(caps.referenceSvmMinParticles) + ".." +
      std::to_string(caps.referenceSvmMaxParticles);
  if (particles == 0 || (particles >= caps.referenceSvmMinParticles &&
                         particles <= caps.referenceSvmMaxParticles))
    return range;
  return "unsupported (A=" + std::to_string(particles) + ")";
}

std::string runnerResponseSvmCapability(const EngineCapabilities &caps,
                                        int particles) {
  if (!caps.responseSvm)
    return "unsupported";
  const std::string range =
      "A=" + std::to_string(caps.responseSvmMinParticles) + ".." +
      std::to_string(caps.responseSvmMaxParticles);
  if (particles == 0 || (particles >= caps.responseSvmMinParticles &&
                         particles <= caps.responseSvmMaxParticles))
    return range;
  return "unsupported (A=" + std::to_string(particles) + ")";
}

std::string runnerResponseShapeSvmCapability(const EngineCapabilities &caps) {
  return caps.responseShapeSvm ? "supported" : "unsupported (boundary only)";
}

std::string runnerClusterCapability(const EngineCapabilities &caps,
                                    int particles) {
  (void)particles;
  if (!caps.cluster)
    return "unsupported (A=" + std::to_string(caps.clusterMinParticles) + ".." +
           std::to_string(caps.clusterMaxParticles) + ")";
  return "A=" + std::to_string(caps.clusterMinParticles) + ".." +
         std::to_string(caps.clusterMaxParticles);
}

bool runnerCapabilitySupported(const EngineCapabilities &caps, int particles) {
  if (particles == 5 || particles == 6)
    return caps.cluster;
  return particles == 0 || (particles >= 2 && particles <= caps.maxParticles);
}

void printRunnerCapability(std::ostream &out, const EngineCapabilities &caps,
                           int particles) {
  out << "radii: " << (caps.radii ? "computed" : "not-computed") << "\n";
  out << "reference_svm: " << runnerReferenceSvmCapability(caps, particles)
      << "\n";
  out << "response_svm: " << runnerResponseSvmCapability(caps, particles)
      << "\n";
  out << "response_candidate_svm: " << runnerResponseShapeSvmCapability(caps)
      << "\n";
  out << "cluster: " << runnerClusterCapability(caps, particles) << "\n";
  if (runnerCapabilitySupported(caps, particles)) {
    out << "capability: ok\n";
  } else if (particles == 5 || particles == 6) {
    out << "capability: unsupported (A=" << particles
        << " Set-0 cluster engine is not implemented in this slice)\n";
  } else {
    out << "capability: unsupported (A=" << particles << ")\n";
  }
}

CoreForceSetView
loadCoreForceSetView(const std::string &inventoryPath,
                     const std::string &basisPath,
                     const std::map<std::string, std::string> &values) {
  const CoreLoaded loaded = loadCoreInputs(inventoryPath, basisPath, values);
  CoreForceSetView view;
  view.operators = loaded.operators;
  view.forceSetName = loaded.forceSet.forceSetName;
  view.h0ModelName = loaded.forceSet.h0ModelName;
  view.parameterSet = loaded.forceSet.parameterSet;
  view.summary.pairObservables = corePairObservablesRecord(
      loaded.forceSet,
      loaded.haveFixture ? loaded.fixture.physConst : PhysConst{});
  view.particles = loaded.particleContext;
  view.rangeWarnings = runnerDerivativeRangeWarnings(loaded.operators);
  if (loaded.haveFixture) {
    view.system = canonicalCoreSystem(loaded.fixture.system);
    view.haveFixture = true;
  }
  return view;
}

PreparedCoreRun prepareCoreRun(const std::string &inventoryPath,
                               const std::string &basisPath,
                               const std::map<std::string, std::string> &values,
                               bool requireSystemKey) {
  if (basisPath.empty())
    throw std::runtime_error("missing required key 'basis'");
  const CoreLoaded loaded = loadCoreInputs(inventoryPath, basisPath, values);
  const Fixture &fixture = loaded.fixture;
  const std::string system = canonicalCoreSystem(fixture.system);
  if (values.count("system")) {
    if (values.at("system") != system)
      throw std::runtime_error("system '" + values.at("system") +
                               "' does not match fixture system '" +
                               fixture.system + "' (canonical name '" + system +
                               "')");
  } else if (requireSystemKey) {
    throw std::runtime_error("job requires key 'system'");
  }
  const CoreClusterContext cluster =
      parseClusterContext(fixture.particles, values);
  double h0 = fixture.traps.empty() ? 0.0 : fixture.traps.front();
  if (values.count("omega0"))
    h0 = runnerParseSingleDouble(values.at("omega0"), "omega0");
  if (!std::isfinite(h0) || h0 < 0.0)
    throw std::runtime_error("omega0 must be nonnegative and finite");
  if (values.count("levels")) {
    const int levels = runnerParseSingleInt(values.at("levels"), "levels");
    if (levels != 1)
      throw std::runtime_error("levels must be 1 in the high-level runner");
  }
  double tol = fixture.overlapTolerance;
  if (values.count("overlap_tolerance")) {
    tol = parseDouble(values.at("overlap_tolerance"), "overlap_tolerance");
    if (!(tol > 0.0 && tol < 1.0))
      throw std::runtime_error("overlap_tolerance must be between 0 and 1");
  }
  const RunStop stop = values.count("stop_at")
                           ? parseRunStop(values.at("stop_at"))
                           : RunStop::W2;
  std::optional<int> twoMT;
  if (values.count("two_mt"))
    twoMT = runnerParseSingleInt(values.at("two_mt"), "two_mt");
  const std::string sectorText =
      values.count("sector") ? values.at("sector") : std::string();
  const std::vector<RunCase> cases = makeRunCases(
      fixture.particles, sectorText, cluster.channel, fixture, twoMT);
  const std::string h0Model = loaded.forceSet.h0ModelName;
  RunRequest request =
      makeRunRequest(fixture, system, loaded.operators, cases, h0, tol, stop,
                     loaded.forceSet.parameterSet, "0", h0Model);
  request.clusterComponent = cluster.component;
  request.clusterChannel = cluster.channel;
  applySvmOptionsFromValues(values, request);
  PreparedCoreRun out;
  out.summary = makeSummaryContext(loaded.forceSet, request, &fixture);
  out.forceSetName = loaded.forceSet.forceSetName;
  out.h0ModelName = h0Model;
  out.parameterSet = loaded.forceSet.parameterSet;
  out.system = system;
  out.basisHash = fixture.basisHash;
  out.particles = fixture.particles;
  out.request = request;
  return out;
}

void applyClusterOptionsFromValues(
    int particles, const std::map<std::string, std::string> &values,
    RunRequest &request) {
  const CoreClusterContext cluster = parseClusterContext(particles, values);
  request.clusterComponent = cluster.component;
  request.clusterChannel = cluster.channel;
  if (particles == 5) {
    for (RunCase &runCase : request.cases)
      runCase.channel = "A=5 cluster " + cluster.channel;
  }
}

std::string runnerClusterChannelToken(const RunRequest &request) {
  if (request.particles == 5)
    return request.clusterChannel == "S" ? "S" : "P";
  if (request.particles == 6)
    return "L0";
  return "";
}

PreparedExplicitRun
prepareExplicitRun(const std::string &basisPath, const OperatorSet &operators,
                   const std::string &sectorText, std::optional<int> twoMT,
                   const std::optional<double> &omega0Override,
                   const std::optional<double> &overlapToleranceOverride,
                   RunStop stop) {
  if (basisPath.empty())
    throw std::runtime_error("missing required key 'basis'");
  const Fixture fixture = readFixture(basisPath);
  double h0 = fixture.traps.empty() ? 0.0 : fixture.traps.front();
  if (omega0Override)
    h0 = *omega0Override;
  if (!std::isfinite(h0) || h0 < 0.0)
    throw std::runtime_error("omega0 must be nonnegative and finite");
  double tol = fixture.overlapTolerance;
  if (overlapToleranceOverride)
    tol = *overlapToleranceOverride;
  if (!(tol > 0.0 && tol < 1.0))
    throw std::runtime_error("overlap_tolerance must be between 0 and 1");
  const std::vector<RunCase> cases =
      makeRunCases(fixture.particles, sectorText,
                   fixture.particles == 5 ? std::string("P") : std::string(),
                   fixture, twoMT);
  const std::string system = canonicalCoreSystem(fixture.system);
  PreparedExplicitRun out;
  out.request = makeRunRequest(fixture, system, operators, cases, h0, tol, stop,
                               "expert", "", "explicit");
  out.system = system;
  out.basisHash = fixture.basisHash;
  out.particles = fixture.particles;
  return out;
}

void writeRunnerRecord(const std::string &path, RunnerProfile profile,
                       const std::string &command, const std::string &program,
                       const RunRequest &request, const std::string &basisPath,
                       const std::string &basisHash,
                       const std::string &inventoryPath,
                       const std::string &jobSource, const RunResult *result) {
  std::ofstream out(path);
  if (!out)
    throw std::runtime_error("cannot write record " + path);
  out << "record: mode=two-runner-" << runnerProfileName(profile)
      << " program=" << program << " command=" << command
      << " system=" << request.system;
  if ((request.particles == 3 || request.particles == 4) &&
      !request.cases.empty()) {
    const RunCase &runCase = request.cases.front();
    out << " orbital_l=" << runCase.orbitalL;
    if (runCase.twoMT)
      out << " two_mt=" << *runCase.twoMT;
    if (runCase.twoJ)
      out << " two_j=" << *runCase.twoJ;
  }
  if (request.particles == 5 || request.particles == 6)
    out << " channel=" << runnerClusterChannelToken(request)
        << " component=" << request.clusterComponent;
  out << " profile=" << (profile == RunnerProfile::Easy ? "core" : "explicit")
      << " basis_sha256=" << sha256File(basisPath)
      << " basis_hash=" << (basisHash.empty() ? "-" : basisHash)
      << " inventory_sha256="
      << (inventoryPath.empty() || inventoryPath == "-"
              ? std::string("-")
              : sha256File(inventoryPath))
      << " force_set="
      << (request.forceSet.empty() ? std::string("-") : request.forceSet)
      << " h0_model=" << request.h0Model
      << " parameter_set=" << request.parameterSet
      << " traps=" << formatDouble(request.h0Mev)
      << " levels=1 stop_at=" << runStopName(request.stop)
      << " overlap_tolerance=" << formatDouble(request.overlapTolerance)
      << " diagonal_floor=" << formatDouble(request.diagonalFloor)
      << " radii=not-computed"
      << " reference_svm=" << (request.referenceSvm.enabled ? "on" : "off");
  if (result && !result->referenceSvm.empty()) {
    const ReferenceSvmDiagnostic &diag = result->referenceSvm.front();
    out << " reference_svm_cases=" << result->referenceSvm.size()
        << " reference_svm_status=" << diag.status
        << " reference_svm_accepted=" << diag.accepted
        << " reference_svm_rejected=" << diag.rejected
        << " reference_svm_batches=" << diag.batches
        << " reference_svm_initial_mev=" << formatDouble(diag.initialEnergy)
        << " reference_svm_final_mev=" << formatDouble(diag.finalEnergy)
        << " reference_svm_shapes=" << diag.initialShapes << "->"
        << diag.finalShapes << " reference_svm_seed=" << diag.seed;
    if (!diag.checkpointPath.empty())
      out << " reference_svm_checkpoint="
          << encodeRecordToken(diag.checkpointPath);
    if (diag.resumed)
      out << " reference_svm_resumed=yes";
    if (result->referenceSvm.size() > 1) {
      out << " reference_svm_details=";
      for (size_t i = 0; i < result->referenceSvm.size(); ++i) {
        const ReferenceSvmDiagnostic &item = result->referenceSvm[i];
        if (i)
          out << ",";
        out << i << ":" << item.status << ":" << item.accepted << ":"
            << item.rejected << ":" << item.batches << ":"
            << formatDouble(item.initialEnergy) << ":"
            << formatDouble(item.finalEnergy) << ":" << item.initialShapes
            << "->" << item.finalShapes << ":" << item.seed << ":"
            << (item.resumed ? 1 : 0);
      }
    }
  }
  out << " response_svm=" << (request.responseSvm.enabled ? "on" : "off");
  if (request.responseSvm.enabled && result && !result->rows.empty()) {
    out << " response_svm_status=" << result->rows.front().responseSvm
        << " response_svm_kets=" << result->rows.front().responseSvmKets
        << " response_svm_cases=" << result->rows.size();
  }
  if (!request.rangeWarnings.empty()) {
    out << " range_warnings=";
    for (size_t i = 0; i < request.rangeWarnings.size(); ++i) {
      if (i)
        out << ",";
      out << request.rangeWarnings[i];
    }
  }
  out << " job=" << jobSource << " status=ok"
      << " code_version=" << codeVersion() << " code_commit=" << codeCommit()
      << "\n";
  out.flush();
  if (!out)
    throw std::runtime_error("write failed for " + path);
}

void writeRunnerOutput(const std::string &format, const std::string &csvPath,
                       const RunResult &result,
                       const PerturbativeSummaryContext &summary,
                       std::ostream *stream) {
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
  std::ostream &out = stream ? *stream : std::cout;
  if (format == "table") {
    writePerturbativeSummary(out, result.rows, summary);
  } else if (csvPath.empty()) {
    writePerturbativeLevels(out, result.rows);
  }
}

} // namespace gausscode
