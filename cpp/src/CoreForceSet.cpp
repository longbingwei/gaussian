// R265: gausscode-owned profile=core Set-0 force-set inventory reader used
// by the two-runner services; removes their dependency on cgv2/ForceSet.
#include "gausscode/CoreForceSet.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Csv.h"
#include "gausscode/SeparableScattering.h"

namespace gausscode {
namespace {

constexpr const char *kHeader = "gausscode operator inventory v1";

std::string trim(const std::string &s) {
  size_t b = 0, e = s.size();
  while (b < e && std::isspace(static_cast<unsigned char>(s[b])))
    ++b;
  while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1])))
    --e;
  return s.substr(b, e - b);
}

std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) {
    return static_cast<char>(std::tolower(c));
  });
  return s;
}

double parseNumber(const std::string &text, const std::string &where) {
  size_t used = 0;
  double value = 0.0;
  try {
    value = std::stod(text, &used);
  } catch (const std::exception &) {
    throw std::runtime_error(where + ": expected a number, got '" + text + "'");
  }
  if (used != text.size())
    throw std::runtime_error(where + ": expected a number, got '" + text + "'");
  return value;
}

int parseForceSetNumber(const std::string &text, const std::string &where) {
  const std::string v = lower(text);
  if (v == "0" || v == "set0")
    return 0;
  if (v == "1" || v == "set1")
    return 1;
  if (v == "2" || v == "set2")
    return 2;
  throw std::runtime_error(where + ": unknown force_set '" + text + "'");
}

using RawTerms = std::vector<std::map<std::string, std::string>>;

std::map<std::string, std::string> parseTermTokens(const std::string &line,
                                                   const std::string &where) {
  std::istringstream in(line);
  std::string token;
  std::map<std::string, std::string> fields;
  while (in >> token) {
    const size_t eq = token.find('=');
    if (eq == std::string::npos || eq == 0)
      throw std::runtime_error(where + ": malformed term field '" + token +
                               "'");
    const std::string key = token.substr(0, eq);
    const std::string value = token.substr(eq + 1);
    if (fields.count(key))
      throw std::runtime_error(where + ": duplicate term field '" + key + "'");
    fields[key] = value;
  }
  return fields;
}

std::string requireField(const std::map<std::string, std::string> &fields,
                         const std::string &key, const std::string &where) {
  const auto it = fields.find(key);
  if (it == fields.end() || it->second.empty())
    throw std::runtime_error(where + ": missing term field '" + key + "'");
  return it->second;
}

bool knownOptionalCgv2Field(const std::string &key) {
  static const char *const known[] = {
      "channel",       "table",           "fitted",           "shifts",
      "singlet_a_fm",  "singlet_re_fm",   "singlet_range_fm", "triplet_a_fm",
      "triplet_re_fm", "triplet_range_fm"};
  for (const char *name : known)
    if (key == name)
      return true;
  return false;
}

void rejectUnknownFields(const std::map<std::string, std::string> &fields,
                         const std::vector<std::string> &allowed,
                         const std::string &where) {
  for (const auto &kv : fields) {
    if (std::find(allowed.begin(), allowed.end(), kv.first) == allowed.end()) {
      if (knownOptionalCgv2Field(kv.first))
        throw std::runtime_error(
            where + ": profile=core does not support term field '" + kv.first +
            "' (supported core terms use common strengths, vc/vsigma or "
            "common NNCommon a_fm/re_fm targets)");
      throw std::runtime_error(where + ": unknown term field '" + kv.first +
                               "'");
    }
  }
}

CorePairForce parsePair(const std::map<std::string, std::string> &fields,
                        const std::string &kind, const std::string &where,
                        const PhysConst &physConst) {
  CorePairForce pair;
  pair.label = requireField(fields, "label", where);
  pair.regulator = requireField(fields, "regulator", where);
  pair.source = requireField(fields, "source", where);
  if (pair.label.find_first_of(" \t\r\n,;=") != std::string::npos)
    throw std::runtime_error(where + ": label contains whitespace or "
                                     "separators");
  if (kind == "NNCommon") {
    rejectUnknownFields(fields,
                        {"label", "kind", "placement", "strength", "range_fm",
                         "a_fm", "re_fm", "regulator", "source"},
                        where);
    const bool haveStrength = fields.count("strength") != 0;
    const bool haveA = fields.count("a_fm") != 0;
    const bool haveRe = fields.count("re_fm") != 0;
    if ((haveA || haveRe) && haveStrength)
      throw std::runtime_error(where +
                               ": NNCommon mixes targets with strength=");
    if (haveA || haveRe) {
      SeparableScatteringTarget target;
      if (haveA)
        target.aFm = parseNumber(fields.at("a_fm"), where);
      if (haveRe)
        target.reFm = parseNumber(fields.at("re_fm"), where);
      if (fields.count("range_fm"))
        target.rangeFm = parseNumber(fields.at("range_fm"), where);
      const SeparablePairSolution sol = resolveSeparableTargets(
          target, separableK(physConst), where + ": NNCommon H0 pair");
      pair.singletMev = pair.tripletMev = sol.strengthMev;
      pair.singletRangeFm = pair.tripletRangeFm = sol.rangeFm;
    } else {
      if (!haveStrength)
        throw std::runtime_error(
            where + ": NNCommon needs strength= (or a_fm/re_fm targets)");
      pair.singletMev = pair.tripletMev =
          parseNumber(fields.at("strength"), where);
      pair.singletRangeFm = pair.tripletRangeFm =
          parseNumber(requireField(fields, "range_fm", where), where);
    }
  } else {
    if (fields.count("a_fm") || fields.count("re_fm"))
      throw std::runtime_error(
          where + ": SeparablePair does not take a_fm/re_fm; use "
                  "singlet_strength/triplet_strength or vc/vsigma");
    rejectUnknownFields(fields,
                        {"label", "kind", "placement", "singlet_strength",
                         "triplet_strength", "vc", "vsigma", "range_fm",
                         "regulator", "source"},
                        where);
    const bool canonical = fields.count("singlet_strength") != 0 ||
                           fields.count("triplet_strength") != 0;
    const bool central = fields.count("vc") != 0 || fields.count("vsigma") != 0;
    if (canonical && central)
      throw std::runtime_error(
          where + ": SeparablePair mixes singlet/triplet and vc/vsigma");
    if (!canonical && !central)
      throw std::runtime_error(
          where + ": SeparablePair needs singlet_strength/triplet_strength "
                  "or vc/vsigma");
    const double range =
        parseNumber(requireField(fields, "range_fm", where), where);
    if (canonical) {
      if (!fields.count("singlet_strength") ||
          !fields.count("triplet_strength"))
        throw std::runtime_error(
            where +
            ": SeparablePair needs both singlet_strength and triplet_strength");
      pair.singletMev = parseNumber(fields.at("singlet_strength"), where);
      pair.tripletMev = parseNumber(fields.at("triplet_strength"), where);
    } else {
      if (!fields.count("vc") || !fields.count("vsigma"))
        throw std::runtime_error(where +
                                 ": SeparablePair needs both vc and vsigma");
      const double vc = parseNumber(fields.at("vc"), where);
      const double vsigma = parseNumber(fields.at("vsigma"), where);
      pair.singletMev = vc - 3.0 * vsigma;
      pair.tripletMev = vc + vsigma;
    }
    pair.singletRangeFm = pair.tripletRangeFm = range;
  }
  if (!std::isfinite(pair.singletMev) || !std::isfinite(pair.tripletMev) ||
      !std::isfinite(pair.singletRangeFm) ||
      !std::isfinite(pair.tripletRangeFm) || !(pair.singletRangeFm > 0.0))
    throw std::runtime_error(
        where + ": pair needs finite strengths and a positive range");
  if (pair.regulator.empty() || pair.source.empty())
    throw std::runtime_error(where + ": pair needs regulator/source");
  return pair;
}

CoreDerivativePair
parseDerivativePair(const std::map<std::string, std::string> &fields,
                    const std::string &where) {
  for (const char *legacy : {"channel", "strength", "table"})
    if (fields.count(legacy))
      throw std::runtime_error(
          where + ": DerivativePair does not take '" + legacy +
          "'; use derivative_singlet_strength, derivative_triplet_strength "
          "and range_fm");
  rejectUnknownFields(
      fields,
      {"label", "kind", "placement", "derivative_singlet_strength",
       "derivative_triplet_strength", "range_fm", "regulator", "source"},
      where);
  CoreDerivativePair pair;
  pair.label = requireField(fields, "label", where);
  pair.regulator = requireField(fields, "regulator", where);
  pair.source = requireField(fields, "source", where);
  if (pair.label.find_first_of(" \t\r\n,;=") != std::string::npos)
    throw std::runtime_error(where +
                             ": label contains whitespace or separators");
  pair.singletC2MevFm2 = parseNumber(
      requireField(fields, "derivative_singlet_strength", where), where);
  pair.tripletC2MevFm2 = parseNumber(
      requireField(fields, "derivative_triplet_strength", where), where);
  pair.rangeFm = parseNumber(requireField(fields, "range_fm", where), where);
  if (!std::isfinite(pair.singletC2MevFm2) ||
      !std::isfinite(pair.tripletC2MevFm2) || !std::isfinite(pair.rangeFm) ||
      !(pair.rangeFm > 0.0))
    throw std::runtime_error(
        where + ": DerivativePair needs finite strengths and range_fm > 0");
  if (pair.regulator.empty() || pair.source.empty())
    throw std::runtime_error(where + ": DerivativePair needs regulator/source");
  return pair;
}

CoreManyBodyForce
parseManyBody(const std::map<std::string, std::string> &fields,
              const std::string &kind, const std::string &where) {
  rejectUnknownFields(fields,
                      {"label", "kind", "placement", "kappa_fm2", "strength",
                       "regulator", "source"},
                      where);
  CoreManyBodyForce body;
  body.label = requireField(fields, "label", where);
  body.bodyRank = kind == "Scalar3NF" ? 3 : 4;
  body.kappaFm2 = parseNumber(requireField(fields, "kappa_fm2", where), where);
  body.strengthMev =
      parseNumber(requireField(fields, "strength", where), where);
  body.regulator = requireField(fields, "regulator", where);
  body.source = requireField(fields, "source", where);
  if (body.label.find_first_of(" \t\r\n,;=") != std::string::npos)
    throw std::runtime_error(where + ": label contains whitespace or "
                                     "separators");
  if (!std::isfinite(body.kappaFm2) || !(body.kappaFm2 > 0.0) ||
      !std::isfinite(body.strengthMev))
    throw std::runtime_error(
        where + ": many-body term needs kappa_fm2 > 0 and finite strength");
  if (body.regulator.empty() || body.source.empty())
    throw std::runtime_error(where + ": many-body term needs "
                                     "regulator/source");
  return body;
}

} // namespace

CoreForceSet readCoreForceSetInventory(const std::string &path,
                                       const CoreForceSetReadOptions &options) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("cannot open force-set inventory: " + path);
  std::string line;
  if (!std::getline(in, line))
    throw std::runtime_error("empty force-set inventory: " + path);
  if (!line.empty() && line.back() == '\r')
    line.pop_back();
  if (line != kHeader)
    throw std::runtime_error("force-set inventory header must be '" +
                             std::string(kHeader) + "': " + path);

  CoreForceSet spec;
  bool haveForceSet = false, haveProfile = false, haveParameterSet = false,
       haveH0Model = false, havePieces = false;
  bool profileCore = false;
  int forceSetNumber = 0;
  std::string profileText = "standard";
  std::string parameterSet;
  std::string h0Model;
  RawTerms rawTerms;
  size_t lineNo = 1;
  while (std::getline(in, line)) {
    ++lineNo;
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    const size_t hash = line.find('#');
    if (hash != std::string::npos)
      line = line.substr(0, hash);
    const std::string text = trim(line);
    if (text.empty())
      continue;
    const std::string where = path + ":" + std::to_string(lineNo);
    if (text.rfind("term ", 0) == 0) {
      rawTerms.push_back(parseTermTokens(text.substr(5), where));
      continue;
    }
    const size_t eq = text.find('=');
    if (eq == std::string::npos)
      throw std::runtime_error(where + ": expected key = value");
    const std::string key = trim(text.substr(0, eq));
    const std::string value = trim(text.substr(eq + 1));
    if (value.empty())
      throw std::runtime_error(where + ": empty value for '" + key + "'");
    if (key == "force_set") {
      if (haveForceSet)
        throw std::runtime_error(where + ": duplicate force_set");
      forceSetNumber = parseForceSetNumber(value, where);
      haveForceSet = true;
    } else if (key == "profile") {
      if (haveProfile)
        throw std::runtime_error(where + ": duplicate profile");
      profileText = lower(value);
      profileCore = profileText == "core";
      if (profileText != "core" && profileText != "standard" &&
          profileText != "default")
        throw std::runtime_error(where + ": unknown profile '" + value + "'");
      haveProfile = true;
    } else if (key == "parameter_set") {
      if (haveParameterSet)
        throw std::runtime_error(where + ": duplicate parameter_set");
      parameterSet = value;
      haveParameterSet = true;
    } else if (key == "h0_model") {
      if (haveH0Model)
        throw std::runtime_error(where + ": duplicate h0_model");
      h0Model = value;
      haveH0Model = true;
    } else if (key == "pieces") {
      if (havePieces)
        throw std::runtime_error(where + ": duplicate pieces");
      if (value != "incremental")
        throw std::runtime_error(
            where + ": profile=core force-set inventory only supports "
                    "pieces = incremental");
      havePieces = true;
    } else {
      throw std::runtime_error(where + ": unknown inventory key '" + key + "'");
    }
  }
  if (!haveForceSet)
    throw std::runtime_error("force-set inventory needs force_set: " + path);
  if (!haveParameterSet)
    throw std::runtime_error("force-set inventory needs parameter_set: " +
                             path);
  if (!haveH0Model)
    throw std::runtime_error("force-set inventory needs h0_model: " + path);
  if (options.expectedSet && *options.expectedSet != forceSetNumber)
    throw std::runtime_error("expected force_set " +
                             std::to_string(*options.expectedSet) +
                             ", file has " + std::to_string(forceSetNumber));
  if (!(haveProfile && profileCore)) {
    // Keep the historical two-runner error and avoid parsing standard
    // contact/table terms; loadCoreInputs reports the profile=core error.
    spec.coreProfile = false;
    spec.forceSetName = std::to_string(forceSetNumber);
    spec.h0ModelName = h0Model;
    spec.parameterSet = parameterSet;
    return spec;
  }
  if (forceSetNumber != 0)
    throw std::runtime_error(
        "two-runner core profile requires a profile=core Set-0 inventory");
  if (h0Model != "su4-common" && h0Model != "Su4Common")
    throw std::runtime_error(
        "profile=core supports the su4-common h0_model only");
  if (parameterSet.find_first_of(" \t\r\n,;=") != std::string::npos)
    throw std::runtime_error(
        "force-set inventory: parameter_set must be a single token");

  spec.coreProfile = true;
  spec.forceSetName = "0";
  spec.h0ModelName = "su4-common";
  spec.parameterSet = parameterSet;
  bool haveH0Pair = false, haveW1Pair = false, haveW1Derivative = false;
  bool haveH0ThreeNf = false, haveH0FourNf = false;
  bool haveW1ThreeNf = false, haveW1FourNf = false;
  std::vector<std::string> labels;
  for (size_t idx = 0; idx < rawTerms.size(); ++idx) {
    const auto &fields = rawTerms[idx];
    const std::string where = path + ": term " + std::to_string(idx + 1);
    const std::string label = requireField(fields, "label", where);
    const std::string kind = requireField(fields, "kind", where);
    const std::string placement = requireField(fields, "placement", where);
    if (std::find(labels.begin(), labels.end(), label) != labels.end())
      throw std::runtime_error(where + ": duplicate label '" + label + "'");
    labels.push_back(label);
    const std::string place = lower(placement);
    if (place != "h0" && place != "w1")
      throw std::runtime_error(where + ": placement must be H0 or W1");
    if (kind == "NNCommon") {
      if (place != "h0")
        throw std::runtime_error(where + ": NNCommon must be in H0");
      if (haveH0Pair)
        throw std::runtime_error(where +
                                 ": only one H0 NNCommon pair is supported");
      spec.h0Pair = parsePair(fields, kind, where, options.physConst);
      haveH0Pair = true;
    } else if (kind == "SeparablePair") {
      if (place != "w1")
        throw std::runtime_error(where +
                                 ": SeparablePair core W1 term must be in W1");
      if (haveW1Pair)
        throw std::runtime_error(where +
                                 ": only one W1 SeparablePair is supported");
      spec.w1Pair = parsePair(fields, kind, where, options.physConst);
      haveW1Pair = true;
    } else if (kind == "DerivativePair") {
      if (place != "w1")
        throw std::runtime_error(where +
                                 ": DerivativePair must be placed in W1");
      if (haveW1Derivative)
        throw std::runtime_error(where +
                                 ": only one W1 DerivativePair is supported");
      spec.w1Derivative = parseDerivativePair(fields, where);
      haveW1Derivative = true;
    } else if (kind == "Scalar3NF" || kind == "Model4NF") {
      CoreManyBodyForce body = parseManyBody(fields, kind, where);
      bool &have = kind == "Scalar3NF"
                       ? (place == "h0" ? haveH0ThreeNf : haveW1ThreeNf)
                       : (place == "h0" ? haveH0FourNf : haveW1FourNf);
      if (have)
        throw std::runtime_error(where + ": duplicate " + kind + " placement");
      auto &slot = kind == "Scalar3NF"
                       ? (place == "h0" ? spec.h0ThreeNf : spec.w1ThreeNf)
                       : (place == "h0" ? spec.h0FourNf : spec.w1FourNf);
      slot = std::move(body);
      have = true;
    } else if (kind == "DerivativeContact" || kind == "NNTablePotential") {
      throw std::runtime_error("profile=core does not support " + kind +
                               " terms");
    } else {
      throw std::runtime_error(where + ": kind '" + kind +
                               "' is not supported in profile=core");
    }
  }
  if (!haveH0Pair)
    throw std::runtime_error(
        "profile=core force-set needs one H0 NNCommon pair");
  if (!haveW1Pair)
    throw std::runtime_error(
        "profile=core force-set needs one W1 SeparablePair");

  if (options.disableH0ThreeNf)
    spec.h0ThreeNf.reset();
  if (options.disableH0FourNf)
    spec.h0FourNf.reset();
  if (options.disableW1ThreeNf)
    spec.w1ThreeNf.reset();
  if (options.disableW1FourNf)
    spec.w1FourNf.reset();
  if (!options.disableW1ThreeNf && !spec.w1ThreeNf)
    throw std::runtime_error(
        "profile=core force-set needs one W1 Scalar3NF unless disabled");
  if (!options.disableW1FourNf && !spec.w1FourNf)
    throw std::runtime_error(
        "profile=core force-set needs one W1 Model4NF unless disabled");
  return spec;
}

std::string corePairObservablesRecord(const CoreForceSet &spec,
                                      const PhysConst &physConst) {
  const double K = separableK(physConst);
  auto clean = [](double value) {
    return std::fabs(value) <= 1e-12 ? 0.0 : value;
  };
  const double a = clean(separableScatteringLength(
      spec.h0Pair.singletMev, spec.h0Pair.singletRangeFm, K));
  const double re = clean(separableEffectiveRange(
      spec.h0Pair.singletMev, spec.h0Pair.singletRangeFm, K));
  return "h0:common:a=" + formatDouble(a) + ",re=" + formatDouble(re);
}

} // namespace gausscode
