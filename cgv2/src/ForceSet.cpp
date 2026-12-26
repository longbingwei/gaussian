// Clean Set 0/1/2 force-set schema: parser, canonicalization, validation
// and provenance records. The operator kernels remain in gausscode; this
// module deliberately has no legacy prescription code.
#include "cgv2/ForceSet.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Csv.h"
#include "gausscode/Hash.h"
#include "gausscode/Momentum.h"
#include "gausscode/SeparableScattering.h"
#include "gausscode/TablePotential.h"

namespace cgv2 {

namespace {

constexpr const char *kInventoryHeader = "gausscode operator inventory v1";

// Nijmegen PWA 1995 NN S-wave low-energy parameters (fm):
// a_1S0 = -23.739, r_e,1S0 = 2.680, a_3S1 = 5.420, r_e,3S1 = 1.753.
constexpr double kDefaultSingletAFm = -23.739;
constexpr double kDefaultSingletReFm = 2.680;
constexpr double kDefaultTripletAFm = 5.420;
constexpr double kDefaultTripletReFm = 1.753;

bool near(double a, double b) {
  return std::fabs(a - b) <=
         1e-12 * std::max({1.0, std::fabs(a), std::fabs(b)});
}

std::string trim(const std::string &s) {
  size_t b = 0, e = s.size();
  while (b < e && std::isspace(static_cast<unsigned char>(s[b])))
    ++b;
  while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1])))
    --e;
  return s.substr(b, e - b);
}

std::vector<std::string> splitWords(const std::string &s) {
  std::istringstream in(s);
  std::vector<std::string> out;
  std::string word;
  while (in >> word)
    out.push_back(word);
  return out;
}

double parseDouble(const std::string &s, const std::string &where) {
  size_t used = 0;
  double value = 0.0;
  try {
    value = std::stod(s, &used);
  } catch (const std::exception &) {
    throw std::runtime_error(where + ": expected a number, got '" + s + "'");
  }
  if (used != s.size())
    throw std::runtime_error(where + ": expected a number, got '" + s + "'");
  return value;
}

ForceSet parseForceSet(const std::string &s, const std::string &where) {
  if (s == "0" || s == "set0" || s == "Set0")
    return ForceSet::Set0;
  if (s == "1" || s == "set1" || s == "Set1")
    return ForceSet::Set1;
  if (s == "2" || s == "set2" || s == "Set2")
    return ForceSet::Set2;
  throw std::runtime_error(where + ": unknown force_set '" + s +
                           "' (use 0, 1 or 2)");
}

H0Model parseH0Model(const std::string &s, const std::string &where) {
  if (s == "su4-common" || s == "Su4Common")
    return H0Model::Su4Common;
  if (s == "separable-singlet-triplet" || s == "SeparableSingletTriplet")
    return H0Model::SeparableSingletTriplet;
  throw std::runtime_error(where + ": unknown h0_model '" + s +
                           "' (use su4-common or separable-singlet-triplet)");
}

bool parseCoreProfile(const std::string &s, const std::string &where) {
  if (s == "standard" || s == "default")
    return false;
  if (s == "core")
    return true;
  throw std::runtime_error(where + ": unknown profile '" + s +
                           "' (use standard or core)");
}

std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) {
    return static_cast<char>(std::tolower(c));
  });
  return s;
}

Placement parsePlacement(const std::string &s, const std::string &where) {
  const std::string v = lower(s);
  if (v == "h0")
    return Placement::H0;
  if (v == "w1")
    return Placement::W1;
  if (v == "w2")
    throw std::runtime_error(
        where + ": placement W2 is not supported by the cgv2 force-set schema");
  if (v == "auto")
    throw std::runtime_error(
        where + ": placement=auto is not allowed in the cgv2 force-set schema");
  throw std::runtime_error(where + ": unknown placement '" + s +
                           "' (use H0 or W1)");
}

ContactChannel parseContactChannel(const std::string &s,
                                   const std::string &where) {
  if (s == "1S0")
    return ContactChannel::OneS0;
  if (s == "3S1")
    return ContactChannel::ThreeS1;
  throw std::runtime_error(where + ": unknown contact channel '" + s +
                           "' (use 1S0 or 3S1)");
}

std::string tableFingerprint(const gausscode::NNTable &table) {
  return table.sha256.empty() ? gausscode::tableContentDigest(table)
                              : table.sha256;
}

struct RawTerm {
  std::string label;
  std::string kind;
  std::string channel;
  std::string placement;
  double strength{1.0};
  bool haveStrength{false};
  double rangeFm{0.0};
  bool haveRange{false};
  double kappaFm2{0.0};
  bool haveKappa{false};
  std::optional<double> singletStrength;
  std::optional<double> tripletStrength;
  std::optional<double> vc;
  std::optional<double> vsigma;
  std::optional<double> aFm;
  std::optional<double> reFm;
  std::optional<double> singletA;
  std::optional<double> singletRe;
  std::optional<double> singletRange;
  std::optional<double> tripletA;
  std::optional<double> tripletRe;
  std::optional<double> tripletRange;
  std::string regulator;
  std::string source;
  std::shared_ptr<const gausscode::NNTable> table;
  bool haveTable{false};
};

std::string uniqueLabel(const ResolvedForceSet &spec, const std::string &base) {
  auto used = [&](const std::string &candidate) {
    if (candidate == spec.h0Pair.label || candidate == spec.w1Pair.label)
      return true;
    if (spec.h0ThreeNf && spec.h0ThreeNf->label == candidate)
      return true;
    if (spec.h0FourNf && spec.h0FourNf->label == candidate)
      return true;
    if (spec.w1ThreeNf && spec.w1ThreeNf->label == candidate)
      return true;
    if (spec.w1FourNf && spec.w1FourNf->label == candidate)
      return true;
    if (spec.w1Table && spec.w1Table->label == candidate)
      return true;
    for (const ContactTerm &contact : spec.contacts)
      if (contact.label == candidate)
        return true;
    return false;
  };
  if (!used(base))
    return base;
  for (int n = 2;; ++n) {
    const std::string candidate = base + "-" + std::to_string(n);
    if (!used(candidate))
      return candidate;
  }
}

// Replacement of one placement's many-body list. Existing labels for the
// same body rank are preserved; otherwise canonical labels are used.
void applyManyBodyOverride(ResolvedForceSet &spec, Placement placement,
                           const std::vector<ManyBodyInput> &terms) {
  std::optional<ManyBodyTerm> &three =
      placement == Placement::H0 ? spec.h0ThreeNf : spec.w1ThreeNf;
  std::optional<ManyBodyTerm> &four =
      placement == Placement::H0 ? spec.h0FourNf : spec.w1FourNf;
  const std::string oldThree = three ? three->label : std::string();
  const std::string oldFour = four ? four->label : std::string();
  const std::string suffix = placement == Placement::H0 ? "h0" : "w1";

  bool seenThree = false, seenFour = false;
  for (const ManyBodyInput &input : terms) {
    if (input.bodyRank != 3 && input.bodyRank != 4)
      throw std::invalid_argument(
          "force-set many-body override expects body rank 3 or 4");
    if (!std::isfinite(input.kappaFm2) || !(input.kappaFm2 > 0.0) ||
        !std::isfinite(input.strength))
      throw std::invalid_argument(
          "force-set many-body override needs finite strength and "
          "kappa_fm2 > 0");
    if (input.bodyRank == 3) {
      if (seenThree)
        throw std::invalid_argument(
            "force-set many-body override has duplicate body rank 3");
      seenThree = true;
    } else {
      if (seenFour)
        throw std::invalid_argument(
            "force-set many-body override has duplicate body rank 4");
      seenFour = true;
    }
  }

  three.reset();
  four.reset();
  for (const ManyBodyInput &input : terms) {
    ManyBodyTerm term;
    term.bodyRank = input.bodyRank;
    term.kappaFm2 = input.kappaFm2;
    term.strength = input.strength;
    term.regulator = "none";
    term.source = "cli";
    if (input.bodyRank == 3)
      term.label =
          !oldThree.empty() ? oldThree : uniqueLabel(spec, "3nf-" + suffix);
    else
      term.label =
          !oldFour.empty() ? oldFour : uniqueLabel(spec, "4nf-" + suffix);
    if (input.bodyRank == 3)
      three = std::move(term);
    else
      four = std::move(term);
  }
}

} // namespace

std::string forceSetName(ForceSet set) {
  switch (set) {
  case ForceSet::Set0:
    return "0";
  case ForceSet::Set1:
    return "1";
  case ForceSet::Set2:
    return "2";
  }
  throw std::logic_error("cgv2: unknown force set");
}

std::string h0ModelName(H0Model model) {
  switch (model) {
  case H0Model::Su4Common:
    return "su4-common";
  case H0Model::SeparableSingletTriplet:
    return "separable-singlet-triplet";
  }
  throw std::logic_error("cgv2: unknown H0 model");
}

std::string contactChannelName(ContactChannel channel) {
  switch (channel) {
  case ContactChannel::OneS0:
    return "1S0";
  case ContactChannel::ThreeS1:
    return "3S1";
  }
  throw std::logic_error("cgv2: unknown contact channel");
}

// Physics [eq:sep-pair-transform]: singlet = V_c - 3 V_sigma,
// triplet = V_c + V_sigma.
PairStrength pairFromCentralSpin(double vc, double vsigma, double rangeFm) {
  if (!std::isfinite(vc) || !std::isfinite(vsigma) || !std::isfinite(rangeFm))
    throw std::invalid_argument(
        "cgv2: pair strengths and range must be finite");
  PairStrength out;
  out.singlet = vc - 3.0 * vsigma;
  out.triplet = vc + vsigma;
  out.singletRangeFm = rangeFm;
  out.tripletRangeFm = rangeFm;
  return out;
}

ResolvedForceSet readForceSetInventory(const std::string &path,
                                       const ReadOptions &options) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("cgv2 readForceSetInventory: cannot open '" +
                             path + "'");
  const std::filesystem::path base = std::filesystem::path(path).parent_path();
  ResolvedForceSet spec;
  bool haveHeader = false;
  bool haveForceSet = false, haveH0Model = false, haveParameterSet = false;
  bool haveProfile = false;
  std::vector<RawTerm> rawTerms;
  int lineNo = 0;
  std::string line;
  while (std::getline(in, line)) {
    ++lineNo;
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    const size_t hash = line.find('#');
    if (hash != std::string::npos)
      line.erase(hash);
    line = trim(line);
    if (line.empty())
      continue;
    const std::string where =
        "cgv2 readForceSetInventory: " + path + ":" + std::to_string(lineNo);
    if (!haveHeader) {
      if (line != kInventoryHeader)
        throw std::runtime_error(where + ": expected header '" +
                                 kInventoryHeader + "', got '" + line + "'");
      haveHeader = true;
      continue;
    }
    const std::vector<std::string> words = splitWords(line);
    if (!words.empty() && words[0] == "term") {
      RawTerm term;
      std::vector<std::string> seenKeys;
      bool haveLabel = false, haveKind = false;
      for (size_t i = 1; i < words.size(); ++i) {
        const std::string &token = words[i];
        const size_t eq = token.find('=');
        if (eq == std::string::npos || eq == 0 || eq + 1 >= token.size())
          throw std::runtime_error(
              where + ": term field expects key=value, got '" + token + "'");
        const std::string key = token.substr(0, eq);
        const std::string val = token.substr(eq + 1);
        if (std::find(seenKeys.begin(), seenKeys.end(), key) != seenKeys.end())
          throw std::runtime_error(where + ": duplicate term field '" + key +
                                   "'");
        seenKeys.push_back(key);
        if (key == "fitted" || key == "shifts")
          throw std::runtime_error(
              where + ": legacy field '" + key +
              "' is not supported by the cgv2 force-set schema");
        if (key == "label") {
          term.label = val;
          haveLabel = true;
        } else if (key == "kind") {
          term.kind = val;
          haveKind = true;
        } else if (key == "channel") {
          term.channel = val == "-" ? std::string() : val;
        } else if (key == "placement") {
          term.placement = val;
        } else if (key == "strength") {
          term.strength = parseDouble(val, where);
          term.haveStrength = true;
        } else if (key == "range_fm") {
          term.rangeFm = parseDouble(val, where);
          term.haveRange = true;
        } else if (key == "kappa_fm2") {
          term.kappaFm2 = parseDouble(val, where);
          term.haveKappa = true;
        } else if (key == "singlet_strength") {
          term.singletStrength = parseDouble(val, where);
        } else if (key == "triplet_strength") {
          term.tripletStrength = parseDouble(val, where);
        } else if (key == "vc") {
          term.vc = parseDouble(val, where);
        } else if (key == "vsigma") {
          term.vsigma = parseDouble(val, where);
        } else if (key == "a_fm") {
          term.aFm = parseDouble(val, where);
        } else if (key == "re_fm") {
          term.reFm = parseDouble(val, where);
        } else if (key == "singlet_a_fm") {
          term.singletA = parseDouble(val, where);
        } else if (key == "singlet_re_fm") {
          term.singletRe = parseDouble(val, where);
        } else if (key == "singlet_range_fm") {
          term.singletRange = parseDouble(val, where);
        } else if (key == "triplet_a_fm") {
          term.tripletA = parseDouble(val, where);
        } else if (key == "triplet_re_fm") {
          term.tripletRe = parseDouble(val, where);
        } else if (key == "triplet_range_fm") {
          term.tripletRange = parseDouble(val, where);
        } else if (key == "regulator") {
          term.regulator = val;
        } else if (key == "source") {
          term.source = val;
        } else if (key == "table") {
          const std::filesystem::path tablePath =
              std::filesystem::path(val).is_absolute()
                  ? std::filesystem::path(val)
                  : base / val;
          term.table = std::make_shared<const gausscode::NNTable>(
              gausscode::readNNTable(tablePath.string()));
          term.haveTable = true;
        } else {
          throw std::runtime_error(where + ": unknown term field '" + key +
                                   "'");
        }
      }
      if (!haveLabel || !haveKind)
        throw std::runtime_error(where +
                                 ": term needs label=... and kind=... fields");
      rawTerms.push_back(std::move(term));
    } else {
      const size_t eq = line.find('=');
      if (eq == std::string::npos)
        throw std::runtime_error(where + ": expected key = value or term line");
      const std::string key = trim(line.substr(0, eq));
      const std::string val = trim(line.substr(eq + 1));
      if (key == "prescription")
        throw std::runtime_error(
            where + ": legacy prescription is not supported by the cgv2 "
                    "force-set schema; use force_set = 0|1|2");
      if (key == "force_set") {
        if (haveForceSet)
          throw std::runtime_error(where + ": duplicate force_set line");
        spec.set = parseForceSet(val, where);
        haveForceSet = true;
      } else if (key == "h0_model") {
        if (haveH0Model)
          throw std::runtime_error(where + ": duplicate h0_model line");
        spec.h0Model = parseH0Model(val, where);
        haveH0Model = true;
      } else if (key == "profile") {
        if (haveProfile)
          throw std::runtime_error(where + ": duplicate profile line");
        spec.coreProfile = parseCoreProfile(val, where);
        haveProfile = true;
      } else if (key == "parameter_set") {
        if (haveParameterSet)
          throw std::runtime_error(where + ": duplicate parameter_set line");
        spec.parameterSet = val;
        haveParameterSet = true;
      } else if (key == "pieces") {
        if (val != "incremental")
          throw std::runtime_error(
              where + ": force-set schema only supports pieces = incremental");
      } else {
        throw std::runtime_error(where + ": unknown inventory key '" + key +
                                 "'");
      }
    }
  }
  if (!haveHeader)
    throw std::runtime_error("cgv2 readForceSetInventory: missing header '" +
                             std::string(kInventoryHeader) + "' in " + path);
  if (!haveForceSet || !haveH0Model || !haveParameterSet)
    throw std::runtime_error(
        "cgv2 readForceSetInventory: force_set, parameter_set and h0_model "
        "are required in " +
        path);

  const double K = gausscode::separableK(options.physConst);
  auto hasChannelTargets = [](const RawTerm &raw) {
    return raw.singletA || raw.singletRe || raw.tripletA || raw.tripletRe;
  };
  auto hasPerChannelRanges = [](const RawTerm &raw) {
    return raw.singletRange || raw.tripletRange;
  };
  auto resolvePairTarget = [&](const gausscode::SeparableScatteringTarget &t,
                               const std::string &what) {
    return gausscode::resolveSeparableTargets(t, K, what);
  };

  auto setPair = [&](const RawTerm &raw, Placement placement) {
    const bool canonical =
        raw.singletStrength.has_value() || raw.tripletStrength.has_value();
    const bool central = raw.vc.has_value() || raw.vsigma.has_value();
    const bool targets = hasChannelTargets(raw);
    if (raw.aFm || raw.reFm)
      throw std::runtime_error(
          "cgv2 force-set: SeparablePair targets use singlet_a_fm/"
          "singlet_re_fm and triplet_a_fm/triplet_re_fm");
    if (raw.haveStrength)
      throw std::runtime_error(
          "cgv2 force-set: kind SeparablePair does not take strength=...");
    if (!raw.channel.empty())
      throw std::runtime_error(
          "cgv2 force-set: SeparablePair takes no channel");
    if (targets && placement == Placement::W1)
      throw std::runtime_error(
          "cgv2 force-set: W1 SeparablePair does not take scattering targets "
          "(W1 is a perturbative placement)");
    if (targets && (canonical || central))
      throw std::runtime_error(
          "cgv2 force-set: SeparablePair mixes targets with strengths");
    if (canonical && central)
      throw std::runtime_error(
          "cgv2 force-set: SeparablePair mixes singlet/triplet and vc/vsigma");
    if (!canonical && !central && !targets)
      throw std::runtime_error(
          "cgv2 force-set: SeparablePair needs singlet_strength and "
          "triplet_strength (or vc and vsigma, or a/re targets)");
    PairTerm term;
    term.label = raw.label;
    term.regulator = raw.regulator;
    term.source = raw.source;
    if (targets) {
      gausscode::SeparableScatteringTarget singletTarget;
      singletTarget.aFm = raw.singletA;
      singletTarget.reFm = raw.singletRe;
      if (raw.singletRange)
        singletTarget.rangeFm = raw.singletRange;
      else if (raw.haveRange)
        singletTarget.rangeFm = raw.rangeFm;
      gausscode::SeparableScatteringTarget tripletTarget;
      tripletTarget.aFm = raw.tripletA;
      tripletTarget.reFm = raw.tripletRe;
      if (raw.tripletRange)
        tripletTarget.rangeFm = raw.tripletRange;
      else if (raw.haveRange)
        tripletTarget.rangeFm = raw.rangeFm;
      const gausscode::SeparablePairSolution singletSol = resolvePairTarget(
          singletTarget, "cgv2 force-set: H0 SeparablePair singlet");
      const gausscode::SeparablePairSolution tripletSol = resolvePairTarget(
          tripletTarget, "cgv2 force-set: H0 SeparablePair triplet");
      term.value.singlet = singletSol.strengthMev;
      term.value.triplet = tripletSol.strengthMev;
      term.value.singletRangeFm = singletSol.rangeFm;
      term.value.tripletRangeFm = tripletSol.rangeFm;
      term.targets.active = true;
      term.targets.common = false;
      term.targets.singletA = raw.singletA;
      term.targets.singletRe = raw.singletRe;
      term.targets.singletRange = raw.singletRange;
      term.targets.tripletA = raw.tripletA;
      term.targets.tripletRe = raw.tripletRe;
      term.targets.tripletRange = raw.tripletRange;
      if (raw.haveRange)
        term.targets.rangeFm = raw.rangeFm;
    } else if (canonical) {
      if (!raw.singletStrength || !raw.tripletStrength)
        throw std::runtime_error(
            "cgv2 force-set: SeparablePair needs both singlet_strength and "
            "triplet_strength");
      const double singletRange = raw.singletRange
                                      ? *raw.singletRange
                                      : (raw.haveRange ? raw.rangeFm : 0.0);
      const double tripletRange = raw.tripletRange
                                      ? *raw.tripletRange
                                      : (raw.haveRange ? raw.rangeFm : 0.0);
      if (placement == Placement::W1) {
        if (hasPerChannelRanges(raw))
          throw std::runtime_error(
              "cgv2 force-set: W1 SeparablePair uses a common range_fm");
        if (!raw.haveRange)
          throw std::runtime_error(
              "cgv2 force-set: SeparablePair needs range_fm");
      } else if (!(singletRange > 0.0) || !(tripletRange > 0.0)) {
        throw std::runtime_error(
            "cgv2 force-set: SeparablePair needs range_fm (or "
            "singlet_range_fm and triplet_range_fm)");
      }
      term.value.singlet = *raw.singletStrength;
      term.value.triplet = *raw.tripletStrength;
      term.value.singletRangeFm = singletRange;
      term.value.tripletRangeFm = tripletRange;
    } else {
      if (hasPerChannelRanges(raw))
        throw std::runtime_error(
            "cgv2 force-set: SeparablePair vc/vsigma requires a common "
            "range_fm");
      if (!raw.vc || !raw.vsigma)
        throw std::runtime_error(
            "cgv2 force-set: SeparablePair needs both vc and vsigma");
      if (!raw.haveRange)
        throw std::runtime_error(
            "cgv2 force-set: SeparablePair needs range_fm");
      term.value = pairFromCentralSpin(*raw.vc, *raw.vsigma, raw.rangeFm);
    }
    if (placement == Placement::H0) {
      if (!spec.h0Pair.label.empty())
        throw std::runtime_error(
            "cgv2 force-set: duplicate H0 SeparablePair term");
      spec.h0Pair = term;
    } else {
      if (!spec.w1Pair.label.empty())
        throw std::runtime_error(
            "cgv2 force-set: duplicate W1 SeparablePair term");
      spec.w1Pair = term;
    }
  };

  auto setManyBody = [&](const RawTerm &raw, Placement placement, bool three) {
    if (!raw.haveKappa)
      throw std::runtime_error(
          "cgv2 force-set: many-body term needs kappa_fm2");
    if (!raw.haveStrength)
      throw std::runtime_error(
          "cgv2 force-set: many-body term needs strength=");
    if (!raw.channel.empty())
      throw std::runtime_error(
          "cgv2 force-set: many-body term takes no channel");
    ManyBodyTerm term;
    term.label = raw.label;
    term.bodyRank = three ? 3 : 4;
    term.kappaFm2 = raw.kappaFm2;
    term.strength = raw.strength;
    term.regulator = raw.regulator;
    term.source = raw.source;
    std::optional<ManyBodyTerm> &slot =
        placement == Placement::H0 ? (three ? spec.h0ThreeNf : spec.h0FourNf)
                                   : (three ? spec.w1ThreeNf : spec.w1FourNf);
    if (slot)
      throw std::runtime_error(
          "cgv2 force-set: duplicate many-body term in placement");
    slot = std::move(term);
  };

  for (const RawTerm &raw : rawTerms) {
    const Placement placement = parsePlacement(raw.placement, "cgv2 term");
    if (raw.label.empty())
      throw std::runtime_error("cgv2 force-set: term needs a label");
    if (raw.kind == "NNCommon") {
      if (placement != Placement::H0)
        throw std::runtime_error("cgv2 force-set: NNCommon must be in H0");
      if (spec.set == ForceSet::Set2)
        throw std::runtime_error(
            "cgv2 force-set: NNCommon is only valid for Set 0/1 H0; Set 2 "
            "H0 uses SeparablePair");
      if (!raw.channel.empty())
        throw std::runtime_error("cgv2 force-set: NNCommon takes no channel");
      if (hasChannelTargets(raw) || hasPerChannelRanges(raw))
        throw std::runtime_error(
            "cgv2 force-set: NNCommon targets use a_fm/re_fm (no "
            "singlet_/triplet_ fields)");
      if (!spec.h0Pair.label.empty())
        throw std::runtime_error("cgv2 force-set: duplicate H0 pair term");
      const bool targets = raw.aFm || raw.reFm;
      if (targets && raw.haveStrength)
        throw std::runtime_error(
            "cgv2 force-set: NNCommon mixes targets with strength=");
      spec.h0Pair.label = raw.label;
      spec.h0Pair.regulator = raw.regulator;
      spec.h0Pair.source = raw.source;
      if (targets) {
        gausscode::SeparableScatteringTarget target;
        target.aFm = raw.aFm;
        target.reFm = raw.reFm;
        if (raw.haveRange)
          target.rangeFm = raw.rangeFm;
        const gausscode::SeparablePairSolution sol =
            resolvePairTarget(target, "cgv2 force-set: NNCommon H0 pair");
        spec.h0Pair.value.singlet = sol.strengthMev;
        spec.h0Pair.value.triplet = sol.strengthMev;
        spec.h0Pair.value.singletRangeFm = sol.rangeFm;
        spec.h0Pair.value.tripletRangeFm = sol.rangeFm;
        spec.h0Pair.targets.active = true;
        spec.h0Pair.targets.common = true;
        spec.h0Pair.targets.aFm = raw.aFm;
        spec.h0Pair.targets.reFm = raw.reFm;
        if (raw.haveRange)
          spec.h0Pair.targets.rangeFm = raw.rangeFm;
      } else {
        if (!raw.haveStrength)
          throw std::runtime_error(
              "cgv2 force-set: NNCommon needs strength= (or a_fm/re_fm "
              "targets)");
        if (!raw.haveRange)
          throw std::runtime_error("cgv2 force-set: NNCommon needs range_fm");
        spec.h0Pair.value.singlet = raw.strength;
        spec.h0Pair.value.triplet = raw.strength;
        spec.h0Pair.value.singletRangeFm = raw.rangeFm;
        spec.h0Pair.value.tripletRangeFm = raw.rangeFm;
      }
    } else if (raw.kind == "SeparablePair") {
      if (placement == Placement::H0 && spec.set != ForceSet::Set2)
        throw std::runtime_error(
            "cgv2 force-set: H0 SeparablePair is only valid for Set 2; "
            "Set 0/1 H0 uses NNCommon");
      setPair(raw, placement);
    } else if (raw.kind == "Scalar3NF") {
      setManyBody(raw, placement, true);
    } else if (raw.kind == "Model4NF") {
      setManyBody(raw, placement, false);
    } else if (raw.kind == "DerivativeContact") {
      if (placement != Placement::W1)
        throw std::runtime_error(
            "cgv2 force-set: DerivativeContact must be in W1");
      if (!raw.haveTable)
        throw std::runtime_error(
            "cgv2 force-set: DerivativeContact needs a table");
      if (!raw.haveStrength)
        throw std::runtime_error(
            "cgv2 force-set: DerivativeContact needs strength=");
      ContactTerm term;
      term.label = raw.label;
      term.channel = parseContactChannel(raw.channel, "cgv2 contact");
      // The attached table must carry the contact's channel block; a table
      // built without it would otherwise act as a silent zero operator.
      const bool haveBlock = term.channel == ContactChannel::OneS0
                                 ? !raw.table->s1s0.empty()
                                 : !raw.table->s3s1.empty();
      if (!haveBlock)
        throw std::runtime_error("cgv2 force-set: DerivativeContact '" +
                                 raw.label + "' table has no " +
                                 contactChannelName(term.channel) + " block");
      term.strength = raw.strength;
      term.table = raw.table;
      term.regulator = raw.regulator;
      term.source = raw.source;
      spec.contacts.push_back(std::move(term));
    } else if (raw.kind == "NNTablePotential") {
      if (placement != Placement::W1)
        throw std::runtime_error(
            "cgv2 force-set: NNTablePotential must be in W1");
      if (!raw.channel.empty())
        throw std::runtime_error(
            "cgv2 force-set: NNTablePotential takes no channel");
      if (!raw.haveTable)
        throw std::runtime_error(
            "cgv2 force-set: NNTablePotential needs a table");
      if (raw.haveStrength && !near(raw.strength, 1.0))
        throw std::runtime_error(
            "cgv2 force-set: NNTablePotential does not take a strength "
            "(must be 1)");
      if (spec.w1Table)
        throw std::runtime_error(
            "cgv2 force-set: duplicate W1 NNTablePotential term");
      TableTerm term;
      term.label = raw.label;
      term.table = raw.table;
      term.regulator = raw.regulator;
      term.source = raw.source;
      spec.w1Table = std::move(term);
    } else {
      throw std::runtime_error(
          "cgv2 force-set: kind '" + raw.kind +
          "' is not supported in the cgv2 Set 0/1/2 schema");
    }
  }

  if (options.expectedSet && *options.expectedSet != spec.set)
    throw std::runtime_error("cgv2 readForceSetInventory: expected force_set " +
                             forceSetName(*options.expectedSet) +
                             ", file has " + forceSetName(spec.set));
  if (options.h0ManyBodyOverride)
    applyManyBodyOverride(spec, Placement::H0, *options.h0ManyBodyOverride);
  if (options.w1ManyBodyOverride)
    applyManyBodyOverride(spec, Placement::W1, *options.w1ManyBodyOverride);
  if (options.w1TablePath) {
    if (spec.set != ForceSet::Set1)
      throw std::runtime_error(
          "cgv2 readForceSetInventory: w1TablePath is only valid for Set 1");
    const std::filesystem::path tablePath(*options.w1TablePath);
    auto table = std::make_shared<const gausscode::NNTable>(
        gausscode::readNNTable(tablePath.string()));
    if (spec.w1Table) {
      spec.w1Table->table = table;
    } else {
      TableTerm term;
      term.label = "table-w1";
      term.table = table;
      term.regulator = table->regulator.empty() ? "nn-table" : table->regulator;
      term.source = "nn-table";
      spec.w1Table = std::move(term);
    }
  }
  if (options.disableH0ThreeNf)
    spec.h0ThreeNf.reset();
  if (options.disableH0FourNf)
    spec.h0FourNf.reset();
  spec.noW1ThreeNf = options.disableW1ThreeNf;
  spec.noW1FourNf = options.disableW1FourNf;
  if (spec.noW1ThreeNf)
    spec.w1ThreeNf.reset();
  if (spec.noW1FourNf)
    spec.w1FourNf.reset();

  if (options.h0PairTargets && options.h0PairTargets->any()) {
    const PairTargetOverrides &ov = *options.h0PairTargets;
    if (spec.h0Pair.label.empty())
      throw std::runtime_error(
          "cgv2 readForceSetInventory: H0 pair target overrides need an H0 "
          "pair term");
    const bool anyCommon = ov.aFm || ov.reFm;
    const bool anyChannel =
        ov.singletA || ov.singletRe || ov.tripletA || ov.tripletRe;
    if (spec.set != ForceSet::Set2) {
      if (anyChannel || ov.singletRange || ov.tripletRange)
        throw std::runtime_error(
            "cgv2 force-set: Set 0/1 H0 target overrides use pair_h0_a_fm/"
            "pair_h0_re_fm (no singlet_/triplet_ fields)");
      if (!anyCommon)
        throw std::runtime_error(
            "cgv2 force-set: Set 0/1 H0 target overrides need pair_h0_a_fm "
            "and/or pair_h0_re_fm");
      gausscode::SeparableScatteringTarget target;
      target.aFm = ov.aFm;
      target.reFm = ov.reFm;
      if (ov.rangeFm)
        target.rangeFm = ov.rangeFm;
      const gausscode::SeparablePairSolution sol =
          resolvePairTarget(target, "cgv2 force-set: H0 pair target override");
      spec.h0Pair.value.singlet = sol.strengthMev;
      spec.h0Pair.value.triplet = sol.strengthMev;
      spec.h0Pair.value.singletRangeFm = sol.rangeFm;
      spec.h0Pair.value.tripletRangeFm = sol.rangeFm;
      PairScatteringTargets rec;
      rec.active = true;
      rec.common = true;
      rec.aFm = ov.aFm;
      rec.reFm = ov.reFm;
      if (ov.rangeFm)
        rec.rangeFm = ov.rangeFm;
      spec.h0Pair.targets = rec;
    } else {
      if (anyCommon)
        throw std::runtime_error(
            "cgv2 force-set: Set 2 H0 target overrides use "
            "pair_h0_singlet_* and pair_h0_triplet_* (not pair_h0_a_fm/"
            "re_fm)");
      if (!anyChannel)
        throw std::runtime_error(
            "cgv2 force-set: Set 2 H0 target overrides need per-channel "
            "singlet/triplet a or re targets");
      gausscode::SeparableScatteringTarget singletTarget;
      singletTarget.aFm = ov.singletA;
      singletTarget.reFm = ov.singletRe;
      if (ov.singletRange)
        singletTarget.rangeFm = ov.singletRange;
      else if (ov.rangeFm)
        singletTarget.rangeFm = ov.rangeFm;
      gausscode::SeparableScatteringTarget tripletTarget;
      tripletTarget.aFm = ov.tripletA;
      tripletTarget.reFm = ov.tripletRe;
      if (ov.tripletRange)
        tripletTarget.rangeFm = ov.tripletRange;
      else if (ov.rangeFm)
        tripletTarget.rangeFm = ov.rangeFm;
      const gausscode::SeparablePairSolution ssol = resolvePairTarget(
          singletTarget, "cgv2 force-set: H0 pair singlet target override");
      const gausscode::SeparablePairSolution tsol = resolvePairTarget(
          tripletTarget, "cgv2 force-set: H0 pair triplet target override");
      spec.h0Pair.value.singlet = ssol.strengthMev;
      spec.h0Pair.value.triplet = tsol.strengthMev;
      spec.h0Pair.value.singletRangeFm = ssol.rangeFm;
      spec.h0Pair.value.tripletRangeFm = tsol.rangeFm;
      PairScatteringTargets rec;
      rec.active = true;
      rec.common = false;
      rec.singletA = ov.singletA;
      rec.singletRe = ov.singletRe;
      rec.singletRange = ov.singletRange;
      rec.tripletA = ov.tripletA;
      rec.tripletRe = ov.tripletRe;
      rec.tripletRange = ov.tripletRange;
      if (ov.rangeFm)
        rec.rangeFm = ov.rangeFm;
      spec.h0Pair.targets = rec;
    }
  }

  validateForceSetSchema(spec);
  return spec;
}

void validateForceSetSchema(const ResolvedForceSet &spec) {
  if (spec.parameterSet.empty())
    throw std::invalid_argument(
        "cgv2 force-set schema: parameter_set is required");
  if (spec.parameterSet.find_first_of(" \t\r\n,;=") != std::string::npos)
    throw std::invalid_argument(
        "cgv2 force-set schema: parameter_set must be a single token");
  const H0Model expectedH0 = spec.set == ForceSet::Set2
                                 ? H0Model::SeparableSingletTriplet
                                 : H0Model::Su4Common;
  if (spec.h0Model != expectedH0)
    throw std::invalid_argument(
        "cgv2 force-set schema: h0_model does not match force_set");
  if (spec.coreProfile && spec.set != ForceSet::Set0)
    throw std::invalid_argument(
        "cgv2 force-set schema: profile=core supports Set 0 only");

  std::vector<std::string> labels;
  auto checkProvenance = [&](const std::string &label, const std::string &what,
                             const std::string &regulator,
                             const std::string &source) {
    if (label.empty())
      throw std::invalid_argument("cgv2 force-set schema: " + what +
                                  " needs a label");
    if (label.find_first_of(" \t\r\n,;=") != std::string::npos)
      throw std::invalid_argument("cgv2 force-set schema: label '" + label +
                                  "' contains whitespace or separators");
    if (std::find(labels.begin(), labels.end(), label) != labels.end())
      throw std::invalid_argument("cgv2 force-set schema: duplicate label '" +
                                  label + "'");
    labels.push_back(label);
    if (regulator.empty() || source.empty())
      throw std::invalid_argument("cgv2 force-set schema: term '" + label +
                                  "' needs regulator and source provenance");
  };
  auto checkPair = [&](const PairTerm &term, const std::string &what) {
    checkProvenance(term.label, what, term.regulator, term.source);
    if (!std::isfinite(term.value.singlet) ||
        !std::isfinite(term.value.triplet) ||
        !std::isfinite(term.value.singletRangeFm) ||
        !(term.value.singletRangeFm > 0.0) ||
        !std::isfinite(term.value.tripletRangeFm) ||
        !(term.value.tripletRangeFm > 0.0))
      throw std::invalid_argument(
          "cgv2 force-set schema: " + what +
          " needs finite strengths and positive singlet/triplet ranges");
  };
  checkPair(spec.h0Pair, "H0 pair");
  if (spec.w1Pair.label.empty())
    throw std::invalid_argument(
        "cgv2 force-set schema: W1 SeparablePair is required");
  checkPair(spec.w1Pair, "W1 pair");
  if (spec.set != ForceSet::Set2 &&
      (!near(spec.h0Pair.value.singlet, spec.h0Pair.value.triplet) ||
       !near(spec.h0Pair.value.singletRangeFm,
             spec.h0Pair.value.tripletRangeFm)))
    throw std::invalid_argument(
        "cgv2 force-set schema: Set 0/1 H0 pair must be NNCommon with equal "
        "singlet/triplet strengths and ranges");
  if (!near(spec.w1Pair.value.singletRangeFm, spec.w1Pair.value.tripletRangeFm))
    throw std::invalid_argument(
        "cgv2 force-set schema: W1 pair must use a common range");

  auto checkManyBody = [&](const std::optional<ManyBodyTerm> &term,
                           int expectedRank, const std::string &what) {
    if (!term)
      return;
    checkProvenance(term->label, what, term->regulator, term->source);
    if (term->bodyRank != expectedRank)
      throw std::invalid_argument("cgv2 force-set schema: " + what +
                                  " has wrong body rank");
    if (!std::isfinite(term->kappaFm2) || !(term->kappaFm2 > 0.0) ||
        !std::isfinite(term->strength))
      throw std::invalid_argument("cgv2 force-set schema: " + what +
                                  " needs kappa_fm2 > 0 and finite strength");
  };
  checkManyBody(spec.h0ThreeNf, 3, "H0 Scalar3NF");
  checkManyBody(spec.h0FourNf, 4, "H0 Model4NF");
  checkManyBody(spec.w1ThreeNf, 3, "W1 Scalar3NF");
  checkManyBody(spec.w1FourNf, 4, "W1 Model4NF");
  if (spec.noW1ThreeNf && spec.w1ThreeNf)
    throw std::invalid_argument(
        "cgv2 force-set schema: no_w1_3nf is set but W1 Scalar3NF is present");
  if (!spec.noW1ThreeNf && !spec.w1ThreeNf)
    throw std::invalid_argument(
        "cgv2 force-set schema: Set 0/1/2 needs one W1 Scalar3NF unless "
        "disabled");
  if (spec.noW1FourNf && spec.w1FourNf)
    throw std::invalid_argument(
        "cgv2 force-set schema: no_w1_4nf is set but W1 Model4NF is present");
  if (!spec.noW1FourNf && !spec.w1FourNf)
    throw std::invalid_argument(
        "cgv2 force-set schema: Set 0/1/2 needs one W1 Model4NF unless "
        "disabled");

  if (spec.coreProfile) {
    if (!spec.contacts.empty())
      throw std::invalid_argument(
          "cgv2 force-set schema: profile=core does not support "
          "DerivativeContact terms");
    if (spec.w1Table)
      throw std::invalid_argument(
          "cgv2 force-set schema: profile=core does not support W1 tables");
  } else {
    std::vector<ContactChannel> seenChannels;
    for (const ContactTerm &term : spec.contacts) {
      checkProvenance(term.label, "DerivativeContact", term.regulator,
                      term.source);
      if (!std::isfinite(term.strength))
        throw std::invalid_argument(
            "cgv2 force-set schema: contact strength must be finite");
      if (!term.table)
        throw std::invalid_argument("cgv2 force-set schema: contact '" +
                                    term.label + "' needs an attached NNTable");
      const bool haveBlock = term.channel == ContactChannel::OneS0
                                 ? !term.table->s1s0.empty()
                                 : !term.table->s3s1.empty();
      if (!haveBlock)
        throw std::invalid_argument(
            "cgv2 force-set schema: contact '" + term.label +
            "' table has no " + contactChannelName(term.channel) + " block");
      if (std::find(seenChannels.begin(), seenChannels.end(), term.channel) !=
          seenChannels.end())
        throw std::invalid_argument(
            "cgv2 force-set schema: duplicate DerivativeContact channel '" +
            contactChannelName(term.channel) + "'");
      seenChannels.push_back(term.channel);
    }
    const bool haveOneS0 =
        std::find(seenChannels.begin(), seenChannels.end(),
                  ContactChannel::OneS0) != seenChannels.end();
    const bool haveThreeS1 =
        std::find(seenChannels.begin(), seenChannels.end(),
                  ContactChannel::ThreeS1) != seenChannels.end();
    if (!haveOneS0 || !haveThreeS1)
      throw std::invalid_argument(
          "cgv2 force-set schema: Set 0/1/2 needs exactly one 1S0 and one 3S1 "
          "W1 DerivativeContact");
  }
  if (spec.set == ForceSet::Set1) {
    if (!spec.w1Table || !spec.w1Table->table)
      throw std::invalid_argument(
          "cgv2 force-set schema: Set 1 needs exactly one W1 "
          "NNTablePotential table");
    checkProvenance(spec.w1Table->label, "W1 NNTablePotential",
                    spec.w1Table->regulator, spec.w1Table->source);
  } else if (spec.w1Table) {
    throw std::invalid_argument(
        "cgv2 force-set schema: Set 0/2 does not use NNTablePotential");
  }
}

std::string OrderingSummary::str() const {
  return "force_set=" + forceSet + "; h0_model=" + h0Model +
         "; iterated=" + iterated + "; w1=" + w1 + "; w2=" + w2 +
         "; 3nf=" + threeNf + "; 4nf=" + fourNf + "; iteration=" + iteration;
}

std::string OrderingSummary::compact() const {
  return "force_set=" + forceSet + ";h0_model=" + h0Model +
         ";iterated=" + iterated + ";w1=" + w1 + ";w2=" + w2 +
         ";3nf=" + threeNf + ";4nf=" + fourNf + ";iteration=" + iteration;
}

OrderingSummary orderingSummary(const ResolvedForceSet &spec) {
  validateForceSetSchema(spec);
  auto joinSorted = [](std::vector<std::string> items) {
    if (items.empty())
      return std::string("none");
    std::sort(items.begin(), items.end());
    std::string out = items.front();
    for (size_t i = 1; i < items.size(); ++i)
      out += "," + items[i];
    return out;
  };
  OrderingSummary out;
  out.forceSet = forceSetName(spec.set);
  out.h0Model = h0ModelName(spec.h0Model);
  std::vector<std::string> h0 = {spec.h0Pair.label};
  if (spec.h0ThreeNf)
    h0.push_back(spec.h0ThreeNf->label);
  if (spec.h0FourNf)
    h0.push_back(spec.h0FourNf->label);
  std::vector<std::string> w1 = {spec.w1Pair.label};
  for (const ContactTerm &contact : spec.contacts)
    w1.push_back(contact.label);
  if (spec.w1ThreeNf)
    w1.push_back(spec.w1ThreeNf->label);
  if (spec.w1FourNf)
    w1.push_back(spec.w1FourNf->label);
  if (spec.w1Table)
    w1.push_back(spec.w1Table->label);
  out.iterated = joinSorted(h0);
  out.w1 = joinSorted(w1);
  out.w2 = "none";
  auto placements = [](bool h0Present, bool w1Present) {
    if (h0Present && w1Present)
      return std::string("H0,W1");
    if (h0Present)
      return std::string("H0");
    if (w1Present)
      return std::string("W1");
    return std::string("none");
  };
  out.threeNf =
      placements(spec.h0ThreeNf.has_value(), spec.w1ThreeNf.has_value());
  out.fourNf = placements(spec.h0FourNf.has_value(), spec.w1FourNf.has_value());
  out.iteration = "W1-only";
  return out;
}

std::string orderingRecord(const ResolvedForceSet &spec) {
  return orderingSummary(spec).compact();
}

namespace {

std::string pairStrengthRecord(const PairStrength &value, bool commonStyle) {
  if (commonStyle)
    return "common:" + gausscode::formatDouble(value.singlet) +
           ",range:" + gausscode::formatDouble(value.singletRangeFm);
  if (near(value.singletRangeFm, value.tripletRangeFm))
    return "singlet:" + gausscode::formatDouble(value.singlet) +
           ",triplet:" + gausscode::formatDouble(value.triplet) +
           ",range:" + gausscode::formatDouble(value.singletRangeFm);
  return "singlet:" + gausscode::formatDouble(value.singlet) +
         ",triplet:" + gausscode::formatDouble(value.triplet) +
         ",range_s:" + gausscode::formatDouble(value.singletRangeFm) +
         ",range_t:" + gausscode::formatDouble(value.tripletRangeFm);
}

std::string joinParts(const std::vector<std::string> &parts,
                      const std::string &separator) {
  std::string out;
  for (const std::string &part : parts) {
    if (part.empty())
      continue;
    if (!out.empty())
      out += separator;
    out += part;
  }
  return out;
}

std::string targetField(const char *name, const std::optional<double> &value) {
  if (!value)
    return "";
  return std::string(name) + "=" + gausscode::formatDouble(*value);
}

} // namespace

H0PairDefaultTargets defaultH0PairTargets(ForceSet set) {
  H0PairDefaultTargets out;
  out.singletAFm = kDefaultSingletAFm;
  out.singletReFm = kDefaultSingletReFm;
  out.tripletAFm = kDefaultTripletAFm;
  out.tripletReFm = kDefaultTripletReFm;
  if (set == ForceSet::Set2) {
    out.perChannel = true;
  } else {
    out.perChannel = false;
    out.aFm = 2.0 / (1.0 / out.singletAFm + 1.0 / out.tripletAFm);
    out.reFm = 0.5 * (out.singletReFm + out.tripletReFm);
  }
  return out;
}

std::string pairDefaultTargetsRecord(ForceSet set) {
  const H0PairDefaultTargets d = defaultH0PairTargets(set);
  auto channel = [](double a, double re) {
    return "a=" + gausscode::formatDouble(a) +
           ",re=" + gausscode::formatDouble(re);
  };
  if (d.perChannel)
    return "singlet:" + channel(d.singletAFm, d.singletReFm) +
           ";triplet:" + channel(d.tripletAFm, d.tripletReFm);
  return "common:" + channel(d.aFm, d.reFm);
}

std::string pairForceRecord(const ResolvedForceSet &spec, Placement placement) {
  validateForceSetSchema(spec);
  if (placement == Placement::H0)
    return pairStrengthRecord(spec.h0Pair.value, spec.set != ForceSet::Set2);
  return pairStrengthRecord(spec.w1Pair.value, false);
}

std::string pairTargetsRecord(const ResolvedForceSet &spec,
                              Placement placement) {
  validateForceSetSchema(spec);
  const PairTerm &term = placement == Placement::H0 ? spec.h0Pair : spec.w1Pair;
  if (!term.targets.active)
    return "";
  if (term.targets.common) {
    const std::vector<std::string> parts = {
        targetField("a", term.targets.aFm),
        targetField("re", term.targets.reFm),
        targetField("R", term.targets.rangeFm)};
    return "common:" + joinParts(parts, ",");
  }
  const std::vector<std::string> singlet = {
      targetField("a", term.targets.singletA),
      targetField("re", term.targets.singletRe),
      targetField("R", term.targets.singletRange)};
  const std::vector<std::string> triplet = {
      targetField("a", term.targets.tripletA),
      targetField("re", term.targets.tripletRe),
      targetField("R", term.targets.tripletRange)};
  const std::string prefix =
      term.targets.rangeFm
          ? "R=" + gausscode::formatDouble(*term.targets.rangeFm) + ";"
          : "";
  return prefix + "singlet:" + joinParts(singlet, ",") +
         ";triplet:" + joinParts(triplet, ",");
}

std::string pairObservablesRecord(const ResolvedForceSet &spec,
                                  const gausscode::PhysConst &pc) {
  validateForceSetSchema(spec);
  const double K = gausscode::separableK(pc);
  auto channel = [&](double g, double R) {
    auto clean = [](double value) {
      return std::fabs(value) <= 1e-12 ? 0.0 : value;
    };
    return "a=" +
           gausscode::formatDouble(
               clean(gausscode::separableScatteringLength(g, R, K))) +
           ",re=" +
           gausscode::formatDouble(
               clean(gausscode::separableEffectiveRange(g, R, K)));
  };
  if (spec.set == ForceSet::Set2)
    return "h0:singlet:" +
           channel(spec.h0Pair.value.singlet,
                   spec.h0Pair.value.singletRangeFm) +
           ";triplet:" +
           channel(spec.h0Pair.value.triplet, spec.h0Pair.value.tripletRangeFm);
  return "h0:common:" +
         channel(spec.h0Pair.value.singlet, spec.h0Pair.value.singletRangeFm);
}

std::string inventoryTableManifest(const ResolvedForceSet &spec) {
  validateForceSetSchema(spec);
  if (spec.set == ForceSet::Set1 && spec.w1Table && spec.w1Table->table)
    return spec.w1Table->label + ":" + tableFingerprint(*spec.w1Table->table);
  return "none";
}

std::string inventoryTableHash(const ResolvedForceSet &spec) {
  return gausscode::sha256Hex(inventoryTableManifest(spec));
}

std::string w1TableFingerprint(const ResolvedForceSet &spec) {
  if (spec.set != ForceSet::Set1 || !spec.w1Table || !spec.w1Table->table)
    return "";
  return tableFingerprint(*spec.w1Table->table);
}

} // namespace cgv2
