// Thin cgv2 CLI (R179): Set 0/1/2 capabilities inquiry and perturbative
// runs through the cgv2 force-set reader/adapter. R190 adds `job FILE`
// (shared cgv1 job keys; `--check` runs the same validation as a run
// without solving or writing). Library-only backend logic stays in cgv2;
// CSV/table/record reuse the existing gausscode helpers.
#include "cgv2/Capabilities.h"
#include "cgv2/ForceSet.h"
#include "cgv2/SectorAdapter.h"
#include "cgv2/StateExport.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Csv.h"
#include "gausscode/Fixture.h"
#include "gausscode/Hash.h"
#include "gausscode/JobFile.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/Sector.h"
#include "gausscode/TableOutput.h"
#include "gausscode/Version.h"

using namespace cgv2;
namespace gs = gausscode;

namespace {

void usage(std::ostream &os) {
  os << "usage: gausscode-cgv2 run --inventory FILE --basis FILE [options]\n"
        "       gausscode-cgv2 capabilities --inventory FILE [options]\n"
        "       gausscode-cgv2 job FILE [key=value ...] [--format csv|table]\n"
        "         [--check] [--explain] [--keys [SYSTEM]]\n"
        "       gausscode-cgv2 template SYSTEM [--force-set N] [--sector S]\n"
        "         [--out FILE]\n"
        "       gausscode-cgv2 defaults --force-set 0|1|2\n"
        "       gausscode-cgv2 manybody --inventory FILE [--basis FILE]\n"
        "Options: --force-set 0|1|2, --no-h0-3nf, --no-h0-4nf,\n"
        "  --no-w1-3nf, --no-w1-4nf,\n"
        "  --nn-table-w1 PATH, --term b,kappa,g (repeatable),\n"
        "  --term-w1 b,kappa,g (repeatable), --particles A,\n"
        "  --orbital-l 0|1 (A=5), --channel SD (A=5,6), --component N "
        "(A=5,6),\n"
        "  --two-mt M (A=3,4 run), --two-t T (capabilities), --sector L,twoS,\n"
        "  twoJ,twoT,parity (A=3,4; L=0,1,2), --stop-at H0|W1|W2, --trap H0,\n"
        "  --overlap-tolerance T, --format csv|table, --csv PATH,\n"
        "  --record PATH, --state PATH,\n"
        "  --pair-h0-a-fm/--pair-h0-re-fm/--pair-h0-range-fm A,\n"
        "  --pair-h0-singlet-*-fm/--pair-h0-triplet-*-fm A (H0 targets)\n";
}

struct Options {
  std::string command;
  std::string jobSource{"-"};
  std::string system;
  std::string inventory;
  std::string basis;
  std::optional<ForceSet> forceSet;
  bool noH0ThreeNf{false};
  bool noH0FourNf{false};
  bool noW1ThreeNf{false};
  bool noW1FourNf{false};
  std::optional<std::string> w1Table;
  std::vector<ManyBodyInput> h0Terms;
  std::vector<ManyBodyInput> w1Terms;
  std::optional<int> particles;
  int orbitalL{0};
  std::string channel;
  std::optional<int> component;
  std::optional<int> twoMT;
  std::optional<int> twoT;
  std::optional<std::string> sectorText;
  gs::PerturbationStop stopAt{gs::PerturbationStop::W2};
  bool stopAtSet{false};
  std::optional<double> trap;
  std::optional<double> overlapTolerance;
  std::string format{"csv"};
  std::optional<std::string> csvPath;
  std::optional<std::string> recordPath;
  std::optional<std::string> statePath;
  bool check{false};
  bool explain{false};
  bool keys{false};
  std::string keysSystem;
  std::optional<double> pairH0A;
  std::optional<double> pairH0Re;
  std::optional<double> pairH0Range;
  std::optional<double> pairH0SingletA;
  std::optional<double> pairH0SingletRe;
  std::optional<double> pairH0SingletRange;
  std::optional<double> pairH0TripletA;
  std::optional<double> pairH0TripletRe;
  std::optional<double> pairH0TripletRange;
};

int parseInt(const std::string &text, const std::string &what) {
  if (text.empty())
    throw std::runtime_error(what + " expects an integer");
  char *end = nullptr;
  const long value = std::strtol(text.c_str(), &end, 10);
  if (end != text.c_str() + text.size())
    throw std::runtime_error(what + " expects an integer: '" + text + "'");
  return (int)value;
}

double parseDouble(const std::string &text, const std::string &what) {
  if (text.empty())
    throw std::runtime_error(what + " expects a number");
  char *end = nullptr;
  const double value = std::strtod(text.c_str(), &end);
  if (end != text.c_str() + text.size() || !std::isfinite(value))
    throw std::runtime_error(what + " expects a finite number: '" + text + "'");
  return value;
}

ForceSet parseForceSet(const std::string &text, const std::string &what) {
  if (text == "0" || text == "set0")
    return ForceSet::Set0;
  if (text == "1" || text == "set1")
    return ForceSet::Set1;
  if (text == "2" || text == "set2")
    return ForceSet::Set2;
  throw std::runtime_error(what + " expects 0, 1 or 2");
}

const gs::Basis *selectReferenceBasis(const gs::Fixture &fx, int particles,
                                      const std::optional<gs::Sector> &sector) {
  const gs::Basis *refBasis = &fx.basis;
  if ((particles == 3 || particles == 4) && sector) {
    if (sector->L == 1 && fx.hasL1Basis)
      refBasis = &fx.l1Basis;
    else if (sector->L == 2 && fx.hasL2Basis)
      refBasis = &fx.l2Basis;
  }
  return refBasis;
}

CapabilityResult checkReferenceBasisDirections(const gs::Basis &basis,
                                               int particles, int orbitalL) {
  if ((particles != 3 && particles != 4) || orbitalL <= 0)
    return CapabilityResult{true, ""};
  if ((int)basis.directions.size() != basis.shapes * basis.dim)
    return CapabilityResult{
        false,
        "cgv2 capability: A=3,4 L>0 reference basis requires directions"};
  for (int i = 0; i < basis.shapes; ++i) {
    double norm2 = 0.0;
    for (int k = 0; k < basis.dim; ++k) {
      const double v = basis.directions[(size_t)i * basis.dim + k];
      norm2 += v * v;
    }
    if (!(norm2 > 0.0))
      return CapabilityResult{
          false, "cgv2 capability: A=3,4 L>0 reference basis requires nonzero "
                 "directions"};
  }
  return CapabilityResult{true, ""};
}

ManyBodyInput parseTerm(const std::string &text, const std::string &what) {
  const size_t first = text.find(',');
  const size_t second = first == std::string::npos ? std::string::npos
                                                   : text.find(',', first + 1);
  if (first == std::string::npos || second == std::string::npos ||
      text.find(',', second + 1) != std::string::npos)
    throw std::runtime_error(what + " expects b,kappa,g");
  ManyBodyInput manyBodyTerm;
  manyBodyTerm.bodyRank = parseInt(text.substr(0, first), what);
  manyBodyTerm.kappaFm2 =
      parseDouble(text.substr(first + 1, second - first - 1), what);
  manyBodyTerm.strength = parseDouble(text.substr(second + 1), what);
  return manyBodyTerm;
}

gs::Sector parseSector(const std::string &text, int particles,
                       const std::string &what) {
  std::vector<std::string> parts;
  std::string current;
  std::istringstream in(text);
  while (std::getline(in, current, ','))
    parts.push_back(current);
  if (parts.size() != 5)
    throw std::runtime_error(what + " expects L,twoS,twoJ,twoT,parity");
  gs::Sector sector;
  sector.particles = particles;
  sector.L = parseInt(parts[0], what);
  sector.twoS = parseInt(parts[1], what);
  sector.twoJ = parseInt(parts[2], what);
  sector.twoT = parseInt(parts[3], what);
  sector.parity = parseInt(parts[4], what);
  gs::validateSector(sector);
  return sector;
}

std::string orNone(const std::string &value) {
  return value.empty() ? "none" : value;
}

// Job-file key metadata lives in the R226 seed table below; strict
// per-front-end key policy stays in applyJobKey.

bool isPhysConstKey(const std::string &key) {
  static const char *keys[] = {"hbarC",    "mN",        "massN", "mpi",
                               "massPi",   "gA",        "fpi",   "massP",
                               "r_proton", "r2_neutron"};
  for (const char *k : keys)
    if (key == k)
      return true;
  return false;
}

bool parseJobFlag(const std::string &value) {
  std::string v = value;
  std::transform(v.begin(), v.end(), v.begin(),
                 [](unsigned char c) { return std::tolower(c); });
  return v == "on" || v == "true" || v == "yes";
}

std::string parseJobSystem(const std::string &text, const std::string &what) {
  if (text == "deuteron" || text == "triton" || text == "alpha" ||
      text == "n-alpha" || text == "a6")
    return text;
  throw std::runtime_error(
      what + " expects deuteron, triton, alpha, n-alpha or a6: '" + text + "'");
}

double parseSingleNumber(const std::string &text, const std::string &what) {
  std::istringstream in(text);
  std::vector<std::string> tokens;
  std::string token;
  while (in >> token)
    tokens.push_back(token);
  if (tokens.size() != 1)
    throw std::runtime_error(what + " expects a single value");
  return parseDouble(tokens.front(), what);
}

struct JobKeyInfo {
  const char *name;
  const char *value;
  const char *help;
};

// R226 metadata seed (R227 promotes this into gausscode_cli). The table is
// the single source for --keys, template comments and unknown-key
// suggestions; per-front-end policies remain in the parser/validator.
const std::vector<JobKeyInfo> &jobKeyInfos() {
  static const std::vector<JobKeyInfo> keys = {
      {"system", "deuteron|triton|alpha|n-alpha|a6", "job system (required)"},
      {"basis", "PATH", "basis fixture path (required)"},
      {"inventory", "PATH", "force-set inventory path (required)"},
      {"force_set", "0|1|2", "force set id (must match inventory)"},
      {"omega0", "NUMBER", "trap hbar*omega0 in MeV (single value)"},
      {"levels", "1", "number of levels (cgv2 supports 1)"},
      {"overlap_tolerance", "(0,1)", "overlap tolerance (default fixture)"},
      {"no_h0_3nf", "yes|no", "disable H0 scalar 3NF"},
      {"no_h0_4nf", "yes|no", "disable H0 scalar 4NF"},
      {"no_w1_3nf", "yes|no", "disable W1 scalar 3NF"},
      {"no_w1_4nf", "yes|no", "disable W1 scalar 4NF"},
      {"nn_table_w1", "PATH", "Set-1 W1 table override"},
      {"term", "b,kappa_fm2,strength_MeV",
       "H0 many-body terms (whitespace list)"},
      {"term_w1", "b,kappa_fm2,strength_MeV",
       "W1 many-body terms (whitespace list)"},
      {"sector", "L,twoS,twoJ,twoT,parity", "A=3,4 explicit reference sector"},
      {"two_mt", "INTEGER", "A=3,4 physical M_T projection"},
      {"stop_at", "H0|W1|W2", "perturbation stop level (default W2)"},
      {"channel", "S|P|SD", "A=5,6 cluster channel"},
      {"csv", "PATH", "CSV output path"},
      {"record", "PATH", "record output path"},
      {"format", "csv|table", "stdout table format (default csv)"},
      {"particles", "2..6", "particle count (optional with fixture)"},
      {"orbital_l", "0|1", "A=5 orbital L"},
      {"component", "0..5", "A=5,6 cluster component"},
      {"state", "PATH", "state export path (single-channel run)"},
      {"pair_h0_a_fm", "NUMBER", "Set 0/1 common H0 scattering length"},
      {"pair_h0_re_fm", "NUMBER", "Set 0/1 common H0 effective range"},
      {"pair_h0_range_fm", "NUMBER", "Set 0/1 common H0 range"},
      {"pair_h0_singlet_a_fm", "NUMBER", "Set 2 1S0 H0 scattering length"},
      {"pair_h0_singlet_re_fm", "NUMBER", "Set 2 1S0 H0 effective range"},
      {"pair_h0_singlet_range_fm", "NUMBER", "Set 2 1S0 H0 range"},
      {"pair_h0_triplet_a_fm", "NUMBER", "Set 2 3S1 H0 scattering length"},
      {"pair_h0_triplet_re_fm", "NUMBER", "Set 2 3S1 H0 effective range"},
      {"pair_h0_triplet_range_fm", "NUMBER", "Set 2 3S1 H0 range"}};
  return keys;
}

std::string knownJobKeysText() {
  std::string out;
  for (const JobKeyInfo &info : jobKeyInfos()) {
    if (!out.empty())
      out += ", ";
    out += info.name;
  }
  return out;
}

int editDistance(const std::string &a, const std::string &b) {
  std::vector<std::vector<int>> d(a.size() + 1, std::vector<int>(b.size() + 1));
  for (size_t i = 0; i <= a.size(); ++i)
    d[i][0] = (int)i;
  for (size_t j = 0; j <= b.size(); ++j)
    d[0][j] = (int)j;
  for (size_t i = 1; i <= a.size(); ++i)
    for (size_t j = 1; j <= b.size(); ++j)
      d[i][j] = std::min({d[i - 1][j] + 1, d[i][j - 1] + 1,
                          d[i - 1][j - 1] + (a[i - 1] == b[j - 1] ? 0 : 1)});
  return d[a.size()][b.size()];
}

std::string suggestJobKey(const std::string &key) {
  static const std::pair<const char *, const char *> aliases[] = {
      {"trap", "omega0"},    {"hw", "omega0"},         {"stop", "stop_at"},
      {"protons", "two_mt"}, {"z", "two_mt"},          {"mt", "two_mt"},
      {"csv_path", "csv"},   {"record_path", "record"}};
  for (const auto &alias : aliases)
    if (key == alias.first)
      return alias.second;
  std::string best;
  int bestDistance = 1000;
  for (const JobKeyInfo &info : jobKeyInfos()) {
    const int distance = editDistance(key, info.name);
    if (distance < bestDistance) {
      bestDistance = distance;
      best = info.name;
    }
  }
  return bestDistance <= 2 ? best : std::string();
}

std::string jobTemplateSystemInfo(const std::string &system, int setNumber) {
  if (setNumber < 0 || setNumber > 2)
    throw std::runtime_error("force set expects 0, 1 or 2");
  const std::string prefix =
      "examples/force-sets/set" + std::to_string(setNumber) + "/";
  struct Row {
    const char *system;
    const char *basis;
    const char *inventory;
    const char *omega;
    const char *sector;
  };
  static const Row rows[] = {
      {"deuteron", "examples/force-sets/fixtures/deuteron.txt", "deuteron.inv",
       "0.5", ""},
      {"triton", "examples/force-sets/fixtures/triton.txt", "setN.inv", "0.0",
       "0,1,1,1,1"},
      {"alpha", "examples/force-sets/fixtures/alpha.txt", "setN.inv", "0.0",
       "0,0,0,0,1"},
      {"n-alpha", "examples/force-sets/fixtures/nalpha.txt", "nalpha.inv",
       "20.0", ""},
      {"a6", "examples/force-sets/fixtures/a6.txt", "a6.inv", "20.0", ""}};
  for (const Row &row : rows)
    if (system == row.system) {
      std::string inventory = prefix + row.inventory;
      if (std::string(row.inventory) == "setN.inv")
        inventory = prefix + "set" + std::to_string(setNumber) + ".inv";
      std::string out;
      out += "# gausscode-cgv2 force-set job template\n";
      out += "# Allowed keys and defaults: gausscode-cgv2 job --keys " +
             system + "\n";
      out += "system = " + system + "\n";
      out += "basis = " + std::string(row.basis) + "\n";
      out += "inventory = " + inventory + "\n";
      out += "force_set = " + std::to_string(setNumber) + "\n";
      out += "omega0 = " + std::string(row.omega) + "\n";
      out += "levels = 1\n";
      if (system == "deuteron") {
        out += "no_w1_3nf = yes\n";
        out += "no_w1_4nf = yes\n";
      }
      if (std::string(row.sector).size())
        out += "sector = " + std::string(row.sector) + "\n";
      if (system == "n-alpha" || system == "a6") {
        out += "component = 0\n";
        out += "# channel = S   # S|P|SD (A=5), SD or empty (A=6)\n";
      }
      out += "# overlap_tolerance = 1e-08\n";
      out += "# stop_at = W2   # H0|W1|W2\n";
      out += "# csv = out.csv\n";
      out += "# record = out.rec\n";
      out += "# state = out.state   # single-channel run only\n";
      return out;
    }
  throw std::runtime_error(
      "template expects deuteron, triton, alpha, n-alpha or a6");
}

void printJobKeys(std::ostream &os) {
  os << "# cgv2 job keys (metadata seed; per-front-end policy applies)\n";
  for (const JobKeyInfo &info : jobKeyInfos())
    os << info.name << " = <" << info.value << ">  # " << info.help << "\n";
}

std::string jobKeyLookupHelp() { return knownJobKeysText(); }

std::vector<ManyBodyInput> parseTermList(const std::string &text,
                                         const std::string &what) {
  std::istringstream in(text);
  std::vector<ManyBodyInput> terms;
  std::string token;
  while (in >> token)
    terms.push_back(parseTerm(token, what));
  if (terms.empty())
    throw std::runtime_error(what + " expects at least one b,kappa,g term");
  return terms;
}

void applyJobKey(const std::string &key, const std::string &value,
                 Options &opt) {
  if (key == "system") {
    opt.system = parseJobSystem(value, "job key 'system'");
  } else if (key == "basis") {
    opt.basis = value;
  } else if (key == "inventory") {
    opt.inventory = value;
  } else if (key == "force_set") {
    opt.forceSet = parseForceSet(value, "job key 'force_set'");
  } else if (key == "omega0") {
    opt.trap = parseSingleNumber(value, "job key 'omega0'");
  } else if (key == "levels") {
    const int levels = parseInt(value, "job key 'levels'");
    if (levels != 1)
      throw std::runtime_error(
          "job key 'levels' must be 1 (cgv2 solves one level)");
  } else if (key == "overlap_tolerance") {
    opt.overlapTolerance = parseDouble(value, "job key 'overlap_tolerance'");
  } else if (key == "no_h0_3nf") {
    opt.noH0ThreeNf = parseJobFlag(value);
  } else if (key == "no_h0_4nf") {
    opt.noH0FourNf = parseJobFlag(value);
  } else if (key == "no_w1_3nf") {
    opt.noW1ThreeNf = parseJobFlag(value);
  } else if (key == "no_w1_4nf") {
    opt.noW1FourNf = parseJobFlag(value);
  } else if (key == "nn_table_w1") {
    opt.w1Table = value;
  } else if (key == "term") {
    for (const ManyBodyInput &term : parseTermList(value, "job key 'term'"))
      opt.h0Terms.push_back(term);
  } else if (key == "term_w1") {
    for (const ManyBodyInput &term : parseTermList(value, "job key 'term_w1'"))
      opt.w1Terms.push_back(term);
  } else if (key == "sector") {
    opt.sectorText = value;
  } else if (key == "two_mt") {
    opt.twoMT = parseInt(value, "job key 'two_mt'");
  } else if (key == "stop_at") {
    if (value != "H0" && value != "W1" && value != "W2")
      throw std::runtime_error("job key 'stop_at' expects H0, W1 or W2 (got '" +
                               value + "')");
    opt.stopAt = gs::parsePerturbationStop(value);
    opt.stopAtSet = true;
  } else if (key == "channel") {
    opt.channel = value;
  } else if (key == "csv") {
    opt.csvPath = value;
  } else if (key == "record") {
    opt.recordPath = value;
  } else if (key == "format") {
    if (value != "csv" && value != "table")
      throw std::runtime_error("job key 'format' expects csv or table");
    opt.format = value;
  } else if (key == "particles") {
    opt.particles = parseInt(value, "job key 'particles'");
  } else if (key == "orbital_l") {
    opt.orbitalL = parseInt(value, "job key 'orbital_l'");
  } else if (key == "component") {
    opt.component = parseInt(value, "job key 'component'");
  } else if (key == "state") {
    opt.statePath = value;
  } else if (key == "pair_h0_a_fm") {
    opt.pairH0A = parseDouble(value, "job key 'pair_h0_a_fm'");
  } else if (key == "pair_h0_re_fm") {
    opt.pairH0Re = parseDouble(value, "job key 'pair_h0_re_fm'");
  } else if (key == "pair_h0_range_fm") {
    opt.pairH0Range = parseDouble(value, "job key 'pair_h0_range_fm'");
  } else if (key == "pair_h0_singlet_a_fm") {
    opt.pairH0SingletA = parseDouble(value, "job key 'pair_h0_singlet_a_fm'");
  } else if (key == "pair_h0_singlet_re_fm") {
    opt.pairH0SingletRe = parseDouble(value, "job key 'pair_h0_singlet_re_fm'");
  } else if (key == "pair_h0_singlet_range_fm") {
    opt.pairH0SingletRange =
        parseDouble(value, "job key 'pair_h0_singlet_range_fm'");
  } else if (key == "pair_h0_triplet_a_fm") {
    opt.pairH0TripletA = parseDouble(value, "job key 'pair_h0_triplet_a_fm'");
  } else if (key == "pair_h0_triplet_re_fm") {
    opt.pairH0TripletRe = parseDouble(value, "job key 'pair_h0_triplet_re_fm'");
  } else if (key == "pair_h0_triplet_range_fm") {
    opt.pairH0TripletRange =
        parseDouble(value, "job key 'pair_h0_triplet_range_fm'");
  } else if (key == "two_t") {
    throw std::runtime_error(
        "job key 'two_t' is not supported by cgv2 job files (--two-t is a "
        "capabilities-only flag)");
  } else if (isPhysConstKey(key)) {
    throw std::runtime_error("job key '" + key +
                             "' is not supported by cgv2 job files (the "
                             "fixture supplies physconst)");
  } else {
    const std::string suggestion = suggestJobKey(key);
    std::string message = "unknown job key '" + key + "'";
    if (!suggestion.empty())
      message += " (did you mean '" + suggestion + "'?)";
    message += " (known keys: " + jobKeyLookupHelp() + ")";
    throw std::runtime_error(message);
  }
}

void printCapabilitiesBlock(std::ostream &os, const ResolvedForceSet &fs,
                            const QuantumContext &ctx,
                            const CapabilityResult &result,
                            const gs::PhysConst &pc) {
  const OrderingSummary ord = orderingSummary(fs);
  const OperatorCharacter oc = forceSetCharacter(fs);
  os << "force_set: " << forceSetName(fs.set) << "\n";
  os << "ordering: " << ord.str() << "\n";
  os << "pair_h0: " << pairForceRecord(fs, Placement::H0) << "\n";
  os << "pair_w1: " << pairForceRecord(fs, Placement::W1) << "\n";
  const std::string targets = pairTargetsRecord(fs, Placement::H0);
  if (!targets.empty())
    os << "pair_targets: " << targets << "\n";
  os << "pair_observables: " << pairObservablesRecord(fs, pc) << "\n";
  os << "pair_default_targets: " << pairDefaultTargetsRecord(fs.set) << "\n";
  os << "operator_character: rotation="
     << (oc.rotation == RotationalCharacter::Scalar ? "scalar" : "non-scalar")
     << " parity="
     << (oc.parity == ParityCharacter::Even
             ? "even"
             : (oc.parity == ParityCharacter::Odd ? "odd" : "mixed"))
     << " isospin="
     << (oc.isospin == IsospinCharacter::Scalar ? "scalar" : "tz-conserving")
     << "\n";
  os << "context: " << quantumContextRecord(ctx) << "\n";
  os << "capability: " << (result.ok ? std::string("ok") : result.message)
     << "\n";
}

} // namespace

int main(int argc, char **argv) {
  try {
    Options opt;
    // --sector is stored as text and parsed once --particles/--basis
    // determine A.
    {
      if (argc < 2) {
        usage(std::cerr);
        return 2;
      }
      opt.command = argv[1];
      if (opt.command == "-h" || opt.command == "--help") {
        usage(std::cout);
        return 0;
      }
      if (opt.command != "run" && opt.command != "capabilities" &&
          opt.command != "job" && opt.command != "defaults" &&
          opt.command != "manybody" && opt.command != "template")
        throw std::runtime_error(
            "unknown command '" + opt.command +
            "' (use run, capabilities, job, template, defaults or manybody)");
    }
    if (opt.command == "template") {
      std::string system;
      int setNumber = 0;
      std::optional<std::string> sectorOverride;
      std::string outPath;
      for (int i = 2; i < argc; ++i) {
        std::string arg = argv[i];
        std::string inlineValue;
        bool hasInline = false;
        if (arg.rfind("--", 0) == 0) {
          const size_t eq = arg.find('=');
          if (eq != std::string::npos) {
            inlineValue = arg.substr(eq + 1);
            arg = arg.substr(0, eq);
            hasInline = true;
          }
        }
        auto value = [&]() -> std::string {
          if (hasInline)
            return inlineValue;
          if (i + 1 >= argc)
            throw std::runtime_error(arg + " needs a value");
          return argv[++i];
        };
        if (arg == "--help" || arg == "-h") {
          usage(std::cout);
          return 0;
        } else if (arg == "--force-set") {
          setNumber = parseInt(value(), arg);
          if (setNumber < 0 || setNumber > 2)
            throw std::runtime_error("--force-set expects 0, 1 or 2");
        } else if (arg == "--sector") {
          sectorOverride = value();
        } else if (arg == "--out") {
          outPath = value();
        } else if (arg.rfind("--", 0) == 0) {
          throw std::runtime_error("unrecognized option '" + arg + "'");
        } else if (system.empty()) {
          system = arg;
        } else {
          throw std::runtime_error("template takes one system");
        }
      }
      if (system.empty())
        throw std::runtime_error(
            "template requires SYSTEM (deuteron|triton|alpha|n-alpha|a6)");
      parseJobSystem(system, "template system");
      if (sectorOverride) {
        int particles = system == "deuteron"  ? 2
                        : system == "triton"  ? 3
                        : system == "alpha"   ? 4
                        : system == "n-alpha" ? 5
                                              : 6;
        (void)parseSector(*sectorOverride, particles, "--sector");
      }
      std::string text = jobTemplateSystemInfo(system, setNumber);
      if (sectorOverride) {
        if (system != "triton" && system != "alpha")
          throw std::runtime_error(
              "--sector is only valid for A=3,4 templates");
        const std::string line = "sector = " + *sectorOverride + "\n";
        const size_t pos = text.find("sector = ");
        if (pos != std::string::npos) {
          const size_t end = text.find('\n', pos);
          text.replace(pos, end - pos + 1, line);
        }
      }
      if (outPath.empty()) {
        std::cout << text;
      } else {
        std::ofstream out(outPath, std::ios::binary);
        if (!out)
          throw std::runtime_error("cannot write " + outPath);
        out << text;
        if (!out)
          throw std::runtime_error("write failed for " + outPath);
        std::cout << "wrote " << outPath << "\n";
      }
      return 0;
    }
    if (opt.command == "job") {
      // Job mode: `job FILE [key=value ...] [--format csv|table] [--check]`.
      // Strip --format/--check before JobFile::loadCli (which treats bare
      // tokens as job paths); CLI key=value overrides beat the file and
      // --format beats both, matching cgv1 job mode.
      std::vector<std::string> jobTokens;
      std::optional<std::string> cliFormat;
      for (int i = 2; i < argc; ++i) {
        const std::string token = argv[i];
        if (token == "--check") {
          opt.check = true;
        } else if (token == "--explain") {
          opt.explain = true;
        } else if (token == "--keys") {
          opt.keys = true;
          if (i + 1 < argc) {
            const std::string next = argv[i + 1];
            if (next.rfind("--", 0) != 0 &&
                next.find('=') == std::string::npos) {
              opt.keysSystem = next;
              ++i;
            }
          }
        } else if (token == "--format") {
          if (i + 1 >= argc)
            throw std::runtime_error("--format needs a value");
          cliFormat = argv[++i];
        } else if (token.rfind("--format=", 0) == 0) {
          cliFormat = token.substr(9);
        } else if (token == "--help" || token == "-h") {
          usage(std::cout);
          return 0;
        } else if (token.rfind("--", 0) == 0) {
          throw std::runtime_error("unrecognized option '" + token + "'");
        } else {
          jobTokens.push_back(token);
        }
      }
      if (cliFormat && *cliFormat != "csv" && *cliFormat != "table")
        throw std::runtime_error("--format expects csv or table");
      if (opt.keys) {
        if (!opt.keysSystem.empty())
          parseJobSystem(opt.keysSystem, "job --keys system");
        printJobKeys(std::cout);
        return 0;
      }
      bool haveJobFile = false;
      for (const std::string &token : jobTokens)
        if (token.find('=') == std::string::npos)
          haveJobFile = true;
      if (!haveJobFile)
        throw std::runtime_error("job FILE is required");
      gs::JobFile job;
      if (!job.loadCli(jobTokens))
        return 2;
      opt.jobSource = job.srcName();
      for (const auto &kv : job.all())
        applyJobKey(kv.first, kv.second, opt);
      if (cliFormat)
        opt.format = *cliFormat;
    } else {
      for (int i = 2; i < argc; ++i) {
        std::string arg = argv[i];
        std::string inlineValue;
        bool hasInline = false;
        if (arg.rfind("--", 0) == 0) {
          const size_t eq = arg.find('=');
          if (eq != std::string::npos) {
            inlineValue = arg.substr(eq + 1);
            arg = arg.substr(0, eq);
            hasInline = true;
          }
        }
        auto value = [&]() -> std::string {
          if (hasInline)
            return inlineValue;
          if (i + 1 >= argc)
            throw std::runtime_error(arg + " needs a value");
          return argv[++i];
        };
        if (arg == "--sector") {
          opt.sectorText = value();
        } else if (arg == "--inventory") {
          opt.inventory = value();
        } else if (arg == "--basis") {
          opt.basis = value();
        } else if (arg == "--force-set") {
          opt.forceSet = parseForceSet(value(), arg);
        } else if (arg == "--no-h0-3nf") {
          opt.noH0ThreeNf = true;
        } else if (arg == "--no-h0-4nf") {
          opt.noH0FourNf = true;
        } else if (arg == "--no-w1-3nf") {
          opt.noW1ThreeNf = true;
        } else if (arg == "--no-w1-4nf") {
          opt.noW1FourNf = true;
        } else if (arg == "--nn-table-w1") {
          opt.w1Table = value();
        } else if (arg == "--term") {
          opt.h0Terms.push_back(parseTerm(value(), arg));
        } else if (arg == "--term-w1") {
          opt.w1Terms.push_back(parseTerm(value(), arg));
        } else if (arg == "--particles") {
          opt.particles = parseInt(value(), arg);
        } else if (arg == "--orbital-l") {
          opt.orbitalL = parseInt(value(), arg);
        } else if (arg == "--channel") {
          opt.channel = value();
        } else if (arg == "--component") {
          opt.component = parseInt(value(), arg);
        } else if (arg == "--two-mt") {
          opt.twoMT = parseInt(value(), arg);
        } else if (arg == "--two-t") {
          opt.twoT = parseInt(value(), arg);
        } else if (arg == "--stop-at") {
          opt.stopAt = gs::parsePerturbationStop(value());
          opt.stopAtSet = true;
        } else if (arg == "--trap") {
          opt.trap = parseDouble(value(), arg);
        } else if (arg == "--overlap-tolerance") {
          opt.overlapTolerance = parseDouble(value(), arg);
        } else if (arg == "--format") {
          opt.format = value();
          if (opt.format != "csv" && opt.format != "table")
            throw std::runtime_error("--format expects csv or table");
        } else if (arg == "--csv") {
          opt.csvPath = value();
        } else if (arg == "--record") {
          opt.recordPath = value();
        } else if (arg == "--state") {
          opt.statePath = value();
        } else if (arg == "--pair-h0-a-fm") {
          opt.pairH0A = parseDouble(value(), arg);
        } else if (arg == "--pair-h0-re-fm") {
          opt.pairH0Re = parseDouble(value(), arg);
        } else if (arg == "--pair-h0-range-fm") {
          opt.pairH0Range = parseDouble(value(), arg);
        } else if (arg == "--pair-h0-singlet-a-fm") {
          opt.pairH0SingletA = parseDouble(value(), arg);
        } else if (arg == "--pair-h0-singlet-re-fm") {
          opt.pairH0SingletRe = parseDouble(value(), arg);
        } else if (arg == "--pair-h0-singlet-range-fm") {
          opt.pairH0SingletRange = parseDouble(value(), arg);
        } else if (arg == "--pair-h0-triplet-a-fm") {
          opt.pairH0TripletA = parseDouble(value(), arg);
        } else if (arg == "--pair-h0-triplet-re-fm") {
          opt.pairH0TripletRe = parseDouble(value(), arg);
        } else if (arg == "--pair-h0-triplet-range-fm") {
          opt.pairH0TripletRange = parseDouble(value(), arg);
        } else if (arg == "--help" || arg == "-h") {
          usage(std::cout);
          return 0;
        } else {
          throw std::runtime_error("unrecognized option '" + arg + "'");
        }
      }
    }
    if (opt.command == "defaults") {
      const ForceSet set = opt.forceSet.value_or(ForceSet::Set0);
      const H0PairDefaultTargets def = defaultH0PairTargets(set);
      const int setNumber =
          set == ForceSet::Set2 ? 2 : (set == ForceSet::Set1 ? 1 : 0);
      std::cout << "force_set = " << setNumber << "\n";
      if (def.perChannel) {
        std::cout << "pair_h0_singlet_a_fm = "
                  << gs::formatDouble(def.singletAFm) << "\n";
        std::cout << "pair_h0_singlet_re_fm = "
                  << gs::formatDouble(def.singletReFm) << "\n";
        std::cout << "pair_h0_triplet_a_fm = "
                  << gs::formatDouble(def.tripletAFm) << "\n";
        std::cout << "pair_h0_triplet_re_fm = "
                  << gs::formatDouble(def.tripletReFm) << "\n";
      } else {
        std::cout << "pair_h0_a_fm = " << gs::formatDouble(def.aFm) << "\n";
        std::cout << "pair_h0_re_fm = " << gs::formatDouble(def.reFm) << "\n";
      }
      return 0;
    }
    if (opt.inventory.empty())
      throw std::runtime_error(opt.command == "job"
                                   ? "job requires the key 'inventory'"
                                   : "--inventory FILE is required");
    if ((opt.command == "run" || opt.command == "job") && opt.basis.empty())
      throw std::runtime_error(opt.command == "run"
                                   ? "--basis FILE is required for run"
                                   : "job requires the key 'basis'");
    if (opt.command == "job" && opt.system.empty())
      throw std::runtime_error("job requires the key 'system'");

    std::optional<gs::Fixture> fx;
    if (!opt.basis.empty())
      fx = gs::readFixture(opt.basis);

    ReadOptions read;
    read.expectedSet = opt.forceSet;
    read.disableH0ThreeNf = opt.noH0ThreeNf;
    read.disableH0FourNf = opt.noH0FourNf;
    read.disableW1ThreeNf = opt.noW1ThreeNf;
    read.disableW1FourNf = opt.noW1FourNf;
    read.w1TablePath = opt.w1Table;
    if (!opt.h0Terms.empty())
      read.h0ManyBodyOverride = opt.h0Terms;
    if (!opt.w1Terms.empty())
      read.w1ManyBodyOverride = opt.w1Terms;
    read.physConst = fx ? fx->physConst : gs::PhysConst{};
    PairTargetOverrides targetOverrides;
    targetOverrides.aFm = opt.pairH0A;
    targetOverrides.reFm = opt.pairH0Re;
    targetOverrides.rangeFm = opt.pairH0Range;
    targetOverrides.singletA = opt.pairH0SingletA;
    targetOverrides.singletRe = opt.pairH0SingletRe;
    targetOverrides.singletRange = opt.pairH0SingletRange;
    targetOverrides.tripletA = opt.pairH0TripletA;
    targetOverrides.tripletRe = opt.pairH0TripletRe;
    targetOverrides.tripletRange = opt.pairH0TripletRange;
    if (targetOverrides.any())
      read.h0PairTargets = targetOverrides;
    const ResolvedForceSet fs = readForceSetInventory(opt.inventory, read);
    if (opt.command == "manybody") {
      auto printTerm = [](const char *key,
                          const std::optional<ManyBodyTerm> &term) {
        std::cout << key << " = ";
        if (!term)
          std::cout << "none\n";
        else
          std::cout << gs::formatDouble(term->kappaFm2) << ","
                    << gs::formatDouble(term->strength) << "\n";
      };
      printTerm("h0_3nf", fs.h0ThreeNf);
      printTerm("h0_4nf", fs.h0FourNf);
      printTerm("w1_3nf", fs.w1ThreeNf);
      printTerm("w1_4nf", fs.w1FourNf);
      return 0;
    }
    if (opt.command == "job" && fx && !fx->system.empty() &&
        fx->system != opt.system)
      throw std::runtime_error("job key 'system' ('" + opt.system +
                               "') does not match the fixture system '" +
                               fx->system + "'");
    int particles = 0;
    if (fx)
      particles = fx->particles;
    if (opt.particles) {
      if (particles != 0 && particles != *opt.particles)
        throw std::runtime_error("--particles does not match the fixture");
      particles = *opt.particles;
    }
    if (particles < 2 || particles > 6)
      throw std::runtime_error(
          "--particles A (A=2..6) or --basis FILE is required");
    if (opt.statePath && opt.command == "capabilities")
      throw std::runtime_error("--state is only valid with run");
    if (opt.statePath && !checkStateExportCapability().ok)
      throw std::runtime_error(checkStateExportCapability().message);
    if (opt.command != "capabilities" && opt.twoT)
      throw std::runtime_error(
          "--two-t is only valid with capabilities (run takes twice-T from "
          "the fixture sector or --sector)");
    if (opt.stopAtSet && opt.command == "capabilities")
      throw std::runtime_error("--stop-at is only valid with run");
    std::optional<gs::Sector> sector;
    if (opt.sectorText)
      sector = parseSector(*opt.sectorText, particles, "--sector");
    else if (fx && fx->hasSector) {
      sector = fx->sector;
      if (sector->particles == 0)
        sector->particles = particles;
    }

    if ((particles == 3 || particles == 4) && opt.orbitalL != 0)
      throw std::runtime_error(
          "A=3,4 explicit sectors take L from --sector/sector; "
          "--orbital-l is A=5 only");

    QuantumContext ctx;
    ctx.particles = particles;
    ctx.orbitalL = (particles == 3 || particles == 4) ? (sector ? sector->L : 0)
                                                      : opt.orbitalL;
    ctx.clusterChannel = opt.channel;
    ctx.twoMT = opt.twoMT;
    if (opt.component)
      ctx.clusterComponent = *opt.component;

    auto capabilityTwoT = [&]() {
      if (opt.twoT)
        return *opt.twoT;
      if (sector)
        return sector->twoT;
      if (particles == 3)
        return 1; // A=3 ground-state sector T=1/2
      if (particles == 4)
        return 0; // A=4 T=0 ground state
      return 0;
    };

    const gs::PhysConst physConst = fx ? fx->physConst : gs::PhysConst{};

    if (opt.command == "capabilities") {
      CapabilityResult result = checkForceSetContext(fs, ctx, capabilityTwoT(),
                                                     cgv1BackendCapabilities());
      if (result.ok && fx) {
        const gs::Basis *refBasis =
            selectReferenceBasis(*fx, particles, sector);
        const CapabilityResult basisResult =
            checkReferenceBasisDirections(*refBasis, particles, ctx.orbitalL);
        if (!basisResult.ok)
          result = basisResult;
      }
      printCapabilitiesBlock(std::cout, fs, ctx, result, physConst);
      return result.ok ? 0 : 2;
    }

    if (!fx)
      throw std::runtime_error(opt.command == "run"
                                   ? "--basis FILE is required for run"
                                   : "job requires the key 'basis'");
    struct Case {
      int twoS;
      int twoT;
      std::string channel;
    };
    std::vector<Case> cases;
    if (particles == 2) {
      if (sector)
        throw std::runtime_error(
            "A=2 cgv2 runs use the 1S0/3S1 channels and do not take --sector");
      if (!opt.channel.empty())
        throw std::runtime_error("--channel is only valid for A=5,6");
      cases = {{0, 2, "1S0"}, {2, 0, "3S1"}};
    } else if (particles == 3 || particles == 4) {
      if (!sector)
        throw std::runtime_error(
            "A=3,4 cgv2 runs require a fixture sector or --sector");
      if (sector->L < 0 || sector->L > 2)
        throw std::runtime_error(
            "A=3,4 cgv2 runs support explicit reference L=0, 1 or 2");
      if (!opt.channel.empty())
        throw std::runtime_error("--channel is only valid for A=5,6");
      cases = {{sector->twoS, sector->twoT, gs::sectorLabel(*sector)}};
    } else {
      if (opt.sectorText)
        throw std::runtime_error("A=5,6 use --component, not --sector");
      std::string label;
      if (particles == 5)
        label = opt.channel == "SD"
                    ? "A=5 cluster SD"
                    : (opt.orbitalL == 1 ? "A=5 cluster P" : "A=5 cluster S");
      else
        label = opt.channel == "SD" ? "A=6 cluster SD" : "A=6 cluster L=0";
      cases = {{0, 0, label}};
    }
    if (opt.statePath && cases.size() != 1)
      throw std::runtime_error(
          "--state requires a single-channel run (A=3..6)");
    const double trap =
        opt.trap ? *opt.trap : (fx->traps.empty() ? 0.0 : fx->traps[0]);
    const double tol =
        opt.overlapTolerance ? *opt.overlapTolerance : fx->overlapTolerance;
    const gs::Basis *refBasis = selectReferenceBasis(*fx, particles, sector);
    auto makeBase = [&](const Case &cc) {
      gs::PerturbativeSectorSpec base;
      base.particles = particles;
      base.basis0 = *refBasis;
      base.basis2 =
          ((particles == 3 || particles == 4) && sector && sector->L > 0)
              ? *refBasis
              : (fx->hasL2Basis ? fx->l2Basis : fx->basis);
      base.orbitalL = ctx.orbitalL;
      base.force = fx->kernelForce;
      base.twoS = cc.twoS;
      base.twoT = cc.twoT;
      base.h0Mev = trap;
      base.overlapTolerance = tol;
      base.physConst = fx->physConst;
      base.stop = opt.stopAt;
      return base;
    };
    const OrderingSummary ordExplain = orderingSummary(fs);
    if (opt.command == "job" && opt.explain) {
      CapabilityResult result = checkForceSetContext(fs, ctx, capabilityTwoT(),
                                                     cgv1BackendCapabilities());
      if (result.ok) {
        try {
          for (const Case &cc : cases)
            (void)adaptForceSet(fs, ctx, makeBase(cc));
        } catch (const std::exception &error) {
          result = CapabilityResult{false, error.what()};
        }
      }
      std::cout << "job: " << opt.jobSource << "\n";
      std::cout << "system: " << (opt.system.empty() ? fx->system : opt.system)
                << "\n";
      std::cout << "basis: " << opt.basis << "\n";
      std::cout << "inventory: " << opt.inventory << "\n";
      std::cout << "force_set: " << ordExplain.forceSet << "\n";
      std::cout << "parameter_set: " << fs.parameterSet << "\n";
      std::cout << "omega0: " << gs::formatDouble(trap)
                << (opt.trap ? " (job)" : " (fixture default)") << "\n";
      std::cout << "levels: 1\n";
      std::cout << "overlap_tolerance: " << gs::formatDouble(tol)
                << (opt.overlapTolerance ? " (job)" : " (fixture default)")
                << "\n";
      std::cout << "stop_at: " << gs::perturbationStopName(opt.stopAt)
                << (opt.stopAtSet ? " (job)" : " (default)") << "\n";
      if (sector)
        std::cout << "sector: " << sector->L << ',' << sector->twoS << ','
                  << sector->twoJ << ',' << sector->twoT << ','
                  << sector->parity
                  << (opt.sectorText ? " (job)" : " (fixture default)") << "\n";
      else
        std::cout << "sector: none\n";
      std::cout << "two_mt: "
                << (opt.twoMT ? std::to_string(*opt.twoMT) : "none") << "\n";
      std::cout << "channel: " << orNone(opt.channel) << "\n";
      std::cout << "component: "
                << (opt.component ? std::to_string(*opt.component) : "none")
                << "\n";
      std::cout << "format: " << opt.format << "\n";
      std::cout << "csv: " << orNone(opt.csvPath.value_or("")) << "\n";
      std::cout << "record: " << orNone(opt.recordPath.value_or("")) << "\n";
      std::cout << "state: " << orNone(opt.statePath.value_or("")) << "\n";
      std::cout << "pair_h0: " << pairForceRecord(fs, Placement::H0) << "\n";
      std::cout << "pair_w1: " << pairForceRecord(fs, Placement::W1) << "\n";
      std::cout << "capability: "
                << (result.ok ? std::string("ok") : result.message) << "\n";
      return result.ok ? 0 : 2;
    }
    if (opt.command == "job" && opt.check) {
      // Authoritative job preflight: the same validation as a run
      // (capability check plus adapter/materialization) without solving or
      // writing anything. The printed block matches `capabilities` on ok.
      CapabilityResult result = checkForceSetContext(fs, ctx, capabilityTwoT(),
                                                     cgv1BackendCapabilities());
      if (result.ok) {
        try {
          for (const Case &cc : cases)
            (void)adaptForceSet(fs, ctx, makeBase(cc));
        } catch (const std::exception &error) {
          result = CapabilityResult{false, error.what()};
        }
      }
      printCapabilitiesBlock(std::cout, fs, ctx, result, physConst);
      return result.ok ? 0 : 2;
    }
    const OrderingSummary ord = orderingSummary(fs);
    const TableProvenance tableProv = tableProvenance(fs, systemContext(ctx));
    std::vector<gs::PerturbativeRow> rows;
    std::optional<StateExportFile> stateFile;
    const std::string systemName =
        fx->system.empty() ? (opt.system.empty() ? "system" : opt.system)
                           : fx->system;
    for (const Case &cc : cases) {
      const gs::PerturbativeSectorSpec spec =
          adaptForceSet(fs, ctx, makeBase(cc));
      const gs::PerturbativeSystem system = gs::buildPerturbativeSystem(spec);
      const gs::PerturbativeLevel lv = gs::solvePerturbativeSystem(system);
      gs::PerturbativeRow row;
      row.system = systemName;
      row.channel = cc.channel;
      row.h0Mev = trap;
      row.index = 0;
      row.shapes = refBasis->shapes;
      row.referenceRank = system.referenceStates.rank;
      row.totalRank = system.space.dim;
      row.responseDimension = lv.responseDimension;
      row.e0Mev = lv.e0;
      row.e1Mev = lv.e1;
      row.e2DirectMev = lv.e2Direct;
      row.e2IterMev = lv.e2Iter;
      row.e2Mev = lv.e2;
      row.cumulativeMev = lv.cumulative;
      row.matterRadiusFm = lv.matterRadius.r;
      row.deltaMatterRadiusFm = lv.matterRadius.delta;
      if (lv.pointProtonRadius) {
        row.pointProtonRadiusFm = lv.pointProtonRadius->r;
        row.deltaPointProtonRadiusFm = lv.pointProtonRadius->delta;
      }
      if (lv.chargeRadius) {
        row.chargeRadiusFm = lv.chargeRadius->r;
        row.deltaChargeRadiusFm = lv.chargeRadius->delta;
      }
      row.hasW2 = lv.hasW2;
      row.w2DeferredTerms = lv.w2DeferredTerms;
      row.prescription = "";
      row.fourNf = ord.fourNf;
      row.iteration = ord.iteration;
      row.forceSet = ord.forceSet;
      row.h0Model = ord.h0Model;
      row.parameterSet = fs.parameterSet;
      row.threeNf = ord.threeNf;
      row.pairH0 = pairForceRecord(fs, Placement::H0);
      row.pairW1 = pairForceRecord(fs, Placement::W1);
      row.responseSvm = "off";
      row.responseSvmKets = 0;
      row.eH0Mev = lv.e0;
      row.eW1Mev = lv.e0 + lv.e1;
      row.eW2Mev = lv.cumulative;
      row.deltaW1Mev = lv.e1;
      row.deltaW2Mev = lv.e2;
      row.dWaveProbability = lv.dWaveProbability;
      row.tensorMode = system.tensorMode;
      row.pieces = tableProv.pieces;
      row.w1TableSha256 = tableProv.w1TableSha256;
      row.consumedBlocks = tableProv.consumedBlocks;
      row.ignoredBlocks = tableProv.ignoredBlocks;
      row.referenceBlocks = lv.referenceBlocks;
      if (opt.statePath) {
        // The reference map is tagged with its basis fingerprint (physical
        // widths B/R^2 for the explicit sectors, the fixture basis for the
        // cluster paths); select the matching reference basis for export.
        const std::uint64_t mapHash = system.referenceStates.map.basisHash;
        gs::Basis exportBasis = *refBasis;
        bool matched = gs::basisFingerprint(exportBasis) == mapHash;
        if (!matched) {
          const double r2 = fx->kernelForce.rangeFm * fx->kernelForce.rangeFm;
          gs::Basis physical = *refBasis;
          for (double &width : physical.widths)
            width /= r2;
          if (gs::basisFingerprint(physical) == mapHash) {
            exportBasis = physical;
            matched = true;
          }
        }
        if (!matched)
          throw std::runtime_error(
              "state export: reference map basis hash does not match the "
              "fixture basis");
        // Stopping at H0 leaves no first-order state: export the reference
        // only (state file v2, no psi1).
        const gs::PerturbativeLevel *exportLevel =
            opt.stopAt == gs::PerturbationStop::H0 ? nullptr : &lv;
        StateExport ex =
            perturbativeReferenceExport(system, exportLevel, ctx.orbitalL);
        ex.basis = exportBasis;
        ex.context = ctx;
        if (particles == 3 || particles == 4) {
          // The exported coefficients are the explicit highest-weight
          // (M_S=S, M_T=T) reference map; context.twoMT is the observable
          // projection, not a different coefficient space (R178/R182).
          ex.twoS = sector->twoS;
          ex.twoT = sector->twoT;
          ex.twoJ = sector->twoJ;
          ex.parity = sector->parity;
          ex.permutationConvention = "explicit-sector";
          ex.spinIsospinConvention = "highest-weight";
        } else if (particles == 5) {
          ex.twoS = 1;
          ex.twoT = 1;
          // L=0: J = S = 1/2. L=1: the driver does not split the
          // degenerate J=1/2,3/2 P-wave partners; record the lowest J.
          ex.twoJ = std::abs(ex.twoS - 2 * ctx.orbitalL);
          ex.parity = (ctx.orbitalL & 1) ? -1 : 1;
          ex.permutationConvention = "cluster-internal";
          ex.spinIsospinConvention = "cluster";
          ex.clusterConvention = "Cluster.h";
        } else {
          const int component = ctx.clusterComponent.value_or(0);
          ex.twoS = component < 3 ? 2 : 0;
          ex.twoT = component < 3 ? 0 : 2;
          ex.twoJ = ex.twoS;
          ex.parity = (ctx.orbitalL & 1) ? -1 : 1;
          ex.permutationConvention = "cluster-internal";
          ex.spinIsospinConvention = "cluster";
          ex.clusterConvention = "Cluster.h";
        }
        ex.state.system = row.system;
        ex.state.channel = row.channel;
        stateFile = writeStateFile(*opt.statePath, ex);
      }
      rows.push_back(std::move(row));
    }
    std::ofstream file;
    if (opt.csvPath) {
      file.open(*opt.csvPath, std::ios::binary);
      if (!file)
        throw std::runtime_error("cannot write " + *opt.csvPath);
      gs::writePerturbativeLevels(file, rows);
    }
    if (opt.format == "table")
      gs::writePerturbativeTable(std::cout, rows);
    else if (!opt.csvPath)
      gs::writePerturbativeLevels(std::cout, rows);
    if (opt.recordPath) {
      std::ofstream record(*opt.recordPath);
      if (!record)
        throw std::runtime_error("cannot write " + *opt.recordPath);
      // Record format: one line `record: ...` of space-separated key=value
      // tokens (no whitespace inside values; ordering uses the compact form).
      record << "record: mode=cgv2 basis_sha256=" << gs::sha256File(opt.basis)
             << " basis_hash=" << (fx->basisHash.empty() ? "-" : fx->basisHash)
             << " inventory_sha256=" << gs::sha256File(opt.inventory)
             << " inventory_tables=" << inventoryTableManifest(fs)
             << " inventory_tables_sha256=" << inventoryTableHash(fs)
             << " traps=" << gs::formatDouble(trap) << " levels=1";
      if (sector)
        record << " sector=" << sector->L << ',' << sector->twoS << ','
               << sector->twoJ << ',' << sector->twoT << ',' << sector->parity;
      record << " overlap_tolerance=" << gs::formatDouble(tol)
             << " stop_at=" << gs::perturbationStopName(opt.stopAt)
             << " force_set=" << ord.forceSet << " h0_model=" << ord.h0Model
             << " parameter_set=" << fs.parameterSet
             << " iterated=" << ord.iterated << " w1=" << ord.w1
             << " w2=" << ord.w2 << " three_nf=" << ord.threeNf
             << " four_nf=" << orNone(ord.fourNf)
             << " pair_h0=" << pairForceRecord(fs, Placement::H0)
             << " pair_w1=" << pairForceRecord(fs, Placement::W1);
      const std::string h0Targets = pairTargetsRecord(fs, Placement::H0);
      if (!h0Targets.empty())
        record << " pair_targets=" << h0Targets;
      record << " pair_observables=" << pairObservablesRecord(fs, physConst)
             << " iteration=" << ord.iteration << " ordering=" << ord.compact()
             << " context=" << quantumContextRecord(ctx);
      if (fs.w1Table) {
        record << " pieces=" << tableProv.pieces
               << " tensor_mode=" << rows.front().tensorMode
               << " d_wave_probability="
               << gs::formatDouble(rows.front().dWaveProbability)
               << " nn_tables=w1:" << tableProv.w1TableSha256
               << " w1_table_sha256=" << tableProv.w1TableSha256
               << " h0_table_sha256= consumed_blocks="
               << tableProv.consumedBlocks
               << " ignored_blocks=" << tableProv.ignoredBlocks;
      }
      record << " reference_blocks=" << rows.front().referenceBlocks
             << " physconst=";
      fx->physConst.dump(record);
      if (stateFile)
        record << " " << stateExportRecord(*stateFile);
      record << " job=" << opt.jobSource
             << " status=ok code_version=" << gs::codeVersion()
             << " code_commit=" << gs::codeCommit() << "\n";
      record.flush();
      if (!record)
        throw std::runtime_error("write failed for " + *opt.recordPath);
    }
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "gausscode-cgv2: " << error.what() << "\n";
    return 2;
  }
}
