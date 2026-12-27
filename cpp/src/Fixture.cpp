// Basis replay fixture reader (schema v3, format in Fixture.h). The legacy
// Python generator legacy/scripts/export_basis.py writes these files; this
// parser is intentionally strict about schema, key values and basis sizes so
// a stale or truncated fixture fails before any kernel allocation.
#include "gausscode/Fixture.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "gausscode/Hash.h"

namespace gausscode {

namespace {

// First line must match exactly (CRLF line endings are stripped at read).
constexpr const char *kHeader = "# fewbody-cg basis fixture v3";
constexpr const char *kHeaderV4 = "# fewbody-cg basis fixture v4";
constexpr const char *kHeaderV5 = "# fewbody-cg basis fixture v5";
constexpr const char *kHeaderV6 = "# fewbody-cg basis fixture v6";

// Whitespace tokenizer for fixture header/record lines.
std::vector<std::string> tokens(const std::string &line) {
  std::istringstream in(line);
  std::vector<std::string> out;
  std::string t;
  while (in >> t)
    out.push_back(t);
  return out;
}

// Trim only fixture whitespace; channel labels may contain spaces ("0+ [42]").
std::string trim(const std::string &s) {
  const size_t begin = s.find_first_not_of(" \t\r\n");
  if (begin == std::string::npos)
    return std::string();
  const size_t end = s.find_last_not_of(" \t\r\n");
  return s.substr(begin, end - begin + 1);
}

// Strict scalar parsers: stod/stoi must consume the entire token, otherwise
// the fixture is malformed (trailing junk is an error).
double toDouble(const std::string &s) {
  size_t used = 0;
  double v = 0.0;
  try {
    v = std::stod(s, &used);
  } catch (const std::exception &) {
    throw std::runtime_error("bad number in fixture: " + s);
  }
  if (used != s.size())
    throw std::runtime_error("bad number in fixture: " + s);
  return v;
}

// The Python generator writes "nan" for unset optional expected fields
// (radii on n-alpha rows, alpha/relative energies on nucleus rows).
std::optional<double> toOptionalDouble(const std::string &s) {
  if (s == "nan")
    return std::nullopt;
  return toDouble(s);
}

// Strict integer parser for counts, indices and force/term parameters.
int toInt(const std::string &s) {
  size_t used = 0;
  int v = 0;
  try {
    v = std::stoi(s, &used);
  } catch (const std::exception &) {
    throw std::runtime_error("bad integer in fixture: " + s);
  }
  if (used != s.size())
    throw std::runtime_error("bad integer in fixture: " + s);
  return v;
}

// Strict unsigned parser for 64-bit generator seeds.
std::uint64_t toUint64(const std::string &s) {
  size_t used = 0;
  unsigned long long v = 0;
  try {
    v = std::stoull(s, &used);
  } catch (const std::exception &) {
    throw std::runtime_error("bad unsigned integer in fixture: " + s);
  }
  if (used != s.size())
    throw std::runtime_error("bad unsigned integer in fixture: " + s);
  return static_cast<std::uint64_t>(v);
}

// Parse "force/kernel_force <kind> <range_fm> <strength_mev> <spin_mev>";
// makeInteraction applies all three values and validates the kind contract.
Interaction readForce(const std::vector<std::string> &t) {
  if (t.size() != 5)
    throw std::runtime_error("force line needs kind and three numbers");
  // makeInteraction validates the kind, finiteness, positive range and
  // spin only for the spin-local force (model.Interaction).
  return makeInteraction(t[1], toDouble(t[2]), toDouble(t[3]), toDouble(t[4]),
                         true, true, true);
}

} // namespace

// Parse and validate one fixture file. Header keys may appear in any order
// (except widths need A/shapes and alpha_widths need alpha_shapes); repeated
// scalar keys overwrite earlier values, while the final completeness checks
// require the mandatory fields plus a v3 physconst line.
Fixture readFixture(const std::string &path) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("cannot open fixture: " + path);
  std::string line;
  if (!std::getline(in, line))
    throw std::runtime_error("empty fixture: " + path);
  if (line.back() == '\r')
    line.pop_back();
  if (line != kHeader && line != kHeaderV4 && line != kHeaderV5 &&
      line != kHeaderV6)
    throw std::runtime_error("unsupported fixture schema '" + line +
                             "' (expected '" + kHeader + "', '" + kHeaderV4 +
                             "', '" + kHeaderV5 + "' or '" + kHeaderV6 +
                             "'): " + path);
  const bool schemaV4 =
      (line == kHeaderV4 || line == kHeaderV5 || line == kHeaderV6);
  const bool schemaV5 = (line == kHeaderV5 || line == kHeaderV6);
  const bool schemaV6 = (line == kHeaderV6);
  Fixture fx;
  fx.schemaVersion =
      line == kHeaderV6 ? 6
                        : (line == kHeaderV5 ? 5 : (line == kHeaderV4 ? 4 : 3));
  // Presence flags distinguish missing mandatory sections from empty values.
  bool haveWidths = false, haveDirections = false;
  bool haveForce = false, haveKernelForce = false, haveSystem = false;
  bool haveSepPair = false;
  SeparablePairForce sepPair;
  bool havePhysConst = false;
  bool haveAlphaWidths = false, haveAlphaDirections = false;
  bool haveL2Widths = false, haveL2Directions = false;
  bool haveL1Widths = false, haveL1Directions = false;
  // Pull the next physical line for multi-line blocks (checks/expected/
  // widths/directions), stripping CR and reporting which block ran out.
  auto next = [&](const std::string &what) {
    if (!std::getline(in, line))
      throw std::runtime_error("unexpected end of fixture (" + what +
                               "): " + path);
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
  };
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    const auto t = tokens(line);
    if (t.empty() || t[0][0] == '#')
      continue;
    const std::string &key = t[0];
    if (key == "system") {
      fx.system = t.at(1);
      haveSystem = true;
    } else if (key == "A") {
      fx.particles = toInt(t.at(1));
      fx.dim = fx.particles - 1;
    } else if (key == "channel") {
      // Channel is the rest of the line so "0+ [42]" stays one token.
      fx.channel = trim(line.substr(line.find("channel") + 7));
    } else if (key == "sector") {
      // Optional v4 explicit spin-isospin sector:
      // sector <L> <twoS> <twoJ> <twoT> <parity>.
      if (!schemaV4)
        throw std::runtime_error("sector line requires fixture schema v4: " +
                                 path);
      if (fx.hasSector)
        throw std::runtime_error("duplicate sector line: " + path);
      if (t.size() != 6)
        throw std::runtime_error("sector line needs L twoS twoJ twoT parity: " +
                                 path);
      if (fx.particles < 2)
        throw std::runtime_error("sector line before A: " + path);
      Sector s;
      s.particles = fx.particles;
      s.L = toInt(t[1]);
      s.twoS = toInt(t[2]);
      s.twoJ = toInt(t[3]);
      s.twoT = toInt(t[4]);
      s.parity = toInt(t[5]);
      validateSector(s);
      fx.sector = s;
      fx.hasSector = true;
    } else if (key == "force") {
      fx.force = readForce(t);
      haveForce = true;
    } else if (key == "kernel_force") {
      fx.kernelForce = readForce(t);
      haveKernelForce = true;
    } else if (key == "overlap_tolerance") {
      fx.overlapTolerance = toDouble(t.at(1));
    } else if (key == "cutoff") {
      // Schema v2 name: reject with the migration hint rather than silently
      // accepting a value that now means a physics cutoff.
      throw std::runtime_error(
          "`cutoff` was renamed `overlap_tolerance` in fixture schema v3 "
          "('cutoff' is reserved for physics cutoffs); regenerate with "
          "legacy/scripts/export_basis.py: " +
          path);
    } else if (key == "diagonal_floor") {
      fx.diagonalFloor = toDouble(t.at(1));
      if (!(std::isfinite(fx.diagonalFloor) && fx.diagonalFloor >= 0.0))
        throw std::runtime_error(
            path + ": diagonal_floor must be finite and nonnegative");
    } else if (key == "traps") {
      fx.traps.clear();
      for (size_t i = 1; i < t.size(); ++i)
        fx.traps.push_back(toDouble(t[i]));
    } else if (key == "levels") {
      fx.levels = toInt(t.at(1));
    } else if (key == "shapes") {
      fx.shapes = toInt(t.at(1));
    } else if (key == "perm_weights") {
      fx.permWeights.clear();
      for (size_t i = 1; i < t.size(); ++i)
        fx.permWeights.push_back(toDouble(t[i]));
    } else if (key == "term") {
      // Many-body projector term: b kappa g.
      if (t.size() != 4)
        throw std::runtime_error("term line needs bodyRank kappa strength: " +
                                 path);
      ForceTerm term;
      term.bodyRank = toInt(t[1]);
      term.kappa = toDouble(t[2]);
      term.strengthMev = toDouble(t[3]);
      validateForceTerm(term);
      fx.terms.push_back(term);
    } else if (key == "separable_pair") {
      if (haveSepPair)
        throw std::runtime_error("duplicate separable_pair line: " + path);
      if (t.size() != 5)
        throw std::runtime_error("separable_pair line needs gs rs gt rt: " +
                                 path);
      sepPair.singletMev = toDouble(t[1]);
      sepPair.singletRangeFm = toDouble(t[2]);
      sepPair.tripletMev = toDouble(t[3]);
      sepPair.tripletRangeFm = toDouble(t[4]);
      validateSeparablePairForce(sepPair);
      haveSepPair = true;
    } else if (key == "generator") {
      fx.generator = t.at(1);
    } else if (key == "generator_family") {
      fx.generatorFamily = t.at(1);
    } else if (key == "generator_seed") {
      fx.generatorSeed = toUint64(t.at(1));
      fx.hasGeneratorSeed = true;
    } else if (key == "generator_requested") {
      fx.generatorRequested = toInt(t.at(1));
    } else if (key == "basis_hash") {
      fx.basisHash = t.at(1);
    } else if (key == "checks") {
      // Fixed raw kernel-slot samples: slot i j value; used by replay tests
      // to detect arithmetic drift independently of the Ritz solve.
      const int count = toInt(t.at(1));
      fx.checks.clear();
      for (int r = 0; r < count; ++r) {
        next("check row");
        const auto e = tokens(line);
        if (e.size() != 4)
          throw std::runtime_error("check row needs slot i j value: " + path);
        SlotSample s;
        s.slot = toInt(e[0]);
        s.i = toInt(e[1]);
        s.j = toInt(e[2]);
        s.value = toDouble(e[3]);
        fx.checks.push_back(s);
      }
    } else if (key == "physconst") {
      // Schema v3 requires all eight key=value pairs, each exactly once.
      if (t.size() != 9)
        throw std::runtime_error(
            "physconst line needs hbarC= mN= mpi= gA= fpi= massP= "
            "r_proton= r2_neutron=: " +
            path);
      struct Field {
        const char *name;
        double *dst;
      } fields[] = {{"hbarC", &fx.physConst.hbarC},
                    {"mN", &fx.physConst.massN},
                    {"mpi", &fx.physConst.massPi},
                    {"gA", &fx.physConst.gA},
                    {"fpi", &fx.physConst.fpi},
                    {"massP", &fx.physConst.massP},
                    {"r_proton", &fx.physConst.protonChargeRadiusFm},
                    {"r2_neutron", &fx.physConst.neutronChargeRadiusSqFm2}};
      bool seen[8] = {};
      for (size_t k = 1; k < t.size(); ++k) {
        const size_t eq = t[k].find('=');
        if (eq == std::string::npos)
          throw std::runtime_error("physconst entry needs key=value: " + path);
        const std::string name = t[k].substr(0, eq);
        int match = -1;
        for (int f = 0; f < 8; ++f)
          if (name == fields[f].name)
            match = f;
        if (match < 0)
          throw std::runtime_error("unknown physconst key '" + name +
                                   "': " + path);
        if (seen[match])
          throw std::runtime_error("duplicate physconst key '" + name +
                                   "': " + path);
        seen[match] = true;
        *fields[match].dst = toDouble(t[k].substr(eq + 1));
      }
      for (int f = 0; f < 8; ++f)
        if (!seen[f])
          throw std::runtime_error(std::string("physconst line misses '") +
                                   fields[f].name + "': " + path);
      fx.physConst.validate();
      havePhysConst = true;
    } else if (key == "expected") {
      // Expected Level rows written by the legacy path for replay parity:
      // h0 index rank shapes energy matter ppr charge alpha relative channel.
      const int count = toInt(t.at(1));
      fx.expected.clear();
      for (int r = 0; r < count; ++r) {
        next("expected row");
        std::istringstream row(line);
        std::vector<std::string> e;
        std::string tok;
        for (int k = 0; k < 10; ++k) {
          if (!(row >> tok))
            throw std::runtime_error(
                "expected row needs 10 numbers and a channel: " + path);
          e.push_back(tok);
        }
        std::string channel;
        std::getline(row, channel);
        ExpectedRow er;
        er.h0Mev = toDouble(e[0]);
        er.index = toInt(e[1]);
        er.rank = toInt(e[2]);
        er.shapes = toInt(e[3]);
        er.energyMev = toDouble(e[4]);
        er.matterRadiusFm = toDouble(e[5]);
        er.pointProtonRadiusFm = toOptionalDouble(e[6]);
        er.chargeRadiusFm = toOptionalDouble(e[7]);
        er.alphaEnergyMev = toOptionalDouble(e[8]);
        er.relativeEnergyMev = toOptionalDouble(e[9]);
        er.channel = trim(channel);
        fx.expected.push_back(er);
      }
    } else if (key == "widths") {
      // Width rows are shapes lines of dim*dim row-major doubles (fm^-2).
      if (fx.shapes < 1 || fx.dim < 1)
        throw std::runtime_error("widths before A/shapes: " + path);
      fx.basis.particles = fx.particles;
      fx.basis.dim = fx.dim;
      fx.basis.shapes = fx.shapes;
      fx.basis.widths.clear();
      for (int i = 0; i < fx.shapes; ++i) {
        next("width row");
        const auto row = tokens(line);
        if ((int)row.size() != fx.dim * fx.dim)
          throw std::runtime_error("width row size mismatch: " + path);
        for (const auto &v : row)
          fx.basis.widths.push_back(toDouble(v));
      }
      haveWidths = true;
    } else if (key == "directions") {
      // L=1 directions v, shapes lines of dim doubles (row-major).
      fx.basis.directions.clear();
      for (int i = 0; i < fx.shapes; ++i) {
        next("direction row");
        const auto row = tokens(line);
        if ((int)row.size() != fx.dim)
          throw std::runtime_error("direction row size mismatch: " + path);
        for (const auto &v : row)
          fx.basis.directions.push_back(toDouble(v));
      }
      haveDirections = true;
    } else if (key == "l2_shapes") {
      if (!schemaV5)
        throw std::runtime_error("l2_shapes requires fixture schema v5: " +
                                 path);
      if (fx.hasL2Basis)
        throw std::runtime_error("duplicate l2_shapes line: " + path);
      if (t.size() != 2)
        throw std::runtime_error("l2_shapes needs one count: " + path);
      if (fx.particles < 2)
        throw std::runtime_error("l2_shapes before A: " + path);
      const int n = toInt(t[1]);
      if (n < 1)
        throw std::runtime_error("l2_shapes must be positive: " + path);
      fx.hasL2Basis = true;
      fx.l2Basis.particles = fx.particles;
      fx.l2Basis.dim = fx.dim;
      fx.l2Basis.shapes = n;
    } else if (key == "l2_widths") {
      if (!schemaV5)
        throw std::runtime_error("l2_widths requires fixture schema v5: " +
                                 path);
      if (!fx.hasL2Basis)
        throw std::runtime_error("l2_widths before l2_shapes: " + path);
      if (haveL2Widths)
        throw std::runtime_error("duplicate l2_widths block: " + path);
      if (fx.dim < 1)
        throw std::runtime_error("l2_widths before A: " + path);
      fx.l2Basis.widths.clear();
      for (int i = 0; i < fx.l2Basis.shapes; ++i) {
        next("l2 width row");
        const auto row = tokens(line);
        if ((int)row.size() != fx.dim * fx.dim)
          throw std::runtime_error("l2 width row size mismatch: " + path);
        for (const auto &v : row) {
          const double x = toDouble(v);
          if (!std::isfinite(x))
            throw std::runtime_error("non-finite l2 width: " + path);
          fx.l2Basis.widths.push_back(x);
        }
        const double *B = &fx.l2Basis.widths[(size_t)i * fx.dim * fx.dim];
        double maxAbs = 0.0;
        for (int k = 0; k < fx.dim * fx.dim; ++k)
          maxAbs = std::max(maxAbs, std::fabs(B[k]));
        for (int r = 0; r < fx.dim; ++r)
          for (int c = r + 1; c < fx.dim; ++c)
            if (std::fabs(B[r * fx.dim + c] - B[c * fx.dim + r]) >
                1e-10 * std::max(1.0, maxAbs))
              throw std::runtime_error("l2 width matrix is not symmetric: " +
                                       path);
        std::vector<double> L((size_t)fx.dim * fx.dim, 0.0);
        for (int r = 0; r < fx.dim; ++r)
          for (int c = 0; c <= r; ++c) {
            double sum = B[r * fx.dim + c];
            for (int k = 0; k < c; ++k)
              sum -= L[(size_t)r * fx.dim + k] * L[(size_t)c * fx.dim + k];
            if (r == c) {
              if (!(sum > 0.0))
                throw std::runtime_error(
                    "l2 width matrix is not positive definite: " + path);
              L[(size_t)r * fx.dim + c] = std::sqrt(sum);
            } else {
              L[(size_t)r * fx.dim + c] = sum / L[(size_t)c * fx.dim + c];
            }
          }
      }
      haveL2Widths = true;
    } else if (key == "l2_directions") {
      if (!schemaV5)
        throw std::runtime_error("l2_directions requires fixture schema v5: " +
                                 path);
      if (!fx.hasL2Basis)
        throw std::runtime_error("l2_directions before l2_shapes: " + path);
      if (haveL2Directions)
        throw std::runtime_error("duplicate l2_directions block: " + path);
      if (fx.dim < 1)
        throw std::runtime_error("l2_directions before A: " + path);
      fx.l2Basis.directions.clear();
      for (int i = 0; i < fx.l2Basis.shapes; ++i) {
        next("l2 direction row");
        const auto row = tokens(line);
        if ((int)row.size() != fx.dim)
          throw std::runtime_error("l2 direction row size mismatch: " + path);
        double norm2 = 0.0;
        for (const auto &v : row) {
          const double x = toDouble(v);
          if (!std::isfinite(x))
            throw std::runtime_error("non-finite l2 direction: " + path);
          fx.l2Basis.directions.push_back(x);
          norm2 += x * x;
        }
        if (!(norm2 > 0.0))
          throw std::runtime_error(
              "l2_directions require nonzero global vectors: " + path);
      }
      haveL2Directions = true;
    } else if (key == "l1_shapes") {
      if (!schemaV6)
        throw std::runtime_error("l1_shapes requires fixture schema v6: " +
                                 path);
      if (fx.hasL1Basis)
        throw std::runtime_error("duplicate l1_shapes line: " + path);
      if (t.size() != 2)
        throw std::runtime_error("l1_shapes needs one count: " + path);
      if (fx.particles < 2)
        throw std::runtime_error("l1_shapes before A: " + path);
      const int n = toInt(t[1]);
      if (n < 1)
        throw std::runtime_error("l1_shapes must be positive: " + path);
      fx.hasL1Basis = true;
      fx.l1Basis.particles = fx.particles;
      fx.l1Basis.dim = fx.dim;
      fx.l1Basis.shapes = n;
    } else if (key == "l1_widths") {
      if (!schemaV6)
        throw std::runtime_error("l1_widths requires fixture schema v6: " +
                                 path);
      if (!fx.hasL1Basis)
        throw std::runtime_error("l1_widths before l1_shapes: " + path);
      if (haveL1Widths)
        throw std::runtime_error("duplicate l1_widths block: " + path);
      if (fx.dim < 1)
        throw std::runtime_error("l1_widths before A: " + path);
      fx.l1Basis.widths.clear();
      for (int i = 0; i < fx.l1Basis.shapes; ++i) {
        next("l1 width row");
        const auto row = tokens(line);
        if ((int)row.size() != fx.dim * fx.dim)
          throw std::runtime_error("l1 width row size mismatch: " + path);
        for (const auto &v : row) {
          const double x = toDouble(v);
          if (!std::isfinite(x))
            throw std::runtime_error("non-finite l1 width: " + path);
          fx.l1Basis.widths.push_back(x);
        }
        const double *B = &fx.l1Basis.widths[(size_t)i * fx.dim * fx.dim];
        double maxAbs = 0.0;
        for (int k = 0; k < fx.dim * fx.dim; ++k)
          maxAbs = std::max(maxAbs, std::fabs(B[k]));
        for (int r = 0; r < fx.dim; ++r)
          for (int c = r + 1; c < fx.dim; ++c)
            if (std::fabs(B[r * fx.dim + c] - B[c * fx.dim + r]) >
                1e-10 * std::max(1.0, maxAbs))
              throw std::runtime_error("l1 width matrix is not symmetric: " +
                                       path);
        std::vector<double> L((size_t)fx.dim * fx.dim, 0.0);
        for (int r = 0; r < fx.dim; ++r)
          for (int c = 0; c <= r; ++c) {
            double sum = B[r * fx.dim + c];
            for (int k = 0; k < c; ++k)
              sum -= L[(size_t)r * fx.dim + k] * L[(size_t)c * fx.dim + k];
            if (r == c) {
              if (!(sum > 0.0))
                throw std::runtime_error(
                    "l1 width matrix is not positive definite: " + path);
              L[(size_t)r * fx.dim + c] = std::sqrt(sum);
            } else {
              L[(size_t)r * fx.dim + c] = sum / L[(size_t)c * fx.dim + c];
            }
          }
      }
      haveL1Widths = true;
    } else if (key == "l1_directions") {
      if (!schemaV6)
        throw std::runtime_error("l1_directions requires fixture schema v6: " +
                                 path);
      if (!fx.hasL1Basis)
        throw std::runtime_error("l1_directions before l1_shapes: " + path);
      if (haveL1Directions)
        throw std::runtime_error("duplicate l1_directions block: " + path);
      if (fx.dim < 1)
        throw std::runtime_error("l1_directions before A: " + path);
      fx.l1Basis.directions.clear();
      for (int i = 0; i < fx.l1Basis.shapes; ++i) {
        next("l1 direction row");
        const auto row = tokens(line);
        if ((int)row.size() != fx.dim)
          throw std::runtime_error("l1 direction row size mismatch: " + path);
        double norm2 = 0.0;
        for (const auto &v : row) {
          const double x = toDouble(v);
          if (!std::isfinite(x))
            throw std::runtime_error("non-finite l1 direction: " + path);
          fx.l1Basis.directions.push_back(x);
          norm2 += x * x;
        }
        if (!(norm2 > 0.0))
          throw std::runtime_error(
              "l1_directions require nonzero global vectors: " + path);
      }
      haveL1Directions = true;
    } else if (key == "alpha_shapes") {
      // Optional alpha reference basis for trapped n-alpha and A=6: A=4, d=3.
      fx.hasAlphaBasis = true;
      fx.alphaBasis.particles = 4;
      fx.alphaBasis.dim = 3;
      fx.alphaBasis.shapes = toInt(t.at(1));
    } else if (key == "alpha_widths") {
      if (!fx.hasAlphaBasis || fx.alphaBasis.shapes < 1)
        throw std::runtime_error("alpha_widths before alpha_shapes: " + path);
      fx.alphaBasis.widths.clear();
      for (int i = 0; i < fx.alphaBasis.shapes; ++i) {
        next("alpha width row");
        const auto row = tokens(line);
        if ((int)row.size() != 9)
          throw std::runtime_error("alpha width row size mismatch: " + path);
        for (const auto &v : row)
          fx.alphaBasis.widths.push_back(toDouble(v));
      }
      haveAlphaWidths = true;
    } else if (key == "alpha_directions") {
      if (!fx.hasAlphaBasis || fx.alphaBasis.shapes < 1)
        throw std::runtime_error("alpha_directions before alpha_shapes: " +
                                 path);
      fx.alphaBasis.directions.clear();
      for (int i = 0; i < fx.alphaBasis.shapes; ++i) {
        next("alpha direction row");
        const auto row = tokens(line);
        if ((int)row.size() != 3)
          throw std::runtime_error("alpha direction row size mismatch: " +
                                   path);
        for (const auto &v : row)
          fx.alphaBasis.directions.push_back(toDouble(v));
      }
      haveAlphaDirections = true;
    } else {
      throw std::runtime_error("unknown fixture key '" + key + "': " + path);
    }
  }
  // Enforce the schema contract after all sections were seen.
  if (!havePhysConst)
    throw std::runtime_error("missing physconst line (schema v3): " + path);
  // Explicit sectors with orbital angular momentum need nonzero global
  // vectors; a schema-v5/v6 l1Basis/l2Basis is the reference block when
  // present, otherwise the primary basis block is used.
  if (fx.hasSector && fx.sector.L > 0) {
    const Basis *refBasis = &fx.basis;
    if (fx.sector.L == 1 && fx.hasL1Basis)
      refBasis = &fx.l1Basis;
    else if (fx.sector.L == 2 && fx.hasL2Basis)
      refBasis = &fx.l2Basis;
    for (int i = 0; i < refBasis->shapes; ++i) {
      double norm2 = 0.0;
      for (int a = 0; a < refBasis->dim; ++a) {
        const double v = refBasis->directions[(size_t)i * refBasis->dim + a];
        norm2 += v * v;
      }
      if (!(norm2 > 0.0))
        throw std::runtime_error(
            "sector L>0 requires nonzero directions (global vectors): " + path);
    }
  }
  if (!haveSystem || !haveForce || !haveKernelForce || fx.particles < 2 ||
      fx.shapes < 1 || !haveWidths || !haveDirections)
    throw std::runtime_error("incomplete fixture: " + path);
  // Copy fixture-level many-body terms into both the display force (CSV
  // label provenance) and the assembly force (actual kernel terms).
  if (fx.hasAlphaBasis && (!haveAlphaWidths || !haveAlphaDirections))
    throw std::runtime_error("incomplete alpha basis: " + path);
  if (fx.hasL2Basis && (!haveL2Widths || !haveL2Directions))
    throw std::runtime_error("incomplete l2 basis: " + path);
  if ((haveL2Widths || haveL2Directions) && !fx.hasL2Basis)
    throw std::runtime_error("l2 basis rows require l2_shapes: " + path);
  if (fx.hasL1Basis && (!haveL1Widths || !haveL1Directions))
    throw std::runtime_error("incomplete l1 basis: " + path);
  if ((haveL1Widths || haveL1Directions) && !fx.hasL1Basis)
    throw std::runtime_error("l1 basis rows require l1_shapes: " + path);
  if (!fx.basisHash.empty()) {
    const std::string expected =
        fixtureBasisHash(fx.basis, fx.hasL2Basis ? &fx.l2Basis : nullptr,
                         fx.hasL1Basis ? &fx.l1Basis : nullptr);
    if (fx.basisHash != expected)
      throw std::runtime_error("basis_hash mismatch: " + path);
  }
  fx.kernelForce.terms = fx.terms;
  fx.force.terms = fx.terms;
  if (haveSepPair) {
    fx.kernelForce.separablePair = sepPair;
    fx.force.separablePair = sepPair;
  }
  return fx;
}

std::string fixtureBasisHash(const Basis &basis, const Basis *l2Basis,
                             const Basis *l1Basis) {
  std::string bytes;
  bytes.reserve(
      (basis.widths.size() + basis.directions.size() +
       (l2Basis ? l2Basis->widths.size() + l2Basis->directions.size() : 0) +
       (l1Basis ? l1Basis->widths.size() + l1Basis->directions.size() : 0)) *
      8);
  const std::uint16_t one = 1;
  const bool littleEndian = *(const unsigned char *)&one == 1;
  auto append = [&](const std::vector<double> &values) {
    for (double x : values) {
      unsigned char raw[8];
      std::memcpy(raw, &x, 8);
      if (littleEndian) {
        bytes.append(reinterpret_cast<const char *>(raw), 8);
      } else {
        for (int k = 7; k >= 0; --k)
          bytes.push_back(static_cast<char>(raw[k]));
      }
    }
  };
  append(basis.widths);
  append(basis.directions);
  if (l2Basis) {
    append(l2Basis->widths);
    append(l2Basis->directions);
  }
  if (l1Basis) {
    append(l1Basis->widths);
    append(l1Basis->directions);
  }
  return sha256Hex(bytes);
}

} // namespace gausscode
