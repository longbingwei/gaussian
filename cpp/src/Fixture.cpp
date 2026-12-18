#include "gausscode/Fixture.h"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace gausscode {

namespace {

constexpr const char *kHeader = "# fewbody-cg basis fixture v3";

std::vector<std::string> tokens(const std::string &line) {
  std::istringstream in(line);
  std::vector<std::string> out;
  std::string t;
  while (in >> t)
    out.push_back(t);
  return out;
}

std::string trim(const std::string &s) {
  const size_t begin = s.find_first_not_of(" \t\r\n");
  if (begin == std::string::npos)
    return std::string();
  const size_t end = s.find_last_not_of(" \t\r\n");
  return s.substr(begin, end - begin + 1);
}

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

std::optional<double> toOptionalDouble(const std::string &s) {
  if (s == "nan")
    return std::nullopt;
  return toDouble(s);
}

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

Interaction readForce(const std::vector<std::string> &t) {
  if (t.size() != 5)
    throw std::runtime_error("force line needs kind and three numbers");
  // makeInteraction validates the kind, finiteness, positive range and
  // spin only for the spin-local force (model.Interaction).
  return makeInteraction(t[1], toDouble(t[2]), toDouble(t[3]), toDouble(t[4]),
                         true, true, true);
}

} // namespace

Fixture readFixture(const std::string &path) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("cannot open fixture: " + path);
  std::string line;
  if (!std::getline(in, line))
    throw std::runtime_error("empty fixture: " + path);
  if (line.back() == '\r')
    line.pop_back();
  if (line != kHeader)
    throw std::runtime_error("unsupported fixture schema '" + line +
                             "' (expected '" + kHeader + "'): " + path);
  Fixture fx;
  bool haveWidths = false, haveDirections = false;
  bool haveForce = false, haveKernelForce = false, haveSystem = false;
  bool havePhysConst = false;
  bool haveAlphaWidths = false, haveAlphaDirections = false;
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
      fx.channel = trim(line.substr(line.find("channel") + 7));
    } else if (key == "force") {
      fx.force = readForce(t);
      haveForce = true;
    } else if (key == "kernel_force") {
      fx.kernelForce = readForce(t);
      haveKernelForce = true;
    } else if (key == "overlap_tolerance") {
      fx.overlapTolerance = toDouble(t.at(1));
    } else if (key == "cutoff") {
      throw std::runtime_error(
          "`cutoff` was renamed `overlap_tolerance` in fixture schema v3 "
          "('cutoff' is reserved for physics cutoffs); regenerate with "
          "legacy/scripts/export_basis.py: " +
          path);
    } else if (key == "diagonal_floor") {
      fx.diagonalFloor = toDouble(t.at(1));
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
      if (t.size() != 4 && t.size() != 5)
        throw std::runtime_error(
            "term line needs bodyRank kappa strength [order]: " + path);
      ForceTerm term;
      term.bodyRank = toInt(t[1]);
      term.kappa = toDouble(t[2]);
      term.strengthMev = toDouble(t[3]);
      term.order = t.size() == 5 ? toInt(t[4]) : 1;
      validateForceTerm(term);
      fx.terms.push_back(term);
    } else if (key == "basis_hash") {
      fx.basisHash = t.at(1);
    } else if (key == "checks") {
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
    } else if (key == "alpha_shapes") {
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
  if (!havePhysConst)
    throw std::runtime_error("missing physconst line (schema v3): " + path);
  if (!haveSystem || !haveForce || !haveKernelForce || fx.particles < 2 ||
      fx.shapes < 1 || !haveWidths || !haveDirections)
    throw std::runtime_error("incomplete fixture: " + path);
  if (fx.hasAlphaBasis && (!haveAlphaWidths || !haveAlphaDirections))
    throw std::runtime_error("incomplete alpha basis: " + path);
  fx.kernelForce.terms = fx.terms;
  fx.force.terms = fx.terms;
  return fx;
}

} // namespace gausscode
