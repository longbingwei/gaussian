#include "gausscode/Fixture.h"

#include <fstream>
#include <sstream>
#include <stdexcept>

namespace gausscode {

namespace {

std::vector<std::string> tokens(const std::string &line) {
  std::istringstream in(line);
  std::vector<std::string> out;
  std::string t;
  while (in >> t)
    out.push_back(t);
  return out;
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
  Fixture fx;
  std::string line;
  bool haveWidths = false, haveDirections = false;
  auto next = [&](const std::string &what) {
    if (!std::getline(in, line))
      throw std::runtime_error("unexpected end of fixture (" + what +
                               "): " + path);
  };
  while (std::getline(in, line)) {
    const auto t = tokens(line);
    if (t.empty() || t[0][0] == '#')
      continue;
    const std::string &key = t[0];
    if (key == "A") {
      fx.particles = toInt(t.at(1));
      fx.dim = fx.particles - 1;
    } else if (key == "channel") {
      fx.channel = t.at(1);
    } else if (key == "force") {
      fx.force = readForce(t);
    } else if (key == "kernel_force") {
      fx.kernelForce = readForce(t);
    } else if (key == "cutoff") {
      fx.cutoff = toDouble(t.at(1));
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
    } else if (key == "expected") {
      const int count = toInt(t.at(1));
      fx.expected.clear();
      for (int r = 0; r < count; ++r) {
        next("expected row");
        const auto e = tokens(line);
        if (e.size() != 8)
          throw std::runtime_error("expected row needs 8 fields: " + path);
        ExpectedRow row;
        row.h0Mev = toDouble(e[0]);
        row.index = toInt(e[1]);
        row.rank = toInt(e[2]);
        row.shapes = toInt(e[3]);
        row.energyMev = toDouble(e[4]);
        row.matterRadiusFm = toDouble(e[5]);
        row.pointProtonRadiusFm = toDouble(e[6]);
        row.chargeRadiusFm = toDouble(e[7]);
        fx.expected.push_back(row);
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
    } else {
      throw std::runtime_error("unknown fixture key '" + key + "': " + path);
    }
  }
  if (fx.particles < 2 || fx.shapes < 1 || !haveWidths || !haveDirections)
    throw std::runtime_error("incomplete fixture: " + path);
  return fx;
}

} // namespace gausscode
