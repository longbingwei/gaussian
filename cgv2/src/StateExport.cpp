// CG-v2 O51: coefficient-level retained-state export.
#include "cgv2/StateExport.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Csv.h"
#include "gausscode/Hash.h"

namespace cgv2 {
namespace {

void require(bool condition, const std::string &message) {
  if (!condition)
    throw std::invalid_argument("cgv2 state export: " + message);
}

bool finiteVector(const std::vector<double> &values) {
  for (double value : values)
    if (!std::isfinite(value))
      return false;
  return true;
}

bool tokenOk(const std::string &value) {
  if (value.empty())
    return false;
  for (unsigned char c : value)
    if (std::isspace(c) || c == '=' || c == ';')
      return false;
  return true;
}

void appendIntVector(std::ostringstream &os, const std::string &name,
                     const std::vector<int> &values) {
  os << name << ' ' << values.size();
  for (int value : values)
    os << ' ' << value;
  os << '\n';
}

void appendVector(std::ostringstream &os, const std::string &name,
                  const std::vector<double> &values) {
  os << name << ' ' << values.size();
  for (double value : values)
    os << ' ' << gausscode::formatDouble(value);
  os << '\n';
}

void appendMatrix(std::ostringstream &os, const std::string &name, int rows,
                  int cols, const std::vector<double> &values) {
  os << name << ' ' << rows << ' ' << cols;
  for (double value : values)
    os << ' ' << gausscode::formatDouble(value);
  os << '\n';
}

std::string recordToken(const std::string &value) {
  bool quote = value.empty();
  for (unsigned char c : value)
    if (std::isspace(c) || c == '"' || c == '\\')
      quote = true;
  if (!quote)
    return value;
  std::string out = "\"";
  for (char c : value) {
    if (c == '"' || c == '\\')
      out += '\\';
    if (c == '\n') {
      out += "\\n";
      continue;
    }
    if (c == '\r') {
      out += "\\r";
      continue;
    }
    if (c == '\t') {
      out += "\\t";
      continue;
    }
    out += c;
  }
  out += '"';
  return out;
}

} // namespace

void validateStateExport(const StateExport &exported) {
  const QuantumContext &context = exported.context;
  const gausscode::Basis &basis = exported.basis;
  const gausscode::RetainedState &state = exported.state;
  const gausscode::MetricMap &map = state.map;

  require(context.particles >= 2 && context.particles <= 6,
          "particles must be A=2..6");
  require(basis.particles == context.particles,
          "basis particles do not match context particles");
  require(basis.dim == context.particles - 1,
          "basis dim does not match particles");
  require(basis.shapes >= 1, "basis shapes must be positive");
  require((int)basis.widths.size() == basis.shapes * basis.dim * basis.dim,
          "basis widths size does not match shapes*dim*dim");
  // Export enforces the full Basis invariant (directions present even for
  // L=0); callers exporting L=0 cluster states must retain the fixture
  // direction block.
  require((int)basis.directions.size() == basis.shapes * basis.dim,
          "basis directions size does not match shapes*dim");
  require(finiteVector(basis.widths) && finiteVector(basis.directions),
          "basis arrays contain non-finite values");

  require(context.orbitalL >= 0 && context.orbitalL <= 2,
          "orbitalL must be 0, 1 or 2");
  require(exported.twoS >= 0 && exported.twoT >= 0 && exported.twoJ >= 0,
          "spin/isospin/angular-momentum labels must be nonnegative");
  require(exported.parity == 1 || exported.parity == -1,
          "parity must be +1 or -1");
  const int twoL = 2 * context.orbitalL;
  require(std::abs(exported.twoS - twoL) <= exported.twoJ &&
              exported.twoJ <= exported.twoS + twoL,
          "twoJ violates the S-L triangle");
  require(exported.parity == ((context.orbitalL & 1) ? -1 : 1),
          "parity does not match orbitalL");
  require(tokenOk(exported.permutationConvention),
          "permutationConvention must be a non-empty single token");
  require(tokenOk(exported.spinIsospinConvention),
          "spinIsospinConvention must be a non-empty single token");

  if (context.particles == 5 || context.particles == 6) {
    require(context.clusterComponent.has_value(),
            "A=5,6 requires an explicit clusterComponent");
    const int nint = context.particles == 5 ? 4 : 6;
    require(*context.clusterComponent >= 0 && *context.clusterComponent < nint,
            "invalid clusterComponent for A=5,6");
    require(tokenOk(exported.clusterConvention),
            "A=5,6 requires a non-empty clusterConvention token");
  } else {
    require(!context.clusterComponent.has_value(),
            "clusterComponent is only valid for A=5,6");
    require(exported.clusterConvention.empty() ||
                tokenOk(exported.clusterConvention),
            "clusterConvention must be empty or a single token");
  }

  if (context.twoMT) {
    require(context.particles == 3 || context.particles == 4,
            "twoMT is only valid for A=3,4");
    require(std::abs(*context.twoMT) <= exported.twoT &&
                ((exported.twoT - *context.twoMT) % 2) == 0,
            "invalid twoMT magnetic quantum number");
  }

  require(map.inputShapes >= 1, "map inputShapes must be positive");
  require(map.rank >= 1, "map rank must be positive");
  require(map.selected >= map.rank, "map selected must be at least rank");
  require(map.selected <= map.inputShapes, "map selected exceeds inputShapes");
  require((int)map.ids.size() == map.selected, "map ids size mismatch");
  require((int)map.scale.size() == map.selected, "map scale size mismatch");
  require((int)map.spectrum.size() == map.selected,
          "map spectrum size mismatch");
  require((int)map.C.size() == map.inputShapes * map.rank,
          "map C size does not match inputShapes*rank");
  require(map.inputShapes >= basis.shapes &&
              map.inputShapes % basis.shapes == 0,
          "map inputShapes is not compatible with basis shapes");
  require(finiteVector(map.scale) && finiteVector(map.spectrum) &&
              finiteVector(map.C),
          "map arrays contain non-finite values");
  for (double value : map.scale)
    require(value > 0.0, "map scale entries must be positive");
  for (size_t i = 0; i < map.spectrum.size(); ++i) {
    require(map.spectrum[i] > 0.0, "map spectrum eigenvalues must be positive");
    if (i > 0)
      require(map.spectrum[i] >= map.spectrum[i - 1],
              "map spectrum must be ascending");
  }
  require(std::isfinite(map.overlapTolerance) && map.overlapTolerance > 0.0 &&
              map.overlapTolerance < 1.0,
          "map overlapTolerance must be in (0,1)");
  require(std::isfinite(map.diagonalFloor) && map.diagonalFloor >= 0.0,
          "map diagonalFloor must be nonnegative");
  std::vector<bool> seen((size_t)map.inputShapes, false);
  for (int id : map.ids) {
    require(id >= 0 && id < map.inputShapes, "map id is out of range");
    require(!seen[(size_t)id], "map ids contain a duplicate");
    seen[(size_t)id] = true;
  }

  auto singleLine = [](const std::string &value) {
    return !value.empty() && value.find_first_of("\r\n") == std::string::npos;
  };
  require(singleLine(state.system),
          "state system must be a non-empty single line");
  require(singleLine(state.channel),
          "state channel must be a non-empty single line");
  require(state.index >= 0, "state index must be nonnegative");
  require((int)state.z.size() == map.rank,
          "state z size does not match map rank");
  require((int)state.c.size() == map.inputShapes,
          "state c size does not match map inputShapes");
  require(finiteVector(state.z) && finiteVector(state.c),
          "state coefficients contain non-finite values");
  double zNorm2 = 0.0;
  for (double value : state.z)
    zNorm2 += value * value;
  require(std::fabs(zNorm2 - 1.0) <= 1e-8, "state z is not normalized");
  for (int a = 0; a < map.inputShapes; ++a) {
    double cz = 0.0;
    for (int k = 0; k < map.rank; ++k)
      cz += map.C[(size_t)a * map.rank + k] * state.z[(size_t)k];
    const double tol =
        1e-9 *
        std::max(1.0, std::max(std::fabs(cz), std::fabs(state.c[(size_t)a])));
    require(std::fabs(cz - state.c[(size_t)a]) <= tol,
            "state c does not match map C times state z");
  }
  require(std::isfinite(state.h0Mev) && std::isfinite(state.energyMev) &&
              std::isfinite(state.residual) &&
              std::isfinite(state.retainedResidual) &&
              std::isfinite(state.discardedResidual),
          "state diagnostics must be finite");
  require(state.residual >= 0.0 && state.retainedResidual >= 0.0 &&
              state.discardedResidual >= 0.0,
          "state residuals must be nonnegative");
  const std::uint64_t fingerprint = gausscode::basisFingerprint(basis);
  require(map.basisHash != 0, "map basisHash must be nonzero");
  require(map.basisHash == fingerprint,
          "map basisHash does not match the basis fingerprint");
}

std::string stateExportText(const StateExport &exported) {
  validateStateExport(exported);
  const gausscode::RetainedState &state = exported.state;
  const gausscode::MetricMap &map = state.map;
  std::ostringstream os;
  os << "gausscode-cgv2-state v2\n";
  os << "particles " << exported.context.particles << '\n';
  os << "orbitalL " << exported.context.orbitalL << '\n';
  os << "clusterChannel "
     << (exported.context.clusterChannel.empty()
             ? "-"
             : exported.context.clusterChannel)
     << '\n';
  os << "twoMT "
     << (exported.context.twoMT ? std::to_string(*exported.context.twoMT)
                                : std::string("-"))
     << '\n';
  os << "clusterComponent "
     << (exported.context.clusterComponent
             ? std::to_string(*exported.context.clusterComponent)
             : std::string("-"))
     << '\n';
  os << "permutationConvention " << exported.permutationConvention << '\n';
  os << "spinIsospinConvention " << exported.spinIsospinConvention << '\n';
  os << "clusterConvention "
     << (exported.clusterConvention.empty() ? "-" : exported.clusterConvention)
     << '\n';
  os << "twoS " << exported.twoS << '\n';
  os << "twoT " << exported.twoT << '\n';
  os << "twoJ " << exported.twoJ << '\n';
  os << "parity " << exported.parity << '\n';
  os << "system " << state.system << '\n';
  os << "channel " << state.channel << '\n';
  os << "h0_mev " << gausscode::formatDouble(state.h0Mev) << '\n';
  os << "index " << state.index << '\n';
  os << "energy_mev " << gausscode::formatDouble(state.energyMev) << '\n';
  os << "residual " << gausscode::formatDouble(state.residual) << '\n';
  os << "retained_residual " << gausscode::formatDouble(state.retainedResidual)
     << '\n';
  os << "discarded_residual "
     << gausscode::formatDouble(state.discardedResidual) << '\n';
  os << "map_input_shapes " << map.inputShapes << '\n';
  os << "map_selected " << map.selected << '\n';
  os << "map_rank " << map.rank << '\n';
  os << "map_overlap_tolerance "
     << gausscode::formatDouble(map.overlapTolerance) << '\n';
  os << "map_diagonal_floor " << gausscode::formatDouble(map.diagonalFloor)
     << '\n';
  os << "map_basis_hash " << map.basisHash << '\n';
  os << "basis_fingerprint " << gausscode::basisFingerprint(exported.basis)
     << '\n';
  appendIntVector(os, "map_ids", map.ids);
  appendVector(os, "map_scale", map.scale);
  appendVector(os, "map_spectrum", map.spectrum);
  appendMatrix(os, "map_C", map.inputShapes, map.rank, map.C);
  os << "basis_particles " << exported.basis.particles << '\n';
  os << "basis_dim " << exported.basis.dim << '\n';
  os << "basis_shapes " << exported.basis.shapes << '\n';
  appendVector(os, "basis_widths", exported.basis.widths);
  appendVector(os, "basis_directions", exported.basis.directions);
  appendVector(os, "state_z", state.z);
  appendVector(os, "state_c", state.c);
  return os.str();
}

StateExportFile writeStateFile(const std::string &path,
                               const StateExport &state) {
  const std::string text = stateExportText(state);
  std::ofstream out(path, std::ios::binary);
  if (!out)
    throw std::runtime_error("cgv2 writeStateFile: cannot write '" + path +
                             "'");
  out << text;
  out.flush();
  if (!out)
    throw std::runtime_error("cgv2 writeStateFile: write failed for '" + path +
                             "'");
  out.close();
  if (out.fail())
    throw std::runtime_error("cgv2 writeStateFile: close failed for '" + path +
                             "'");
  return StateExportFile{path, gausscode::sha256Hex(text)};
}

std::string stateExportRecord(const StateExportFile &file) {
  return "state_file=" + recordToken(file.path) +
         " state_sha256=" + file.sha256;
}

} // namespace cgv2
