// CG-v2 O51: coefficient-level retained-state export.
#include "cgv2/StateExport.h"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <set>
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
  const bool combinedBlocks = !exported.basisBlocks.empty();
  if (!combinedBlocks) {
    require(exported.combinedBasisConvention.empty(),
            "combinedBasisConvention requires basisBlocks");
    require(map.inputShapes >= basis.shapes &&
                map.inputShapes % basis.shapes == 0,
            "map inputShapes is not compatible with basis shapes");
  } else {
    require(context.particles == 5 || context.particles == 6,
            "basisBlocks are only supported for A=5,6 cluster exports");
    require(tokenOk(exported.combinedBasisConvention),
            "basisBlocks require a non-empty combinedBasisConvention token");
    std::set<std::string> labels;
    long long total = 0;
    for (size_t i = 0; i < exported.basisBlocks.size(); ++i) {
      const BasisBlock &block = exported.basisBlocks[i];
      require(tokenOk(block.label),
              "basis block label must be a non-empty single token");
      require(labels.insert(block.label).second,
              "duplicate basis block label '" + block.label + "'");
      require(block.components >= 1, "basis block components must be positive");
      const bool alphaCore = block.label == "alpha-core";
      if (alphaCore)
        require(block.basis.particles == 4 && block.basis.dim == 3,
                "alpha-core block requires particles 4 and dim 3");
      else
        require(block.basis.particles == context.particles &&
                    block.basis.dim == context.particles - 1,
                "basis block particles/dim do not match the context");
      require(block.basis.shapes >= 1, "basis block shapes must be positive");
      require((int)block.basis.widths.size() ==
                  block.basis.shapes * block.basis.dim * block.basis.dim,
              "basis block widths size does not match shapes*dim*dim");
      require((int)block.basis.directions.size() ==
                  block.basis.shapes * block.basis.dim,
              "basis block directions size does not match shapes*dim");
      require(finiteVector(block.basis.widths) &&
                  finiteVector(block.basis.directions),
              "basis block arrays contain non-finite values");
      if (i == 0) {
        const gausscode::Basis &b = block.basis;
        require(b.particles == basis.particles && b.dim == basis.dim &&
                    b.shapes == basis.shapes && b.widths == basis.widths &&
                    b.directions == basis.directions,
                "first basis block must match the primary basis");
      }
      total += (long long)block.basis.shapes * block.components;
    }
    require(total == (long long)map.inputShapes,
            "basis block dimensions do not sum to map inputShapes");
  }
  require(exported.psi1Dimension >= 0, "psi1Dimension must be nonnegative");
  require(std::isfinite(exported.psi1Scale) && exported.psi1Scale >= 0.0,
          "psi1Scale must be finite and nonnegative");
  if (exported.psi1Dimension == 0) {
    require(exported.psi1Scale == 0.0, "psi1Scale requires psi1Dimension > 0");
    require(exported.psi1Direction.empty(),
            "psi1Direction requires psi1Dimension > 0");
  } else {
    require((int)exported.psi1Direction.size() == exported.psi1Dimension,
            "psi1Direction size does not match psi1Dimension");
    require(exported.psi1Dimension == map.rank,
            "psi1Dimension must equal the exported map rank");
    require(finiteVector(exported.psi1Direction),
            "psi1Direction contains non-finite values");
    double psiNorm2 = 0.0;
    for (double value : exported.psi1Direction)
      psiNorm2 += value * value;
    if (exported.psi1Scale == 0.0)
      require(psiNorm2 == 0.0, "zero psi1Scale requires a zero psi1Direction");
    else
      require(std::fabs(psiNorm2 - 1.0) <= 1e-8,
              "psi1Direction is not normalized");
  }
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
  const bool v3 = !exported.basisBlocks.empty() || exported.psi1Dimension > 0;
  std::ostringstream os;
  os << (v3 ? "gausscode-cgv2-state v3\n" : "gausscode-cgv2-state v2\n");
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
  if (v3) {
    os << "psi1_dimension " << exported.psi1Dimension << '\n';
    os << "psi1_scale " << gausscode::formatDouble(exported.psi1Scale) << '\n';
    appendVector(os, "psi1_direction", exported.psi1Direction);
    os << "combinedBasisConvention "
       << (exported.combinedBasisConvention.empty()
               ? "-"
               : exported.combinedBasisConvention)
       << '\n';
    os << "basis_block_count " << exported.basisBlocks.size() << '\n';
    for (const BasisBlock &block : exported.basisBlocks) {
      os << "basis_block " << block.label << ' ' << block.basis.particles << ' '
         << block.basis.dim << ' ' << block.basis.shapes << ' '
         << block.components << '\n';
      os << "basis_block_widths " << block.label << ' '
         << block.basis.widths.size();
      for (double value : block.basis.widths)
        os << ' ' << gausscode::formatDouble(value);
      os << '\n';
      os << "basis_block_directions " << block.label << ' '
         << block.basis.directions.size();
      for (double value : block.basis.directions)
        os << ' ' << gausscode::formatDouble(value);
      os << '\n';
    }
  }
  return os.str();
}

StateExport
perturbativeReferenceExport(const gausscode::PerturbativeSystem &system,
                            const gausscode::PerturbativeLevel *level,
                            int orbitalL) {
  if (system.referenceBlock != 0)
    throw std::invalid_argument(
        "cgv2 state export: coupled multi-block perturbative reference export "
        "(Stage B) is not supported");
  if (orbitalL < 0)
    throw std::invalid_argument(
        "cgv2 state export: orbitalL must be nonnegative");
  const gausscode::ExplicitSectorStates &ref = system.referenceStates;
  if (ref.rank < 1 || ref.vectors.empty() ||
      (int)ref.vectors[0].size() != ref.rank)
    throw std::invalid_argument(
        "cgv2 state export: perturbative system has no reference eigenstate");
  const int rank = ref.rank;
  gausscode::RetainedState st;
  st.map = ref.map;
  if (st.map.basisHash == 0)
    throw std::invalid_argument(
        "cgv2 state export: perturbative reference map has no basisHash");
  st.z = ref.vectors[0];
  st.c.assign((size_t)st.map.inputShapes, 0.0);
  for (int a = 0; a < st.map.inputShapes; ++a) {
    double sum = 0.0;
    for (int r = 0; r < rank; ++r)
      sum += st.map.C[(size_t)a * rank + r] * st.z[(size_t)r];
    st.c[(size_t)a] = sum;
  }
  const double e0 = ref.values.empty() ? 0.0 : ref.values[0];
  const std::vector<double> &h = ref.h0;
  if ((int)h.size() != rank * rank)
    throw std::invalid_argument(
        "cgv2 state export: perturbative reference H0 size mismatch");
  double res2 = 0.0;
  for (int i = 0; i < rank; ++i) {
    double sum = 0.0;
    for (int j = 0; j < rank; ++j)
      sum += h[(size_t)i * rank + j] * st.z[(size_t)j];
    sum -= e0 * st.z[(size_t)i];
    res2 += sum * sum;
  }
  st.energyMev = e0;
  st.h0Mev = system.h0Mev;
  st.index = 0;
  st.residual = std::sqrt(res2);
  st.retainedResidual = st.residual;
  st.discardedResidual = 0.0;
  static const char *names[] = {"",      "",        "deuteron", "triton",
                                "alpha", "n-alpha", "a6"};
  st.system = system.particles >= 2 && system.particles <= 6
                  ? names[system.particles]
                  : std::string("system");
  st.channel = "reference";
  StateExport out;
  out.state = st;
  out.context.particles = system.particles;
  out.context.orbitalL = orbitalL;
  out.context.twoMT = system.twoMT;
  out.twoS = system.twoS;
  out.twoT = system.twoT;
  out.twoJ = system.twoS;
  out.parity = (orbitalL & 1) ? -1 : 1;
  out.permutationConvention = "perturbative-reference";
  out.spinIsospinConvention = "spin-local";
  if (level) {
    const std::vector<double> &psi1 = level->pt.psi1;
    if ((int)psi1.size() != system.space.dim)
      throw std::invalid_argument(
          "cgv2 state export: psi1 dimension does not match the retained "
          "space dimension");
    // Only the reference-block slice of psi1 acts on the exported
    // reference map (`referenceBlock == 0`, so block 0 at offset 0 with
    // dimension rank). Components in other retained blocks (L=2 response
    // channels) have no exported map and are omitted, so psi1Dimension
    // equals the exported map rank.
    if (system.space.blockCount > 1) {
      if ((int)system.space.offsets.size() != system.space.blockCount + 1 ||
          system.space.offsets[0] != 0 || system.space.offsets[1] != rank)
        throw std::invalid_argument(
            "cgv2 state export: reference block is not block 0");
    } else if (system.space.dim != rank) {
      throw std::invalid_argument(
          "cgv2 state export: reference space dimension mismatch");
    }
    out.psi1Dimension = rank;
    double norm2 = 0.0;
    for (int i = 0; i < rank; ++i)
      norm2 += psi1[(size_t)i] * psi1[(size_t)i];
    out.psi1Scale = std::sqrt(norm2);
    out.psi1Direction.assign((size_t)rank, 0.0);
    if (out.psi1Scale > 0.0)
      for (int i = 0; i < rank; ++i)
        out.psi1Direction[(size_t)i] = psi1[(size_t)i] / out.psi1Scale;
  }
  return out;
}

namespace {

[[noreturn]] void fail(const std::string &message) {
  throw std::invalid_argument("cgv2 state export: " + message);
}

int parseIntField(const std::string &token, const std::string &key) {
  if (token.empty())
    fail("missing integer for field '" + key + "'");
  char *end = nullptr;
  errno = 0;
  const long value = std::strtol(token.c_str(), &end, 10);
  if (errno != 0 || end != token.c_str() + token.size() || value < INT_MIN ||
      value > INT_MAX)
    fail("invalid integer in field '" + key + "': '" + token + "'");
  return (int)value;
}

double parseDoubleField(const std::string &token, const std::string &key) {
  if (token.empty())
    fail("missing number for field '" + key + "'");
  char *end = nullptr;
  errno = 0;
  const double value = std::strtod(token.c_str(), &end);
  if (end != token.c_str() + token.size() || end == token.c_str())
    fail("invalid number in field '" + key + "': '" + token + "'");
  return value;
}

std::uint64_t parseHashField(const std::string &token, const std::string &key) {
  if (token.empty() || token[0] == '-' || token[0] == '+')
    fail("invalid hash in field '" + key + "': '" + token + "'");
  char *end = nullptr;
  errno = 0;
  const unsigned long long value = std::strtoull(token.c_str(), &end, 10);
  if (errno != 0 || end != token.c_str() + token.size() || end == token.c_str())
    fail("invalid hash in field '" + key + "': '" + token + "'");
  return (std::uint64_t)value;
}

std::vector<std::string> splitTokens(const std::string &rest) {
  std::istringstream in(rest);
  std::vector<std::string> out;
  std::string token;
  while (in >> token)
    out.push_back(token);
  return out;
}

} // namespace

StateExport parseStateExportText(const std::string &text) {
  std::istringstream stream(text);
  std::string line;
  if (!std::getline(stream, line))
    fail("empty state file");
  if (!line.empty() && line.back() == '\r')
    line.pop_back();
  int version = 0;
  if (line == "gausscode-cgv2-state v2")
    version = 2;
  else if (line == "gausscode-cgv2-state v3")
    version = 3;
  else
    fail("unsupported state file header: '" + line + "'");
  StateExport out;
  std::set<std::string> seen;
  int mapRows = -1;
  int mapCols = -1;
  int expectedBlocks = -1;
  std::vector<bool> blockWidthsDone;
  std::vector<bool> blockDirectionsDone;
  std::uint64_t fileFingerprint = 0;
  auto scalar = [&](const std::string &key, const std::string &rest) {
    const auto tokens = splitTokens(rest);
    if (tokens.size() != 1)
      fail("field '" + key + "' expects one value");
    return tokens[0];
  };
  auto parseDoubles = [&](const std::string &key, const std::string &rest) {
    const auto tokens = splitTokens(rest);
    if (tokens.empty())
      fail("field '" + key + "' is empty");
    const int n = parseIntField(tokens[0], key);
    if (n < 0 || (int)tokens.size() != n + 1)
      fail("field '" + key + "' expects " + std::to_string(n) + " values");
    std::vector<double> values;
    values.reserve((size_t)n);
    for (int i = 0; i < n; ++i)
      values.push_back(parseDoubleField(tokens[(size_t)i + 1], key));
    return values;
  };
  auto parseInts = [&](const std::string &key, const std::string &rest) {
    const auto tokens = splitTokens(rest);
    if (tokens.empty())
      fail("field '" + key + "' is empty");
    const int n = parseIntField(tokens[0], key);
    if (n < 0 || (int)tokens.size() != n + 1)
      fail("field '" + key + "' expects " + std::to_string(n) + " values");
    std::vector<int> values;
    values.reserve((size_t)n);
    for (int i = 0; i < n; ++i)
      values.push_back(parseIntField(tokens[(size_t)i + 1], key));
    return values;
  };
  auto parseMatrix = [&](const std::string &key, const std::string &rest) {
    const auto tokens = splitTokens(rest);
    if (tokens.size() < 2)
      fail("field '" + key + "' expects rows cols and values");
    const int rows = parseIntField(tokens[0], key);
    const int cols = parseIntField(tokens[1], key);
    if (rows < 0 || cols < 0 ||
        (long long)rows * cols != (long long)tokens.size() - 2)
      fail("field '" + key + "' value count does not match its dimensions");
    std::vector<double> values;
    values.reserve((size_t)rows * (size_t)cols);
    for (size_t i = 2; i < tokens.size(); ++i)
      values.push_back(parseDoubleField(tokens[i], key));
    mapRows = rows;
    mapCols = cols;
    return values;
  };

  while (std::getline(stream, line)) {
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    if (line.empty())
      fail("empty line in state file");
    const size_t space = line.find(' ');
    const std::string key = line.substr(0, space);
    const std::string rest =
        space == std::string::npos ? std::string() : line.substr(space + 1);
    const bool blockLine = key == "basis_block" ||
                           key == "basis_block_widths" ||
                           key == "basis_block_directions";
    if (!blockLine && !seen.insert(key).second)
      fail("duplicate field '" + key + "'");
    if (blockLine)
      seen.insert(key);
    auto single = [&]() { return scalar(key, rest); };
    if (version < 3 &&
        (key == "psi1_dimension" || key == "psi1_scale" ||
         key == "psi1_direction" || key == "combinedBasisConvention" ||
         key == "basis_block_count" || key == "basis_block" ||
         key == "basis_block_widths" || key == "basis_block_directions"))
      fail("unknown field '" + key + "'");
    if (key == "particles")
      out.context.particles = parseIntField(single(), key);
    else if (key == "orbitalL")
      out.context.orbitalL = parseIntField(single(), key);
    else if (key == "clusterChannel") {
      const std::string value = single();
      if (value == "-")
        out.context.clusterChannel.clear();
      else
        out.context.clusterChannel = value;
    } else if (key == "twoMT") {
      const std::string value = single();
      if (value == "-")
        out.context.twoMT.reset();
      else
        out.context.twoMT = parseIntField(value, key);
    } else if (key == "clusterComponent") {
      const std::string value = single();
      if (value == "-")
        out.context.clusterComponent.reset();
      else
        out.context.clusterComponent = parseIntField(value, key);
    } else if (key == "permutationConvention")
      out.permutationConvention = single();
    else if (key == "spinIsospinConvention")
      out.spinIsospinConvention = single();
    else if (key == "clusterConvention") {
      const std::string value = single();
      out.clusterConvention = value == "-" ? std::string() : value;
    } else if (key == "twoS")
      out.twoS = parseIntField(single(), key);
    else if (key == "twoT")
      out.twoT = parseIntField(single(), key);
    else if (key == "twoJ")
      out.twoJ = parseIntField(single(), key);
    else if (key == "parity")
      out.parity = parseIntField(single(), key);
    else if (key == "system") {
      if (rest.empty())
        fail("field 'system' must not be empty");
      out.state.system = rest;
    } else if (key == "channel") {
      if (rest.empty())
        fail("field 'channel' must not be empty");
      out.state.channel = rest;
    } else if (key == "h0_mev")
      out.state.h0Mev = parseDoubleField(single(), key);
    else if (key == "index")
      out.state.index = parseIntField(single(), key);
    else if (key == "energy_mev")
      out.state.energyMev = parseDoubleField(single(), key);
    else if (key == "residual")
      out.state.residual = parseDoubleField(single(), key);
    else if (key == "retained_residual")
      out.state.retainedResidual = parseDoubleField(single(), key);
    else if (key == "discarded_residual")
      out.state.discardedResidual = parseDoubleField(single(), key);
    else if (key == "map_input_shapes")
      out.state.map.inputShapes = parseIntField(single(), key);
    else if (key == "map_selected")
      out.state.map.selected = parseIntField(single(), key);
    else if (key == "map_rank")
      out.state.map.rank = parseIntField(single(), key);
    else if (key == "map_overlap_tolerance")
      out.state.map.overlapTolerance = parseDoubleField(single(), key);
    else if (key == "map_diagonal_floor")
      out.state.map.diagonalFloor = parseDoubleField(single(), key);
    else if (key == "map_basis_hash")
      out.state.map.basisHash = parseHashField(single(), key);
    else if (key == "basis_fingerprint")
      fileFingerprint = parseHashField(single(), key);
    else if (key == "map_ids")
      out.state.map.ids = parseInts(key, rest);
    else if (key == "map_scale")
      out.state.map.scale = parseDoubles(key, rest);
    else if (key == "map_spectrum")
      out.state.map.spectrum = parseDoubles(key, rest);
    else if (key == "map_C")
      out.state.map.C = parseMatrix(key, rest);
    else if (key == "basis_particles")
      out.basis.particles = parseIntField(single(), key);
    else if (key == "basis_dim")
      out.basis.dim = parseIntField(single(), key);
    else if (key == "basis_shapes")
      out.basis.shapes = parseIntField(single(), key);
    else if (key == "basis_widths")
      out.basis.widths = parseDoubles(key, rest);
    else if (key == "basis_directions")
      out.basis.directions = parseDoubles(key, rest);
    else if (key == "state_z")
      out.state.z = parseDoubles(key, rest);
    else if (key == "state_c")
      out.state.c = parseDoubles(key, rest);
    else if (key == "psi1_dimension")
      out.psi1Dimension = parseIntField(single(), key);
    else if (key == "psi1_scale")
      out.psi1Scale = parseDoubleField(single(), key);
    else if (key == "psi1_direction")
      out.psi1Direction = parseDoubles(key, rest);
    else if (key == "combinedBasisConvention") {
      const std::string value = single();
      out.combinedBasisConvention = value == "-" ? std::string() : value;
    } else if (key == "basis_block_count")
      expectedBlocks = parseIntField(single(), key);
    else if (key == "basis_block") {
      const auto tokens = splitTokens(rest);
      if (tokens.size() != 5)
        fail("field 'basis_block' expects label particles dim shapes "
             "components");
      BasisBlock block;
      block.label = tokens[0];
      block.basis.particles = parseIntField(tokens[1], key);
      block.basis.dim = parseIntField(tokens[2], key);
      block.basis.shapes = parseIntField(tokens[3], key);
      block.components = parseIntField(tokens[4], key);
      out.basisBlocks.push_back(std::move(block));
      blockWidthsDone.push_back(false);
      blockDirectionsDone.push_back(false);
    } else if (key == "basis_block_widths" || key == "basis_block_directions") {
      const auto tokens = splitTokens(rest);
      if (tokens.size() < 2)
        fail("field '" + key + "' expects a label and count");
      if (out.basisBlocks.empty() || out.basisBlocks.back().label != tokens[0])
        fail("field '" + key +
             "' label does not match the preceding "
             "basis_block");
      const int n = parseIntField(tokens[1], key);
      if (n < 0 || (int)tokens.size() != n + 2)
        fail("field '" + key + "' expects " + std::to_string(n) + " values");
      std::vector<double> values;
      values.reserve((size_t)n);
      for (int i = 0; i < n; ++i)
        values.push_back(parseDoubleField(tokens[(size_t)i + 2], key));
      if (key == "basis_block_widths") {
        if (blockWidthsDone.back())
          fail("duplicate basis_block_widths for block '" + tokens[0] + "'");
        blockWidthsDone.back() = true;
        out.basisBlocks.back().basis.widths = std::move(values);
      } else {
        if (blockDirectionsDone.back())
          fail("duplicate basis_block_directions for block '" + tokens[0] +
               "'");
        blockDirectionsDone.back() = true;
        out.basisBlocks.back().basis.directions = std::move(values);
      }
    } else
      fail("unknown field '" + key + "'");
  }
  static const char *required[] = {"particles",
                                   "orbitalL",
                                   "clusterChannel",
                                   "twoMT",
                                   "clusterComponent",
                                   "permutationConvention",
                                   "spinIsospinConvention",
                                   "clusterConvention",
                                   "twoS",
                                   "twoT",
                                   "twoJ",
                                   "parity",
                                   "system",
                                   "channel",
                                   "h0_mev",
                                   "index",
                                   "energy_mev",
                                   "residual",
                                   "retained_residual",
                                   "discarded_residual",
                                   "map_input_shapes",
                                   "map_selected",
                                   "map_rank",
                                   "map_overlap_tolerance",
                                   "map_diagonal_floor",
                                   "map_basis_hash",
                                   "basis_fingerprint",
                                   "map_ids",
                                   "map_scale",
                                   "map_spectrum",
                                   "map_C",
                                   "basis_particles",
                                   "basis_dim",
                                   "basis_shapes",
                                   "basis_widths",
                                   "basis_directions",
                                   "state_z",
                                   "state_c"};
  for (const char *name : required)
    if (!seen.count(name))
      fail(std::string("missing field '") + name + "'");
  if (version == 3) {
    static const char *requiredV3[] = {
        "psi1_dimension", "psi1_scale", "psi1_direction",
        "combinedBasisConvention", "basis_block_count"};
    for (const char *name : requiredV3)
      if (!seen.count(name))
        fail(std::string("missing field '") + name + "'");
    if (expectedBlocks != (int)out.basisBlocks.size())
      fail("basis_block_count does not match the number of basis_block "
           "records");
  }
  validateStateExport(out);
  if (mapRows != out.state.map.inputShapes || mapCols != out.state.map.rank)
    fail("map_C dimensions do not match map_input_shapes/map_rank");
  if (fileFingerprint != gausscode::basisFingerprint(out.basis))
    fail("basis_fingerprint does not match the basis");
  return out;
}

StateExport readStateFile(const std::string &path) {
  std::ifstream in(path, std::ios::binary);
  if (!in)
    throw std::runtime_error("cgv2 readStateFile: cannot read '" + path + "'");
  std::ostringstream buffer;
  buffer << in.rdbuf();
  if (in.bad())
    throw std::runtime_error("cgv2 readStateFile: read failed for '" + path +
                             "'");
  return parseStateExportText(buffer.str());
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
