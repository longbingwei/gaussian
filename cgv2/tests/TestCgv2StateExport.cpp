// CG-v2 O51: coefficient-level retained-state export tests.
#include "cgv2/StateExport.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

#include <unistd.h>

#include "gausscode/Basis.h"
#include "gausscode/Hash.h"
#include "gausscode/Interaction.h"
#include "gausscode/MetricMap.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Solver.h"

namespace fs = std::filesystem;
using namespace cgv2;
namespace gs = gausscode;

namespace {

int failures = 0;
void check(bool cond, const char *expr, int line) {
  if (!cond) {
    std::printf("FAIL %s:%d: %s\n", __FILE__, line, expr);
    ++failures;
  }
}
#define CHECK(expr) check((expr), #expr, __LINE__)

template <typename Fn> void expectThrow(const Fn &fn, const char *fragment) {
  bool threw = false;
  std::string message;
  try {
    fn();
  } catch (const std::exception &e) {
    threw = true;
    message = e.what();
  }
  check(threw, "expected exception", __LINE__);
  if (threw && message.find(fragment) == std::string::npos) {
    std::printf("FAIL %s:%d: message '%s' does not contain '%s'\n", __FILE__,
                __LINE__, message.c_str(), fragment);
    ++failures;
  }
}

} // namespace

int main() {
  const gs::PhysConst pc;
  gs::Basis basis;
  basis.particles = 2;
  basis.dim = 1;
  basis.shapes = 2;
  basis.widths = {0.6, 1.4};
  basis.directions = {0.0, 0.0};
  const gs::Interaction force =
      gs::makeInteraction("separable", 2.0, -12.0, 0.0, true, true, true);
  std::vector<gs::RetainedState> states;
  const gs::SolveResult result =
      gs::solveNucleus(2, {0.5}, force, basis, 1, 1e-8, "0", 0.0, nullptr,
                       nullptr, &states, gs::EigenOptions{}, nullptr, pc);
  CHECK(result.levels.size() == 1);
  CHECK(states.size() == 1);
  if (states.empty())
    return 1;
  CHECK(states[0].map.basisHash == gs::basisFingerprint(basis));

  StateExport exported;
  exported.state = states[0];
  exported.basis = basis;
  exported.context.particles = 2;
  exported.twoS = 2;
  exported.twoT = 0;
  exported.twoJ = 2;
  exported.parity = 1;
  exported.permutationConvention = "su4-exchange";
  exported.spinIsospinConvention = "su4";
  const std::string text = stateExportText(exported);
  CHECK(text == stateExportText(exported));
  CHECK(text.rfind("gausscode-cgv2-state v2\n", 0) == 0);
  CHECK(text.find("particles 2\n") != std::string::npos);
  CHECK(text.find("permutationConvention su4-exchange\n") != std::string::npos);
  CHECK(text.find("spinIsospinConvention su4\n") != std::string::npos);
  CHECK(text.find("clusterConvention -\n") != std::string::npos);
  CHECK(text.find("twoS 2\n") != std::string::npos);
  CHECK(text.find("twoJ 2\n") != std::string::npos);
  CHECK(text.find("map_selected ") != std::string::npos);
  CHECK(text.find("map_overlap_tolerance ") != std::string::npos);
  CHECK(text.find("map_diagonal_floor ") != std::string::npos);
  CHECK(text.find("map_ids ") != std::string::npos);
  CHECK(text.find("map_scale ") != std::string::npos);
  CHECK(text.find("map_spectrum ") != std::string::npos);
  CHECK(text.find("map_C ") != std::string::npos);
  CHECK(text.find("map_basis_hash " +
                  std::to_string(gs::basisFingerprint(basis)) + "\n") !=
        std::string::npos);
  CHECK(text.find("basis_fingerprint " +
                  std::to_string(gs::basisFingerprint(basis)) + "\n") !=
        std::string::npos);
  CHECK(text.find("basis_widths 2 0.6 1.4\n") != std::string::npos);
  CHECK(text.find("state_z ") != std::string::npos);
  CHECK(text.find("state_c ") != std::string::npos);

  const fs::path dir =
      fs::temp_directory_path() /
      ("cgv2_state_export_" + std::to_string((long long)getpid()));
  fs::create_directories(dir);
  const fs::path path = dir / "state.txt";
  const StateExportFile file = writeStateFile(path.string(), exported);
  CHECK(file.path == path.string());
  CHECK(file.sha256 == gs::sha256Hex(text));
  std::ifstream in(path, std::ios::binary);
  std::string read((std::istreambuf_iterator<char>(in)),
                   std::istreambuf_iterator<char>());
  CHECK(read == text);
  {
    const StateExport parsed = parseStateExportText(text);
    CHECK(stateExportText(parsed) == text);
    CHECK(parsed.state.map.C == exported.state.map.C);
    CHECK(parsed.state.map.ids == exported.state.map.ids);
    CHECK(parsed.basis.widths == exported.basis.widths);
    CHECK(parsed.basis.directions == exported.basis.directions);
    CHECK(parsed.context.particles == 2);
    CHECK(parsed.permutationConvention == "su4-exchange");
    const StateExport fromFile = readStateFile(path.string());
    CHECK(stateExportText(fromFile) == text);
  }
  {
    auto replaceFirst = [](std::string value, const std::string &from,
                           const std::string &to) {
      const size_t pos = value.find(from);
      if (pos != std::string::npos)
        value.replace(pos, from.size(), to);
      return value;
    };
    expectThrow(
        [&] { (void)parseStateExportText("gausscode-cgv2-state v9\n"); },
        "unsupported state file header");
    expectThrow([&] { (void)parseStateExportText(""); }, "empty state file");
    expectThrow(
        [&] { (void)parseStateExportText(replaceFirst(text, "twoJ 2\n", "")); },
        "missing field 'twoJ'");
    expectThrow(
        [&] {
          (void)parseStateExportText(
              replaceFirst(text, "twoS 2\n", "twoS 2\ntwoS 2\n"));
        },
        "duplicate field 'twoS'");
    expectThrow([&] { (void)parseStateExportText(text + "unknown_field 1\n"); },
                "unknown field 'unknown_field'");
    expectThrow(
        [&] {
          (void)parseStateExportText(
              replaceFirst(text, "index 0\n", "index x\n"));
        },
        "invalid integer in field 'index'");
    expectThrow(
        [&] {
          (void)parseStateExportText(
              replaceFirst(text, "particles 2\n", "particles 7\n"));
        },
        "particles must be A=2..6");
  }
  const std::string record = stateExportRecord(file);
  CHECK(record ==
        "state_file=" + path.string() + " state_sha256=" + file.sha256);

  const fs::path spacedPath = dir / "state file.txt";
  const StateExportFile spacedFile =
      writeStateFile(spacedPath.string(), exported);
  const std::string spacedRecord = stateExportRecord(spacedFile);
  CHECK(spacedRecord == "state_file=\"" + spacedPath.string() +
                            "\" state_sha256=" + spacedFile.sha256);

  const fs::path quotedPath = dir / "state \"file\".txt";
  const StateExportFile quotedFile =
      writeStateFile(quotedPath.string(), exported);
  std::string escapedPath;
  for (char c : quotedPath.string()) {
    if (c == '"' || c == '\\')
      escapedPath += '\\';
    escapedPath += c;
  }
  CHECK(stateExportRecord(quotedFile) ==
        "state_file=\"" + escapedPath + "\" state_sha256=" + quotedFile.sha256);

  CHECK(!cgv1BackendCapabilities().supportsStateExport);
  CHECK(!checkStateExportCapability().ok);
  BackendCapabilities withState = cgv1BackendCapabilities();
  withState.supportsStateExport = true;
  CHECK(checkStateExportCapability(withState).ok);

  // Validation rejects inconsistent shape/fingerprint/convention data.
  {
    StateExport bad = exported;
    bad.state.z.pop_back();
    expectThrow([&] { stateExportText(bad); }, "state z size");
  }
  {
    StateExport bad = exported;
    bad.state.c.pop_back();
    expectThrow([&] { stateExportText(bad); }, "state c size");
  }
  {
    StateExport bad = exported;
    bad.state.map.C.pop_back();
    expectThrow([&] { stateExportText(bad); }, "map C size");
  }
  {
    StateExport bad = exported;
    bad.state.c[0] += 1.0;
    expectThrow([&] { stateExportText(bad); },
                "state c does not match map C times state z");
  }
  {
    StateExport bad = exported;
    for (double &value : bad.state.z)
      value *= 2.0;
    expectThrow([&] { stateExportText(bad); }, "state z is not normalized");
  }
  {
    StateExport bad = exported;
    bad.context.particles = 3;
    expectThrow([&] { stateExportText(bad); }, "basis particles");
  }
  {
    StateExport bad = exported;
    bad.permutationConvention.clear();
    expectThrow([&] { stateExportText(bad); }, "permutationConvention");
  }
  {
    StateExport bad = exported;
    bad.state.map.basisHash = 0;
    expectThrow([&] { stateExportText(bad); }, "basisHash must be nonzero");
  }
  {
    StateExport bad = exported;
    bad.state.map.basisHash ^= 1;
    expectThrow([&] { stateExportText(bad); },
                "does not match the basis fingerprint");
  }
  {
    StateExport bad = exported;
    bad.state.z[0] = std::numeric_limits<double>::quiet_NaN();
    expectThrow([&] { stateExportText(bad); }, "non-finite");
  }
  {
    StateExport bad = exported;
    bad.basis.directions.clear();
    expectThrow([&] { stateExportText(bad); }, "basis directions size");
  }
  {
    StateExport bad = exported;
    bad.state.system.clear();
    expectThrow([&] { stateExportText(bad); }, "state system");
  }
  {
    StateExport bad = exported;
    bad.state.channel = "bad\nline";
    expectThrow([&] { stateExportText(bad); }, "state channel");
  }
  {
    StateExport bad = exported;
    bad.state.index = -1;
    expectThrow([&] { stateExportText(bad); }, "state index");
  }
  {
    StateExport bad = exported;
    bad.state.residual = -1.0;
    expectThrow([&] { stateExportText(bad); }, "state residuals");
  }
  {
    StateExport bad = exported;
    bad.state.map.scale[0] = 0.0;
    expectThrow([&] { stateExportText(bad); }, "map scale entries");
  }
  {
    StateExport bad = exported;
    bad.state.map.spectrum[0] = -1.0;
    expectThrow([&] { stateExportText(bad); }, "map spectrum eigenvalues");
  }
  {
    StateExport bad = exported;
    bad.state.map.overlapTolerance = 0.0;
    expectThrow([&] { stateExportText(bad); }, "map overlapTolerance");
  }
  {
    StateExport bad = exported;
    bad.state.map.diagonalFloor = -1.0;
    expectThrow([&] { stateExportText(bad); }, "map diagonalFloor");
  }
  {
    StateExport bad = exported;
    bad.twoJ = 0;
    expectThrow([&] { stateExportText(bad); },
                "twoJ violates the S-L triangle");
  }
  {
    StateExport bad = exported;
    bad.parity = -1;
    expectThrow([&] { stateExportText(bad); },
                "parity does not match orbitalL");
  }
  {
    StateExport bad = exported;
    bad.context.orbitalL = 3;
    expectThrow([&] { stateExportText(bad); }, "orbitalL");
  }

  // A=5/6 cluster metadata is serialized and required.
  auto checkClusterExport = [&](int A, int component) {
    const int dim = A - 1;
    gs::Basis bA;
    bA.particles = A;
    bA.dim = dim;
    bA.shapes = 1;
    bA.widths.assign((size_t)dim * dim, 0.0);
    for (int a = 0; a < dim; ++a)
      bA.widths[(size_t)a * dim + a] = 0.5;
    bA.directions.assign((size_t)dim, 0.0);
    gs::RetainedState stA;
    stA.system = A == 5 ? "n-alpha" : "a6";
    stA.channel = "S";
    stA.h0Mev = 20.0;
    stA.index = 0;
    stA.energyMev = -1.0;
    stA.residual = 0.0;
    stA.retainedResidual = 0.0;
    stA.discardedResidual = 0.0;
    stA.map.inputShapes = 1;
    stA.map.selected = 1;
    stA.map.rank = 1;
    stA.map.ids = {0};
    stA.map.scale = {1.0};
    stA.map.spectrum = {1.0};
    stA.map.overlapTolerance = 1e-8;
    stA.map.diagonalFloor = 0.0;
    stA.map.C = {1.0};
    stA.map.basisHash = gs::basisFingerprint(bA);
    stA.z = {1.0};
    stA.c = {1.0};
    StateExport eA;
    eA.state = stA;
    eA.basis = bA;
    eA.context.particles = A;
    eA.context.orbitalL = 0;
    eA.context.clusterComponent = component;
    eA.twoS = 1;
    eA.twoT = 1;
    eA.twoJ = 1;
    eA.parity = 1;
    eA.permutationConvention = "cluster-internal";
    eA.spinIsospinConvention = "cluster";
    eA.clusterConvention = "Cluster.h";
    const std::string tA = stateExportText(eA);
    CHECK(tA.find("particles " + std::to_string(A) + "\n") !=
          std::string::npos);
    CHECK(tA.find("clusterComponent " + std::to_string(component) + "\n") !=
          std::string::npos);
    CHECK(tA.find("clusterConvention Cluster.h\n") != std::string::npos);
    CHECK(tA.find("map_C 1 1 1.0\n") != std::string::npos);

    StateExport badA = eA;
    badA.context.clusterComponent.reset();
    expectThrow([&] { stateExportText(badA); },
                "requires an explicit clusterComponent");
    badA = eA;
    badA.clusterConvention.clear();
    expectThrow([&] { stateExportText(badA); },
                "requires a non-empty clusterConvention");
  };
  checkClusterExport(5, 2);
  checkClusterExport(6, 5);

  // A=3 twoMT metadata is accepted when admissible and rejected otherwise.
  {
    gs::Basis b3;
    b3.particles = 3;
    b3.dim = 2;
    b3.shapes = 1;
    b3.widths.assign(4, 0.0);
    for (int a = 0; a < 2; ++a)
      b3.widths[(size_t)a * 2 + a] = 0.5;
    b3.directions.assign(2, 0.0);
    gs::RetainedState st3;
    st3.system = "triton";
    st3.channel = "0";
    st3.h0Mev = 0.0;
    st3.index = 0;
    st3.energyMev = -1.0;
    st3.residual = 0.0;
    st3.retainedResidual = 0.0;
    st3.discardedResidual = 0.0;
    st3.map.inputShapes = 1;
    st3.map.selected = 1;
    st3.map.rank = 1;
    st3.map.ids = {0};
    st3.map.scale = {1.0};
    st3.map.spectrum = {1.0};
    st3.map.overlapTolerance = 1e-8;
    st3.map.diagonalFloor = 0.0;
    st3.map.C = {1.0};
    st3.map.basisHash = gs::basisFingerprint(b3);
    st3.z = {1.0};
    st3.c = {1.0};
    StateExport e3;
    e3.state = st3;
    e3.basis = b3;
    e3.context.particles = 3;
    e3.context.twoMT = 1;
    e3.twoS = 1;
    e3.twoT = 1;
    e3.twoJ = 1;
    e3.parity = 1;
    e3.permutationConvention = "su4-exchange";
    e3.spinIsospinConvention = "su4";
    CHECK(stateExportText(e3).find("twoMT 1\n") != std::string::npos);
    StateExport bad3 = e3;
    bad3.context.twoMT = 2;
    expectThrow([&] { stateExportText(bad3); },
                "invalid twoMT magnetic quantum number");
    bad3 = e3;
    bad3.context.twoMT = 0;
    expectThrow([&] { stateExportText(bad3); },
                "invalid twoMT magnetic quantum number");
  }

  // R174: A=3 explicit-sector retained-state retrieval and round-trip.
  {
    gs::Basis b3;
    b3.particles = 3;
    b3.dim = 2;
    b3.shapes = 2;
    b3.widths = {1.0, 0.0, 0.0, 1.0, 0.8, 0.1, 0.1, 1.2};
    b3.directions.assign(4, 0.0);
    const gs::Interaction spin =
        gs::makeInteraction("spin-local", 2.0, -10.0, -2.0, true, true, true);
    gs::Sector sector{3, 0, 1, 1, 1, 1};
    std::vector<gs::RetainedState> explicitStates;
    const gs::SolveResult explicitRes = gs::solveExplicitSector(
        3, b3, spin, {0.0}, 1, 1e-8, sector, nullptr, pc, &explicitStates);
    CHECK(explicitRes.levels.size() == 1);
    CHECK(explicitStates.size() == 1);
    if (!explicitStates.empty()) {
      const gs::RetainedState &st = explicitStates[0];
      CHECK(st.system == "triton");
      CHECK(st.channel == gs::sectorLabel(sector));
      CHECK(st.map.basisHash == gs::basisFingerprint(b3));
      CHECK((int)st.z.size() == st.map.rank);
      CHECK((int)st.c.size() == st.map.inputShapes);
      CHECK(std::fabs(st.energyMev - explicitRes.levels[0].energyMev) < 1e-12);
      double norm2 = 0.0;
      for (double value : st.z)
        norm2 += value * value;
      CHECK(std::fabs(norm2 - 1.0) <= 1e-8);
      for (int a = 0; a < st.map.inputShapes; ++a) {
        double cz = 0.0;
        for (int r = 0; r < st.map.rank; ++r)
          cz += st.map.C[(size_t)a * st.map.rank + r] * st.z[(size_t)r];
        CHECK(std::fabs(cz - st.c[(size_t)a]) <=
              1e-9 * std::max(1.0, std::fabs(cz)));
      }
      CHECK(st.residual >= 0.0 && st.residual < 1e-8);
      StateExport ex;
      ex.state = st;
      ex.basis = b3;
      ex.context.particles = 3;
      ex.context.orbitalL = 0;
      ex.twoS = sector.twoS;
      ex.twoT = sector.twoT;
      ex.twoJ = sector.twoJ;
      ex.parity = sector.parity;
      ex.permutationConvention = "explicit-sector";
      ex.spinIsospinConvention = "highest-weight";
      const std::string t3 = stateExportText(ex);
      const StateExport back = parseStateExportText(t3);
      CHECK(stateExportText(back) == t3);
      CHECK(back.state.energyMev == st.energyMev);
      CHECK(back.state.map.C == st.map.C);
    }
  }

  fs::remove_all(dir);

  if (failures == 0)
    std::printf("TestCgv2StateExport: ok (0 failures)\n");
  else
    std::printf("TestCgv2StateExport: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
