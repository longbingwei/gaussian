// CG-v2 O51: coefficient-level retained-state export tests.
#include "cgv2/StateExport.h"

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
  const std::string record = stateExportRecord(file);
  CHECK(record ==
        "state_file=" + path.string() + " state_sha256=" + file.sha256);

  const fs::path spacedPath = dir / "state file.txt";
  const StateExportFile spacedFile =
      writeStateFile(spacedPath.string(), exported);
  const std::string spacedRecord = stateExportRecord(spacedFile);
  CHECK(spacedRecord == "state_file=\"" + spacedPath.string() +
                            "\" state_sha256=" + spacedFile.sha256);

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

  // A=5 cluster metadata is serialized and required.
  {
    gs::Basis b5;
    b5.particles = 5;
    b5.dim = 4;
    b5.shapes = 1;
    b5.widths.assign(16, 0.0);
    for (int a = 0; a < 4; ++a)
      b5.widths[(size_t)a * 4 + a] = 0.5;
    b5.directions.assign(4, 0.0);
    gs::RetainedState st5;
    st5.system = "n-alpha";
    st5.channel = "S";
    st5.h0Mev = 20.0;
    st5.index = 0;
    st5.energyMev = -1.0;
    st5.residual = 0.0;
    st5.retainedResidual = 0.0;
    st5.discardedResidual = 0.0;
    st5.map.inputShapes = 1;
    st5.map.selected = 1;
    st5.map.rank = 1;
    st5.map.ids = {0};
    st5.map.scale = {1.0};
    st5.map.spectrum = {1.0};
    st5.map.overlapTolerance = 1e-8;
    st5.map.diagonalFloor = 0.0;
    st5.map.C = {1.0};
    st5.map.basisHash = gs::basisFingerprint(b5);
    st5.z = {1.0};
    st5.c = {1.0};
    StateExport e5;
    e5.state = st5;
    e5.basis = b5;
    e5.context.particles = 5;
    e5.context.orbitalL = 0;
    e5.context.clusterComponent = 2;
    e5.twoS = 1;
    e5.twoT = 1;
    e5.twoJ = 1;
    e5.parity = 1;
    e5.permutationConvention = "cluster-internal";
    e5.spinIsospinConvention = "cluster";
    e5.clusterConvention = "Cluster.h";
    const std::string t5 = stateExportText(e5);
    CHECK(t5.find("particles 5\n") != std::string::npos);
    CHECK(t5.find("clusterComponent 2\n") != std::string::npos);
    CHECK(t5.find("clusterConvention Cluster.h\n") != std::string::npos);
    CHECK(t5.find("map_C 1 1 1.0\n") != std::string::npos);

    StateExport bad5 = e5;
    bad5.context.clusterComponent.reset();
    expectThrow([&] { stateExportText(bad5); },
                "requires an explicit clusterComponent");
    bad5 = e5;
    bad5.clusterConvention.clear();
    expectThrow([&] { stateExportText(bad5); },
                "requires a non-empty clusterConvention");
  }

  fs::remove_all(dir);

  if (failures == 0)
    std::printf("TestCgv2StateExport: ok (0 failures)\n");
  else
    std::printf("TestCgv2StateExport: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
