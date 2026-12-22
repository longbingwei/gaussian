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

  fs::remove_all(dir);

  if (failures == 0)
    std::printf("TestCgv2StateExport: ok (0 failures)\n");
  else
    std::printf("TestCgv2StateExport: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
