// CG-v2 O51: coefficient-level retained-state export tests.
#include "cgv2/StateExport.h"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include <unistd.h>

#include "gausscode/Basis.h"
#include "gausscode/Hash.h"
#include "gausscode/Interaction.h"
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

  StateExport exported;
  exported.state = states[0];
  exported.basis = basis;
  exported.context.particles = 2;
  exported.twoS = 2;
  exported.twoT = 0;
  exported.twoJ = 2;
  exported.parity = 1;
  const std::string text = stateExportText(exported);
  CHECK(text.find("gausscode-cgv2-state v1") == 0);
  CHECK(text.find("particles 2\n") != std::string::npos);
  CHECK(text.find("twoS 2\n") != std::string::npos);
  CHECK(text.find("twoJ 2\n") != std::string::npos);
  CHECK(text.find("basis_widths 2 0.6 1.4\n") != std::string::npos);
  CHECK(text.find("state_z ") != std::string::npos);
  CHECK(text.find("state_c ") != std::string::npos);
  CHECK(text.find("map_rank ") != std::string::npos);
  CHECK(text.find("map_basis_hash ") != std::string::npos);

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
  CHECK(record.find("state_file=" + path.string()) == 0);
  CHECK(record.find("state_sha256=" + file.sha256) != std::string::npos);
  CHECK(cgv1BackendCapabilities().supportsStateExport);
  fs::remove_all(dir);

  if (failures == 0)
    std::printf("TestCgv2StateExport: ok (0 failures)\n");
  else
    std::printf("TestCgv2StateExport: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
