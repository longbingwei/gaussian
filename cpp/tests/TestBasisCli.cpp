// R228 basis app parity: `gausscode-basis` and the `gausscode basis`
// compatibility alias share the extracted entry point and write identical
// fixtures.
#include "TestHarness.h"

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

namespace fs = std::filesystem;

namespace {

fs::path tempPath(const std::string &tag) {
  return fs::temp_directory_path() / ("gausscode_basis_cli_" + tag);
}

std::string readAll(const fs::path &path) {
  std::ifstream in(path, std::ios::binary);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

int run(const std::string &arguments) {
  const std::string command =
      std::string("\"") + GAUSSCODE_BINARY + "\" " + arguments;
  return std::system(command.c_str());
}

int runBasis(const std::string &arguments) {
  const std::string command =
      std::string("\"") + GAUSSCODE_BASIS_BINARY + "\" " + arguments;
  return std::system(command.c_str());
}

} // namespace

int main() {
  const fs::path dir = tempPath("parity");
  fs::create_directories(dir);
  const fs::path oldOut = dir / "old.txt";
  const fs::path newOut = dir / "new.txt";
  const std::string common =
      "triton --kind spin-local --family trial --shapes 4 --seed 7 "
      "--range 2.0 --strength 0 --spin-strength 0 --traps 0";
  CHECK(run("basis " + common + " --out \"" + oldOut.string() + "\"") == 0);
  CHECK(runBasis(common + " --out \"" + newOut.string() + "\"") == 0);
  CHECK(fs::exists(oldOut) && fs::exists(newOut));
  CHECK(readAll(oldOut) == readAll(newOut));

  // L=1 direction/sector generation parity through both entry points.
  const fs::path oldL1 = dir / "old_l1.txt";
  const fs::path newL1 = dir / "new_l1.txt";
  const std::string l1 =
      "triton --kind spin-local --family trial --shapes 3 --seed 11 "
      "--range 2.0 --strength 0 --spin-strength 0 --traps 0 --orbital-l 1 "
      "--sector 1,1,3,3,-1";
  CHECK(run("basis " + l1 + " --out \"" + oldL1.string() + "\"") == 0);
  CHECK(runBasis(l1 + " --out \"" + newL1.string() + "\"") == 0);
  CHECK(fs::exists(oldL1) && fs::exists(newL1));
  CHECK(readAll(oldL1) == readAll(newL1));

  // Rejection paths preserve exit status.
  const fs::path help = dir / "help.txt";
  CHECK(runBasis("--help > \"" + help.string() + "\"") == 0);
  CHECK(readAll(help).find("usage: gausscode-basis ") != std::string::npos);
  CHECK(runBasis("helium --out \"" + (dir / "bad.txt").string() + "\"") != 0);
  CHECK(!fs::exists(dir / "bad.txt"));
  fs::remove_all(dir);
  return gausscode_test::finish("TestBasisCli");
}
