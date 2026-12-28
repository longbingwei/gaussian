// R229 SVM app parity: `gausscode-svm` and the `gausscode svm` alias
// share the extracted entry point and write identical fixtures.
#include "TestHarness.h"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

namespace fs = std::filesystem;

namespace {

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

int runSvm(const std::string &arguments) {
  const std::string command =
      std::string("\"") + GAUSSCODE_SVM_BINARY + "\" " + arguments;
  return std::system(command.c_str());
}

} // namespace

int main() {
  const fs::path dir = fs::temp_directory_path() / "gausscode_svm_cli_parity";
  fs::create_directories(dir);
  const std::string basis = std::string("\"") + GAUSSCODE_SOURCE_DIR +
                            "/examples/force-sets/toy-bases/triton.txt\"";
  const fs::path oldOut = dir / "old.txt";
  const fs::path newOut = dir / "new.txt";
  const std::string common = "triton --basis " + basis + " --shapes 2 --seed 7";
  CHECK(run("svm " + common + " --out \"" + oldOut.string() + "\"") == 0);
  CHECK(runSvm(common + " --out \"" + newOut.string() + "\"") == 0);
  CHECK(fs::exists(oldOut) && fs::exists(newOut));
  CHECK(readAll(oldOut) == readAll(newOut));
  const fs::path help = dir / "help.txt";
  CHECK(runSvm("--help > \"" + help.string() + "\"") == 0);
  CHECK(readAll(help).find("usage: gausscode-svm ") != std::string::npos);
  // Rejection path preserves exit status.
  CHECK(runSvm("helium --basis " + basis + " --out \"" +
               (dir / "bad.txt").string() + "\"") != 0);
  CHECK(!fs::exists(dir / "bad.txt"));
  fs::remove_all(dir);
  return gausscode_test::finish("TestSvmApp");
}
