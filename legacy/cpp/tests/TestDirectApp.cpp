// R230 direct app parity and routing: `gausscode-direct` matches the
// compatibility facade for dense jobs and rejects inventory/perturbative
// jobs.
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

int run(const std::string &binary, const std::string &arguments) {
  const std::string command = std::string("\"") + binary + "\" " + arguments;
  return std::system(command.c_str());
}

} // namespace

int main() {
  const fs::path dir = fs::temp_directory_path() / "gausscode_direct_app";
  fs::create_directories(dir);
  const std::string source = GAUSSCODE_SOURCE_DIR;
  const fs::path fixture =
      fs::path(GAUSSCODE_FIXTURE_DIR) / "deuteron_small_separable.txt";
  const fs::path job = dir / "dense.job";
  {
    std::ofstream out(job);
    out << "system = deuteron\n"
        << "basis = " << fixture.string() << "\n"
        << "omega0 = 0.0\nlevels = 1\n";
  }
  const fs::path facadeCsv = dir / "facade.csv";
  const fs::path directCsv = dir / "direct.csv";
  CHECK(run(GAUSSCODE_BINARY, "job \"" + job.string() + "\" csv=\"" +
                                  facadeCsv.string() + "\"") == 0);
  CHECK(run(GAUSSCODE_DIRECT_BINARY, "job \"" + job.string() + "\" csv=\"" +
                                         directCsv.string() + "\"") == 0);
  CHECK(fs::exists(facadeCsv) && fs::exists(directCsv));
  CHECK(readAll(facadeCsv) == readAll(directCsv));

  // Inventory/perturbative jobs route to cgv2/legacy, not direct.
  const fs::path errFile = dir / "err.txt";
  const fs::path invJob =
      fs::path(source) / "examples/force-sets/set0/deuteron.job";
  CHECK(run(GAUSSCODE_DIRECT_BINARY, "job \"" + invJob.string() + "\" 2> \"" +
                                         errFile.string() + "\"") != 0);
  CHECK(readAll(errFile).find("handles direct-Hamiltonian solves only") !=
        std::string::npos);
  // Basis/SVM subcommands belong to their dedicated apps.
  CHECK(run(GAUSSCODE_DIRECT_BINARY, "basis --help") != 0);
  CHECK(run(GAUSSCODE_DIRECT_BINARY, "svm --help") != 0);
  const fs::path help = dir / "help.txt";
  CHECK(run(GAUSSCODE_DIRECT_BINARY, "--help > \"" + help.string() + "\"") ==
        0);
  CHECK(readAll(help).find("usage: gausscode-direct ") != std::string::npos);
  // Routing errors precede the basis requirement.
  CHECK(run(GAUSSCODE_DIRECT_BINARY, "job \"" + invJob.string() + "\" 2> \"" +
                                         errFile.string() + "\"") != 0);
  CHECK(readAll(errFile).find("handles direct-Hamiltonian solves only") !=
        std::string::npos);
  fs::remove_all(dir);
  return gausscode_test::finish("TestDirectApp");
}
