// R231 legacy test/reference app routing: requires an inventory, rejects
// dense and force-set jobs with pointers, and matches the facade on a tiny
// legacy su4-study H0 job.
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
  const fs::path dir = fs::temp_directory_path() / "gausscode_legacy_app";
  fs::create_directories(dir);
  const fs::path fixture = dir / "fx.txt";
  {
    std::ofstream out(fixture);
    out << "# fewbody-cg basis fixture v4\n"
        << "system triton\nA 3\nchannel 0\nsector 0 1 1 1 1\n"
        << "force spin-local 2.06472 -33.801424 0.0\n"
        << "kernel_force spin-local 2.06472 -33.801424 0.0\n"
        << "physconst hbarC=197.3269804 mN=939.0 mpi=138.03 gA=1.29 "
           "fpi=92.4 massP=938.27208943 r_proton=0.84075 r2_neutron=-0.1155\n"
        << "overlap_tolerance 1e-8\ndiagonal_floor 0.0\ntraps 0.0\n"
        << "levels 1\nshapes 2\nwidths\n1.1 0.4 0.4 0.9\n"
        << "0.7 -0.25 -0.25 1.3\ndirections\n1.0 0.0\n0.6 0.8\n";
  }
  const fs::path inv = dir / "su4.inv";
  {
    std::ofstream out(inv);
    out << "gausscode operator inventory v1\n"
        << "prescription = su4-study\n"
        << "term label=nn-common kind=NNCommon strength=-33.801424 "
           "range_fm=2.06472 fitted=yes regulator=none "
           "source=default-local\n";
  }
  const fs::path job = dir / "legacy.job";
  {
    std::ofstream out(job);
    out << "system = triton\nbasis = " << fixture.string()
        << "\ninventory = " << inv.string()
        << "\nsector = L=0, S=1/2, J=1/2, T=1/2, parity=+\n"
        << "omega0 = 0.0\nstop_at = H0\n";
  }
  const fs::path facadeCsv = dir / "facade.csv";
  const fs::path legacyCsv = dir / "legacy.csv";
  CHECK(run(GAUSSCODE_BINARY, "job \"" + job.string() + "\" csv=\"" +
                                  facadeCsv.string() + "\"") == 0);
  CHECK(run(GAUSSCODE_LEGACY_BINARY, "job \"" + job.string() + "\" csv=\"" +
                                         legacyCsv.string() + "\"") == 0);
  CHECK(fs::exists(facadeCsv) && fs::exists(legacyCsv));
  CHECK(readAll(facadeCsv) == readAll(legacyCsv));

  // Dense jobs route to direct; force-set jobs route to cgv2.
  const fs::path err = dir / "err.txt";
  const fs::path dense = fs::path(GAUSSCODE_SOURCE_DIR) /
                         "examples/force-sets/toy-bases/deuteron.txt";
  CHECK(run(GAUSSCODE_LEGACY_BINARY, "deuteron --basis \"" + dense.string() +
                                         "\" 2> \"" + err.string() + "\"") !=
        0);
  CHECK(readAll(err).find("handles legacy perturbative jobs only") !=
        std::string::npos);
  const fs::path forceSet =
      fs::path(GAUSSCODE_SOURCE_DIR) / "examples/force-sets/set0/deuteron.job";
  CHECK(run(GAUSSCODE_LEGACY_BINARY, "job \"" + forceSet.string() + "\" 2> \"" +
                                         err.string() + "\"") != 0);
  CHECK(readAll(err).find("force-set jobs use gausscode-cgv2") !=
        std::string::npos);
  // Force-set inventory content is detected even when the job omits the
  // force_set key.
  const fs::path hiddenForceSet = dir / "hidden_force_set.job";
  {
    std::ofstream out(hiddenForceSet);
    out << "system = triton\n"
        << "basis = " << fixture.string() << "\n"
        << "inventory = "
        << (fs::path(GAUSSCODE_SOURCE_DIR) /
            "examples/force-sets/set0/set0.inv")
               .string()
        << "\nsector = 0,1,1,1,1\nomega0 = 0.0\nstop_at = H0\n";
  }
  CHECK(run(GAUSSCODE_LEGACY_BINARY, "job \"" + hiddenForceSet.string() +
                                         "\" 2> \"" + err.string() + "\"") !=
        0);
  CHECK(readAll(err).find("force-set jobs use gausscode-cgv2") !=
        std::string::npos);
  const fs::path help = dir / "help.txt";
  CHECK(run(GAUSSCODE_LEGACY_BINARY, "--help > \"" + help.string() + "\"") ==
        0);
  CHECK(readAll(help).find("usage: gausscode-legacy ") != std::string::npos);
  // Routing error precedes the basis requirement.
  CHECK(run(GAUSSCODE_LEGACY_BINARY, "deuteron 2> \"" + err.string() + "\"") !=
        0);
  CHECK(readAll(err).find("handles legacy perturbative jobs only") !=
        std::string::npos);
  fs::remove_all(dir);
  return gausscode_test::finish("TestLegacyApp");
}
