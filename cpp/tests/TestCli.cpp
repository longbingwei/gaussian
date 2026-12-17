// CLI test: run the gausscode binary on replay fixtures and compare the CSV
// output with the fixture rows; when the generated fixtures exist, compare
// all six rows of examples/deuteron.csv with their generated fixtures and
// check the error paths.
#include "TestHarness.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "gausscode/Csv.h"
#include "gausscode/Fixture.h"

using namespace gausscode;
namespace fs = std::filesystem;

namespace {

std::vector<std::vector<std::string>> readCsv(const fs::path &path) {
  std::ifstream in(path);
  std::vector<std::vector<std::string>> rows;
  std::string line;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    std::vector<std::string> fields;
    std::stringstream ss(line);
    std::string field;
    while (std::getline(ss, field, ','))
      fields.push_back(field);
    rows.push_back(fields);
  }
  return rows;
}

fs::path tempCsv(const std::string &tag) {
  return fs::temp_directory_path() / ("gausscode_cli_" + tag + ".csv");
}

int runCli(const std::string &arguments, const fs::path &csvOut) {
  std::string command = std::string("\"") + GAUSSCODE_BINARY + "\" " +
                        arguments + " --csv \"" + csvOut.string() + "\"";
  return std::system(command.c_str());
}

void compareRow(const std::vector<std::string> &got,
                const std::vector<std::string> &ref, const char *what) {
  if (got.size() != 16 || ref.size() != 16) {
    CHECK(got.size() == 16 && ref.size() == 16);
    return;
  }
  const double refEnergy = std::stod(ref[6]);
  const double tolE = gausscode_test::energyTolerance(refEnergy);
  CHECK(got[0] == ref[0]);
  CHECK(got[1] == ref[1]);
  CHECK_CLOSE(std::stod(got[2]), std::stod(ref[2]), 1e-12);
  CHECK(std::stoi(got[3]) == std::stoi(ref[3]));
  CHECK(std::stoi(got[4]) == std::stoi(ref[4]));
  CHECK(std::stoi(got[5]) == std::stoi(ref[5]));
  const double refMatter = std::stod(ref[7]);
  CHECK_CLOSE(std::stod(got[6]), refEnergy, tolE);
  CHECK_CLOSE(std::stod(got[7]), refMatter,
              gausscode_test::radiusTolerance(refEnergy, refMatter));
  CHECK(got[8].empty() && got[9].empty());
  const double refProton = std::stod(ref[10]);
  const double refCharge = std::stod(ref[11]);
  CHECK_CLOSE(std::stod(got[10]), refProton,
              gausscode_test::radiusTolerance(refEnergy, refProton));
  CHECK_CLOSE(std::stod(got[11]), refCharge,
              gausscode_test::radiusTolerance(refEnergy, refCharge));
  CHECK(got[12] == ref[12]);
  CHECK(got[13] == ref[13]);
  CHECK(got[14] == ref[14]);
  CHECK(got[15] == ref[15]);
  if (std::fabs(std::stod(got[6]) - refEnergy) > tolE)
    std::printf("  %s: E %.12g vs %.12g\n", what, std::stod(got[6]), refEnergy);
}

} // namespace

int main() {
  fs::path fixture =
      fs::path(GAUSSCODE_FIXTURE_DIR) / "deuteron_small_separable.txt";
  bool large = false;
  fs::path generatedDir;
  if (const char *env = std::getenv("GAUSSCODE_FIXTURES")) {
    const fs::path generated = fs::path(env) / "deuteron_separable.txt";
    if (fs::exists(generated)) {
      fixture = generated;
      large = true;
      generatedDir = env;
    }
  }
  const Fixture fx = readFixture(fixture.string());
  const fs::path out = tempCsv("small");
  const int rc = runCli("deuteron --basis \"" + fixture.string() + "\"", out);
  CHECK(rc == 0);
  if (rc != 0)
    return gausscode_test::finish("TestCli");

  const auto rows = readCsv(out);
  CHECK(!rows.empty());
  if (!rows.empty()) {
    CHECK(rows[0].size() == 16);
    std::vector<std::string> header;
    {
      std::stringstream ss(csvHeader());
      std::string field;
      while (std::getline(ss, field, ','))
        header.push_back(field);
    }
    CHECK(rows[0] == header);
  }
  CHECK((int)rows.size() - 1 == (int)fx.expected.size());
  for (size_t i = 1; i < rows.size() && i - 1 < fx.expected.size(); ++i) {
    const auto &r = rows[i];
    const ExpectedRow &want = fx.expected[i - 1];
    CHECK(r.size() == 16);
    if (r.size() != 16)
      continue;
    CHECK(r[0] == "deuteron");
    CHECK(r[1] == fx.channel);
    CHECK(r[2] == formatDouble(want.h0Mev));
    CHECK(std::stoi(r[3]) == want.index);
    CHECK(std::stoi(r[4]) == want.shapes);
    CHECK(std::stoi(r[5]) == want.rank);
    const double tolE = gausscode_test::energyTolerance(want.energyMev);
    CHECK_CLOSE(std::stod(r[6]), want.energyMev, tolE);
    CHECK_CLOSE(
        std::stod(r[7]), want.matterRadiusFm,
        gausscode_test::radiusTolerance(want.energyMev, want.matterRadiusFm));
    CHECK(r[8].empty() && r[9].empty());
    CHECK_CLOSE(std::stod(r[10]), want.pointProtonRadiusFm,
                gausscode_test::radiusTolerance(want.energyMev,
                                                want.pointProtonRadiusFm));
    CHECK_CLOSE(
        std::stod(r[11]), want.chargeRadiusFm,
        gausscode_test::radiusTolerance(want.energyMev, want.chargeRadiusFm));
    CHECK(r[12] == fx.force.kind);
    CHECK(r[13] == formatDouble(fx.force.rangeFm));
    CHECK(r[14] == formatDouble(fx.force.strengthMev));
    CHECK(r[15] == formatDouble(fx.force.spinMev));
  }
  fs::remove(out);

  if (large) {
    // All six rows of examples/deuteron.csv, one generated fixture each.
    const auto reference =
        readCsv(fs::path(GAUSSCODE_SOURCE_DIR) / "examples" / "deuteron.csv");
    const std::pair<const char *, int> cases[] = {
        {"deuteron_separable.txt", 1},    {"deuteron_local.txt", 2},
        {"deuteron_spin_3S1.txt", 3},     {"deuteron_spin_1S0.txt", 4},
        {"deuteron_calibrated_1.txt", 5}, {"deuteron_calibrated_2.txt", 6},
    };
    CHECK(reference.size() == 7);
    for (const auto &[name, row] : cases) {
      const fs::path path = generatedDir / name;
      CHECK(fs::exists(path));
      if (!fs::exists(path) || (size_t)row >= reference.size())
        continue;
      const fs::path csv = tempCsv("row");
      const int ok = runCli("deuteron --basis \"" + path.string() + "\"", csv);
      CHECK(ok == 0);
      const auto got = readCsv(csv);
      fs::remove(csv);
      CHECK(got.size() == 2);
      if (ok == 0 && got.size() == 2)
        compareRow(got[1], reference[row], name);
    }
  }

  // Error paths: no --basis, too many levels and a malformed number must
  // fail; --help succeeds.
  const std::string quiet = " 2>/dev/null";
  CHECK(
      std::system((std::string("\"") + GAUSSCODE_BINARY + "\" deuteron" + quiet)
                      .c_str()) != 0);
  CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                     "\" deuteron --basis \"" + fixture.string() +
                     "\" --levels 99" + quiet)
                        .c_str()) != 0);
  CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                     "\" deuteron --basis \"" + fixture.string() +
                     "\" --levels 3x" + quiet)
                        .c_str()) != 0);
  CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY + "\" --help" + quiet)
                        .c_str()) == 0);
  return gausscode_test::finish("TestCli");
}
