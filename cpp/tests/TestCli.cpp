// CLI test: run the gausscode binary on replay fixtures and compare the CSV
// output with the fixture rows and the committed reference data
// (examples/deuteron.csv, the SU(4) rows of charge_radii.csv and the
// a6_convergence.csv rows; the 902/1102-shape scans when the heavy fixtures
// are present). Error paths check the exit codes.
#include "TestHarness.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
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

void compareOptional(const std::string &got, const std::string &want,
                     const std::function<double(double)> &tolOf,
                     const char *what) {
  CHECK(got.empty() == want.empty());
  if (got.empty() || want.empty())
    return;
  const double w = std::stod(want);
  const double tol = tolOf(w);
  CHECK_CLOSE(std::stod(got), w, tol);
  if (std::fabs(std::stod(got) - w) > tol)
    std::printf("  %s: %.12g vs %.12g\n", what, std::stod(got), w);
}

// Compare two CSV data rows (got against a committed reference row).
void compareRow(const std::vector<std::string> &got,
                const std::vector<std::string> &ref, const char *what) {
  if (got.size() != 16 || ref.size() != 16) {
    CHECK(got.size() == 16 && ref.size() == 16);
    return;
  }
  CHECK(got[0] == ref[0]);
  CHECK(got[1] == ref[1]);
  CHECK_CLOSE(std::stod(got[2]), std::stod(ref[2]), 1e-12);
  CHECK(std::stoi(got[3]) == std::stoi(ref[3]));
  CHECK(std::stoi(got[4]) == std::stoi(ref[4]));
  CHECK(std::stoi(got[5]) == std::stoi(ref[5]));
  if (std::stoi(got[5]) != std::stoi(ref[5]))
    std::printf("  %s: rank %s vs %s\n", what, got[5].c_str(), ref[5].c_str());
  const double refE = std::stod(ref[6]);
  const double tolE = gausscode_test::energyTolerance(refE);
  CHECK_CLOSE(std::stod(got[6]), refE, tolE);
  const double refM = std::stod(ref[7]);
  CHECK_CLOSE(std::stod(got[7]), refM,
              gausscode_test::radiusTolerance(refE, refM));
  compareOptional(
      got[8], ref[8],
      [](double v) { return gausscode_test::energyTolerance(v); }, "alpha");
  compareOptional(
      got[9], ref[9],
      [](double v) { return gausscode_test::energyTolerance(v); }, "relative");
  compareOptional(
      got[10], ref[10],
      [&](double v) { return gausscode_test::radiusTolerance(refE, v); },
      "ppr");
  compareOptional(
      got[11], ref[11],
      [&](double v) { return gausscode_test::radiusTolerance(refE, v); },
      "charge");
  for (int c = 12; c < 16; ++c)
    CHECK(got[c] == ref[c]);
  if (std::fabs(std::stod(got[6]) - refE) > tolE)
    std::printf("  %s %s: E %.12g vs %.12g\n", what, ref[1].c_str(),
                std::stod(got[6]), refE);
}

void compareExpectedRow(const std::vector<std::string> &r,
                        const ExpectedRow &want, const Fixture &fx) {
  CHECK(r.size() == 16);
  if (r.size() != 16)
    return;
  CHECK(r[0] == fx.system);
  CHECK(r[1] == want.channel);
  CHECK(r[2] == formatDouble(want.h0Mev));
  CHECK(std::stoi(r[3]) == want.index);
  CHECK(std::stoi(r[4]) == want.shapes);
  CHECK(std::stoi(r[5]) == want.rank);
  const double tolE = gausscode_test::energyTolerance(want.energyMev);
  CHECK_CLOSE(std::stod(r[6]), want.energyMev, tolE);
  CHECK_CLOSE(
      std::stod(r[7]), want.matterRadiusFm,
      gausscode_test::radiusTolerance(want.energyMev, want.matterRadiusFm));
  auto checkOptional = [](const std::string &field,
                          const std::optional<double> &value, double tol) {
    CHECK(field.empty() == !value.has_value());
    if (!field.empty() && value)
      CHECK_CLOSE(std::stod(field), *value, tol);
  };
  auto energyTol = [](const std::optional<double> &v) {
    return v ? gausscode_test::energyTolerance(*v) : 0.0;
  };
  auto radiusTol = [&](const std::optional<double> &v) {
    return v ? gausscode_test::radiusTolerance(want.energyMev, *v) : 0.0;
  };
  checkOptional(r[8], want.alphaEnergyMev, energyTol(want.alphaEnergyMev));
  checkOptional(r[9], want.relativeEnergyMev,
                energyTol(want.relativeEnergyMev));
  checkOptional(r[10], want.pointProtonRadiusFm,
                radiusTol(want.pointProtonRadiusFm));
  checkOptional(r[11], want.chargeRadiusFm, radiusTol(want.chargeRadiusFm));
  CHECK(r[12] == fx.force.kind);
  CHECK(r[13] == formatDouble(fx.force.rangeFm));
  CHECK(r[14] == formatDouble(fx.force.strengthMev));
  CHECK(r[15] == formatDouble(fx.force.spinMev));
}

// Run the binary on a fixture and compare its CSV with the fixture rows;
// channelFilter restricts the expected rows (and passes --channel).
void checkFixtureRows(const fs::path &path, const std::string &channelFilter,
                      const std::string &tag) {
  const Fixture fx = readFixture(path.string());
  std::string args = fx.system + " --basis \"" + path.string() + "\"";
  if (!channelFilter.empty())
    args += " --channel " + channelFilter;
  const fs::path csv = tempCsv(tag);
  const int rc = runCli(args, csv);
  CHECK(rc == 0);
  if (rc != 0)
    return;
  const auto rows = readCsv(csv);
  fs::remove(csv);
  std::vector<const ExpectedRow *> want;
  for (const auto &e : fx.expected)
    if (channelFilter.empty() || e.channel == channelFilter)
      want.push_back(&e);
  CHECK(rows.size() == want.size() + 1);
  if (rows.empty() || rows[0].size() != 16)
    return;
  for (size_t i = 0; i < rows.size() - 1 && i < want.size(); ++i)
    compareExpectedRow(rows[i + 1], *want[i], fx);
}

// Run the binary on a fixture and compare its rows with reference rows
// [first, last) of a committed CSV (data rows, 1-based after the header).
void checkReferenceRows(const fs::path &fixture,
                        const std::vector<std::vector<std::string>> &reference,
                        int firstRow, int rowsPerFixture, const char *what) {
  if (!fs::exists(fixture)) {
    CHECK(false);
    return;
  }
  const Fixture fx = readFixture(fixture.string());
  const fs::path csv = tempCsv("ref");
  const int rc =
      runCli(fx.system + " --basis \"" + fixture.string() + "\"", csv);
  CHECK(rc == 0);
  if (rc != 0)
    return;
  const auto got = readCsv(csv);
  fs::remove(csv);
  CHECK((int)got.size() == rowsPerFixture + 1);
  for (int k = 0; k < rowsPerFixture; ++k) {
    const int refRow = firstRow + k;
    CHECK(refRow < (int)reference.size());
    if (refRow < (int)reference.size() && k + 1 < (int)got.size())
      compareRow(got[k + 1], reference[refRow], what);
  }
}

} // namespace

int main() {
  fs::path fixture =
      fs::path(GAUSSCODE_FIXTURE_DIR) / "deuteron_small_separable.txt";
  fs::path defaultDir;
  bool large = false;
  if (const char *env = std::getenv("GAUSSCODE_FIXTURES")) {
    const fs::path generated = fs::path(env) / "deuteron_separable.txt";
    if (fs::exists(generated)) {
      fixture = generated;
      large = true;
      defaultDir = env;
    }
  }
  checkFixtureRows(fixture, "", "small");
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
  CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                     "\" triton --basis \"" + fixture.string() + "\"" + quiet)
                        .c_str()) != 0);
  CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY + "\" --help" + quiet)
                        .c_str()) == 0);

  // Run record file: status=ok with the hashes, status=error on failure.
  {
    const fs::path rec = tempCsv("record");
    const std::string okCmd = std::string("\"") + GAUSSCODE_BINARY +
                              "\" deuteron --basis \"" + fixture.string() +
                              "\" --record \"" + rec.string() + "\"" + quiet;
    CHECK(std::system(okCmd.c_str()) == 0);
    std::ifstream in(rec);
    std::string line;
    std::getline(in, line);
    CHECK(line.find("record: basis_sha256=") == 0);
    CHECK(line.find("status=ok") != std::string::npos);
    const std::string badCmd = std::string("\"") + GAUSSCODE_BINARY +
                               "\" deuteron --basis \"" + fixture.string() +
                               "\" --max-memory-gb 0.000001 --record \"" +
                               rec.string() + "\"" + quiet;
    CHECK(std::system(badCmd.c_str()) != 0);
    std::ifstream in2(rec);
    std::getline(in2, line);
    CHECK(line == "status=error");
    fs::remove(rec);
  }

  // NN table (P4a): --nn-table attaches a momentum-space pair potential;
  // the CSV force label and the record carry the table provenance.
  {
    const fs::path table = fs::path(GAUSSCODE_SOURCE_DIR) /
                           "cpp/tests/fixtures/nn/mmwly_600_lo.txt";
    if (fs::exists(table)) {
      const fs::path csv = tempCsv("nn");
      const fs::path rec = tempCsv("nnrec");
      const int rc =
          runCli("deuteron --basis \"" + fixture.string() + "\" --nn-table \"" +
                     table.string() + "\" --record \"" + rec.string() + "\"",
                 csv);
      CHECK(rc == 0);
      const auto rows = readCsv(csv);
      fs::remove(csv);
      if (rc == 0 && rows.size() == 2 && rows[1].size() == 16)
        CHECK(rows[1][12] == "separable+nn");
      std::ifstream in(rec);
      std::string line;
      std::getline(in, line);
      CHECK(line.find(" nn_table_sha256=") != std::string::npos);
      CHECK(line.find(" nn_preset=mmwly_600 nn_order=0 ") != std::string::npos);
      fs::remove(rec);
    }
  }

  if (large) {
    // All six rows of examples/deuteron.csv.
    const auto deuteron =
        readCsv(fs::path(GAUSSCODE_SOURCE_DIR) / "examples" / "deuteron.csv");
    CHECK(deuteron.size() == 7);
    const std::pair<const char *, int> deuteronCases[] = {
        {"deuteron_separable.txt", 1},    {"deuteron_local.txt", 2},
        {"deuteron_spin_3S1.txt", 3},     {"deuteron_spin_1S0.txt", 4},
        {"deuteron_calibrated_1.txt", 5}, {"deuteron_calibrated_2.txt", 6},
    };
    for (const auto &[name, row] : deuteronCases)
      checkReferenceRows(defaultDir / name, deuteron, row, 1, name);

    // The four SU(4) rows of examples/charge_radii.csv.
    const auto radii = readCsv(fs::path(GAUSSCODE_SOURCE_DIR) / "examples" /
                               "charge_radii.csv");
    CHECK(radii.size() == 7);
    struct RadiiCase {
      const char *fixture;
      int row;
    };
    const RadiiCase radiiCases[] = {
        {"triton_separable.txt", 1},  {"alpha_separable.txt", 2},
        {"triton_local.txt", 3},      {"alpha_local.txt", 4},
        {"triton_spin_local.txt", 5}, {"alpha_spin_local.txt", 6},
    };
    for (const auto &c : radiiCases)
      checkReferenceRows(defaultDir / c.fixture, radii, c.row, 1, c.fixture);

    // a6_convergence.csv: the default basis and (with the heavy fixtures)
    // the 902 and 1102 shape scans.
    const auto a6 = readCsv(fs::path(GAUSSCODE_SOURCE_DIR) / "examples" /
                            "a6_convergence.csv");
    CHECK(a6.size() == 37);
    checkReferenceRows(defaultDir / "a6_default.txt", a6, 1, 12, "a6_default");
    if (const char *heavy = std::getenv("GAUSSCODE_HEAVY_FIXTURES")) {
      const fs::path heavyDir(heavy);
      checkReferenceRows(heavyDir / "a6_902.txt", a6, 13, 12, "a6_902");
      checkReferenceRows(heavyDir / "a6_1102.txt", a6, 25, 12, "a6_1102");
    }

    // Many-body projector terms (P3): --term changes the force label and
    // the energy; malformed terms and spin-local fixtures are rejected.
    {
      const fs::path sepFixture = defaultDir / "triton_separable.txt";
      if (fs::exists(sepFixture)) {
        const fs::path csv = tempCsv("term");
        const int ok = runCli("triton --basis \"" + sepFixture.string() +
                                  "\" --term 3,2.0,-1.0",
                              csv);
        CHECK(ok == 0);
        const auto got = readCsv(csv);
        fs::remove(csv);
        if (ok == 0 && got.size() == 2 && got[1].size() == 16) {
          CHECK(got[1][12] == "separable+3b");
          CHECK(std::stod(got[1][6]) < -8.0);
        }
        CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                           "\" triton --basis \"" + sepFixture.string() +
                           "\" --term 9,1,1" + quiet)
                              .c_str()) != 0);
      }
      const fs::path spinFixture = defaultDir / "triton_spin_local.txt";
      if (fs::exists(spinFixture))
        CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                           "\" triton --basis \"" + spinFixture.string() +
                           "\" --term 3,2.0,-1.0" + quiet)
                              .c_str()) != 0);
    }

    // n-alpha channels through the CLI (no committed reference rows); the
    // a6 default rows are already covered by the a6_convergence reference
    // comparison above.
    const fs::path nalpha = defaultDir / "nalpha_reduced.txt";
    if (fs::exists(nalpha)) {
      checkFixtureRows(nalpha, "", "nalpha");
      checkFixtureRows(nalpha, "P", "nalpha_p");
      CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                         "\" n-alpha --basis \"" + nalpha.string() +
                         "\" --omega0 0" + quiet)
                            .c_str()) != 0);
    }
    const fs::path a6Default = defaultDir / "a6_default.txt";
    if (fs::exists(a6Default)) {
      CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                         "\" a6 --basis \"" + a6Default.string() +
                         "\" --omega0 0" + quiet)
                            .c_str()) != 0);
    }
  }
  return gausscode_test::finish("TestCli");
}
