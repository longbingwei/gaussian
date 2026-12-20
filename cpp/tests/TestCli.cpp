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

#include <unistd.h>

#include "gausscode/Csv.h"
#include "gausscode/EftOperators.h"
#include "gausscode/Fixture.h"
#include "gausscode/Momentum.h"
#include "gausscode/OperatorInventory.h"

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
    std::string field;
    bool quoted = false;
    for (size_t i = 0; i < line.size(); ++i) {
      const char c = line[i];
      if (quoted) {
        if (c == '"') {
          if (i + 1 < line.size() && line[i + 1] == '"') {
            field += '"';
            ++i;
          } else {
            quoted = false;
          }
        } else {
          field += c;
        }
      } else if (c == '"') {
        quoted = true;
      } else if (c == ',') {
        fields.push_back(field);
        field.clear();
      } else {
        field += c;
      }
    }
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

std::string readFirstLine(const fs::path &path) {
  std::ifstream in(path);
  std::string line;
  std::getline(in, line);
  return line;
}

void writeFile(const fs::path &path, const std::string &text) {
  std::ofstream out(path);
  out << text;
}

void writeTritonExplicitFixture(const fs::path &path, double rangeFm,
                                double strengthMev, double spinMev,
                                bool withManyBodyTerms) {
  std::ostringstream out;
  out << "# fewbody-cg basis fixture v4\n"
      << "system triton\n"
      << "A 3\n"
      << "channel 0\n"
      << "sector 0 1 1 1 1\n"
      << "force spin-local " << formatDouble(rangeFm) << " "
      << formatDouble(strengthMev) << " " << formatDouble(spinMev) << "\n"
      << "kernel_force spin-local " << formatDouble(rangeFm) << " "
      << formatDouble(strengthMev) << " " << formatDouble(spinMev) << "\n"
      << "physconst hbarC=197.3269804 mN=939.0 mpi=138.03 gA=1.29 "
         "fpi=92.4 massP=938.27208943 r_proton=0.84075 "
         "r2_neutron=-0.1155\n"
      << "overlap_tolerance 1e-8\ndiagonal_floor 0.0\n"
      << "traps 0.0\nlevels 1\nshapes 2\n"
      << "widths\n"
      << "1.1 0.4 0.4 0.9\n"
      << "0.7 -0.25 -0.25 1.3\n"
      << "directions\n"
      << "1.0 0.0\n"
      << "0.6 0.8\n";
  if (withManyBodyTerms)
    out << "term 3 2.0 -5.0 1\n"
        << "term 4 1.5 2.0 2\n";
  writeFile(path, out.str());
}

void writeAlphaExplicitFixture(const fs::path &path, double rangeFm,
                               double strengthMev) {
  std::ostringstream out;
  out << "# fewbody-cg basis fixture v4\n"
      << "system alpha\n"
      << "A 4\n"
      << "channel 0\n"
      << "sector 0 0 0 0 1\n"
      << "force spin-local " << formatDouble(rangeFm) << " "
      << formatDouble(strengthMev) << " 0.0\n"
      << "kernel_force spin-local " << formatDouble(rangeFm) << " "
      << formatDouble(strengthMev) << " 0.0\n"
      << "physconst hbarC=197.3269804 mN=939.0 mpi=138.03 gA=1.29 "
         "fpi=92.4 massP=938.27208943 r_proton=0.84075 "
         "r2_neutron=-0.1155\n"
      << "overlap_tolerance 1e-8\ndiagonal_floor 0.0\n"
      << "traps 0.0\nlevels 1\nshapes 2\n"
      << "widths\n"
      << "0.9 0.25 0.1 0.25 1.1 0.15 0.1 0.15 0.8\n"
      << "0.6 -0.15 0.05 -0.15 1.3 0.1 0.05 0.1 1.0\n"
      << "directions\n"
      << "1.0 0.0 0.0\n"
      << "0.0 1.0 0.0\n";
  writeFile(path, out.str());
}

void writeAnalyticTables(const fs::path &dir, int n, int nTail) {
  const EftRegulator reg{600.0, 2, 197.3269804};
  const RadialGrid grid = glTailGrid(n, nTail, reg.lambdaFm());
  // The inventory OPE-central operator uses only 1S0/3S1; clear the
  // SD/DS/D3D1 projection blocks so the table file carries only the
  // required Hermitian blocks.
  NNTable opeCentral =
      eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Central, 12);
  opeCentral.sd.clear();
  opeCentral.ds.clear();
  opeCentral.d3d1.clear();
  writeNNTable((dir / "ope_central.txt").string(), opeCentral);
  writeNNTable(
      (dir / "ope_tensor.txt").string(),
      eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Tensor, 12));
  const EftContactCoefficients unitS{1.0, 0.0, 0.0, 0.0};
  const EftContactCoefficients unitT{0.0, 1.0, 0.0, 0.0};
  const EftContactCoefficients unitSD{0.0, 0.0, 0.0, 1.0};
  writeNNTable((dir / "unit_s.txt").string(),
               eftContactTable(grid, unitS, reg));
  writeNNTable((dir / "unit_t.txt").string(),
               eftContactTable(grid, unitT, reg));
  writeNNTable((dir / "unit_sd.txt").string(),
               eftContactTable(grid, unitSD, reg));
  writeNNTable((dir / "separable_unit.txt").string(),
               separableTable(grid, 1.0, 1.77479439));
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

  // R62b/R63: basis_hash validation/non-perturbative --iterate-tensor,
  // SU(4) spatial SVM with --nn-table and its record provenance.
  {
    const fs::path dir =
        fs::temp_directory_path() /
        ("gausscode_cli_r63_" + std::to_string((long long)getpid()));
    fs::remove_all(dir);
    fs::create_directories(dir);
    const fs::path deut = fs::path(GAUSSCODE_SOURCE_DIR) /
                          "cpp/tests/fixtures/deuteron_small_separable.txt";
    // Non-perturbative --iterate-tensor is rejected (R62b).
    CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                       "\" deuteron --basis \"" + deut.string() +
                       "\" --iterate-tensor" + quiet)
                          .c_str()) != 0);
    // --nn-table in the SU(4) spatial SVM (R63).
    const RadialGrid g = glTailGrid(64, 48, 12.0);
    const Interaction sep = defaultInteraction("separable");
    const NNTable table = separableTable(g, sep.strengthMev, sep.rangeFm);
    const fs::path tablePath = dir / "sep_table.txt";
    writeNNTable(tablePath.string(), table);
    const NNTable tableOnDisk = readNNTable(tablePath.string());
    const fs::path nnOut = dir / "nn_svm.txt";
    const fs::path nnRec = dir / "nn_svm.rec";
    CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                       "\" svm deuteron --basis \"" + deut.string() +
                       "\" --nn-table \"" + tablePath.string() + "\" --out \"" +
                       nnOut.string() +
                       "\" --shapes 8 --batch 2 --seed 233 --record \"" +
                       nnRec.string() + "\"" + quiet)
                          .c_str()) == 0);
    const Fixture nnFx = readFixture(nnOut.string());
    const Fixture deutFx = readFixture(deut.string());
    CHECK(nnFx.shapes >= deutFx.shapes);
    const std::string nnLine = readFirstLine(nnRec);
    CHECK(nnLine.find(" h0=nn_table ") != std::string::npos);
    CHECK(nnLine.find(" nn_table_sha256=" + tableOnDisk.sha256) !=
          std::string::npos);
    CHECK(nnLine.find(" nn_preset=") != std::string::npos);
    CHECK(nnLine.find(" nn_order=0 ") != std::string::npos);
    CHECK(nnLine.find(" nn_consumed_blocks=3S1 ") != std::string::npos);
    CHECK(nnLine.find(" nn_ignored_blocks=") != std::string::npos);
    CHECK(nnLine.find(" basis_hash=" + fixtureBasisHash(nnFx.basis, nullptr)) !=
          std::string::npos);
    CHECK(nnLine.find(" input_basis_hash=" + (deutFx.basisHash.empty()
                                                  ? std::string("-")
                                                  : deutFx.basisHash)) !=
          std::string::npos);
    // --nn-table cannot be combined with --inventory.
    const fs::path inv = dir / "nn.inv";
    writeFile(inv, "gausscode operator inventory v1\n"
                   "prescription = table-driven\n"
                   "pieces = incremental\n"
                   "term label=nn-lo kind=NNTablePotential order=0 strength=1 "
                   "regulator=gaussian source=fdv2 table=" +
                       (fs::path(GAUSSCODE_SOURCE_DIR) /
                        "cpp/tests/fixtures/nn/pionlessG_600_lo.txt")
                           .string() +
                       "\n");
    CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                       "\" svm deuteron --basis \"" + deut.string() +
                       "\" --nn-table \"" + tablePath.string() +
                       "\" --inventory \"" + inv.string() + "\" --out \"" +
                       (dir / "bad_nn.txt").string() + "\"" + quiet)
                          .c_str()) != 0);
    fs::remove_all(dir);
  }

  // P6c-3 perturbative CLI: inventory file, perturbative CSV columns and
  // ordering/iterated-term record fields. The SU(4)-study inventory uses
  // the R39/R42 regression fixtures and pins; the PPI-inspired inventory
  // (with iterated 4NF and a singlet separable shift in W1) reproduces the
  // TestPpiH0 driver numbers. The SU(4) run goes through a job file with
  // the conjugate-gradient reduced solver; an explicit W2 placement checks
  // the W1+W2 record and CSV fields.
  {
    const fs::path dir =
        fs::temp_directory_path() /
        ("gausscode_cli_perturbative_" + std::to_string((long long)getpid()));
    fs::remove_all(dir);
    fs::create_directories(dir);
    const std::string gaussReg = "gaussian2:Lambda=600MeV";
    const std::string physconstFoo = "# fewbody-cg basis fixture v4\n";

    // --- SU(4)-study inventory with OPE + derivative contacts in W1 ---
    writeAnalyticTables(dir, 16, 8);
    const fs::path su4Fixture = dir / "triton_su4.txt";
    writeTritonExplicitFixture(su4Fixture, 2.06472, -33.801424, 0.0, false);
    const std::string su4Inv =
        std::string("gausscode operator inventory v1\n") +
        "prescription = su4-study\n" +
        "term label=nn-common kind=NNCommon order=0 strength=-33.801424 "
        "range_fm=2.06472 fitted=yes regulator=none source=default-local\n" +
        "term label=ope-central kind=OPE channel=central order=0 strength=1.0 "
        "regulator=" +
        gaussReg +
        " source=analytic-ope "
        "table=ope_central.txt\n" +
        "term label=ope-tensor kind=OPE channel=tensor order=0 strength=1.0 "
        "regulator=" +
        gaussReg +
        " source=analytic-ope "
        "table=ope_tensor.txt\n" +
        "term label=c2s kind=DerivativeContact channel=1S0 order=1 "
        "strength=-0.5 regulator=" +
        gaussReg +
        " source=analytic-contacts "
        "table=unit_s.txt\n" +
        "term label=c2t kind=DerivativeContact channel=3S1 order=1 "
        "strength=-0.5 regulator=" +
        gaussReg +
        " source=analytic-contacts "
        "table=unit_t.txt\n" +
        "term label=c2sd kind=DerivativeContact channel=SD order=1 "
        "strength=0.3 regulator=" +
        gaussReg +
        " source=analytic-contacts "
        "table=unit_sd.txt\n";
    const fs::path su4Inventory = dir / "su4.inv";
    writeFile(su4Inventory, su4Inv);
    {
      const fs::path job = dir / "su4.job";
      const fs::path csv = dir / "su4.csv";
      const fs::path rec = dir / "su4.record";
      std::ostringstream jt;
      jt << "system = triton\n"
         << "basis = " << su4Fixture.string() << "\n"
         << "inventory = " << su4Inventory.string() << "\n"
         << "sector = 0,1,1,1,1\n"
         << "omega0 = 0.0\n"
         << "csv = " << csv.string() << "\n"
         << "record = " << rec.string() << "\n"
         << "pt_solver = cg\n"
         << "pt_cg_tol = 1e-11\n"
         << "pt_cg_max_iterations = 200\n";
      writeFile(job, jt.str());
      const std::string cmd = std::string("\"") + GAUSSCODE_BINARY +
                              "\" job \"" + job.string() + "\" " + quiet;
      CHECK(std::system(cmd.c_str()) == 0);
      const auto rows = readCsv(csv);
      CHECK(rows.size() == 2);
      if (rows.size() == 2) {
        CHECK(rows[0].size() == 41);
        CHECK(rows[0][0] == "system" && rows[0][4 + 1] == "reference_rank" &&
              rows[0][12] == "e2_mev" && rows[0][22] == "prescription" &&
              rows[0][24] == "iteration" && rows[0][25] == "response_svm" &&
              rows[0][26] == "response_svm_kets" && rows[0][27] == "e_lo_mev" &&
              rows[0][28] == "e_nlo_mev" && rows[0][29] == "e_n2lo_mev" &&
              rows[0][30] == "delta_e_nlo_mev" &&
              rows[0][31] == "delta_e_n2lo_mev" &&
              rows[0][32] == "d_wave_probability" &&
              rows[0][33] == "tensor_mode" && rows[0][34] == "pieces" &&
              rows[0][35] == "lo_table_sha256" &&
              rows[0][36] == "nlo_table_sha256" &&
              rows[0][37] == "n2lo_table_sha256" &&
              rows[0][38] == "consumed_blocks" &&
              rows[0][39] == "ignored_blocks" &&
              rows[0][40] == "reference_blocks");
        if (rows[0].size() == 41 && rows[1].size() == 41) {
          const auto &r = rows[1];
          CHECK(r[0] == "triton");
          CHECK(r[1].find("A=3 L=0") != std::string::npos);
          CHECK_CLOSE(std::stod(r[2]), 0.0, 1e-14);
          CHECK(std::stoi(r[3]) == 0);
          CHECK(std::stoi(r[4]) == 2);
          CHECK(std::stoi(r[5]) > 0);
          CHECK(std::stoi(r[6]) >= std::stoi(r[5]));
          CHECK(std::stoi(r[7]) == std::stoi(r[6]) - 1);
          CHECK_CLOSE(std::stod(r[8]), -5.137711, 2e-5 * 5.137711);
          CHECK_CLOSE(std::stod(r[9]), 3.577105, 2e-5 * 3.577105);
          CHECK_CLOSE(std::stod(r[10]), 0.0, 1e-10);
          CHECK_CLOSE(std::stod(r[11]), -0.970023, 2e-5 * 0.970023);
          CHECK_CLOSE(std::stod(r[12]), -0.970023, 2e-5 * 0.970023);
          CHECK_CLOSE(std::stod(r[13]), -5.137711 + 3.577105 - 0.970023,
                      2e-5 * 5.137711);
          CHECK_CLOSE(std::stod(r[14]), 2.14446, 2e-5 * 2.14446);
          CHECK_CLOSE(std::stod(r[15]), 0.013336, 2e-5);
          CHECK_CLOSE(std::stod(r[16]), 2.14446, 2e-5 * 2.14446);
          CHECK_CLOSE(std::stod(r[17]), 0.013336, 2e-5);
          CHECK_CLOSE(std::stod(r[18]), 2.26003, 2e-5 * 2.26003);
          CHECK_CLOSE(std::stod(r[19]), 0.012654, 2e-5);
          CHECK(r[20] == "false");
          CHECK(std::stoi(r[21]) == 0);
          CHECK(r[22] == "su4-study");
          CHECK(r[23] == "none");
          CHECK(r[24] == "W1-only");
          CHECK(r[25] == "off" && std::stoi(r[26]) == 0);
        }
      }
      const std::string rline = readFirstLine(rec);
      CHECK(rline.find(" mode=perturbative ") != std::string::npos);
      CHECK(rline.find(" inventory_sha256=") != std::string::npos);
      CHECK(rline.find(" inventory_tables=c2s:") != std::string::npos);
      CHECK(rline.find(" inventory_tables_sha256=") != std::string::npos);
      CHECK(rline.find(" prescription=su4-study ") != std::string::npos);
      CHECK(rline.find(" iterated=nn-common(LO) ") != std::string::npos);
      CHECK(rline.find(" w1=c2s(NLO),c2sd(NLO),c2t(NLO),ope-central(LO),"
                       "ope-tensor(LO) ") != std::string::npos);
      CHECK(rline.find(" w2=none ") != std::string::npos);
      CHECK(rline.find(" 4nf=none ") != std::string::npos);
      CHECK(rline.find(" iteration=W1-only ") != std::string::npos);
      CHECK(
          rline.find(" ordering=prescription=su4-study;iterated=nn-common(LO);"
                     "w1=c2s(NLO),c2sd(NLO),c2t(NLO),ope-central(LO),"
                     "ope-tensor(LO);w2=none;4nf=none;iteration=W1-only ") !=
          std::string::npos);
      CHECK(rline.find(" pt_solver=cg ") != std::string::npos);
      CHECK(rline.find(" pt_cg_tol=1e-11 ") != std::string::npos);
      CHECK(rline.find(" pt_cg_max_iterations=200 ") != std::string::npos);
      CHECK(rline.find(" status=ok") != std::string::npos);
    }
    // Explicit W2 placement of c2s: W1+W2 record, direct W2 in CSV.
    {
      const std::string needle =
          "term label=c2s kind=DerivativeContact channel=1S0 order=1 "
          "strength=-0.5 regulator=" +
          gaussReg + " source=analytic-contacts table=unit_s.txt";
      const std::string shifted = needle + " placement=W2";
      CHECK(su4Inv.find(needle) != std::string::npos);
      std::string w2Inv = su4Inv;
      w2Inv.replace(w2Inv.find(needle), needle.size(), shifted);
      const fs::path inv = dir / "su4_w2.inv";
      writeFile(inv, w2Inv);
      const fs::path csv = dir / "su4_w2.csv";
      const fs::path rec = dir / "su4_w2.record";
      const int rc = runCli("triton --basis \"" + su4Fixture.string() +
                                "\" --inventory \"" + inv.string() +
                                "\" --record \"" + rec.string() + "\"",
                            csv);
      CHECK(rc == 0);
      const auto rows = readCsv(csv);
      CHECK(rows.size() == 2 && rows[1].size() == 41);
      if (rows.size() == 2 && rows[1].size() == 41) {
        const auto &r = rows[1];
        CHECK(r[20] == "true");
        CHECK(std::fabs(std::stod(r[10])) > 1e-4);
        CHECK_CLOSE(std::stod(r[12]), std::stod(r[10]) + std::stod(r[11]),
                    1e-10 * std::max(1.0, std::fabs(std::stod(r[12]))));
        CHECK(r[24] == "W1+W2");
      }
      const std::string rline = readFirstLine(rec);
      CHECK(rline.find(" w2=c2s(NLO) ") != std::string::npos);
      CHECK(rline.find(" iteration=W1+W2 ") != std::string::npos);
      CHECK(rline.find(" pt_solver=dense ") != std::string::npos);
    }

    // Alpha through the same SU(4) inventory (L=0 S=0,T=0; L=2 S'=2
    // channel from the fixture directions); alpha point-proton equals
    // matter radius and the charge radius carries the one-body correction.
    {
      const fs::path alphaFixture = dir / "alpha_su4.txt";
      writeAlphaExplicitFixture(alphaFixture, 2.06472, -33.801424);
      const fs::path csv = dir / "alpha_su4.csv";
      const int rc =
          runCli("alpha --basis \"" + alphaFixture.string() +
                     "\" --inventory \"" + su4Inventory.string() + "\"",
                 csv);
      CHECK(rc == 0);
      const auto rows = readCsv(csv);
      CHECK(rows.size() == 2 && rows[1].size() == 41);
      if (rows.size() == 2 && rows[1].size() == 41) {
        const auto &r = rows[1];
        CHECK(r[0] == "alpha");
        CHECK(r[1].find("A=4 L=0") != std::string::npos);
        CHECK_CLOSE(std::stod(r[8]), -16.611703, 2e-5 * 16.611703);
        CHECK_CLOSE(std::stod(r[9]), 7.177907, 2e-5 * 7.177907);
        CHECK_CLOSE(std::stod(r[12]), -2.150025, 2e-5 * 2.150025);
        CHECK_CLOSE(std::stod(r[14]), 2.26656, 2e-5 * 2.26656);
        CHECK_CLOSE(std::stod(r[15]), 0.013855, 2e-5);
        CHECK_CLOSE(std::stod(r[16]), 2.26656, 2e-5 * 2.26656);
        CHECK_CLOSE(std::stod(r[17]), 0.013855, 2e-5);
        CHECK_CLOSE(std::stod(r[18]), 2.40038, 2e-5 * 2.40038);
        CHECK_CLOSE(std::stod(r[19]), 0.013083, 2e-5);
        CHECK(r[22] == "su4-study");
        CHECK(r[24] == "W1-only");
        CHECK(r[25] == "off" && std::stoi(r[26]) == 0);
      }
    }

    // O33: Model4NF placed in W1 through the CLI alpha inventory.
    {
      const fs::path alphaFixture = dir / "alpha_su4.txt";
      const fs::path inv = dir / "su4_4nf_w1.inv";
      writeFile(inv, su4Inv +
                         "term label=4nf kind=Model4NF order=1 strength=2.0 "
                         "kappa_fm2=1.2 placement=W1 regulator=none "
                         "source=model\n");
      const fs::path csv = dir / "alpha_4nf_w1.csv";
      const fs::path rec = dir / "alpha_4nf_w1.record";
      const int rc = runCli("alpha --basis \"" + alphaFixture.string() +
                                "\" --inventory \"" + inv.string() +
                                "\" --record \"" + rec.string() + "\"",
                            csv);
      CHECK(rc == 0);
      const auto rows = readCsv(csv);
      CHECK(rows.size() == 2 && rows[1].size() == 41);
      if (rows.size() == 2 && rows[1].size() == 41) {
        const auto &r = rows[1];
        CHECK(r[0] == "alpha");
        CHECK(r[22] == "su4-study");
        CHECK(r[23] == "W1");
        CHECK(r[24] == "W1-only");
        CHECK_CLOSE(std::stod(r[10]), 0.0, 1e-10);
        CHECK(std::fabs(std::stod(r[9]) - 7.177907) > 1e-4);
      }
      const std::string rline = readFirstLine(rec);
      CHECK(rline.find(" 4nf=W1 ") != std::string::npos);
      CHECK(rline.find(" w1=4nf(NLO),") != std::string::npos);
      CHECK(rline.find(" status=ok") != std::string::npos);
    }

    // P8b-2: response-state SVM through the perturbative CLI/CSV/record.
    {
      const fs::path csv = dir / "su4_svm.csv";
      const fs::path rec = dir / "su4_svm.record";
      const int rc =
          runCli("triton --basis \"" + su4Fixture.string() +
                     "\" --inventory \"" + su4Inventory.string() +
                     "\" --response-svm --record \"" + rec.string() + "\"",
                 csv);
      CHECK(rc == 0);
      const auto rows = readCsv(csv);
      CHECK(rows.size() == 2 && rows[1].size() == 41);
      if (rows.size() == 2 && rows[1].size() == 41) {
        const auto &r = rows[1];
        CHECK_CLOSE(std::stod(r[11]), -0.970023, 2e-5 * 0.970023);
        CHECK_CLOSE(std::stod(r[12]), -0.970023, 2e-5 * 0.970023);
        CHECK(r[25] != "off" && std::stoi(r[26]) > 0);
      }
      const std::string rline = readFirstLine(rec);
      CHECK(rline.find(" response_svm=on ") != std::string::npos);
      CHECK(rline.find(" response_svm_status=") != std::string::npos);
      CHECK(rline.find(" response_svm_kets=") != std::string::npos);
      CHECK(rline.find(" response_svm_candidates=") != std::string::npos);
    }

    // R55: new response candidates beyond the retained space.
    {
      const fs::path cw = dir / "resp_cand_w.txt";
      const fs::path cd = dir / "resp_cand_d.txt";
      writeFile(cw, "1.3 0.45 0.45 1.05\n0.8 -0.28 -0.28 1.45\n");
      writeFile(cd, "1.0 0.0\n0.6 0.8\n");
      const fs::path cf = dir / "resp_cand.txt";
      const std::string imp =
          std::string("\"") + GAUSSCODE_BINARY +
          "\" basis import triton --kind spin-local --out \"" + cf.string() +
          "\" --widths \"" + cw.string() + "\" --directions \"" + cd.string() +
          "\" > /dev/null 2>&1";
      CHECK(std::system(imp.c_str()) == 0);
      const fs::path csv = dir / "su4_respcand.csv";
      const fs::path rec = dir / "su4_respcand.record";
      const int rc = runCli("triton --basis \"" + su4Fixture.string() +
                                "\" --inventory \"" + su4Inventory.string() +
                                "\" --response-candidates \"" + cf.string() +
                                "\" --record \"" + rec.string() + "\"",
                            csv);
      CHECK(rc == 0);
      const auto rows = readCsv(csv);
      CHECK(rows.size() == 2 && rows[1].size() == 41);
      if (rows.size() == 2 && rows[1].size() == 41) {
        const auto &r = rows[1];
        // New L=2 response shapes lower the iterated E2 beyond the
        // base-basis pin (-0.970023 MeV).
        CHECK(std::stod(r[11]) < -0.970023 - 1e-4);
        CHECK_CLOSE(std::stod(r[12]), std::stod(r[11]), 1e-10);
        CHECK(r[25] != "off" && std::stoi(r[26]) > 0);
      }
      const std::string rline = readFirstLine(rec);
      CHECK(rline.find(" response_svm=on ") != std::string::npos);
      CHECK(rline.find(" response_shapes_status=") != std::string::npos);
      CHECK(rline.find(" response_shapes_selected=") != std::string::npos);
      CHECK(rline.find(" response_shapes_candidates=") != std::string::npos);
    }

    // --- PPI-inspired inventory (R42 PPI driver row) ---
    writeAnalyticTables(dir, 24, 8);
    const double Rppi = 1.77479439;
    const fs::path ppiFixture = dir / "triton_ppi.txt";
    writeTritonExplicitFixture(ppiFixture, Rppi, -12.0, 0.0, true);
    const std::string ppiInv =
        std::string("gausscode operator inventory v1\n") +
        "# PPI-inspired counting with iterated 4NF and a singlet shift\n" +
        "prescription = ppi-inspired\n" +
        "term label=nn-lo-singlet kind=NNSinglet order=0 strength=-17.0 "
        "range_fm=1.77479439 fitted=yes regulator=separable "
        "source=separable-table\n" +
        "term label=nn-lo-triplet kind=NNTriplet order=0 strength=-9.0 "
        "range_fm=1.77479439 fitted=yes regulator=separable "
        "source=separable-table\n" +
        "term label=3nf kind=Scalar3NF order=0 strength=-5.0 kappa_fm2=2.0 "
        "fitted=yes regulator=none source=model\n" +
        "term label=ope-central kind=OPE channel=central order=0 strength=1.0 "
        "fitted=yes regulator=" +
        gaussReg +
        " source=analytic-ope "
        "table=ope_central.txt\n" +
        "term label=ope-tensor kind=OPE channel=tensor order=0 strength=1.0 "
        "fitted=yes regulator=" +
        gaussReg +
        " source=analytic-ope "
        "table=ope_tensor.txt\n" +
        "term label=c2s kind=DerivativeContact channel=1S0 order=1 "
        "strength=-0.4 fitted=yes regulator=" +
        gaussReg + " source=analytic-contacts table=unit_s.txt\n" +
        "term label=c2t kind=DerivativeContact channel=3S1 order=1 "
        "strength=-0.4 fitted=yes regulator=" +
        gaussReg + " source=analytic-contacts table=unit_t.txt\n" +
        "term label=c2sd kind=DerivativeContact channel=SD order=1 "
        "strength=0.25 fitted=yes regulator=" +
        gaussReg + " source=analytic-contacts table=unit_sd.txt\n" +
        "term label=shift-singlet kind=FittedShift order=1 strength=-0.5 "
        "fitted=yes shifts=nn-lo-singlet regulator=separable source=fit "
        "table=separable_unit.txt\n" +
        "term label=4nf kind=Model4NF order=1 strength=2.0 kappa_fm2=1.5 "
        "placement=H0 regulator=none source=model\n";
    const fs::path ppiInventory = dir / "ppi.inv";
    writeFile(ppiInventory, ppiInv);
    {
      const fs::path csv = dir / "ppi.csv";
      const fs::path rec = dir / "ppi.record";
      const int rc = runCli("triton --basis \"" + ppiFixture.string() +
                                "\" --inventory \"" + ppiInventory.string() +
                                "\" --record \"" + rec.string() + "\"",
                            csv);
      CHECK(rc == 0);
      const auto rows = readCsv(csv);
      CHECK(rows.size() == 2 && rows[1].size() == 41);
      if (rows.size() == 2 && rows[1].size() == 41) {
        const auto &r = rows[1];
        CHECK_CLOSE(std::stod(r[8]), -1.498567, 2e-5 * 1.498567);
        CHECK_CLOSE(std::stod(r[9]), 5.599964, 2e-5 * 5.599964);
        CHECK_CLOSE(std::stod(r[10]), 0.0, 1e-10);
        CHECK_CLOSE(std::stod(r[11]), -1.606509, 2e-5 * 1.606509);
        CHECK_CLOSE(std::stod(r[12]), -1.606509, 2e-5 * 1.606509);
        CHECK_CLOSE(std::stod(r[14]), 1.86052, 2e-5 * 1.86052);
        CHECK_CLOSE(std::stod(r[15]), 0.019945, 2e-5);
        CHECK_CLOSE(std::stod(r[16]), 1.93765, 2e-5 * 1.93765);
        CHECK_CLOSE(std::stod(r[17]), 0.025285, 2e-5);
        CHECK_CLOSE(std::stod(r[18]), 2.06483, 2e-5 * 2.06483);
        CHECK_CLOSE(std::stod(r[19]), 0.023727, 2e-5);
        CHECK(r[20] == "false");
        CHECK(std::stoi(r[21]) == 0);
        CHECK(r[22] == "ppi-inspired");
        CHECK(r[23] == "H0");
        CHECK(r[24] == "W1-only");
      }
      const std::string rline = readFirstLine(rec);
      CHECK(rline.find(" prescription=ppi-inspired ") != std::string::npos);
      CHECK(rline.find(" iterated=3nf(LO),4nf(NLO),nn-lo-singlet(LO),"
                       "nn-lo-triplet(LO) ") != std::string::npos);
      CHECK(rline.find(" w1=c2s(NLO),c2sd(NLO),c2t(NLO),ope-central(LO),"
                       "ope-tensor(LO),shift-singlet(NLO) ") !=
            std::string::npos);
      CHECK(rline.find(" w2=none ") != std::string::npos);
      CHECK(rline.find(" 4nf=H0 ") != std::string::npos);
      CHECK(rline.find(" iteration=W1-only ") != std::string::npos);
      CHECK(rline.find(" ordering=prescription=ppi-inspired;iterated=3nf(LO),"
                       "4nf(NLO),nn-lo-singlet(LO),nn-lo-triplet(LO);"
                       "w1=c2s(NLO),c2sd(NLO),c2t(NLO),ope-central(LO),"
                       "ope-tensor(LO),shift-singlet(NLO);w2=none;4nf=H0;"
                       "iteration=W1-only ") != std::string::npos);
      CHECK(rline.find(" status=ok") != std::string::npos);
    }

    // --- error paths ---
    {
      // Missing sector, non-L=0 sector, levels > 1, wrong system,
      // --nn-table combined with --inventory and a malformed inventory.
      const fs::path rec = dir / "err.record";
      const std::string base = "triton --basis \"" + ppiFixture.string() +
                               "\" --inventory \"" + ppiInventory.string() +
                               "\" --record \"" + rec.string() + "\" " + quiet;
      CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY + "\" " + base +
                         " --sector 2,3,1,1,1")
                            .c_str()) != 0);
      CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                         "\" deuteron --basis \"" + fixture.string() +
                         "\" --inventory \"" + su4Inventory.string() + "\" " +
                         quiet)
                            .c_str()) != 0);
      CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY + "\" " + base +
                         " --levels 2")
                            .c_str()) != 0);
      CHECK(
          std::system((std::string("\"") + GAUSSCODE_BINARY + "\" triton" +
                       " --basis \"" + ppiFixture.string() + "\" --sector " +
                       "0,1,1,1,1 --inventory \"" + ppiInventory.string() +
                       "\" --nn-table \"" + std::string(GAUSSCODE_SOURCE_DIR) +
                       "/cpp/tests/fixtures/nn/mmwly_600_lo.txt\" " + quiet)
                          .c_str()) != 0);
      CHECK(readFirstLine(rec) == "status=error");
      // Missing sector on a fixture without a sector line: write a v3
      // fixture (no sector) and check the explicit error.
      const fs::path noSector = dir / "triton_v3.txt";
      writeTritonExplicitFixture(noSector, 2.06472, -33.801424, 0.0, false);
      {
        std::ifstream in(noSector);
        std::ostringstream text;
        text << in.rdbuf();
        std::string t = text.str();
        t.replace(t.find("v4"), 2, "v3");
        const std::string sectorLine = "sector 0 1 1 1 1\n";
        const size_t pos = t.find(sectorLine);
        if (pos != std::string::npos)
          t.erase(pos, sectorLine.size());
        writeFile(noSector, t);
      }
      CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                         "\" triton --basis \"" + noSector.string() +
                         "\" --inventory \"" + su4Inventory.string() + "\" " +
                         quiet)
                            .c_str()) != 0);
      const fs::path badInv = dir / "bad.inv";
      writeFile(badInv, "gausscode operator inventory v1\n"
                        "prescription = su4-study\n"
                        "term label=x kind=NoSuchKind order=0 strength=1\n");
      CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                         "\" triton --basis \"" + su4Fixture.string() +
                         "\" --sector 0,1,1,1,1 --inventory \"" +
                         badInv.string() + "\" " + quiet)
                            .c_str()) != 0);
      const fs::path dupInv = dir / "dup.inv";
      writeFile(dupInv, "gausscode operator inventory v1\n"
                        "prescription = su4-study\n"
                        "term label=x kind=NNCommon order=0 strength=1 "
                        "strength=2 range_fm=1.0 regulator=none source=none\n");
      CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                         "\" triton --basis \"" + su4Fixture.string() +
                         "\" --sector 0,1,1,1,1 --inventory \"" +
                         dupInv.string() + "\" " + quiet)
                            .c_str()) != 0);
    }

    // P6d-2 (R58): table-driven inventory through the perturbative CLI.
    {
      const fs::path nnDir =
          fs::path(GAUSSCODE_SOURCE_DIR) / "cpp/tests/fixtures/nn";
      const fs::path tfix = dir / "triton_table.txt";
      writeTritonExplicitFixture(tfix, 2.06472, 0.0, 0.0, false);
      const std::string tableInv =
          std::string("gausscode operator inventory v1\n") +
          "prescription = table-driven\n"
          "pieces = incremental\n"
          "term label=nn-lo kind=NNTablePotential order=0 strength=1 "
          "regulator=gaussian source=fdv2 table=" +
          (nnDir / "pionlessG_600_lo.txt").string() +
          "\nterm label=nn-nlo kind=NNTablePotential order=1 strength=1 "
          "regulator=gaussian source=fdv2 table=" +
          (nnDir / "pionlessG_600_nlo.txt").string() +
          "\nterm label=nn-n2lo kind=NNTablePotential order=2 strength=1 "
          "regulator=gaussian source=fdv2 table=" +
          (nnDir / "pionlessG_600_n2lo.txt").string() + "\n";
      const fs::path tInv = dir / "table.inv";
      writeFile(tInv, tableInv);
      const fs::path csv = dir / "table.csv";
      const fs::path rec = dir / "table.record";
      const fs::path rep = dir / "table.report";
      const int rc =
          runCli("triton --basis \"" + tfix.string() +
                     "\" --sector 0,1,1,1,1 --inventory \"" + tInv.string() +
                     "\" --record \"" + rec.string() + "\" --pt-report \"" +
                     rep.string() + "\" " + quiet,
                 csv);
      CHECK(rc == 0);
      const auto rows = readCsv(csv);
      CHECK(rows.size() == 2);
      if (rows.size() == 2 && rows[0].size() == 41 && rows[1].size() == 41) {
        const auto &r = rows[1];
        CHECK(r[22] == "table-driven");
        const double e0 = std::stod(r[8]), e1 = std::stod(r[9]);
        const double e2d = std::stod(r[10]), e2i = std::stod(r[11]);
        const double cum = std::stod(r[13]);
        CHECK_CLOSE(std::stod(r[27]), e0, 1e-12 * std::max(1.0, std::fabs(e0)));
        CHECK_CLOSE(std::stod(r[28]), e0 + e1,
                    1e-12 * std::max(1.0, std::fabs(e0 + e1)));
        CHECK_CLOSE(std::stod(r[29]), cum,
                    1e-12 * std::max(1.0, std::fabs(cum)));
        CHECK_CLOSE(std::stod(r[30]), e1, 1e-12 * std::max(1.0, std::fabs(e1)));
        CHECK_CLOSE(std::stod(r[31]), e2d + e2i,
                    1e-12 * std::max(1.0, std::fabs(e2d + e2i)));
        CHECK(r[32] == "0.0");
        CHECK(r[33] == "perturbative");
        CHECK(r[34] == "incremental");
        CHECK(r[35].size() == 64 && r[36].size() == 64 && r[37].size() == 64);
        CHECK(r[35] != r[36] && r[36] != r[37]);
        CHECK(r[38] == "1S0,3S1,SD,DS,D3D1");
        CHECK(r[39] == "none");
        CHECK(r[40] == "1");
        CHECK(std::stoi(r[21]) == 2); // N2LO SD/DS deferred tensor blocks
      }
      const std::string rline = readFirstLine(rec);
      CHECK(rline.find(" prescription=table-driven ") != std::string::npos);
      CHECK(rline.find(" pieces=incremental ") != std::string::npos);
      CHECK(rline.find(" tensor_mode=perturbative ") != std::string::npos);
      CHECK(rline.find(" d_wave_probability=0.0 ") != std::string::npos);
      CHECK(rline.find(" nn_tables=lo:") != std::string::npos);
      CHECK(rline.find(",nlo:") != std::string::npos);
      CHECK(rline.find(",n2lo:") != std::string::npos);
      CHECK(rline.find(" nn_parameters=lo:") != std::string::npos);
      CHECK(rline.find(" consumed_blocks=1S0,3S1,SD,DS,D3D1 ") !=
            std::string::npos);
      CHECK(rline.find(" ignored_blocks=none ") != std::string::npos);
      CHECK(rline.find(" reference_blocks=1 ") != std::string::npos);
      {
        std::ifstream in(rep);
        std::ostringstream text;
        text << in.rdbuf();
        const std::string report = text.str();
        CHECK(report.find("gausscode perturbative report") == 0);
        CHECK(report.find("table lo label=nn-lo order=0") != std::string::npos);
        CHECK(report.find("table nlo label=nn-nlo order=1") !=
              std::string::npos);
        CHECK(report.find("table n2lo label=nn-n2lo order=2") !=
              std::string::npos);
        CHECK(report.find("block 3S1 consumed max_abs=") != std::string::npos);
        CHECK(report.find("consumed_blocks=1S0,3S1,SD,DS,D3D1 "
                          "ignored_blocks=none") != std::string::npos);
        CHECK(report.find("tensor_mode=perturbative d_wave_probability=0.0 "
                          "reference_blocks=1") != std::string::npos);
        CHECK(report.find("e_lo_mev=") != std::string::npos);
        CHECK(report.find("e_nlo_mev=") != std::string::npos);
        CHECK(report.find("e_n2lo_mev=") != std::string::npos);
        CHECK(report.find("e1_split: nn-nlo:1S0=") != std::string::npos);
        CHECK(report.find("w2_direct_split: nn-n2lo:1S0=") !=
              std::string::npos);
        CHECK(report.find("e2_iter_split") != std::string::npos);
        CHECK(report.find("diagnostics: reference_residual=") !=
              std::string::npos);
      }
      // The fixture's non-zero Gaussian force is ignored for table-driven
      // runs (the table is the NN force): same energies as the zero-force
      // fixture.
      const fs::path tfix2 = dir / "triton_table_force.txt";
      writeTritonExplicitFixture(tfix2, 2.06472, -38.8, -5.0, false);
      const fs::path csv2 = dir / "table2.csv";
      const int rc2 = runCli("triton --basis \"" + tfix2.string() +
                                 "\" --sector 0,1,1,1,1 --inventory \"" +
                                 tInv.string() + "\" " + quiet,
                             csv2);
      CHECK(rc2 == 0);
      const auto rows2 = readCsv(csv2);
      CHECK(rows2.size() == 2 && rows2[1].size() == 41);
      if (rows.size() == 2 && rows2.size() == 2 && rows[1].size() == 41 &&
          rows2[1].size() == 41) {
        CHECK_CLOSE(std::stod(rows2[1][8]), std::stod(rows[1][8]),
                    1e-12 * std::max(1.0, std::fabs(std::stod(rows[1][8]))));
        CHECK_CLOSE(std::stod(rows2[1][9]), std::stod(rows[1][9]),
                    1e-10 * std::max(1.0, std::fabs(std::stod(rows[1][9]))));
        CHECK_CLOSE(std::stod(rows2[1][12]), std::stod(rows[1][12]),
                    1e-8 * std::max(1.0, std::fabs(std::stod(rows[1][12]))));
      }
      // Constants mismatch: run constants (hbarC via a job file) differing
      // from the table header are rejected.
      {
        const fs::path pcJob = dir / "pc_mismatch.job";
        writeFile(pcJob, std::string("system = triton\nbasis = ") +
                             tfix.string() + "\ninventory = " + tInv.string() +
                             "\nsector = 0,1,1,1,1\nhbarC = 197.0\n");
        CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY + "\" job \"" +
                           pcJob.string() + "\" " + quiet)
                              .c_str()) != 0);
      }
      // Coverage: generic 3P0 and scalar:<l> blocks are consumed by Stage C
      // (strict coverage succeeds).
      {
        const EftRegulator reg{600.0, 2, 197.3269804};
        const RadialGrid g = glTailGrid(8, 4, reg.lambdaFm());
        NNTable covT =
            eftContactTable(g, EftContactCoefficients{1.0, 0.0, 0.0, 0.0}, reg);
        covT.order = 0;
        covT.preset = "cov_test";
        covT.regulator = "gaussian";
        covT.gaussianPower = 2;
        covT.nz = 16;
        covT.lambdaRegMev = 600.0;
        covT.channels = "";
        covT.scalar = {covT.s1s0};
        const fs::path covTable = dir / "cov_table.txt";
        writeNNTable(covTable.string(), covT);
        const fs::path covInv = dir / "cov.inv";
        writeFile(covInv,
                  std::string("gausscode operator inventory v1\n") +
                      "prescription = table-driven\n"
                      "term label=cov-lo kind=NNTablePotential order=0 "
                      "strength=1 regulator=gaussian source=test table=" +
                      covTable.string() + "\n");
        const fs::path recCov = dir / "cov.record";
        const int rcWarn = runCli("triton --basis \"" + tfix.string() +
                                      "\" --sector 0,1,1,1,1 --inventory \"" +
                                      covInv.string() + "\" --record \"" +
                                      recCov.string() + "\" " + quiet,
                                  dir / "cov.csv");
        CHECK(rcWarn == 0);
        const std::string covLine = readFirstLine(recCov);
        CHECK(covLine.find(" ignored_blocks=none ") != std::string::npos);
        CHECK(
            covLine.find(" consumed_blocks=1S0,3S1,SD,DS,D3D1,3P0,scalar:0 ") !=
            std::string::npos);
        CHECK(
            std::system((std::string("\"") + GAUSSCODE_BINARY +
                         "\" triton --basis \"" + tfix.string() +
                         "\" --sector 0,1,1,1,1 --inventory \"" +
                         covInv.string() + "\" --nn-require-coverage " + quiet)
                            .c_str()) == 0);
      }
    }

    // P6d-3 (R62): schema v5 L=2 fixture, Stage B reference/response SVM
    // and production table-driven CLI rows.
    {
      const fs::path nnDir =
          fs::path(GAUSSCODE_SOURCE_DIR) / "cpp/tests/fixtures/nn";
      auto recDouble = [](const std::string &line, const std::string &key) {
        const std::string needle = " " + key + "=";
        const size_t pos = line.find(needle);
        if (pos == std::string::npos)
          return std::nan("");
        return std::stod(line.substr(pos + needle.size()));
      };
      auto invFile = [&](const fs::path &path, const std::string &lo,
                         const std::string &nlo, const std::string &n2lo) {
        std::ostringstream out;
        out << "gausscode operator inventory v1\n"
            << "prescription = table-driven\n"
            << "pieces = incremental\n"
            << "term label=nn-lo kind=NNTablePotential order=0 strength=1 "
               "regulator=gaussian source=fdv2 table="
            << lo << "\n";
        if (!nlo.empty())
          out << "term label=nn-nlo kind=NNTablePotential order=1 strength=1 "
                 "regulator=gaussian source=fdv2 table="
              << nlo << "\n";
        if (!n2lo.empty())
          out << "term label=nn-n2lo kind=NNTablePotential order=2 strength=1 "
                 "regulator=gaussian source=fdv2 table="
              << n2lo << "\n";
        writeFile(path, out.str());
      };
      // --- Triton mmwly_600: v5 import -> Stage B reference SVM -> PT+SVM.
      {
        const fs::path l0w = dir / "r62_t_l0w.txt";
        const fs::path l0d = dir / "r62_t_l0d.txt";
        const fs::path l2w = dir / "r62_t_l2w.txt";
        const fs::path l2d = dir / "r62_t_l2d.txt";
        writeFile(l0w, "1.1 0.4 0.4 0.9\n0.7 -0.25 -0.25 1.3\n");
        writeFile(l0d, "1.0 0.0\n0.6 0.8\n");
        writeFile(l2w, "0.9 0.2 0.2 1.0\n0.6 -0.1 -0.1 1.2\n");
        writeFile(l2d, "1.0 0.0\n0.0 1.0\n");
        const fs::path tV5 = dir / "r62_t_v5.txt";
        CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                           "\" basis import triton --kind spin-local --out \"" +
                           tV5.string() + "\" --widths \"" + l0w.string() +
                           "\" --directions \"" + l0d.string() +
                           "\" --sector 0,1,1,1,1 --l2-widths \"" +
                           l2w.string() + "\" --l2-directions \"" +
                           l2d.string() + "\" > /dev/null 2>&1")
                              .c_str()) == 0);
        const Fixture tv5 = readFixture(tV5.string());
        CHECK(tv5.hasL2Basis && tv5.l2Basis.shapes == 2 &&
              tv5.basisHash == fixtureBasisHash(tv5.basis, &tv5.l2Basis));
        const fs::path invM = dir / "r62_mmwly.inv";
        invFile(invM, (nnDir / "mmwly_600_lo.txt").string(),
                (nnDir / "mmwly_600_nlo.txt").string(),
                (nnDir / "mmwly_600_n2lo.txt").string());
        // A v5 fixture without --iterate-tensor stays in Stage A, using the
        // v5 L=2 basis for response channels and preserving it in SVM output.
        {
          const fs::path stageACsv = dir / "r62_t_stageA.csv";
          const fs::path stageARec = dir / "r62_t_stageA.rec";
          CHECK(runCli("triton --basis \"" + tV5.string() +
                           "\" --inventory \"" + invM.string() +
                           "\" --response-svm --record \"" +
                           stageARec.string() + "\" " + quiet,
                       stageACsv) == 0);
          const auto sarows = readCsv(stageACsv);
          CHECK(sarows.size() == 2 && sarows[1].size() == 41);
          if (sarows.size() == 2 && sarows[1].size() == 41) {
            CHECK(sarows[1][33] == "perturbative");
            CHECK(sarows[1][32] == "0.0");
            CHECK(sarows[1][40] == "1");
          }
          const std::string srec = readFirstLine(stageARec);
          CHECK(srec.find(" l2_shapes=2 ") != std::string::npos);
          CHECK(srec.find(" l2_reference_blocks=0 ") != std::string::npos);
          const fs::path stageASvm = dir / "r62_t_stageA_svm.txt";
          const fs::path stageASvmRec = dir / "r62_t_stageA_svm.rec";
          CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                             "\" svm triton --basis \"" + tV5.string() +
                             "\" --inventory \"" + invM.string() +
                             "\" --out \"" + stageASvm.string() +
                             "\" --shapes 3 --batch 1 --record \"" +
                             stageASvmRec.string() + "\" > /dev/null 2>&1")
                                .c_str()) == 0);
          const Fixture sasvm = readFixture(stageASvm.string());
          CHECK(sasvm.hasL2Basis && sasvm.l2Basis.shapes == 2);
          const std::string asrec = readFirstLine(stageASvmRec);
          CHECK(asrec.find(" l2_shapes=0 ") != std::string::npos);
          CHECK(asrec.find(" tensor_mode=iterated ") == std::string::npos);
          CHECK(asrec.find(" basis_hash=" +
                           fixtureBasisHash(sasvm.basis, &sasvm.l2Basis)) !=
                std::string::npos);
          CHECK(asrec.find(" input_basis_hash=" + tv5.basisHash) !=
                std::string::npos);
        }
        // R62b: v5 --candidates supplies a separate L=2 candidate pool.
        {
          const fs::path c0w = dir / "r62_c0w.txt";
          const fs::path c0d = dir / "r62_c0d.txt";
          const fs::path c2w = dir / "r62_c2w.txt";
          const fs::path c2d = dir / "r62_c2d.txt";
          writeFile(c0w, "0.8 0.1 0.1 0.9\n");
          writeFile(c0d, "1.0 0.0\n");
          writeFile(c2w, "0.65 0.05 0.05 0.75\n");
          writeFile(c2d, "0.0 1.0\n");
          const fs::path candV5 = dir / "r62_cand_v5.txt";
          CHECK(
              std::system((std::string("\"") + GAUSSCODE_BINARY +
                           "\" basis import triton --kind spin-local --out \"" +
                           candV5.string() + "\" --widths \"" + c0w.string() +
                           "\" --directions \"" + c0d.string() +
                           "\" --sector 0,1,1,1,1 --l2-widths \"" +
                           c2w.string() + "\" --l2-directions \"" +
                           c2d.string() + "\" > /dev/null 2>&1")
                              .c_str()) == 0);
          const fs::path candOut = dir / "r62_cand_out.txt";
          const fs::path candRec = dir / "r62_cand.rec";
          CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                             "\" svm triton --basis \"" + tV5.string() +
                             "\" --inventory \"" + invM.string() +
                             "\" --candidates \"" + candV5.string() +
                             "\" --out \"" + candOut.string() +
                             "\" --shapes 3 --batch 1 --iterate-tensor "
                             "--record \"" +
                             candRec.string() + "\" > /dev/null 2>&1")
                                .c_str()) == 0);
          const Fixture cfx = readFixture(candOut.string());
          CHECK(cfx.hasL2Basis && cfx.l2Basis.shapes == 3);
          CHECK_CLOSE(cfx.l2Basis.widths[(size_t)2 * 4 + 0], 0.65, 1e-12);
          CHECK_CLOSE(cfx.l2Basis.widths[(size_t)2 * 4 + 1], 0.05, 1e-12);
          CHECK_CLOSE(cfx.l2Basis.directions[(size_t)2 * 2 + 0], 0.0, 1e-12);
          CHECK_CLOSE(cfx.l2Basis.directions[(size_t)2 * 2 + 1], 1.0, 1e-12);
          const std::string crec = readFirstLine(candRec);
          CHECK(crec.find(" candidate_l2_pool=1 ") != std::string::npos);
        }
        const fs::path svmOut = dir / "r62_t_svm.txt";
        const fs::path svmRec = dir / "r62_t_svm.rec";
        CHECK(std::system(
                  (std::string("\"") + GAUSSCODE_BINARY +
                   "\" svm triton --basis \"" + tV5.string() +
                   "\" --inventory \"" + invM.string() + "\" --out \"" +
                   svmOut.string() + "\" --shapes 3 --batch 1 --record \"" +
                   svmRec.string() + "\" --iterate-tensor > /dev/null 2>&1")
                      .c_str()) == 0);
        const Fixture tsvm = readFixture(svmOut.string());
        CHECK(tsvm.hasL2Basis && tsvm.basis.shapes == 3 &&
              tsvm.l2Basis.shapes == 3);
        const std::string sline = readFirstLine(svmRec);
        CHECK(sline.find(" h0=table lo_table_sha256=") != std::string::npos);
        CHECK(sline.find(" l2_shapes=3 ") != std::string::npos);
        CHECK(sline.find(" l2_rank=") != std::string::npos);
        CHECK(sline.find(" tensor_mode=iterated ") != std::string::npos);
        CHECK(sline.find(" reference_blocks=5 ") != std::string::npos);
        const double svmE0 = recDouble(sline, "initial_energy");
        const double svmE1 = recDouble(sline, "final_energy");
        CHECK(svmE1 < svmE0 && recDouble(sline, "d_wave_probability") > 0.0);
        const fs::path ptCsv = dir / "r62_t_pt.csv";
        const fs::path ptRec = dir / "r62_t_pt.rec";
        const fs::path ptRep = dir / "r62_t_pt.rep";
        const int rcT =
            runCli("triton --basis \"" + svmOut.string() + "\" --inventory \"" +
                       invM.string() +
                       "\" --iterate-tensor --response-svm --record \"" +
                       ptRec.string() + "\" --pt-report \"" + ptRep.string() +
                       "\" " + quiet,
                   ptCsv);
        CHECK(rcT == 0);
        const auto trows = readCsv(ptCsv);
        CHECK(trows.size() == 2 && trows[1].size() == 41);
        if (trows.size() == 2 && trows[1].size() == 41) {
          const auto &r = trows[1];
          CHECK(r[33] == "iterated");
          CHECK(std::stod(r[32]) > 0.0);
          CHECK(r[40] == "5");
          CHECK(std::stoi(r[21]) == 0);
          CHECK(r[25] == "converged" && std::stoi(r[26]) > 0);
          CHECK(std::isfinite(std::stod(r[8])) &&
                std::isfinite(std::stod(r[12])));
        }
        const std::string trec = readFirstLine(ptRec);
        CHECK(trec.find(" tensor_mode=iterated ") != std::string::npos);
        CHECK(trec.find(" l2_shapes=3 ") != std::string::npos);
        CHECK(trec.find(" l2_reference_blocks=4 ") != std::string::npos);
        CHECK(trec.find(" reference_blocks=5 ") != std::string::npos);
        CHECK(trec.find(" d_wave_probability=") != std::string::npos);
        {
          std::ifstream in(ptRep);
          std::ostringstream text;
          text << in.rdbuf();
          const std::string rep = text.str();
          CHECK(rep.find("tensor_mode=iterated d_wave_probability=") !=
                std::string::npos);
          CHECK(rep.find("e2_iter_split") != std::string::npos);
          CHECK(rep.find("diagnostics: reference_residual=") !=
                std::string::npos);
        }
        // Grid sensitivity on the larger 48-node pionlessG_600 LO mesh.
        const fs::path inv24 = dir / "r62_pg24.inv";
        const fs::path inv48 = dir / "r62_pg48.inv";
        invFile(inv24, (nnDir / "pionlessG_600_lo.txt").string(), "", "");
        invFile(inv48, (nnDir / "pionlessG_600_lo48.txt").string(), "", "");
        const fs::path gCsv24 = dir / "r62_grid24.csv";
        const fs::path gCsv48 = dir / "r62_grid48.csv";
        CHECK(runCli("triton --basis \"" + tV5.string() + "\" --inventory \"" +
                         inv24.string() + "\" --iterate-tensor " + quiet,
                     gCsv24) == 0);
        CHECK(runCli("triton --basis \"" + tV5.string() + "\" --inventory \"" +
                         inv48.string() + "\" --iterate-tensor " + quiet,
                     gCsv48) == 0);
        const auto g24 = readCsv(gCsv24);
        const auto g48 = readCsv(gCsv48);
        CHECK(g24.size() == 2 && g48.size() == 2 && g24[1].size() == 41 &&
              g48[1].size() == 41);
        if (g24.size() == 2 && g48.size() == 2 && g24[1].size() == 41 &&
            g48[1].size() == 41) {
          const double e24 = std::stod(g24[1][8]);
          const double e48 = std::stod(g48[1][8]);
          CHECK(std::isfinite(e24) && std::isfinite(e48));
          CHECK(std::fabs(e48 - e24) < 0.1);
          CHECK(g24[1][33] == "iterated" && g48[1][33] == "iterated");
          CHECK(g24[1][32] == "0.0" && g48[1][32] == "0.0");
          std::printf("  R62 Stage B production triton: SVM E %.9f -> %.9f; "
                      "PT E0 %.6f dw %s; grid E0(24) %.6f vs E0(48) %.6f "
                      "(diff %.3e MeV)\n",
                      svmE0, svmE1, std::stod(trows[1][8]),
                      trows[1][32].c_str(), e24, e48, e48 - e24);
        }
      }
      // --- Alpha pionlessG_600: v5 import -> Stage B reference SVM -> PT.
      {
        const fs::path l0w = dir / "r62_a_l0w.txt";
        const fs::path l0d = dir / "r62_a_l0d.txt";
        const fs::path l2w = dir / "r62_a_l2w.txt";
        const fs::path l2d = dir / "r62_a_l2d.txt";
        writeFile(l0w, "0.9 0.25 0.1 0.25 1.1 0.15 0.1 0.15 0.8\n"
                       "0.6 -0.15 0.05 -0.15 1.3 0.1 0.05 0.1 1.0\n");
        writeFile(l0d, "1 0 0\n0 1 0\n");
        writeFile(l2w, "0.85 0.15 0.05 0.15 1.0 0.1 0.05 0.1 0.9\n"
                       "0.55 -0.1 0.03 -0.1 1.2 0.08 0.03 0.08 1.1\n");
        writeFile(l2d, "1 0 0\n0 0 1\n");
        const fs::path aV5 = dir / "r62_a_v5.txt";
        CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                           "\" basis import alpha --kind spin-local --out \"" +
                           aV5.string() + "\" --widths \"" + l0w.string() +
                           "\" --directions \"" + l0d.string() +
                           "\" --sector 0,0,0,0,1 --l2-widths \"" +
                           l2w.string() + "\" --l2-directions \"" +
                           l2d.string() + "\" > /dev/null 2>&1")
                              .c_str()) == 0);
        const fs::path invP = dir / "r62_pionless.inv";
        invFile(invP, (nnDir / "pionlessG_600_lo.txt").string(),
                (nnDir / "pionlessG_600_nlo.txt").string(),
                (nnDir / "pionlessG_600_n2lo.txt").string());
        const fs::path svmOut = dir / "r62_a_svm.txt";
        const fs::path svmRec = dir / "r62_a_svm.rec";
        CHECK(std::system(
                  (std::string("\"") + GAUSSCODE_BINARY +
                   "\" svm alpha --basis \"" + aV5.string() +
                   "\" --inventory \"" + invP.string() + "\" --out \"" +
                   svmOut.string() + "\" --shapes 3 --batch 1 --record \"" +
                   svmRec.string() + "\" --iterate-tensor > /dev/null 2>&1")
                      .c_str()) == 0);
        const Fixture asvm = readFixture(svmOut.string());
        CHECK(asvm.hasL2Basis && asvm.basis.shapes == 3 &&
              asvm.l2Basis.shapes == 3);
        const std::string asline = readFirstLine(svmRec);
        CHECK(asline.find(" l2_shapes=3 ") != std::string::npos);
        CHECK(asline.find(" tensor_mode=iterated ") != std::string::npos);
        CHECK(asline.find(" reference_blocks=6 ") != std::string::npos);
        CHECK(asline.find(" d_wave_probability=0.0 ") != std::string::npos);
        const fs::path ptCsv = dir / "r62_a_pt.csv";
        const fs::path ptRec = dir / "r62_a_pt.rec";
        const int rcA =
            runCli("alpha --basis \"" + svmOut.string() + "\" --inventory \"" +
                       invP.string() +
                       "\" --iterate-tensor --response-svm --record \"" +
                       ptRec.string() + "\" " + quiet,
                   ptCsv);
        CHECK(rcA == 0);
        const auto arows = readCsv(ptCsv);
        CHECK(arows.size() == 2 && arows[1].size() == 41);
        if (arows.size() == 2 && arows[1].size() == 41) {
          const auto &r = arows[1];
          CHECK(r[33] == "iterated" && r[32] == "0.0" && r[40] == "6");
          CHECK(std::stoi(r[21]) == 0);
          CHECK(r[25] == "converged" && std::stoi(r[26]) > 0);
          CHECK(std::isfinite(std::stod(r[8])) &&
                std::isfinite(std::stod(r[12])));
          std::printf("  R62 Stage B production alpha pionlessG: E0 %.6f "
                      "E1 %.6f E2 %.6f (svm %d kets, l2 %d shapes)\n",
                      std::stod(r[8]), std::stod(r[9]), std::stod(r[12]),
                      std::stoi(r[26]), asvm.l2Basis.shapes);
        }
        const std::string arec = readFirstLine(ptRec);
        CHECK(arec.find(" l2_shapes=3 ") != std::string::npos);
        CHECK(arec.find(" l2_reference_blocks=5 ") != std::string::npos);
        // Triton pionlessG_600 response-SVM row on the same triton v5 fixture.
        const fs::path tVCsv = dir / "r62_t_pg.csv";
        CHECK(runCli("triton --basis \"" + (dir / "r62_t_v5.txt").string() +
                         "\" --inventory \"" + invP.string() +
                         "\" --iterate-tensor --response-svm " + quiet,
                     tVCsv) == 0);
        const auto tvr = readCsv(tVCsv);
        CHECK(tvr.size() == 2 && tvr[1].size() == 41);
        if (tvr.size() == 2 && tvr[1].size() == 41) {
          CHECK(tvr[1][33] == "iterated" && tvr[1][40] == "5");
          CHECK(std::stoi(tvr[1][21]) == 0);
          CHECK(tvr[1][25] == "converged" && std::stoi(tvr[1][26]) > 0);
          std::printf("  R62 Stage B production triton pionlessG: E0 %.6f "
                      "E1 %.6f E2 %.6f\n",
                      std::stod(tvr[1][8]), std::stod(tvr[1][9]),
                      std::stod(tvr[1][12]));
        }
        // Alpha mmwly_600 D3D1 production row (larger 48-node/heavy gate):
        // one-shape v5 fixture to bound the D3D1 kernel cost.
        if (large) {
          const fs::path a1w = dir / "r62_a1_w.txt";
          const fs::path a1d = dir / "r62_a1_d.txt";
          const fs::path a2w = dir / "r62_a1_l2w.txt";
          const fs::path a2d = dir / "r62_a1_l2d.txt";
          writeFile(a1w, "0.9 0.25 0.1 0.25 1.1 0.15 0.1 0.15 0.8\n");
          writeFile(a1d, "1 0 0\n");
          writeFile(a2w, "0.85 0.15 0.05 0.15 1.0 0.1 0.05 0.1 0.9\n");
          writeFile(a2d, "1 0 0\n");
          const fs::path a1V5 = dir / "r62_a1_v5.txt";
          CHECK(
              std::system((std::string("\"") + GAUSSCODE_BINARY +
                           "\" basis import alpha --kind spin-local --out \"" +
                           a1V5.string() + "\" --widths \"" + a1w.string() +
                           "\" --directions \"" + a1d.string() +
                           "\" --sector 0,0,0,0,1 --l2-widths \"" +
                           a2w.string() + "\" --l2-directions \"" +
                           a2d.string() + "\" > /dev/null 2>&1")
                              .c_str()) == 0);
          const fs::path a1Csv = dir / "r62_a1_mmwly.csv";
          const fs::path a1Rec = dir / "r62_a1_mmwly.rec";
          const fs::path invMA = dir / "r62_mmwly.inv";
          const int rcAm =
              runCli("alpha --basis \"" + a1V5.string() + "\" --inventory \"" +
                         invMA.string() +
                         "\" --iterate-tensor --response-svm --record \"" +
                         a1Rec.string() + "\" " + quiet,
                     a1Csv);
          CHECK(rcAm == 0);
          const auto amrows = readCsv(a1Csv);
          CHECK(amrows.size() == 2 && amrows[1].size() == 41);
          if (amrows.size() == 2 && amrows[1].size() == 41) {
            CHECK(amrows[1][33] == "iterated" && amrows[1][40] == "6");
            CHECK(std::stoi(amrows[1][21]) == 0);
            CHECK(std::stod(amrows[1][32]) > 0.0);
            CHECK(amrows[1][25] == "converged" && std::stoi(amrows[1][26]) > 0);
            std::printf("  R62 Stage B production alpha mmwly: E0 %.6f "
                        "E1 %.6f E2 %.6f dw %.3e\n",
                        std::stod(amrows[1][8]), std::stod(amrows[1][9]),
                        std::stod(amrows[1][12]), std::stod(amrows[1][32]));
          }
        }
      }
    }

    fs::remove_all(dir);
  }

  // R67: v6 fixture with a separate L=1 linear basis and --l1-reference SVM.
  {
    const fs::path l1dir =
        fs::temp_directory_path() /
        ("gausscode_cli_l1_" + std::to_string((long long)getpid()));
    fs::create_directories(l1dir);
    const fs::path l0w = l1dir / "l0w.txt";
    const fs::path l0d = l1dir / "l0d.txt";
    const fs::path l1w = l1dir / "l1w.txt";
    const fs::path l1d = l1dir / "l1d.txt";
    writeFile(l0w, "1.1 0.4 0.4 0.9\n0.7 -0.25 -0.25 1.3\n");
    writeFile(l0d, "1.0 0.0\n0.6 0.8\n");
    writeFile(l1w, "0.8 0.15 0.15 1.05\n0.55 -0.1 -0.1 1.2\n");
    writeFile(l1d, "1.0 0.0\n0.0 1.0\n");
    const fs::path v6 = l1dir / "v6.txt";
    CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                       "\" basis import triton --kind spin-local --out \"" +
                       v6.string() + "\" --widths \"" + l0w.string() +
                       "\" --directions \"" + l0d.string() +
                       "\" --sector 0,1,1,1,1 --l1-widths \"" + l1w.string() +
                       "\" --l1-directions \"" + l1d.string() +
                       "\" > /dev/null 2>&1")
                          .c_str()) == 0);
    const fs::path out = l1dir / "l1_out.txt";
    const fs::path rec = l1dir / "l1.rec";
    CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                       "\" svm triton --basis \"" + v6.string() +
                       "\" --l1-reference --out \"" + out.string() +
                       "\" --shapes 3 --batch 1 --record \"" + rec.string() +
                       "\" > /dev/null 2>&1")
                          .c_str()) == 0);
    const Fixture fo = readFixture(out.string());
    CHECK(fo.schemaVersion == 6 && fo.hasL1Basis && fo.l1Basis.shapes >= 2 &&
          fo.basisHash == fixtureBasisHash(fo.basis, nullptr, &fo.l1Basis));
    std::ifstream rin(rec);
    std::string line;
    std::getline(rin, line);
    CHECK(line.find(" reference_orbital_l=1 ") != std::string::npos);
    CHECK(line.find(" l1_shapes=") != std::string::npos);
    CHECK(line.find(" l1_rank=") != std::string::npos);
    CHECK(line.find(" basis_hash=" + fo.basisHash) != std::string::npos);

    // R71: width-only L=1 candidates get deterministic fallback directions.
    const fs::path l1Cand = l1dir / "l1_cand_widths.txt";
    writeFile(l1Cand, "0.75 0.2 0.2 0.95\n");
    const fs::path l1CandOut = l1dir / "l1_cand_out.txt";
    CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                       "\" svm triton --basis \"" + v6.string() +
                       "\" --l1-reference --candidates \"" + l1Cand.string() +
                       "\" --out \"" + l1CandOut.string() +
                       "\" --shapes 3 --batch 1 > /dev/null 2>&1")
                          .c_str()) == 0);
    const Fixture fcand = readFixture(l1CandOut.string());
    CHECK(fcand.schemaVersion == 6 && fcand.hasL1Basis &&
          fcand.l1Basis.shapes == 3);
    for (int i = 0; i < fcand.l1Basis.shapes; ++i) {
      double n2 = 0.0;
      for (int k = 0; k < fcand.l1Basis.dim; ++k) {
        const double v =
            fcand.l1Basis.directions[(size_t)i * fcand.l1Basis.dim + k];
        n2 += v * v;
      }
      CHECK(n2 > 0.0);
    }

    // R71: explicit L=1 sector solve uses the v6 l1Basis instead of the
    // primary L0 block (which may have no directions at all).
    const fs::path v6NoDir = l1dir / "v6_nodir.txt";
    CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                       "\" basis import triton --kind spin-local --out \"" +
                       v6NoDir.string() + "\" --widths \"" + l0w.string() +
                       "\" --sector 0,1,1,1,1 --l1-widths \"" + l1w.string() +
                       "\" --l1-directions \"" + l1d.string() +
                       "\" > /dev/null 2>&1")
                          .c_str()) == 0);
    const fs::path v4L1 = l1dir / "v4_l1.txt";
    writeFile(v4L1, "# fewbody-cg basis fixture v4\n"
                    "system triton\nA 3\nchannel 0\n"
                    "sector 1 1 1 1 -1\n"
                    "force spin-local 2.06472 -38.814608 -5.013184\n"
                    "kernel_force spin-local 2.06472 -38.814608 -5.013184\n"
                    "physconst hbarC=197.3269804 mN=939.0 mpi=138.03 gA=1.29 "
                    "fpi=92.4 massP=938.27208943 r_proton=0.84075 "
                    "r2_neutron=-0.1155\n"
                    "overlap_tolerance 1e-8\ndiagonal_floor 0.0\n"
                    "traps 0.0\nlevels 1\nshapes 2\n"
                    "widths\n"
                    "0.8 0.15 0.15 1.05\n"
                    "0.55 -0.1 -0.1 1.2\n"
                    "directions\n"
                    "1.0 0.0\n"
                    "0.0 1.0\n");
    const fs::path csvV6 = l1dir / "l1_solve_v6.csv";
    const fs::path csvV4 = l1dir / "l1_solve_v4.csv";
    CHECK(runCli("triton --basis \"" + v6NoDir.string() +
                     "\" --sector 1,1,1,1,-1",
                 csvV6) == 0);
    CHECK(runCli("triton --basis \"" + v4L1.string() + "\" --sector 1,1,1,1,-1",
                 csvV4) == 0);
    const auto rowsV6 = readCsv(csvV6);
    const auto rowsV4 = readCsv(csvV4);
    CHECK(rowsV6.size() == 2 && rowsV4.size() == 2);
    if (rowsV6.size() == 2 && rowsV4.size() == 2) {
      CHECK(rowsV6[1][0] == "triton" && rowsV4[1][0] == "triton");
      CHECK_CLOSE(std::stod(rowsV6[1][6]), std::stod(rowsV4[1][6]),
                  1e-9 * std::max(1.0, std::fabs(std::stod(rowsV4[1][6]))));
    }

    // R72/O43: explicit L=2 sector solve uses the v5 l2Basis when present.
    const fs::path l2w = l1dir / "l2w.txt";
    const fs::path l2d = l1dir / "l2d.txt";
    writeFile(l2w, "0.95 0.2 0.2 1.0\n0.6 -0.1 -0.1 1.25\n");
    writeFile(l2d, "1.0 0.0\n0.0 1.0\n");
    const fs::path v5NoDir = l1dir / "v5_nodir.txt";
    CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                       "\" basis import triton --kind spin-local --out \"" +
                       v5NoDir.string() + "\" --widths \"" + l0w.string() +
                       "\" --sector 0,1,1,1,1 --l2-widths \"" + l2w.string() +
                       "\" --l2-directions \"" + l2d.string() +
                       "\" > /dev/null 2>&1")
                          .c_str()) == 0);
    const fs::path v4L2 = l1dir / "v4_l2.txt";
    writeFile(v4L2, "# fewbody-cg basis fixture v4\n"
                    "system triton\nA 3\nchannel 0\n"
                    "sector 2 1 3 1 1\n"
                    "force spin-local 2.06472 -38.814608 -5.013184\n"
                    "kernel_force spin-local 2.06472 -38.814608 -5.013184\n"
                    "physconst hbarC=197.3269804 mN=939.0 mpi=138.03 gA=1.29 "
                    "fpi=92.4 massP=938.27208943 r_proton=0.84075 "
                    "r2_neutron=-0.1155\n"
                    "overlap_tolerance 1e-8\ndiagonal_floor 0.0\n"
                    "traps 0.0\nlevels 1\nshapes 2\n"
                    "widths\n"
                    "0.95 0.2 0.2 1.0\n"
                    "0.6 -0.1 -0.1 1.25\n"
                    "directions\n"
                    "1.0 0.0\n"
                    "0.0 1.0\n");
    const fs::path csvV5 = l1dir / "l2_solve_v5.csv";
    const fs::path csvL2V4 = l1dir / "l2_solve_v4.csv";
    CHECK(
        runCli("triton --basis \"" + v5NoDir.string() + "\" --sector 2,1,3,1,1",
               csvV5) == 0);
    CHECK(runCli("triton --basis \"" + v4L2.string() + "\" --sector 2,1,3,1,1",
                 csvL2V4) == 0);
    const auto rowsV5 = readCsv(csvV5);
    const auto rowsL2V4 = readCsv(csvL2V4);
    CHECK(rowsV5.size() == 2 && rowsL2V4.size() == 2);
    if (rowsV5.size() == 2 && rowsL2V4.size() == 2) {
      CHECK_CLOSE(std::stod(rowsV5[1][6]), std::stod(rowsL2V4[1][6]),
                  1e-9 * std::max(1.0, std::fabs(std::stod(rowsL2V4[1][6]))));
    }

    // R70: L=1 reference coverage reports P-wave/other LO blocks as ignored.
    const RadialGrid covGrid = glTailGrid(8, 4, 8.0);
    NNTable l1Table = separableTable(covGrid, -8.0, 1.5);
    l1Table.order = 0;
    l1Table.preset = "l1_cov_test";
    l1Table.regulator = "gaussian";
    l1Table.gaussianPower = 2;
    l1Table.nz = 16;
    l1Table.lambdaRegMev = 600.0;
    l1Table.channels = "";
    l1Table.p30 = l1Table.s3s1;
    const fs::path l1TablePath = l1dir / "l1_table.txt";
    writeNNTable(l1TablePath.string(), l1Table);
    const fs::path l1Inv = l1dir / "l1_table.inv";
    writeFile(l1Inv, std::string("gausscode operator inventory v1\n") +
                         "prescription = table-driven\n"
                         "term label=l1-lo kind=NNTablePotential order=0 "
                         "strength=1 regulator=gaussian source=test table=" +
                         l1TablePath.string() + "\n");
    const fs::path l1TabOut = l1dir / "l1_tab_out.txt";
    const fs::path l1TabRec = l1dir / "l1_tab.rec";
    const fs::path l1TabErr = l1dir / "l1_tab.err";
    const int tabRc = std::system(
        (std::string("\"") + GAUSSCODE_BINARY + "\" svm triton --basis \"" +
         v6.string() + "\" --l1-reference --inventory \"" + l1Inv.string() +
         "\" --out \"" + l1TabOut.string() +
         "\" --shapes 3 --batch 1 --record \"" + l1TabRec.string() +
         "\" 2> \"" + l1TabErr.string() + "\" > /dev/null")
            .c_str());
    CHECK(tabRc == 0);
    if (tabRc == 0) {
      const std::string tabLine = readFirstLine(l1TabRec);
      CHECK(tabLine.find(" reference_orbital_l=1 ") != std::string::npos);
      CHECK(tabLine.find(" consumed_blocks=1S0,3S1 ") != std::string::npos);
      CHECK(tabLine.find(" ignored_blocks=3P0,scalar:0 ") != std::string::npos);
      std::ifstream errIn(l1TabErr);
      std::ostringstream errText;
      errText << errIn.rdbuf();
      const std::string errs = errText.str();
      CHECK(errs.find("ignored block 3P0") != std::string::npos);
      CHECK(errs.find("ignored block scalar:0") != std::string::npos);
      const Fixture ft = readFixture(l1TabOut.string());
      CHECK(ft.schemaVersion == 6 && ft.hasL1Basis);
    }
    fs::remove_all(l1dir);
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
