// O44 split 5: fast Set-1 CLI gate (standalone incremental W1 table source,
// record/CSV provenance, --nn-table-w1 supply/override, and capability exits).
#include "TestHarness.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include <unistd.h>

#include "gausscode/EftOperators.h"
#include "gausscode/Momentum.h"
#include "gausscode/PhysConst.h"

using namespace gausscode;
namespace fs = std::filesystem;

namespace {

void writeFile(const fs::path &path, const std::string &text) {
  std::ofstream out(path);
  out << text;
}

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

std::string readFirstLine(const fs::path &path) {
  std::ifstream in(path);
  std::string line;
  std::getline(in, line);
  return line;
}

std::string readText(const fs::path &path) {
  std::ifstream in(path);
  std::ostringstream text;
  text << in.rdbuf();
  return text.str();
}

void writeDeuteronFixture(const fs::path &path) {
  writeFile(path, "# fewbody-cg basis fixture v4\n"
                  "system deuteron\n"
                  "A 2\n"
                  "channel 0\n"
                  "force spin-local 2.0 0.0 0.0\n"
                  "kernel_force spin-local 2.0 0.0 0.0\n"
                  "physconst hbarC=197.3269804 mN=939.0 mpi=138.03 gA=1.29 "
                  "fpi=92.4 massP=938.27208943 r_proton=0.84075 "
                  "r2_neutron=-0.1155\n"
                  "overlap_tolerance 1e-8\n"
                  "diagonal_floor 0.0\n"
                  "traps 0.5\n"
                  "levels 1\n"
                  "shapes 4\n"
                  "widths\n"
                  "0.6\n1.0\n1.7\n3.0\n"
                  "directions\n"
                  "0\n0\n0\n0\n");
}

void writeContactTable(const fs::path &path) {
  const EftRegulator reg{600.0, 2, 197.3269804};
  const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
  EftContactCoefficients cc;
  cc.c2sMevFm5 = 1.0;
  cc.c2tMevFm5 = 1.0;
  writeNNTable(path.string(), eftContactTable(grid, cc, reg));
}

std::string set1InventoryText(const std::string &tableLine) {
  return "gausscode operator inventory v1\n"
         "force_set = 1\n"
         "parameter_set = set1-cli\n"
         "h0_model = su4-common\n"
         "term label=nn-h0 kind=NNCommon placement=H0 strength=-30.0 "
         "range_fm=2.0 regulator=none source=test\n"
         "term label=pair-w1 kind=SeparablePair placement=W1 "
         "singlet_strength=-12.0 triplet_strength=-6.0 range_fm=1.7 "
         "regulator=separable source=test\n" +
         tableLine +
         "term label=c1s0-w1 kind=DerivativeContact channel=1S0 placement=W1 "
         "strength=-0.5 regulator=gaussian2:Lambda=600MeV "
         "source=analytic-contacts table=contact.txt\n"
         "term label=c3s1-w1 kind=DerivativeContact channel=3S1 placement=W1 "
         "strength=-0.5 regulator=gaussian2:Lambda=600MeV "
         "source=analytic-contacts table=contact.txt\n";
}

} // namespace

int main() {
  const fs::path dir =
      fs::temp_directory_path() /
      ("gausscode_set1_cli_" + std::to_string((long long)getpid()));
  fs::remove_all(dir);
  fs::create_directories(dir);
  const fs::path fixture = dir / "deuteron.txt";
  const fs::path contact = dir / "contact.txt";
  const fs::path w1Table = dir / "nn_w1.txt";
  writeDeuteronFixture(fixture);
  writeContactTable(contact);
  {
    const PhysConst pc;
    const RadialGrid grid = glTailGrid(16, 8, 600.0 / pc.hbarC);
    NNTable t = separableTable(grid, -8.0, 1.5);
    t.scalar.clear();
    t.preset = "set1-test-w1";
    t.regulator = "gaussian";
    t.gaussianPower = 2;
    t.lambdaRegMev = 600.0;
    writeNNTable(w1Table.string(), t);
  }
  const std::string tableLine =
      "term label=table-w1 kind=NNTablePotential placement=W1 strength=1 "
      "regulator=gaussian source=fdv2 table=nn_w1.txt\n";
  const fs::path inv = dir / "set1.inv";
  writeFile(inv, set1InventoryText(tableLine));

  const std::string quiet = " 2>/dev/null";
  const std::string bin = std::string("\"") + GAUSSCODE_BINARY + "\"";
  std::string w1Sha;
  {
    const fs::path csv = dir / "out.csv";
    const fs::path rec = dir / "out.record";
    const fs::path rep = dir / "out.report";
    const std::string cmd =
        bin + " deuteron --basis \"" + fixture.string() + "\" --inventory \"" +
        inv.string() + "\" --force-set 1 --no-w1-3nf --no-w1-4nf --csv \"" +
        csv.string() + "\" --record \"" + rec.string() + "\" --pt-report \"" +
        rep.string() + "\"" + quiet;
    CHECK(std::system(cmd.c_str()) == 0);
    const auto rows = readCsv(csv);
    CHECK(rows.size() == 3);
    if (rows.size() == 3) {
      CHECK(rows[0].size() == 47 && rows[1].size() == 47 &&
            rows[2].size() == 47);
      CHECK(rows[1][1] == "1S0" && rows[2][1] == "3S1");
      CHECK(rows[1][22].empty() && rows[1][23] == "none");
      CHECK(rows[1][33] == "perturbative" || rows[1][33] == "none");
      CHECK(rows[1][34] == "incremental");
      CHECK(rows[1][35].empty());
      CHECK(rows[1][36].size() == 64);
      CHECK(rows[1][38] == "1S0,3S1");
      CHECK(rows[1][39] == "none");
      CHECK(rows[1][41] == "1" && rows[1][42] == "su4-common" &&
            rows[1][43] == "set1-cli" && rows[1][44] == "none");
      CHECK(rows[1][45] == "common:-30.0,range:2.0");
      CHECK(rows[1][46] == "singlet:-12.0,triplet:-6.0,range:1.7");
      w1Sha = rows[1][36];
      CHECK(std::fabs(std::stod(rows[1][9])) > 1e-4);
    }
    const std::string r = readFirstLine(rec);
    CHECK(r.find(" force_set=1 ") != std::string::npos);
    CHECK(r.find(" parameter_set=set1-cli ") != std::string::npos);
    CHECK(r.find(" w1=c1s0-w1,c3s1-w1,pair-w1,table-w1 ") != std::string::npos);
    CHECK(r.find(" inventory_tables=table-w1:") != std::string::npos);
    CHECK(r.find(" inventory_tables=c1s0-w1:") == std::string::npos);
    CHECK(r.find(" nn_tables=w1:") != std::string::npos);
    CHECK(r.find(" w1_table_sha256=" + w1Sha) != std::string::npos);
    CHECK(r.find(" h0_table_sha256=") != std::string::npos);
    CHECK(r.find(" h0_table_sha256=0") == std::string::npos);
    CHECK(r.find(" pieces=incremental ") != std::string::npos);
    CHECK(r.find(" consumed_blocks=1S0,3S1 ") != std::string::npos);
    CHECK(r.find(" ignored_blocks=none ") != std::string::npos);
    CHECK(r.find(" prescription=") == std::string::npos);
    CHECK(r.find(" status=ok") != std::string::npos);
    const std::string report = readText(rep);
    CHECK(report.find("pieces=incremental") != std::string::npos);
    CHECK(report.find("table W1 label=table-w1") != std::string::npos);
    CHECK(report.find("block 1S0 consumed max_abs=") != std::string::npos);
    CHECK(report.find("consumed_blocks=1S0,3S1 ignored_blocks=none") !=
          std::string::npos);
    CHECK(report.find("inventory_tables=table-w1:") != std::string::npos);
    CHECK(report.find("tables=none (force_set 1)") == std::string::npos);
  }
  // --nn-table-w1 supplies a missing W1 table term.
  {
    const fs::path noTableInv = dir / "set1_notable.inv";
    writeFile(noTableInv, set1InventoryText(""));
    const fs::path csv = dir / "supply.csv";
    const std::string cmd = bin + " deuteron --basis \"" + fixture.string() +
                            "\" --inventory \"" + noTableInv.string() +
                            "\" --force-set 1 --no-w1-3nf --no-w1-4nf "
                            "--nn-table-w1 \"" +
                            w1Table.string() + "\" --csv \"" + csv.string() +
                            "\"" + quiet;
    CHECK(std::system(cmd.c_str()) == 0);
    const auto rows = readCsv(csv);
    CHECK(rows.size() == 3 && rows[1].size() == 47);
    if (rows.size() == 3 && rows[1].size() == 47) {
      CHECK(rows[1][34] == "incremental");
      CHECK(rows[1][36] == w1Sha);
    }
  }
  // Rejections: non-S-wave W1 table block at A=2; wrong set selector; legacy
  // --nn-table-w1 misuse.
  {
    const fs::path sdTable = dir / "sd_w1.txt";
    writeContactTable(sdTable);
    std::string sdInv = set1InventoryText(
        "term label=table-w1 kind=NNTablePotential placement=W1 strength=1 "
        "regulator=gaussian source=fdv2 table=" +
        sdTable.string() + "\n");
    const fs::path sdInvPath = dir / "set1_sd.inv";
    writeFile(sdInvPath, sdInv);
    const std::string sdCmd = bin + " deuteron --basis \"" + fixture.string() +
                              "\" --inventory \"" + sdInvPath.string() +
                              "\" --force-set 1 --no-w1-3nf --no-w1-4nf " +
                              quiet;
    CHECK(std::system(sdCmd.c_str()) != 0);
    const std::string base = bin + " deuteron --basis \"" + fixture.string() +
                             "\" --inventory \"" + inv.string() + "\" ";
    CHECK(std::system((base + "--force-set 0 --no-w1-3nf --no-w1-4nf" + quiet)
                          .c_str()) != 0);
  }

  fs::remove_all(dir);
  return gausscode_test::finish("TestSet1Cli");
}
