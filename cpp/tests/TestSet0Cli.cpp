// O44 split 4: fast Set-0 force-set CLI gate (A=2 two-channel CSV/record and
// schema/capability error exits).
#include "TestHarness.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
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

std::string set0InventoryText() {
  return "gausscode operator inventory v1\n"
         "force_set = 0\n"
         "parameter_set = set0-cli\n"
         "h0_model = su4-common\n"
         "term label=nn-h0 kind=NNCommon placement=H0 strength=-30.0 "
         "range_fm=2.0 regulator=none source=test\n"
         "term label=pair-w1 kind=SeparablePair placement=W1 "
         "singlet_strength=-12.0 triplet_strength=-6.0 range_fm=1.7 "
         "regulator=separable source=test\n"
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
      ("gausscode_set0_cli_" + std::to_string((long long)getpid()));
  fs::remove_all(dir);
  fs::create_directories(dir);
  const fs::path fixture = dir / "deuteron.txt";
  const fs::path contact = dir / "contact.txt";
  const fs::path inv = dir / "set0.inv";
  writeDeuteronFixture(fixture);
  writeContactTable(contact);
  writeFile(inv, set0InventoryText());

  const std::string quiet = " 2>/dev/null";
  const std::string bin = std::string("\"") + GAUSSCODE_BINARY + "\"";
  {
    const fs::path csv = dir / "out.csv";
    const fs::path rec = dir / "out.record";
    const std::string cmd =
        bin + " deuteron --basis \"" + fixture.string() + "\" --inventory \"" +
        inv.string() + "\" --force-set 0 --no-w1-3nf --no-w1-4nf --csv \"" +
        csv.string() + "\" --record \"" + rec.string() + "\"" + quiet;
    CHECK(std::system(cmd.c_str()) == 0);
    const auto rows = readCsv(csv);
    CHECK(rows.size() == 3);
    if (rows.size() == 3) {
      CHECK(rows[0].size() == 47 && rows[1].size() == 47 &&
            rows[2].size() == 47);
      CHECK(rows[0][41] == "force_set" && rows[0][42] == "h0_model" &&
            rows[0][43] == "parameter_set" && rows[0][44] == "three_nf" &&
            rows[0][45] == "pair_h0" && rows[0][46] == "pair_w1");
      CHECK(rows[1][0] == "deuteron" && rows[1][1] == "1S0");
      CHECK(rows[2][0] == "deuteron" && rows[2][1] == "3S1");
      CHECK_CLOSE(std::stod(rows[1][8]), -10.270601638, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][9]), -7.689006584, 2e-5);
      CHECK_CLOSE(std::stod(rows[2][8]), -10.270601638, 2e-5);
      CHECK_CLOSE(std::stod(rows[2][9]), -3.977210471, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][14]), 1.413573366, 2e-5);
      CHECK(rows[1][22].empty() && rows[1][23] == "none");
      CHECK(rows[1][41] == "0" && rows[1][42] == "su4-common" &&
            rows[1][43] == "set0-cli" && rows[1][44] == "none");
      CHECK(rows[1][45] == "common:-30.0,range:2.0");
      CHECK(rows[1][46] == "singlet:-12.0,triplet:-6.0,range:1.7");
      CHECK(rows[2][41] == "0" && rows[2][43] == "set0-cli");
    }
    const std::string r = readFirstLine(rec);
    CHECK(r.find(" mode=perturbative ") != std::string::npos);
    CHECK(r.find(" force_set=0 ") != std::string::npos);
    CHECK(r.find(" h0_model=su4-common ") != std::string::npos);
    CHECK(r.find(" parameter_set=set0-cli ") != std::string::npos);
    CHECK(r.find(" three_nf=none four_nf=none ") != std::string::npos);
    CHECK(r.find(" pair_h0=common:-30.0,range:2.0 ") != std::string::npos);
    CHECK(r.find(" pair_w1=singlet:-12.0,triplet:-6.0,range:1.7 ") !=
          std::string::npos);
    CHECK(r.find(" prescription=") == std::string::npos);
    CHECK(r.find(" status=ok") != std::string::npos);
  }
  // Error exits: force-set mismatch, missing W1-only disable flags, SD
  // contact capability rejection, and legacy inventory on deuteron.
  {
    const std::string base = bin + " deuteron --basis \"" + fixture.string() +
                             "\" --inventory \"" + inv.string() + "\" ";
    CHECK(std::system((base + "--force-set 1 --no-w1-3nf --no-w1-4nf" + quiet)
                          .c_str()) != 0);
    CHECK(std::system((base + "--force-set 0" + quiet).c_str()) != 0);

    std::string withSD = set0InventoryText();
    withSD += "term label=csd-w1 kind=DerivativeContact channel=SD "
              "placement=W1 strength=0.2 regulator=gaussian2:Lambda=600MeV "
              "source=analytic-contacts table=contact.txt\n";
    const fs::path sdInv = dir / "set0_sd.inv";
    writeFile(sdInv, withSD);
    const std::string sdCmd =
        bin + " deuteron --basis \"" + fixture.string() + "\" --inventory \"" +
        sdInv.string() + "\" --force-set 0 --no-w1-3nf --no-w1-4nf " + quiet;
    CHECK(std::system(sdCmd.c_str()) != 0);

    const fs::path legacy = dir / "legacy.inv";
    writeFile(legacy,
              "gausscode operator inventory v1\n"
              "prescription = su4-study\n"
              "term label=nn-h0 kind=NNCommon strength=-30.0 range_fm=2.0 "
              "regulator=none source=test\n"
              "term label=c1s0-w1 kind=DerivativeContact channel=1S0 "
              "strength=-0.5 regulator=gaussian2:Lambda=600MeV "
              "source=analytic-contacts table=contact.txt\n");
    const std::string legacyCmd = bin + " deuteron --basis \"" +
                                  fixture.string() + "\" --inventory \"" +
                                  legacy.string() + "\" " + quiet;
    CHECK(std::system(legacyCmd.c_str()) != 0);
  }

  fs::remove_all(dir);
  return gausscode_test::finish("TestSet0Cli");
}
