// O44 split 4: fast Set-2 force-set CLI gate (A=2 separable H0/W1 CSV/record
// and capability error exits).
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

std::string set2InventoryText() {
  return "gausscode operator inventory v1\n"
         "force_set = 2\n"
         "parameter_set = set2-cli\n"
         "h0_model = separable-singlet-triplet\n"
         "term label=pair-h0 kind=SeparablePair placement=H0 "
         "singlet_strength=-20.0 triplet_strength=-11.0 range_fm=2.0 "
         "regulator=separable source=test\n"
         "term label=pair-w1 kind=SeparablePair placement=W1 "
         "singlet_strength=-15.0 triplet_strength=-7.0 range_fm=1.7 "
         "regulator=separable source=test\n"
         "term label=c1s0-w1 kind=DerivativeContact channel=1S0 placement=W1 "
         "strength=-0.4 regulator=gaussian2:Lambda=600MeV "
         "source=analytic-contacts table=contact.txt\n"
         "term label=c3s1-w1 kind=DerivativeContact channel=3S1 placement=W1 "
         "strength=-0.4 regulator=gaussian2:Lambda=600MeV "
         "source=analytic-contacts table=contact.txt\n";
}

} // namespace

int main() {
  const fs::path dir =
      fs::temp_directory_path() /
      ("gausscode_set2_cli_" + std::to_string((long long)getpid()));
  fs::remove_all(dir);
  fs::create_directories(dir);
  const fs::path fixture = dir / "deuteron.txt";
  const fs::path contact = dir / "contact.txt";
  const fs::path inv = dir / "set2.inv";
  writeDeuteronFixture(fixture);
  writeContactTable(contact);
  writeFile(inv, set2InventoryText());

  const std::string quiet = " 2>/dev/null";
  const std::string bin = std::string("\"") + GAUSSCODE_BINARY + "\"";
  {
    const fs::path csv = dir / "out.csv";
    const fs::path rec = dir / "out.record";
    const std::string cmd =
        bin + " deuteron --basis \"" + fixture.string() + "\" --inventory \"" +
        inv.string() + "\" --force-set 2 --no-w1-3nf --no-w1-4nf --csv \"" +
        csv.string() + "\" --record \"" + rec.string() + "\"" + quiet;
    CHECK(std::system(cmd.c_str()) == 0);
    const auto rows = readCsv(csv);
    CHECK(rows.size() == 3);
    if (rows.size() == 3) {
      CHECK(rows[0].size() == 47 && rows[1].size() == 47 &&
            rows[2].size() == 47);
      CHECK(rows[1][1] == "1S0" && rows[2][1] == "3S1");
      CHECK_CLOSE(std::stod(rows[1][8]), -3.394389415, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][9]), -7.023878590, 2e-5);
      CHECK_CLOSE(std::stod(rows[2][8]), 0.799635976, 2e-5);
      CHECK_CLOSE(std::stod(rows[2][9]), -1.698444332, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][14]), 1.786150670, 2e-5);
      CHECK(rows[1][22].empty() && rows[1][23] == "none");
      CHECK(rows[1][41] == "2" && rows[1][42] == "separable-singlet-triplet" &&
            rows[1][43] == "set2-cli" && rows[1][44] == "none");
      CHECK(rows[1][45] == "singlet:-20.0,triplet:-11.0,range:2.0");
      CHECK(rows[1][46] == "singlet:-15.0,triplet:-7.0,range:1.7");
    }
    const std::string r = readFirstLine(rec);
    CHECK(r.find(" force_set=2 ") != std::string::npos);
    CHECK(r.find(" h0_model=separable-singlet-triplet ") != std::string::npos);
    CHECK(r.find(" parameter_set=set2-cli ") != std::string::npos);
    CHECK(r.find(" pair_h0=singlet:-20.0,triplet:-11.0,range:2.0 ") !=
          std::string::npos);
    CHECK(r.find(" pair_w1=singlet:-15.0,triplet:-7.0,range:1.7 ") !=
          std::string::npos);
    CHECK(r.find(" prescription=") == std::string::npos);
    CHECK(r.find(" status=ok") != std::string::npos);
  }
  // Error exits: wrong force-set selector, missing W1 flags, missing H0 pair.
  {
    const std::string base = bin + " deuteron --basis \"" + fixture.string() +
                             "\" --inventory \"" + inv.string() + "\" ";
    CHECK(std::system((base + "--force-set 0 --no-w1-3nf --no-w1-4nf" + quiet)
                          .c_str()) != 0);
    CHECK(std::system((base + "--force-set 2" + quiet).c_str()) != 0);
    std::string noH0 = set2InventoryText();
    const std::string line =
        "term label=pair-h0 kind=SeparablePair placement=H0 "
        "singlet_strength=-20.0 triplet_strength=-11.0 range_fm=2.0 "
        "regulator=separable source=test\n";
    noH0.erase(noH0.find(line), line.size());
    const fs::path badInv = dir / "set2_noh0.inv";
    writeFile(badInv, noH0);
    const std::string badCmd =
        bin + " deuteron --basis \"" + fixture.string() + "\" --inventory \"" +
        badInv.string() + "\" --force-set 2 --no-w1-3nf --no-w1-4nf " + quiet;
    CHECK(std::system(badCmd.c_str()) != 0);
  }

  fs::remove_all(dir);
  return gausscode_test::finish("TestSet2Cli");
}
