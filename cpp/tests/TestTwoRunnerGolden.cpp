// R255: Set-0 core golden-row provenance contract. Regenerates the
// temporary zero-strength derivative-contact baseline from the default
// Set-0 inventories through gausscode-cgv2 and compares its numeric
// columns (energies/ranks/response; radii ignored per O64) with the
// committed examples/force-sets/set0/core-golden.txt fixture.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <unistd.h>

#include "cgv2/ForceSet.h"
#include "cgv2/SectorAdapter.h"
#include "gausscode/Engine.h"
#include "gausscode/Fixture.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/RunnerServices.h"

namespace fs = std::filesystem;
namespace gs = gausscode;

namespace {

int failures = 0;
void check(bool cond, const char *expr, int line) {
  if (!cond) {
    std::printf("FAIL %s:%d: %s\n", __FILE__, line, expr);
    ++failures;
  }
}
void checkClose(double got, double want, double tol, const char *expr,
                int line) {
  if (!(std::fabs(got - want) <= tol * std::max(1.0, std::fabs(want)))) {
    std::printf("FAIL %s:%d: %s: got %.12g want %.12g\n", __FILE__, line, expr,
                got, want);
    ++failures;
  }
}
#define CHECK(expr) check((expr), #expr, __LINE__)
#define CHECK_CLOSE(got, want, tol)                                            \
  checkClose((got), (want), (tol), #got, __LINE__)

void writeText(const fs::path &path, const std::string &text) {
  std::ofstream out(path);
  out << text;
}

std::vector<std::vector<std::string>> readCsv(const fs::path &path) {
  std::vector<std::vector<std::string>> rows;
  std::ifstream in(path);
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

int runCapture(const std::string &binary, const std::string &args,
               const fs::path &out, const fs::path &err) {
  const std::string cmd = "\"" + binary + "\" " + args + " > \"" +
                          out.string() + "\" 2> \"" + err.string() + "\"";
  return std::system(cmd.c_str());
}

struct GoldenRow {
  std::string system;
  std::string channel;
  int referenceRank{0};
  int totalRank{0};
  int responseDimension{0};
  double e0{0.0};
  double e1{0.0};
  double e2{0.0};
  double cumulative{0.0};
};

std::vector<GoldenRow> readGolden(const fs::path &path) {
  std::vector<GoldenRow> rows;
  std::ifstream in(path);
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    std::istringstream ss(line);
    std::vector<std::string> tokens;
    std::string token;
    while (ss >> token)
      tokens.push_back(token);
    if (tokens.size() < 9)
      continue;
    GoldenRow row;
    const size_t base = tokens.size() - 7;
    row.system = tokens[0];
    for (size_t i = 1; i < base; ++i) {
      if (!row.channel.empty())
        row.channel += " ";
      row.channel += tokens[i];
    }
    row.referenceRank = std::stoi(tokens[base + 0]);
    row.totalRank = std::stoi(tokens[base + 1]);
    row.responseDimension = std::stoi(tokens[base + 2]);
    row.e0 = std::stod(tokens[base + 3]);
    row.e1 = std::stod(tokens[base + 4]);
    row.e2 = std::stod(tokens[base + 5]);
    row.cumulative = std::stod(tokens[base + 6]);
    rows.push_back(row);
  }
  return rows;
}

} // namespace

int main() {
  const fs::path root = fs::path(GAUSSCODE_SOURCE_DIR);
  const fs::path base = root / "examples" / "force-sets";
  const fs::path set0 = base / "set0";
  const fs::path toys = base / "toy-bases";
  const fs::path dir =
      fs::temp_directory_path() /
      ("gausscode_two_runner_golden_" + std::to_string((long long)getpid()));
  fs::remove_all(dir);
  fs::create_directories(dir);
  const fs::path out = dir / "out.txt";
  const fs::path err = dir / "err.txt";
  const std::string cgv2 = CGV2_BINARY;
  const std::vector<GoldenRow> golden = readGolden(set0 / "core-golden.txt");
  CHECK(golden.size() == 4);
  const std::string table = (base / "tables" / "contact.txt").string();

  struct System {
    const char *name;
    const char *standardInv;
    int expectedRows;
  };
  const System systems[] = {
      {"deuteron", "deuteron.inv", 2},
      {"triton", "set0.inv", 1},
      {"alpha", "set0.inv", 1},
  };
  size_t goldenIndex = 0;
  for (const System &system : systems) {
    std::ifstream in(set0 / system.standardInv);
    CHECK((bool)in);
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(in, line)) {
      if (line.find("kind=DerivativeContact") != std::string::npos) {
        const size_t pos = line.find("strength=-0.5");
        if (pos != std::string::npos)
          line.replace(pos, std::string("strength=-0.5").size(),
                       "strength=0.0");
        const size_t tablePos = line.find("table=../tables/contact.txt");
        if (tablePos != std::string::npos)
          line.replace(tablePos,
                       std::string("table=../tables/contact.txt").size(),
                       "table=" + table);
      }
      lines.push_back(line);
    }
    std::string text;
    for (const std::string &row : lines)
      text += row + "\n";
    const fs::path tempInv =
        dir / (std::string(system.name) + "-zero-contact.inv");
    writeText(tempInv, text);
    const fs::path csv = dir / (std::string(system.name) + ".csv");
    std::string args = "run --inventory \"" + tempInv.string() +
                       "\" --basis \"" +
                       (toys / (std::string(system.name) + ".txt")).string() +
                       "\" --force-set 0";
    if (std::string(system.name) == "deuteron")
      args += " --no-w1-3nf --no-w1-4nf";
    args += " --csv \"" + csv.string() + "\"";
    CHECK(runCapture(cgv2, args, out, err) == 0);
    const auto rows = readCsv(csv);
    CHECK((int)rows.size() == system.expectedRows + 1);
    if ((int)rows.size() != system.expectedRows + 1)
      continue;
    for (int r = 1; r <= system.expectedRows; ++r) {
      CHECK(rows[r].size() == 47);
      if (rows[r].size() != 47)
        continue;
      const GoldenRow &g = golden.at(goldenIndex++);
      CHECK(rows[r][0] == g.system);
      CHECK(rows[r][1] == g.channel);
      CHECK(std::stoi(rows[r][5]) == g.referenceRank);
      CHECK(std::stoi(rows[r][6]) == g.totalRank);
      CHECK(std::stoi(rows[r][7]) == g.responseDimension);
      CHECK_CLOSE(std::stod(rows[r][8]), g.e0, 1e-9);
      CHECK_CLOSE(std::stod(rows[r][9]), g.e1, 1e-9);
      CHECK_CLOSE(std::stod(rows[r][12]), g.e2, 1e-9);
      CHECK_CLOSE(std::stod(rows[r][13]), g.cumulative, 1e-9);
    }

    // R256: the inventory-based analytic engine source splits must match
    // the legacy zero-contact driver on the same terms.
    std::string coreText;
    for (const std::string &row : lines) {
      if (row.find("kind=DerivativeContact") != std::string::npos)
        continue;
      coreText += row + "\n";
      if (row.rfind("h0_model", 0) == 0)
        coreText += "profile = core\n";
    }
    const fs::path coreInv =
        dir / (std::string(system.name) + "-core-provenance.inv");
    writeText(coreInv, coreText);
    const std::string toyPath =
        (toys / (std::string(system.name) + ".txt")).string();
    const gs::PreparedCoreRun prep = gs::prepareCoreRun(
        coreInv.string(), toyPath, std::map<std::string, std::string>(), false);
    const std::unique_ptr<gs::Engine> engine = gs::makeAnalyticEngine();
    const gs::RunResult engineResult = engine->solve(prep.request);
    cgv2::ReadOptions legacyRead;
    if (std::string(system.name) == "deuteron") {
      legacyRead.disableW1ThreeNf = true;
      legacyRead.disableW1FourNf = true;
    }
    const cgv2::ResolvedForceSet fsZero =
        cgv2::readForceSetInventory(tempInv.string(), legacyRead);
    const gs::Fixture fixture = gs::readFixture(toyPath);
    CHECK(engineResult.rows.size() == prep.request.cases.size());
    for (size_t k = 0;
         k < prep.request.cases.size() && k < engineResult.rows.size(); ++k) {
      gs::PerturbativeSectorSpec base;
      base.particles = fixture.particles;
      base.basis0 = fixture.basis;
      base.basis2 = fixture.basis;
      base.force = fixture.kernelForce;
      base.twoS = prep.request.cases[k].twoS;
      base.twoT = prep.request.cases[k].twoT;
      base.h0Mev = prep.request.h0Mev;
      base.overlapTolerance = prep.request.overlapTolerance;
      base.physConst = fixture.physConst;
      cgv2::QuantumContext ctx;
      ctx.particles = fixture.particles;
      ctx.orbitalL = 0;
      const gs::PerturbativeSectorSpec spec =
          cgv2::adaptForceSet(fsZero, ctx, base);
      const gs::PerturbativeLevel legacy = gs::perturbSector(spec);
      // The temporary legacy baseline still carries the two zero-strength
      // contact source groups; compare the contact-free source submatrix
      // by name so provenance rows/labels stay separately defined.
      std::map<std::string, size_t> legacyIndex;
      for (size_t s = 0; s < legacy.sourceNames.size(); ++s)
        legacyIndex[legacy.sourceNames[s]] = s;
      std::vector<size_t> keep;
      for (const std::string &name : engineResult.rows[k].sourceNames) {
        const auto it = legacyIndex.find(name);
        CHECK(it != legacyIndex.end());
        if (it != legacyIndex.end())
          keep.push_back(it->second);
      }
      CHECK(keep.size() == engineResult.rows[k].sourceNames.size());
      for (const std::string &name : legacy.sourceNames) {
        bool engineHas = false;
        for (const std::string &engineName : engineResult.rows[k].sourceNames)
          if (engineName == name)
            engineHas = true;
        if (!engineHas)
          CHECK(name == "c1s0-w1" || name == "c3s1-w1");
      }
      const size_t nsrc = engineResult.rows[k].sourceNames.size();
      const size_t legacyN = legacy.sourceNames.size();
      CHECK(engineResult.rows[k].sourceSplit.size() == nsrc * nsrc);
      CHECK(legacy.sourceSplit.size() == legacyN * legacyN);
      if (keep.size() == nsrc &&
          engineResult.rows[k].sourceSplit.size() == nsrc * nsrc &&
          legacy.sourceSplit.size() == legacyN * legacyN) {
        for (size_t a = 0; a < nsrc; ++a)
          for (size_t b = 0; b < nsrc; ++b)
            CHECK_CLOSE(engineResult.rows[k].sourceSplit[a * nsrc + b],
                        legacy.sourceSplit[keep[a] * legacyN + keep[b]], 1e-9);
      }
    }
  }
  CHECK(goldenIndex == golden.size());

  fs::remove_all(dir);
  if (failures == 0)
    std::printf("TestTwoRunnerGolden: ok (0 failures)\n");
  else
    std::printf("TestTwoRunnerGolden: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
