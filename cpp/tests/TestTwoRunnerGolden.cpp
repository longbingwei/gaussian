// R255/R265/R292: Set-0 core golden-row contract. The default build
// compares the new engine rows against the committed
// examples/force-sets/set0/core-golden.txt fixture (energies/ranks/response;
// radii ignored per O64). When the opt-in legacy CLI/core is built, the
// test also regenerates the zero-strength derivative-contact baseline with
// the legacy operator-inventory/PerturbativeSector path and checks the
// engine source split against that legacy driver.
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

#include "gausscode/Engine.h"
#include "gausscode/Fixture.h"
#ifdef GAUSSCODE_BUILD_LEGACY_CLI
#include "gausscode/OperatorInventory.h"
#include "gausscode/PerturbativeSector.h"
#endif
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
#ifdef GAUSSCODE_BUILD_LEGACY_CLI
    std::string text;
    for (const std::string &row : lines)
      text += row + "\n";
    const fs::path tempInv =
        dir / (std::string(system.name) + "-zero-contact.inv");
    writeText(tempInv, text);
    gs::InventoryReadOptions legacyOptions;
    if (std::string(system.name) == "deuteron") {
      legacyOptions.noW1ThreeNf = true;
      legacyOptions.noW1FourNf = true;
    }
    const gs::OperatorInventory legacyInv =
        gs::readOperatorInventory(tempInv.string(), legacyOptions);
#endif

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
    const std::unique_ptr<gs::Engine> engine = gs::makeSet0CoreEngine();
    const gs::RunResult engineResult = engine->solve(prep.request);
    const gs::Fixture fixture = gs::readFixture(toyPath);
    CHECK(engineResult.rows.size() == prep.request.cases.size());
    CHECK((int)engineResult.rows.size() == system.expectedRows);
    for (size_t k = 0;
         k < prep.request.cases.size() && k < engineResult.rows.size(); ++k) {
      const GoldenRow &g = golden.at(goldenIndex++);
      CHECK(g.system == fixture.system);
      CHECK(g.channel == prep.request.cases[k].channel);
      const gs::PerturbativeRow &erow = engineResult.rows[k];
      CHECK(erow.system == fixture.system);
      CHECK(erow.channel == prep.request.cases[k].channel);
      CHECK(erow.referenceRank == g.referenceRank);
      CHECK(erow.totalRank == g.totalRank);
      CHECK(erow.responseDimension == g.responseDimension);
      CHECK_CLOSE(erow.e0Mev, g.e0, 1e-9);
      CHECK_CLOSE(erow.e1Mev, g.e1, 1e-9);
      CHECK_CLOSE(erow.e2Mev, g.e2, 1e-9);
      CHECK_CLOSE(erow.cumulativeMev, g.cumulative, 1e-9);

#ifdef GAUSSCODE_BUILD_LEGACY_CLI
      // Regenerate the committed baseline with the legacy driver and compare
      // both the golden file and the engine source split to it.
      gs::PerturbativeSectorSpec legacyBase;
      legacyBase.particles = fixture.particles;
      legacyBase.basis0 = fixture.basis;
      legacyBase.basis2 = fixture.basis;
      legacyBase.force = fixture.kernelForce;
      legacyBase.force.terms.clear();
      for (const gs::InventoryTerm &term : legacyInv.terms) {
        if (!term.placement || *term.placement != gs::InventoryPlacement::H0)
          continue;
        if (term.kind == gs::InventoryKind::Scalar3NF)
          legacyBase.force.terms.push_back({3, term.kappaFm2, term.strength});
        else if (term.kind == gs::InventoryKind::Model4NF)
          legacyBase.force.terms.push_back({4, term.kappaFm2, term.strength});
      }
      legacyBase.twoS = prep.request.cases[k].twoS;
      legacyBase.twoT = prep.request.cases[k].twoT;
      legacyBase.h0Mev = prep.request.h0Mev;
      legacyBase.overlapTolerance = prep.request.overlapTolerance;
      legacyBase.physConst = fixture.physConst;
      const gs::PerturbativeSectorSpec spec =
          gs::sectorSpecFromInventory(legacyInv, legacyBase);
      const gs::PerturbativeSystem legacySystem =
          gs::buildPerturbativeSystem(spec);
      const gs::PerturbativeLevel legacy =
          gs::solvePerturbativeSystem(legacySystem);
      CHECK(legacySystem.referenceStates.rank == g.referenceRank);
      CHECK(legacySystem.space.dim == g.totalRank);
      CHECK(legacy.responseDimension == g.responseDimension);
      CHECK_CLOSE(legacy.e0, g.e0, 1e-9);
      CHECK_CLOSE(legacy.e1, g.e1, 1e-9);
      CHECK_CLOSE(legacy.e2, g.e2, 1e-9);
      CHECK_CLOSE(legacy.cumulative, g.cumulative, 1e-9);

      // R256: compare the contact-free engine source split against the
      // legacy zero-contact baseline (filter the zero-strength contact
      // groups by name so provenance rows/labels stay separately defined).
      std::map<std::string, size_t> legacyIndex;
      for (size_t s = 0; s < legacy.sourceNames.size(); ++s)
        legacyIndex[legacy.sourceNames[s]] = s;
      std::vector<size_t> keep;
      for (const std::string &name : erow.sourceNames) {
        const auto it = legacyIndex.find(name);
        CHECK(it != legacyIndex.end());
        if (it != legacyIndex.end())
          keep.push_back(it->second);
      }
      CHECK(keep.size() == erow.sourceNames.size());
      for (const std::string &name : legacy.sourceNames) {
        bool engineHas = false;
        for (const std::string &engineName : erow.sourceNames)
          if (engineName == name)
            engineHas = true;
        if (!engineHas)
          CHECK(name == "c1s0-w1" || name == "c3s1-w1");
      }
      const size_t nsrc = erow.sourceNames.size();
      const size_t legacyN = legacy.sourceNames.size();
      CHECK(erow.sourceSplit.size() == nsrc * nsrc);
      CHECK(legacy.sourceSplit.size() == legacyN * legacyN);
      if (keep.size() == nsrc && erow.sourceSplit.size() == nsrc * nsrc &&
          legacy.sourceSplit.size() == legacyN * legacyN) {
        for (size_t a = 0; a < nsrc; ++a)
          for (size_t b = 0; b < nsrc; ++b)
            CHECK_CLOSE(erow.sourceSplit[a * nsrc + b],
                        legacy.sourceSplit[keep[a] * legacyN + keep[b]], 1e-9);
      }
#else
      const size_t nsrc = erow.sourceNames.size();
      CHECK(erow.sourceSplit.size() == nsrc * nsrc);
#endif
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
