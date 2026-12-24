// P8a-1 native basis generation gates: deterministic seed frequencies,
// compact SU(4) and spin-local trial families, SPD/extension properties, and
// the CLI `basis` fixture writer/reader with generator provenance.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <unistd.h>

#include "gausscode/BasisGen.h"
#include "gausscode/Csv.h"
#include "gausscode/Fixture.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Solver.h"

using namespace gausscode;
namespace fs = std::filesystem;

namespace {

bool isSpd(const Basis &b, int shape) {
  const int d = b.dim;
  const double *B = &b.widths[(size_t)shape * d * d];
  double L[25] = {};
  for (int i = 0; i < d; ++i) {
    for (int j = 0; j <= i; ++j) {
      double s = B[i * d + j];
      for (int k = 0; k < j; ++k)
        s -= L[i * d + k] * L[j * d + k];
      if (i == j) {
        if (!(s > 0.0) || !std::isfinite(s))
          return false;
        L[i * d + j] = std::sqrt(s);
      } else {
        L[i * d + j] = s / L[j * d + j];
      }
    }
  }
  return true;
}

bool allSpd(const Basis &b) {
  if (b.shapes < 1 || (int)b.widths.size() != b.shapes * b.dim * b.dim ||
      (int)b.directions.size() != b.shapes * b.dim)
    return false;
  for (int i = 0; i < b.shapes; ++i)
    if (!isSpd(b, i))
      return false;
  return true;
}

int runBasisCli(const std::string &args) {
  const std::string cmd = std::string("\"") + GAUSSCODE_BINARY + "\" basis " +
                          args + " > /dev/null 2>&1";
  return std::system(cmd.c_str());
}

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

std::string firstLine(const fs::path &path) {
  std::ifstream in(path);
  std::string line;
  std::getline(in, line);
  return line;
}

} // namespace

int main() {
  const PhysConst pc;
  // 1. seedFrequency against legacy Python values for default forces.
  {
    struct Ref {
      const char *kind;
      int A, ell;
      double value;
    };
    const Ref refs[] = {
        {"separable", 2, 0, 6.125033751803265},
        {"separable", 3, 0, 16.473574117215414},
        {"separable", 4, 0, 21.348949861954843},
        {"separable", 5, 0, 11.611081300668447},
        {"separable", 5, 1, 17.70134366729348},
        {"local", 2, 0, 9.72713668927566},
        {"local", 3, 0, 17.348550928030168},
        {"local", 4, 0, 24.948944274720482},
        {"local", 5, 0, 20.27747029342867},
        {"local", 5, 1, 26.611865892035276},
        {"spin-local", 3, 0, 17.348550928030168},
        {"spin-local", 4, 0, 24.948944274720482},
    };
    double worst = 0.0;
    for (const Ref &r : refs) {
      const Interaction f = defaultInteraction(r.kind);
      const double got = seedFrequency(r.A, r.ell, f, pc);
      worst = std::max(worst, std::fabs(got - r.value) / r.value);
      CHECK_CLOSE(got, r.value, 1e-5 * r.value);
    }
    std::printf("  seedFrequency: %d references, worst rel %.2e\n",
                (int)(sizeof(refs) / sizeof(*refs)), worst);
  }
  // 2. compactBasis: shape counts, SPD, determinism and nested extension.
  {
    const Interaction sep = defaultInteraction("separable");
    for (int A : {2, 3, 4, 5}) {
      const int n = A == 5 ? 30 : 9;
      const Basis b = compactBasis(A, n, 513, sep, pc);
      CHECK(b.particles == A && b.dim == A - 1);
      CHECK(b.shapes == n && allSpd(b));
      const Basis again = compactBasis(A, n, 513, sep, pc);
      CHECK(again.shapes == b.shapes && again.widths == b.widths &&
            again.directions == b.directions);
    }
    const Basis smallReq = compactBasis(3, 1, 513, sep, pc);
    CHECK(smallReq.shapes == 9); // prescribed seeds are always emitted
    const Basis b9 = compactBasis(3, 9, 513, sep, pc);
    const Basis b15 = compactBasis(3, 15, 513, sep, pc);
    CHECK(b15.shapes == 15 && allSpd(b15));
    const int d = 2;
    for (int i = 0; i < 9; ++i)
      for (int k = 0; k < d * d; ++k)
        CHECK(b9.widths[(size_t)i * 4 + k] == b15.widths[(size_t)i * 4 + k]);
    const Basis b15b = compactBasis(3, 15, 514, sep, pc);
    double diff = 0.0;
    for (size_t k = 0; k < b15.widths.size(); ++k)
      diff = std::max(diff, std::fabs(b15.widths[k] - b15b.widths[k]));
    CHECK(diff > 1e-6);
    const Basis a5more = compactBasis(5, 36, 991, sep, pc);
    CHECK(a5more.shapes == 36 && allSpd(a5more));
    std::printf("  compactBasis: nested extension and SPD checks passed\n");
  }
  // 3. trialShapes: exact count, SPD, determinism and seed dependence.
  {
    const Interaction spin = defaultInteraction("spin-local");
    for (int A : {3, 4}) {
      const Basis b = trialShapes(A, spin, 40, 38603, pc);
      CHECK(b.particles == A && b.dim == A - 1 && b.shapes == 40);
      CHECK(allSpd(b));
      const Basis again = trialShapes(A, spin, 40, 38603, pc);
      CHECK(again.widths == b.widths && again.directions == b.directions);
      const Basis other = trialShapes(A, spin, 40, 38604, pc);
      double diff = 0.0;
      for (size_t k = 0; k < b.widths.size(); ++k)
        diff = std::max(diff, std::fabs(b.widths[k] - other.widths[k]));
      CHECK(diff > 1e-6);
    }
    const Basis q = trialShapes(3, spin, 1, 38603, pc);
    CHECK(q.shapes == 1 && allSpd(q));
    const double qref =
        spin.rangeFm * spin.rangeFm * seedFrequency(3, 0, spin, pc) / pc.K();
    CHECK_CLOSE(q.widths[0], qref, 1e-10 * qref);
    CHECK_CLOSE(q.widths[1], 0.0, 1e-14);
    CHECK_CLOSE(q.widths[2], 0.0, 1e-14);
    CHECK_CLOSE(q.widths[3], qref, 1e-10 * qref);
    for (int A : {3, 4}) {
      const int d = A - 1;
      for (int L : {1, 2}) {
        const Basis bl = trialShapes(A, spin, 6, 38603, pc, L);
        CHECK(bl.shapes == 6 && allSpd(bl));
        for (int i = 0; i < bl.shapes; ++i) {
          double norm2 = 0.0;
          for (int k = 0; k < d; ++k)
            norm2 += bl.directions[(size_t)i * d + k] *
                     bl.directions[(size_t)i * d + k];
          CHECK(std::fabs(norm2 - 1.0) < 1e-12);
        }
        const Basis again = trialShapes(A, spin, 6, 38603, pc, L);
        CHECK(again.directions == bl.directions);
        const Basis zero = trialShapes(A, spin, 6, 38603, pc);
        for (double v : zero.directions)
          CHECK(v == 0.0);
      }
    }
    bool threw = false;
    try {
      (void)trialShapes(5, spin, 2, 38603, pc, 1);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)trialShapes(3, spin, 2, 38603, pc, 3);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    std::printf(
        "  trialShapes: exact count/SPD/seed/directions checks passed\n");
  }
  // 3b. Trapped-channel native families: cluster products, pair sources,
  // alpha subset/core selection and A=6 [42] basis.
  {
    const Interaction sep = defaultInteraction("separable");
    const Interaction local = defaultInteraction("local");
    const Basis alpha = compactBasis(4, 2, 817, sep, pc);
    const std::vector<double> hGrid = {2.0, 5.0};
    const Basis cluster = clusterBasis(alpha, hGrid, pc);
    CHECK(cluster.particles == 5 && cluster.dim == 4 &&
          cluster.shapes == alpha.shapes * 2 && allSpd(cluster));
    for (int i = 0; i < cluster.shapes; ++i)
      for (int r = 0; r < 3; ++r)
        for (int c = 3; c < 4; ++c)
          CHECK(cluster.widths[(size_t)i * 16 + r * 4 + c] == 0.0);
    // Legacy-pinned deterministic values: cluster_basis and both
    // cluster_pair_sources branches (separable uses the spectator Schur
    // complement S B n and the S d - q (d.n) (S B n) direction).
    CHECK_CLOSE(cluster.widths[0 * 16 + 0], 0.514836310424, 1e-6);
    CHECK_CLOSE(cluster.widths[1 * 16 + 15], 0.120576495273, 1e-6);
    CHECK_CLOSE(cluster.widths[9 * 16 + 0], 0.616638635547, 1e-6);
    CHECK_CLOSE(cluster.directions[0 * 4 + 3], -0.894427191, 1e-8);
    const Basis localSrc = clusterPairSources(alpha, hGrid, local, pc);
    const Basis sepSrc = clusterPairSources(alpha, hGrid, sep, pc);
    CHECK(localSrc.shapes == cluster.shapes &&
          sepSrc.shapes == cluster.shapes && allSpd(localSrc) &&
          allSpd(sepSrc));
    CHECK_CLOSE(localSrc.widths[0 * 16 + 0], 0.749409120632, 1e-6);
    CHECK_CLOSE(localSrc.widths[0 * 16 + 15], 0.634662623628, 1e-6);
    CHECK_CLOSE(sepSrc.widths[0 * 16 + 0], 0.616450852881, 1e-6);
    CHECK_CLOSE(sepSrc.widths[0 * 16 + 14], 0.15559721543, 1e-6);
    CHECK_CLOSE(sepSrc.widths[5 * 16 + 15], 0.92716017814, 1e-6);
    CHECK_CLOSE(sepSrc.widths[17 * 16 + 0], 0.97110237249, 1e-6);
    CHECK_CLOSE(sepSrc.directions[0 * 4 + 3], -0.400922062397, 1e-6);
    CHECK_CLOSE(sepSrc.directions[0 * 4 + 0], 0.422608960462, 1e-6);
    CHECK_CLOSE(sepSrc.directions[5 * 4 + 3], -0.392188673512, 1e-6);
    CHECK_CLOSE(sepSrc.directions[17 * 4 + 3], -0.444363721235, 1e-6);
    double maxShift = 0.0;
    for (size_t k = 0; k < localSrc.widths.size(); ++k)
      maxShift =
          std::max(maxShift, std::fabs(localSrc.widths[k] - cluster.widths[k]));
    CHECK(maxShift > 1e-6);
    const Basis pool = compactBasis(4, 5, 817, sep, pc);
    const std::vector<int> ids = alphaSubset(pool, sep, 2, {4.0}, 1e-8, pc);
    CHECK(ids.size() == 2 && ids[0] != ids[1] && ids[0] >= 0 && ids[1] >= 0 &&
          ids[0] < pool.shapes && ids[1] < pool.shapes);
    const std::vector<int> again = alphaSubset(pool, sep, 2, {4.0}, 1e-8, pc);
    CHECK(ids == again);
    const Basis core = clusterCore({4.0}, sep, 4, 2, 1e-8, false, pc);
    CHECK(core.particles == 4 && core.shapes == 2 && allSpd(core));
    const Basis coreTrap = clusterCore({4.0}, sep, 4, 2, 1e-8, true, pc);
    CHECK(coreTrap.particles == 4 && coreTrap.shapes >= 2 && allSpd(coreTrap));
    const Basis a6 = a6Basis(alpha, {1.0}, 1, 2, 1669, sep, pc);
    CHECK(a6.particles == 6 && a6.dim == 5 &&
          a6.shapes == 2 + alpha.shapes + 2 && allSpd(a6));
    // a6Basis deterministic part against legacy a6_basis (same core/grid).
    const Basis a6pin = a6Basis(alpha, {1.0}, 2, 0, 1669, sep, pc);
    CHECK(a6pin.shapes == 2 + alpha.shapes * 4);
    CHECK_CLOSE(a6pin.widths[0 * 25 + 18], 0.023825915466, 1e-7);
    CHECK_CLOSE(a6pin.widths[1 * 25 + 24], 0.0245493744377, 1e-7);
    CHECK_CLOSE(a6pin.widths[2 * 25 + 0], 0.514836310424, 1e-6);
    CHECK_CLOSE(a6pin.widths[5 * 25 + 24], 1.35045674706, 1e-6);
    CHECK_CLOSE(a6pin.widths[37 * 25 + 0], 1.26988354818, 1e-6);
    std::printf("  cluster/A=6 native families: cluster %d, pair-src %d, "
                "core %d (trap %d), a6 %d shapes\n",
                cluster.shapes, localSrc.shapes, core.shapes, coreTrap.shapes,
                a6.shapes);
  }
  // 4. CLI basis writer + fixture reader + solve/record provenance.
  {
    const fs::path dir =
        fs::temp_directory_path() /
        ("gausscode_test_basisgen_" + std::to_string((long long)getpid()));
    fs::create_directories(dir);
    const fs::path fixture = dir / "triton_compact.txt";
    CHECK(runBasisCli("triton --out \"" + fixture.string() +
                      "\" --kind separable --family compact --shapes 9 "
                      "--seed 513 --traps 0 --levels 1") == 0);
    const Fixture fx = readFixture(fixture.string());
    CHECK(fx.system == "triton" && fx.particles == 3 && fx.shapes == 9);
    CHECK(fx.generator == "native-basisgen-v1" &&
          fx.generatorFamily == "compact" && fx.generatorSeed == 513 &&
          fx.generatorRequested == 9);
    CHECK(fx.force.kind == "separable" && allSpd(fx.basis));
    const Interaction sep = defaultInteraction("separable");
    const Basis direct = compactBasis(3, 9, 513, sep, pc);
    double wdiff = 0.0;
    for (size_t k = 0; k < direct.widths.size(); ++k)
      wdiff = std::max(wdiff, std::fabs(direct.widths[k] - fx.basis.widths[k]));
    CHECK(wdiff < 1e-13);
    const fs::path csv = dir / "levels.csv";
    const fs::path rec = dir / "run.record";
    const std::string solveCmd =
        std::string("\"") + GAUSSCODE_BINARY + "\" triton --basis \"" +
        fixture.string() + "\" --csv \"" + csv.string() + "\" --record \"" +
        rec.string() + "\" > /dev/null 2>&1";
    CHECK(std::system(solveCmd.c_str()) == 0);
    // 64-bit generator seeds round-trip (previously truncated to int).
    {
      const fs::path bigFixture = dir / "triton_bigseed.txt";
      CHECK(runBasisCli("triton --out \"" + bigFixture.string() +
                        "\" --shapes 9 --seed 4294967295") == 0);
      const Fixture big = readFixture(bigFixture.string());
      CHECK(big.hasGeneratorSeed && big.generatorSeed == 4294967295ULL);
      const fs::path zeroFixture = dir / "triton_zeroseed.txt";
      CHECK(runBasisCli("triton --out \"" + zeroFixture.string() +
                        "\" --shapes 9 --seed 0") == 0);
      const Fixture zero = readFixture(zeroFixture.string());
      CHECK(zero.hasGeneratorSeed && zero.generatorSeed == 0ULL);
    }
    const auto rows = readCsv(csv);
    CHECK(rows.size() == 2 && rows[0].size() == 16 && rows[1].size() == 16);
    const SolveResult directSolve =
        solveNucleus(3, {0.0}, sep, direct, 1, 1e-8, "0", 0.0, nullptr, nullptr,
                     nullptr, EigenOptions{}, nullptr, pc);
    if (rows.size() == 2 && rows[1].size() == 16)
      CHECK_CLOSE(
          std::stod(rows[1][6]), directSolve.levels[0].energyMev,
          1e-8 * std::max(1.0, std::fabs(directSolve.levels[0].energyMev)));
    const std::string rline = firstLine(rec);
    CHECK(rline.find(" generator=native-basisgen-v1 ") != std::string::npos);
    CHECK(rline.find(" generator_family=compact ") != std::string::npos);
    CHECK(rline.find(" generator_seed=513 ") != std::string::npos);
    CHECK(rline.find(" generator_requested=9 ") != std::string::npos);
    CHECK(rline.find(" code_version=") != std::string::npos);
    CHECK(rline.find(" code_commit=") != std::string::npos);
    // Version command and fixture writer comment line.
    {
      const fs::path verFile = dir / "version.txt";
      const std::string verCmd = std::string("\"") + GAUSSCODE_BINARY +
                                 "\" --version > \"" + verFile.string() +
                                 "\" 2>&1";
      CHECK(std::system(verCmd.c_str()) == 0);
      const std::string vline = firstLine(verFile);
      CHECK(vline.find("gausscode 0.4.0 (commit ") == 0);
      std::ifstream fixtureIn(fixture);
      std::string l0, l1;
      std::getline(fixtureIn, l0);
      std::getline(fixtureIn, l1);
      CHECK(l1.find("# gausscode ") == 0);
      CHECK(l1.find(" commit ") != std::string::npos);
    }
    // Shape import: plain widths file -> validated fixture, fresh basis hash.
    {
      const fs::path wfile = dir / "widths.txt";
      {
        std::ofstream out(wfile);
        out << "0.514836 0 0 0.514836\n1.269884 0 0 0.514836\n";
      }
      const fs::path imp = dir / "imported.txt";
      CHECK(runBasisCli("import triton --out \"" + imp.string() +
                        "\" --widths \"" + wfile.string() + "\"") == 0);
      const Fixture ifx = readFixture(imp.string());
      CHECK(ifx.generator == "native-import-v1" &&
            ifx.generatorFamily == "import" && ifx.shapes == 2 &&
            allSpd(ifx.basis));
      CHECK(ifx.basisHash == fixtureBasisHash(ifx.basis));
      CHECK_CLOSE(ifx.basis.widths[0], 0.514836, 1e-14);
      CHECK_CLOSE(ifx.basis.directions[0], 0.0, 1e-14);
      const SolveResult impSolve =
          solveNucleus(3, {0.0}, sep, ifx.basis, 1, 1e-8, "0", 0.0, nullptr,
                       nullptr, nullptr, EigenOptions{}, nullptr, pc);
      const fs::path impCsv = dir / "imported.csv";
      const std::string impCmd = std::string("\"") + GAUSSCODE_BINARY +
                                 "\" triton --basis \"" + imp.string() +
                                 "\" --csv \"" + impCsv.string() +
                                 "\" > /dev/null 2>&1";
      CHECK(std::system(impCmd.c_str()) == 0);
      const auto irows = readCsv(impCsv);
      CHECK(irows.size() == 2 && irows[1].size() == 16);
      if (irows.size() == 2 && irows[1].size() == 16)
        CHECK_CLOSE(std::stod(irows[1][6]), impSolve.levels[0].energyMev,
                    1e-8 *
                        std::max(1.0, std::fabs(impSolve.levels[0].energyMev)));
      // Symmetric indefinite matrix is rejected.
      const fs::path badW = dir / "bad_widths.txt";
      {
        std::ofstream out(badW);
        out << "1 0 0 -1\n";
      }
      CHECK(runBasisCli("import triton --out \"" +
                        (dir / "bad_imp.txt").string() + "\" --widths \"" +
                        badW.string() + "\"") != 0);
      // --add-shapes appends designed shapes to a generated family.
      const fs::path added = dir / "added.txt";
      CHECK(runBasisCli("triton --out \"" + added.string() +
                        "\" --shapes 9 --seed 513 --add-shapes \"" +
                        wfile.string() + "\"") == 0);
      const Fixture afx = readFixture(added.string());
      CHECK(afx.shapes == 11 && allSpd(afx.basis));
      CHECK_CLOSE(afx.basis.widths[9 * 4 + 0], 0.514836, 1e-14);
      CHECK_CLOSE(afx.basis.widths[10 * 4 + 0], 1.269884, 1e-14);
      // Spin-local sector import: L=2 needs directions, L=0 does not.
      const fs::path sw = dir / "spin_widths.txt";
      {
        std::ofstream out(sw);
        out << "1.0 0.2 0.2 1.1\n";
      }
      const fs::path spinImp = dir / "spin_import.txt";
      CHECK(runBasisCli("import triton --kind spin-local --out \"" +
                        spinImp.string() + "\" --widths \"" + sw.string() +
                        "\" --sector 0,1,1,1,1") == 0);
      const Fixture sifx = readFixture(spinImp.string());
      CHECK(sifx.hasSector && sifx.sector.L == 0 && sifx.sector.twoS == 1 &&
            sifx.force.kind == "spin-local");
      CHECK(runBasisCli("import triton --kind spin-local --out \"" +
                        (dir / "bad_spin.txt").string() + "\" --widths \"" +
                        sw.string() + "\" --sector 2,1,3,1,1") != 0);
      const fs::path sd = dir / "spin_dirs.txt";
      {
        std::ofstream out(sd);
        out << "1.0 0.5\n";
      }
      CHECK(runBasisCli("import triton --kind spin-local --out \"" +
                        (dir / "spin_l2.txt").string() + "\" --widths \"" +
                        sw.string() + "\" --directions \"" + sd.string() +
                        "\" --sector 2,1,3,1,1") == 0);
      // P6d-3 (R62): schema v5 L=2 basis blocks and import flags.
      {
        const fs::path l0w = dir / "v5_l0w.txt";
        const fs::path l0d = dir / "v5_l0d.txt";
        const fs::path l2w = dir / "v5_l2w.txt";
        const fs::path l2d = dir / "v5_l2d.txt";
        {
          std::ofstream out(l0w);
          out << "1.1 0.4 0.4 0.9\n0.7 -0.25 -0.25 1.3\n";
        }
        {
          std::ofstream out(l0d);
          out << "1.0 0.0\n0.6 0.8\n";
        }
        {
          std::ofstream out(l2w);
          out << "0.9 0.2 0.2 1.0\n0.6 -0.1 -0.1 1.2\n";
        }
        {
          std::ofstream out(l2d);
          out << "1.0 0.0\n0.0 1.0\n";
        }
        const fs::path v5 = dir / "v5.txt";
        CHECK(runBasisCli("import triton --kind spin-local --out \"" +
                          v5.string() + "\" --widths \"" + l0w.string() +
                          "\" --directions \"" + l0d.string() +
                          "\" --sector 0,1,1,1,1 --l2-widths \"" +
                          l2w.string() + "\" --l2-directions \"" +
                          l2d.string() + "\"") == 0);
        const Fixture vfx = readFixture(v5.string());
        CHECK(vfx.schemaVersion == 5 && vfx.hasL2Basis &&
              vfx.l2Basis.particles == 3 && vfx.l2Basis.dim == 2 &&
              vfx.l2Basis.shapes == 2 && allSpd(vfx.l2Basis));
        CHECK(vfx.basisHash == fixtureBasisHash(vfx.basis, &vfx.l2Basis));
        CHECK(vfx.basisHash != fixtureBasisHash(vfx.basis));
        // R62b: tampered basis_hash is rejected on read.
        {
          const fs::path badHash = dir / "v5_badhash.txt";
          std::ifstream src(v5.string());
          std::ofstream out(badHash);
          std::string line;
          bool flipped = false;
          while (std::getline(src, line)) {
            if (!flipped && line.rfind("basis_hash ", 0) == 0) {
              const size_t at = line.find(' ', 10);
              line[at + 1] = (line[at + 1] == '0') ? '1' : '0';
              flipped = true;
            }
            out << line << "\n";
          }
          out.close();
          bool threw = false;
          try {
            (void)readFixture(badHash.string());
          } catch (const std::runtime_error &e) {
            threw = std::string(e.what()).find("basis_hash mismatch") !=
                    std::string::npos;
          }
          CHECK(flipped && threw);
        }
        // Missing directions / schema-v4 l2 key / zero direction rejected.
        CHECK(runBasisCli("import triton --kind spin-local --out \"" +
                          (dir / "v5bad.txt").string() + "\" --widths \"" +
                          l0w.string() + "\" --directions \"" + l0d.string() +
                          "\" --l2-widths \"" + l2w.string() + "\"") != 0);
        {
          const fs::path zd = dir / "v5_zerodir.txt";
          std::ofstream out(zd);
          out << "0 0\n1 0\n";
          CHECK(runBasisCli("import triton --kind spin-local --out \"" +
                            (dir / "v5bad2.txt").string() + "\" --widths \"" +
                            l0w.string() + "\" --directions \"" + l0d.string() +
                            "\" --l2-widths \"" + l2w.string() +
                            "\" --l2-directions \"" + zd.string() + "\"") != 0);
        }
        {
          // A v4 fixture carrying l2 keys is rejected by the reader.
          const fs::path v4bad = dir / "v4_l2.txt";
          std::ifstream src(v5.string());
          std::ofstream out(v4bad);
          std::string line;
          bool first = true;
          while (std::getline(src, line)) {
            if (first) {
              out << "# fewbody-cg basis fixture v4\n";
              first = false;
            } else if (line.rfind("l2_shapes", 0) == 0) {
              break;
            } else {
              out << line << "\n";
            }
          }
          bool threw = false;
          try {
            (void)readFixture(v4bad.string());
          } catch (const std::runtime_error &) {
            threw = true;
          }
          CHECK(threw);
        }
        std::printf("  fixture v5 L=2 basis import/hash/rejections ok\n");
      }
      // R65: schema v6 L=1 linear basis blocks and import flags.
      {
        const fs::path l0w = dir / "v6_l0w.txt";
        const fs::path l0d = dir / "v6_l0d.txt";
        const fs::path l1w = dir / "v6_l1w.txt";
        const fs::path l1d = dir / "v6_l1d.txt";
        {
          std::ofstream out(l0w);
          out << "1.1 0.4 0.4 0.9\n";
        }
        {
          std::ofstream out(l0d);
          out << "1.0 0.0\n";
        }
        {
          std::ofstream out(l1w);
          out << "0.8 0.15 0.15 1.05\n0.55 -0.1 -0.1 1.2\n";
        }
        {
          std::ofstream out(l1d);
          out << "1.0 0.0\n0.0 1.0\n";
        }
        const fs::path v6 = dir / "v6.txt";
        CHECK(runBasisCli("import triton --kind spin-local --out \"" +
                          v6.string() + "\" --widths \"" + l0w.string() +
                          "\" --directions \"" + l0d.string() +
                          "\" --sector 0,1,1,1,1 --l1-widths \"" +
                          l1w.string() + "\" --l1-directions \"" +
                          l1d.string() + "\"") == 0);
        const Fixture vfx = readFixture(v6.string());
        CHECK(vfx.schemaVersion == 6 && vfx.hasL1Basis && !vfx.hasL2Basis &&
              vfx.l1Basis.particles == 3 && vfx.l1Basis.dim == 2 &&
              vfx.l1Basis.shapes == 2 && allSpd(vfx.l1Basis));
        // A v6 l1Basis supplies the L=1 reference even when the primary
        // L=0 block has zero directions.
        const fs::path l0zero = dir / "v6_l0zero.txt";
        {
          std::ofstream out(l0zero);
          out << "0 0\n";
        }
        const fs::path v6zero = dir / "v6_zero_primary.txt";
        CHECK(runBasisCli("import triton --kind spin-local --out \"" +
                          v6zero.string() + "\" --widths \"" + l0w.string() +
                          "\" --directions \"" + l0zero.string() +
                          "\" --sector 1,1,1,1,-1 --l1-widths \"" +
                          l1w.string() + "\" --l1-directions \"" +
                          l1d.string() + "\"") == 0);
        const Fixture zfx = readFixture(v6zero.string());
        CHECK(zfx.hasSector && zfx.sector.L == 1 && zfx.hasL1Basis &&
              zfx.shapes == 1 && zfx.l1Basis.shapes == 2 && allSpd(zfx.basis) &&
              allSpd(zfx.l1Basis));
        CHECK(vfx.basisHash ==
              fixtureBasisHash(vfx.basis, nullptr, &vfx.l1Basis));
        CHECK(vfx.basisHash != fixtureBasisHash(vfx.basis));
        CHECK(runBasisCli("import triton --kind spin-local --out \"" +
                          (dir / "v6bad.txt").string() + "\" --widths \"" +
                          l0w.string() + "\" --directions \"" + l0d.string() +
                          "\" --l1-widths \"" + l1w.string() + "\"") != 0);
        {
          const fs::path zd = dir / "v6_zerodir.txt";
          std::ofstream out(zd);
          out << "0 0\n1 0\n";
          CHECK(runBasisCli("import triton --kind spin-local --out \"" +
                            (dir / "v6bad2.txt").string() + "\" --widths \"" +
                            l0w.string() + "\" --directions \"" + l0d.string() +
                            "\" --l1-widths \"" + l1w.string() +
                            "\" --l1-directions \"" + zd.string() + "\"") != 0);
        }
        {
          const fs::path v5bad = dir / "v5_l1.txt";
          std::ifstream src(v6.string());
          std::ofstream out(v5bad);
          std::string line;
          bool first = true;
          while (std::getline(src, line)) {
            if (first) {
              out << "# fewbody-cg basis fixture v5\n";
              first = false;
            } else {
              out << line << "\n";
            }
          }
          bool threw = false;
          try {
            (void)readFixture(v5bad.string());
          } catch (const std::runtime_error &) {
            threw = true;
          }
          CHECK(threw);
        }
        // Both L=2 and L=1 blocks use schema v6 and one combined hash.
        const fs::path l2w = dir / "v6_l2w.txt";
        const fs::path l2d = dir / "v6_l2d.txt";
        {
          std::ofstream out(l2w);
          out << "0.9 0.2 0.2 1.0\n";
        }
        {
          std::ofstream out(l2d);
          out << "1.0 0.0\n";
        }
        const fs::path v6both = dir / "v6both.txt";
        CHECK(runBasisCli("import triton --kind spin-local --out \"" +
                          v6both.string() + "\" --widths \"" + l0w.string() +
                          "\" --directions \"" + l0d.string() +
                          "\" --l2-widths \"" + l2w.string() +
                          "\" --l2-directions \"" + l2d.string() +
                          "\" --l1-widths \"" + l1w.string() +
                          "\" --l1-directions \"" + l1d.string() + "\"") == 0);
        const Fixture bfx = readFixture(v6both.string());
        CHECK(bfx.schemaVersion == 6 && bfx.hasL2Basis && bfx.hasL1Basis);
        CHECK(bfx.basisHash ==
              fixtureBasisHash(bfx.basis, &bfx.l2Basis, &bfx.l1Basis));
        CHECK(bfx.basisHash != fixtureBasisHash(bfx.basis, &bfx.l2Basis));
        std::printf("  fixture v6 L=1 basis import/hash/rejections ok\n");
      }
      // n-alpha import with an explicit alpha block.
      const fs::path nw = dir / "nalpha_widths.txt";
      {
        std::ofstream out(nw);
        out << "0.514836 0 0 0 0 0.514836 0 0 0 0 0.514836 0 0 0 0 0.004823\n";
      }
      const fs::path aw = dir / "alpha_widths.txt";
      {
        std::ofstream out(aw);
        out << "0.514836 0 0 0 0.514836 0 0 0 0.514836\n";
      }
      const fs::path nimp = dir / "nalpha_import.txt";
      CHECK(runBasisCli("import n-alpha --out \"" + nimp.string() +
                        "\" --widths \"" + nw.string() +
                        "\" --alpha-widths \"" + aw.string() +
                        "\" --traps 1.0") == 0);
      const Fixture nifx = readFixture(nimp.string());
      CHECK(nifx.channel == "both" && nifx.hasAlphaBasis && nifx.shapes == 1 &&
            nifx.alphaBasis.shapes == 1 &&
            nifx.generator == "native-import-v1");
    }
    // Spin-local trial fixture.
    const fs::path spinFixture = dir / "triton_trial.txt";
    CHECK(runBasisCli("triton --out \"" + spinFixture.string() +
                      "\" --kind spin-local --family trial --shapes 20 "
                      "--seed 38603") == 0);
    const Fixture sfx = readFixture(spinFixture.string());
    CHECK(sfx.force.kind == "spin-local" && sfx.shapes == 20 &&
          sfx.generatorFamily == "trial" && sfx.generatorSeed == 38603);
    CHECK(allSpd(sfx.basis));
    // Generated L=1/L=2 trial fixtures carry nonzero directions and sectors.
    const fs::path l1Fixture = dir / "triton_l1_trial.txt";
    CHECK(runBasisCli("triton --out \"" + l1Fixture.string() +
                      "\" --kind spin-local --family trial --shapes 4 "
                      "--seed 513 --orbital-l 1 --sector 1,1,1,1,-1") == 0);
    const Fixture l1fx = readFixture(l1Fixture.string());
    CHECK(l1fx.hasSector && l1fx.sector.L == 1 && l1fx.sector.twoJ == 1 &&
          l1fx.shapes == 4 && allSpd(l1fx.basis));
    for (int i = 0; i < l1fx.shapes; ++i) {
      double norm2 = 0.0;
      for (int k = 0; k < l1fx.basis.dim; ++k)
        norm2 += l1fx.basis.directions[(size_t)i * l1fx.basis.dim + k] *
                 l1fx.basis.directions[(size_t)i * l1fx.basis.dim + k];
      CHECK(std::fabs(norm2 - 1.0) < 1e-12);
    }
    const fs::path l2Fixture = dir / "alpha_l2_trial.txt";
    CHECK(runBasisCli("alpha --out \"" + l2Fixture.string() +
                      "\" --kind spin-local --family trial --shapes 3 "
                      "--seed 817 --orbital-l 2 --sector 2,0,4,0,1") == 0);
    const Fixture l2fx = readFixture(l2Fixture.string());
    CHECK(l2fx.hasSector && l2fx.sector.L == 2 && l2fx.sector.twoJ == 4 &&
          l2fx.shapes == 3 && allSpd(l2fx.basis));
    const fs::path l1Auto = dir / "triton_l1_auto.txt";
    CHECK(runBasisCli("triton --out \"" + l1Auto.string() +
                      "\" --kind spin-local --family trial --shapes 2 "
                      "--seed 513 --sector 1,1,1,1,-1") == 0);
    const Fixture l1af = readFixture(l1Auto.string());
    CHECK(l1af.hasSector && l1af.sector.L == 1 && allSpd(l1af.basis));
    for (double v : l1af.basis.directions)
      CHECK(std::isfinite(v));
    CHECK(runBasisCli("triton --out \"" + (dir / "bad_l1.txt").string() +
                      "\" --kind spin-local --family trial --shapes 2 "
                      "--orbital-l 1 --sector 0,1,1,1,1") != 0);
    CHECK(runBasisCli("triton --out \"" + (dir / "bad_l2.txt").string() +
                      "\" --kind separable --family compact --shapes 2 "
                      "--orbital-l 1") != 0);
    const fs::path lw = dir / "l1_import_widths.txt";
    {
      std::ofstream out(lw);
      out << "1.0 0.0 0.0 1.0\n";
    }
    CHECK(runBasisCli("import triton --kind spin-local --out \"" +
                      (dir / "bad_l3.txt").string() + "\" --widths \"" +
                      lw.string() + "\" --orbital-l 1") != 0);
    // Invalid combinations / missing output.
    CHECK(runBasisCli("triton --kind separable --family trial") != 0);
    CHECK(runBasisCli("triton --out \"" + (dir / "bad.txt").string() +
                      "\" --kind separable --family compact --shapes 0") != 0);
    CHECK(runBasisCli("triton --out \"" + (dir / "bad.txt").string() +
                      "\" --kind spin-local --family compact --shapes 2") != 0);
    const fs::path nalphaFixture = dir / "nalpha.txt";
    CHECK(runBasisCli("n-alpha --out \"" + nalphaFixture.string() +
                      "\" --shapes 5 --alpha-shapes 4 --core-shapes 4 "
                      "--relative-widths 4 --traps 1.0") == 0);
    const Fixture nfx = readFixture(nalphaFixture.string());
    CHECK(nfx.system == "n-alpha" && nfx.particles == 5 && nfx.hasAlphaBasis &&
          nfx.basis.shapes >= 5 && nfx.alphaBasis.shapes >= 4 &&
          nfx.channel == "both" && allSpd(nfx.basis) && allSpd(nfx.alphaBasis));
    // Generated trapped fixtures solve through the normal CLI without extra
    // channel flags (M1 regression).
    const fs::path nalphaCsv = dir / "nalpha.csv";
    const std::string nalphaSolve = std::string("\"") + GAUSSCODE_BINARY +
                                    "\" n-alpha --basis \"" +
                                    nalphaFixture.string() + "\" --csv \"" +
                                    nalphaCsv.string() + "\" > /dev/null 2>&1";
    CHECK(std::system(nalphaSolve.c_str()) == 0);
    const auto nrows = readCsv(nalphaCsv);
    CHECK(nrows.size() == 3 && nrows[1].size() == 16 && nrows[1][1] == "S" &&
          nrows[2][1] == "P");
    const fs::path a6Fixture = dir / "a6.txt";
    CHECK(runBasisCli("a6 --out \"" + a6Fixture.string() +
                      "\" --shapes 2 --alpha-shapes 4 --core-shapes 2 "
                      "--relative-widths 1 --traps 1.0") == 0);
    const Fixture afx = readFixture(a6Fixture.string());
    CHECK(afx.system == "a6" && afx.particles == 6 && afx.hasAlphaBasis &&
          afx.channel == "0+ [42]" && afx.basis.shapes >= 2 &&
          allSpd(afx.basis) && allSpd(afx.alphaBasis));
    const fs::path a6Csv = dir / "a6.csv";
    const std::string a6Solve = std::string("\"") + GAUSSCODE_BINARY +
                                "\" a6 --basis \"" + a6Fixture.string() +
                                "\" --csv \"" + a6Csv.string() +
                                "\" > /dev/null 2>&1";
    CHECK(std::system(a6Solve.c_str()) == 0);
    const auto arows = readCsv(a6Csv);
    CHECK(arows.size() == 2 && arows[1].size() == 16);
    fs::remove_all(dir);
    std::printf("  CLI basis fixture + solve/provenance checks passed\n");
  }
  return gausscode_test::finish("TestBasisGen");
}
