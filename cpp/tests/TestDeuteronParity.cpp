// Replay parity: native solveNucleus on fixture bases versus the Python
// reference rows stored in the fixtures (in-tree small cases plus the
// generated default and edge cases when GAUSSCODE_FIXTURES is set).
// Acceptance: TestHarness.h energyTolerance/radiusTolerance (testing.md).
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <stdexcept>
#include <vector>

#include <lapacke.h>

#include "gausscode/Fixture.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Observables.h"
#include "gausscode/Solver.h"
#include "gausscode/Symmetry.h"

using namespace gausscode;
namespace fs = std::filesystem;

int main() {
  std::vector<fs::path> fixtures;
  std::vector<std::string> seen;
  auto collect = [&](const fs::path &dir) {
    if (!fs::exists(dir))
      return;
    std::vector<fs::path> files;
    for (const auto &entry : fs::directory_iterator(dir))
      if (entry.path().extension() == ".txt")
        files.push_back(entry.path());
    std::sort(files.begin(), files.end());
    for (const auto &path : files) {
      const std::string name = path.filename().string();
      if (std::find(seen.begin(), seen.end(), name) != seen.end())
        continue;
      seen.push_back(name);
      fixtures.push_back(path);
    }
  };
  collect(GAUSSCODE_FIXTURE_DIR);
  if (const char *env = std::getenv("GAUSSCODE_FIXTURES"))
    collect(env);
  CHECK(!fixtures.empty());

  int checked = 0;
  for (const auto &path : fixtures) {
    const Fixture fx = readFixture(path.string());
    CHECK(fx.particles == 2);
    // The fixture's permutation weights are the C++ projector of Symmetry.h.
    const SpatialWeights sw = spatialWeights(fx.particles);
    CHECK(fx.permWeights.size() == sw.weights.size());
    for (size_t p = 0; p < fx.permWeights.size() && p < sw.weights.size(); ++p)
      CHECK_CLOSE(fx.permWeights[p], sw.weights[p], 1e-15);

    const SolveResult res =
        solveNucleus(fx.particles, fx.traps, fx.kernelForce, fx.basis,
                     fx.levels, fx.cutoff, fx.channel, fx.diagonalFloor);
    CHECK(res.levels.size() == fx.expected.size());
    for (size_t i = 0; i < res.levels.size() && i < fx.expected.size(); ++i) {
      const LevelRow &got = res.levels[i];
      const ExpectedRow &want = fx.expected[i];
      CHECK(got.index == want.index);
      CHECK(got.rank == want.rank);
      CHECK(got.shapes == want.shapes);
      CHECK_CLOSE(got.h0Mev, want.h0Mev, 1e-12);
      const double tolE = gausscode_test::energyTolerance(want.energyMev);
      const double tolM =
          gausscode_test::radiusTolerance(want.energyMev, want.matterRadiusFm);
      CHECK_CLOSE(got.energyMev, want.energyMev, tolE);
      CHECK_CLOSE(got.matterRadiusFm, want.matterRadiusFm, tolM);
      CHECK(got.pointProtonRadiusFm.has_value() &&
            got.chargeRadiusFm.has_value());
      if (got.pointProtonRadiusFm && got.chargeRadiusFm) {
        CHECK_CLOSE(*got.pointProtonRadiusFm, want.pointProtonRadiusFm,
                    gausscode_test::radiusTolerance(want.energyMev,
                                                    want.pointProtonRadiusFm));
        CHECK_CLOSE(*got.chargeRadiusFm, want.chargeRadiusFm,
                    gausscode_test::radiusTolerance(want.energyMev,
                                                    want.chargeRadiusFm));
      }
      if (got.rank != want.rank ||
          std::fabs(got.energyMev - want.energyMev) > tolE)
        std::printf("  %s row %zu: E %.12g vs %.12g, rank %d vs %d\n",
                    path.filename().c_str(), i, got.energyMev, want.energyMev,
                    got.rank, want.rank);
    }
    // State round trip in the primitive basis on the first fixture:
    // c = C z from the lowest Ritz state of the canonical operators has
    // c^T N c = 1 and generalized residual H c - E N c small relative to
    // |H c| + |E N c| (CG_FewBody [eq:canonical-transform], [eq:ritz]).
    if (checked == 0 && !fx.traps.empty()) {
      const Slots slots =
          spatialMatrices(fx.particles, fx.basis, fx.kernelForce);
      const PrimitiveOperators ops = spatialOperators(slots, fx.kernelForce);
      const CanonicalResult can =
          canonicalize(ops.norm, {ops.kinetic, ops.potential, ops.rho},
                       fx.cutoff, fx.diagonalFloor);
      const MetricMap &map = can.map;
      const int r = map.rank, n = fx.basis.shapes;
      CHECK((int)map.ids.size() == map.selected);
      for (int i = 0; i < n; ++i) {
        const bool selected =
            std::find(map.ids.begin(), map.ids.end(), i) != map.ids.end();
        double rowNorm = 0.0;
        for (int a = 0; a < r; ++a)
          rowNorm += std::fabs(map.C[(size_t)i * r + a]);
        CHECK((rowNorm > 0.0) == selected);
      }
      const double cTrap = fx.traps[0] * fx.traps[0] / (2.0 * kK);
      std::vector<double> H((size_t)r * r), A((size_t)r * r);
      for (int i = 0; i < r; ++i)
        for (int j = 0; j < r; ++j) {
          const size_t idx = (size_t)i * r + j;
          H[idx] = can.operators[0][idx] + can.operators[1][idx] +
                   cTrap * can.operators[2][idx];
          A[(size_t)j * r + i] = H[idx];
        }
      std::vector<double> w(r);
      CHECK(LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'V', 'L', r, A.data(), r,
                           w.data()) == 0);
      // Lowest eigenvector z (column 0 of the column-major eigensolve).
      std::vector<double> c((size_t)n, 0.0);
      for (int i = 0; i < n; ++i)
        for (int a = 0; a < r; ++a)
          c[i] += map.C[(size_t)i * r + a] * A[a];
      std::vector<double> primitiveH((size_t)n * n);
      for (size_t k = 0; k < primitiveH.size(); ++k)
        primitiveH[k] = ops.kinetic[k] + ops.potential[k] + cTrap * ops.rho[k];
      double hc2 = 0.0, enc2 = 0.0, res2 = 0.0, cNc = 0.0;
      for (int i = 0; i < n; ++i) {
        double hc = 0.0, nc = 0.0;
        for (int j = 0; j < n; ++j) {
          hc += primitiveH[(size_t)i * n + j] * c[j];
          nc += ops.norm[(size_t)i * n + j] * c[j];
        }
        const double enc = w[0] * nc;
        cNc += c[i] * nc;
        hc2 += hc * hc;
        enc2 += enc * enc;
        res2 += (hc - enc) * (hc - enc);
      }
      CHECK_CLOSE(cNc, 1.0, 1e-10);
      CHECK(res2 <= 1e-20 * (hc2 + enc2));
    }
    ++checked;
  }
  std::printf("checked %d fixtures\n", checked);
  return gausscode_test::finish("TestDeuteronParity");
}
