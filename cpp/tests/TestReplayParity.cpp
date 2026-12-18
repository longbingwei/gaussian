// Replay parity: native solver on fixture bases (A=2..6: deuteron,
// triton, alpha, n-alpha, a6) versus the Python reference rows stored in
// the fixtures. Acceptance: TestHarness.h energyTolerance/radiusTolerance
// (testing.md); near-degenerate rows are compared by multiplet sums.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Fixture.h"
#include "gausscode/Hash.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Observables.h"
#include "gausscode/Solver.h"
#include "gausscode/Symmetry.h"

using namespace gausscode;
namespace fs = std::filesystem;

namespace {

template <class F> bool throwsInvalid(F fn) {
  try {
    fn();
  } catch (const std::invalid_argument &) {
    return true;
  }
  return false;
}

bool sameMultiplet(const LevelRow &a, const LevelRow &b) {
  return a.h0Mev == b.h0Mev && a.channel == b.channel &&
         std::fabs(a.energyMev - b.energyMev) <=
             1e-7 * std::max(1.0, std::fabs(a.energyMev));
}

void compareRow(const LevelRow &got, const ExpectedRow &want, const Fixture &fx,
                const fs::path &path) {
  CHECK(got.system == fx.system);
  CHECK(got.channel == want.channel);
  CHECK(got.index == want.index);
  // The default overlap tolerance (1e-8) sits at least 10x above the noise
  // floor of the normalized overlap: the retained rank must match exactly.
  CHECK(got.rank == want.rank);
  if (got.rank != want.rank)
    std::printf("  %s: rank %d vs %d\n", path.filename().c_str(), got.rank,
                want.rank);
  CHECK(got.shapes == want.shapes);
  CHECK_CLOSE(got.h0Mev, want.h0Mev, 1e-12);
  const double tolE = gausscode_test::energyTolerance(want.energyMev);
  CHECK_CLOSE(got.energyMev, want.energyMev, tolE);
  CHECK_CLOSE(
      got.matterRadiusFm, want.matterRadiusFm,
      gausscode_test::radiusTolerance(want.energyMev, want.matterRadiusFm));
  CHECK(got.pointProtonRadiusFm.has_value() ==
        want.pointProtonRadiusFm.has_value());
  if (got.pointProtonRadiusFm && want.pointProtonRadiusFm)
    CHECK_CLOSE(*got.pointProtonRadiusFm, *want.pointProtonRadiusFm,
                gausscode_test::radiusTolerance(want.energyMev,
                                                *want.pointProtonRadiusFm));
  CHECK(got.chargeRadiusFm.has_value() == want.chargeRadiusFm.has_value());
  if (got.chargeRadiusFm && want.chargeRadiusFm)
    CHECK_CLOSE(
        *got.chargeRadiusFm, *want.chargeRadiusFm,
        gausscode_test::radiusTolerance(want.energyMev, *want.chargeRadiusFm));
  CHECK(got.alphaEnergyMev.has_value() == want.alphaEnergyMev.has_value());
  if (got.alphaEnergyMev && want.alphaEnergyMev)
    CHECK_CLOSE(*got.alphaEnergyMev, *want.alphaEnergyMev,
                gausscode_test::energyTolerance(*want.alphaEnergyMev));
  CHECK(got.relativeEnergyMev.has_value() ==
        want.relativeEnergyMev.has_value());
  if (got.relativeEnergyMev && want.relativeEnergyMev)
    CHECK_CLOSE(*got.relativeEnergyMev, *want.relativeEnergyMev,
                gausscode_test::energyTolerance(*want.relativeEnergyMev));
  if (std::fabs(got.energyMev - want.energyMev) > tolE)
    std::printf("  %s %s h0=%g i=%d: E %.12g vs %.12g, rank %d vs %d\n",
                path.filename().c_str(), want.channel.c_str(), want.h0Mev,
                want.index, got.energyMev, want.energyMev, got.rank, want.rank);
}

// Invariant-subspace comparison for a near-degenerate multiplet: the
// individual eigenvectors (and radii) are arbitrary inside the subspace,
// so compare the summed energy and summed <rho^2> ([eq:ritz]).
void compareMultiplet(const std::vector<LevelRow> &gotRows,
                      const std::vector<ExpectedRow> &wantRows,
                      const Fixture &fx, const fs::path &path) {
  const size_t m = gotRows.size();
  for (size_t k = 0; k < m; ++k) {
    CHECK(gotRows[k].system == fx.system);
    CHECK(gotRows[k].channel == wantRows[k].channel);
    CHECK(gotRows[k].index == wantRows[k].index);
    CHECK(gotRows[k].rank == wantRows[k].rank);
    CHECK(gotRows[k].shapes == wantRows[k].shapes);
    CHECK_CLOSE(gotRows[k].h0Mev, wantRows[k].h0Mev, 1e-12);
    CHECK(gotRows[k].pointProtonRadiusFm.has_value() ==
          wantRows[k].pointProtonRadiusFm.has_value());
    CHECK(gotRows[k].chargeRadiusFm.has_value() ==
          wantRows[k].chargeRadiusFm.has_value());
    CHECK(gotRows[k].alphaEnergyMev.has_value() ==
          wantRows[k].alphaEnergyMev.has_value());
    CHECK(gotRows[k].relativeEnergyMev.has_value() ==
          wantRows[k].relativeEnergyMev.has_value());
  }
  double eGot = 0.0, eWant = 0.0, r2Got = 0.0, r2Want = 0.0, maxR = 0.0;
  for (size_t k = 0; k < m; ++k) {
    eGot += gotRows[k].energyMev;
    eWant += wantRows[k].energyMev;
    r2Got += gotRows[k].matterRadiusFm * gotRows[k].matterRadiusFm;
    r2Want += wantRows[k].matterRadiusFm * wantRows[k].matterRadiusFm;
    maxR = std::max(maxR, std::fabs(wantRows[k].matterRadiusFm));
  }
  const double tolE =
      (double)m * gausscode_test::energyTolerance(wantRows[0].energyMev);
  CHECK_CLOSE(eGot, eWant, tolE);
  const double tolR2 =
      (double)m * 2.0 * maxR *
      gausscode_test::radiusTolerance(wantRows[0].energyMev, maxR);
  CHECK_CLOSE(r2Got, r2Want, std::max(tolR2, 1e-12));
  if (std::fabs(eGot - eWant) > tolE)
    std::printf("  %s multiplet %s h0=%g: sum E %.12g vs %.12g\n",
                path.filename().c_str(), wantRows[0].channel.c_str(),
                wantRows[0].h0Mev, eGot, eWant);
}

// Retained-state check on the first fixture: c = C z, c^T N c = 1 and
// the generalized residual ||H c - E N c|| / (||H c|| + |E| ||N c||).
void checkState(const Fixture &fx, const SolveResult &res,
                const RetainedState &st) {
  const LevelRow &row = res.levels[0];
  CHECK(st.system == fx.system);
  CHECK(st.channel == row.channel);
  CHECK(st.h0Mev == row.h0Mev);
  CHECK(st.index == row.index);
  CHECK(st.energyMev == row.energyMev);
  const int n = fx.basis.shapes, r = row.rank;
  CHECK((int)st.z.size() == r);
  CHECK((int)st.c.size() == n);
  CHECK((int)st.map.C.size() == n * r);
  CHECK((int)st.map.ids.size() == st.map.selected);
  for (int i = 0; i < n; ++i) {
    const bool selected =
        std::find(st.map.ids.begin(), st.map.ids.end(), i) != st.map.ids.end();
    double rowNorm = 0.0;
    for (int a = 0; a < r; ++a)
      rowNorm += std::fabs(st.map.C[(size_t)i * r + a]);
    CHECK((rowNorm > 0.0) == selected);
  }
  const Slots slots = spatialMatrices(fx.particles, fx.basis, fx.kernelForce);
  const PrimitiveOperators ops = spatialOperators(slots, fx.kernelForce, 0);
  double cNc = 0.0, hc2 = 0.0, nc2 = 0.0, res2 = 0.0;
  const double cTrap = fx.traps[0] * fx.traps[0] / (2.0 * fx.physConst.K());
  for (int i = 0; i < n; ++i) {
    double cz = 0.0;
    for (int a = 0; a < r; ++a)
      cz += st.map.C[(size_t)i * r + a] * st.z[a];
    CHECK_CLOSE(st.c[i], cz, 1e-12 * (1.0 + std::fabs(cz)));
    double nc = 0.0, hc = 0.0;
    for (int j = 0; j < n; ++j) {
      nc += ops.norm[(size_t)i * n + j] * st.c[j];
      hc += (ops.kinetic[(size_t)i * n + j] + ops.potential[(size_t)i * n + j] +
             cTrap * ops.rho[(size_t)i * n + j]) *
            st.c[j];
    }
    cNc += st.c[i] * nc;
    hc2 += hc * hc;
    nc2 += nc * nc;
    const double d = hc - st.energyMev * nc;
    res2 += d * d;
  }
  CHECK_CLOSE(cNc, 1.0, 1e-10);
  const double scale =
      std::sqrt(hc2) + std::fabs(st.energyMev) * std::sqrt(nc2);
  const double residual = scale > 0.0 ? std::sqrt(res2) / scale : 0.0;
  CHECK(residual <= 1e-10);
  CHECK_CLOSE(st.residual, residual, 1e-12);
  CHECK(st.retainedResidual <= 1e-10);
  CHECK(st.discardedResidual >= 0.0);
  if (st.map.selected == r)
    CHECK(st.discardedResidual <= 1e-10);
}

} // namespace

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
  if (!std::getenv("GAUSSCODE_FIXTURES_ONLY"))
    collect(GAUSSCODE_FIXTURE_DIR);
  if (const char *env = std::getenv("GAUSSCODE_FIXTURES"))
    collect(env);
  CHECK(!fixtures.empty());

  int checked = 0;
  for (const auto &path : fixtures) {
    const Fixture fx = readFixture(path.string());
    // The physconst line records the constants the fixture was generated
    // with; the native defaults must equal them (schema v3).
    {
      const PhysConst defaults;
      const bool same =
          fx.physConst.hbarC == defaults.hbarC &&
          fx.physConst.massN == defaults.massN &&
          fx.physConst.massPi == defaults.massPi &&
          fx.physConst.gA == defaults.gA && fx.physConst.fpi == defaults.fpi &&
          fx.physConst.massP == defaults.massP &&
          fx.physConst.protonChargeRadiusFm == defaults.protonChargeRadiusFm &&
          fx.physConst.neutronChargeRadiusSqFm2 ==
              defaults.neutronChargeRadiusSqFm2;
      CHECK(same);
      if (!same)
        std::printf("  %s: physconst differs from the native defaults\n",
                    path.filename().c_str());
    }
    // The fixture's permutation weights are the C++ projector of Symmetry.h.
    const SpatialWeights sw = spatialWeights(fx.particles);
    CHECK(fx.permWeights.size() == sw.weights.size());
    for (size_t p = 0; p < fx.permWeights.size() && p < sw.weights.size(); ++p)
      CHECK_CLOSE(fx.permWeights[p], sw.weights[p], 1e-15);
    // Manifest hash of the basis arrays (little-endian doubles) and fixed
    // raw kernel-slot samples ([eq:scalar], [eq:linear]).
    if (!fx.basisHash.empty()) {
      std::string payload;
      auto append = [&](const std::vector<double> &values) {
        for (double value : values) {
          std::uint64_t bits = 0;
          std::memcpy(&bits, &value, 8);
          for (int byte = 0; byte < 8; ++byte)
            payload.push_back(static_cast<char>((bits >> (8 * byte)) & 0xff));
        }
      };
      append(fx.basis.widths);
      append(fx.basis.directions);
      CHECK(sha256Hex(payload) == fx.basisHash);
    }
    if (!fx.checks.empty()) {
      const Slots slots =
          spatialMatrices(fx.particles, fx.basis, fx.kernelForce);
      for (const SlotSample &c : fx.checks) {
        const double value = slots.at(c.slot, c.i, c.j);
        CHECK_CLOSE(value, c.value, 1e-11 * (std::fabs(c.value) + 1e-12));
      }
    }

    const bool keepState = checked == 0 && fx.basis.shapes <= 640;
    const bool spinLocal = fx.kernelForce.kind == "spin-local";
    std::vector<RetainedState> states;
    std::vector<RetainedState> *stateOut =
        (keepState || spinLocal) ? &states : nullptr;
    SolveResult res;
    if (fx.system == "deuteron" || fx.system == "triton" ||
        fx.system == "alpha") {
      res = solveNucleus(fx.particles, fx.traps, fx.kernelForce, fx.basis,
                         fx.levels, fx.overlapTolerance, fx.channel,
                         fx.diagonalFloor, nullptr, nullptr, stateOut);
    } else if (fx.system == "n-alpha") {
      CHECK(fx.hasAlphaBasis);
      res = solveNalpha(fx.traps, fx.kernelForce, fx.basis, fx.alphaBasis,
                        fx.levels, fx.overlapTolerance, fx.channel, nullptr,
                        stateOut);
    } else if (fx.system == "a6") {
      CHECK(fx.hasAlphaBasis);
      res = solveA6(fx.traps, fx.kernelForce, fx.basis, fx.alphaBasis,
                    fx.levels, fx.overlapTolerance, nullptr, stateOut);
    } else {
      CHECK(false);
      continue;
    }
    CHECK(res.levels.size() == fx.expected.size());
    if (res.levels.size() != fx.expected.size()) {
      std::printf("  %s: %zu rows, expected %zu\n", path.filename().c_str(),
                  res.levels.size(), fx.expected.size());
      ++checked;
      continue;
    }
    for (size_t i = 0; i < res.levels.size();) {
      size_t j = i + 1;
      while (j < res.levels.size() &&
             sameMultiplet(res.levels[i], res.levels[j]))
        ++j;
      if (j == i + 1) {
        compareRow(res.levels[i], fx.expected[i], fx, path);
      } else {
        compareMultiplet(std::vector<LevelRow>(res.levels.begin() + i,
                                               res.levels.begin() + j),
                         std::vector<ExpectedRow>(fx.expected.begin() + i,
                                                  fx.expected.begin() + j),
                         fx, path);
      }
      i = j;
    }
    if (keepState && !states.empty() && !res.levels.empty())
      checkState(fx, res, states[0]);
    // Spin-local benchmarks (legacy/tests/test_solver.py) and the analytic
    // free-trap levels E = 1.5 (A-1) h0.
    const std::string fname = path.filename().string();
    if (!res.levels.empty()) {
      const LevelRow &row = res.levels[0];
      if (fname == "triton_spin_local.txt") {
        CHECK_CLOSE(row.energyMev, -8.9236, 1e-4);
        CHECK(row.pointProtonRadiusFm.has_value() &&
              row.chargeRadiusFm.has_value());
        if (row.pointProtonRadiusFm) {
          CHECK_CLOSE(*row.pointProtonRadiusFm, 1.66812652, 5e-6);
          CHECK(row.matterRadiusFm > *row.pointProtonRadiusFm);
        }
        if (row.chargeRadiusFm)
          CHECK_CLOSE(*row.chargeRadiusFm, 1.81429850, 5e-6);
        if (!states.empty()) {
          CHECK(states[0].retainedResidual <= 1e-10);
          std::printf("  triton_spin_local retained %.2e, discarded %.2e\n",
                      states[0].retainedResidual, states[0].discardedResidual);
        }
      } else if (fname == "alpha_spin_local.txt") {
        CHECK_CLOSE(row.energyMev, -31.42449, 1e-4);
      } else if (fname == "triton_spin_free.txt" ||
                 fname == "alpha_spin_free.txt") {
        const double d = fx.particles - 1;
        CHECK_CLOSE(row.energyMev, 1.5 * d * 12.0, 0.02);
        CHECK_CLOSE(
            row.matterRadiusFm,
            std::sqrt(1.5 * d * fx.physConst.K() / (fx.particles * 12.0)),
            0.015);
      }
    }
    ++checked;
  }
  std::printf("checked %d fixtures\n", checked);

  // Validation of the A=5/6 entry points (all before any basis access).
  const Interaction sep = defaultInteraction("separable");
  const Interaction spin = defaultInteraction("spin-local");
  const Basis empty;
  CHECK(throwsInvalid([&] { solveNucleus(5, {1.0}, sep, empty, 1, 1e-11); }));
  CHECK(throwsInvalid([&] { solveNucleus(2, {0.0}, spin, empty, 1, 1e-11); }));
  CHECK(throwsInvalid(
      [&] { solveNalpha({0.0}, sep, empty, empty, 1, 1e-11, "S"); }));
  CHECK(throwsInvalid(
      [&] { solveNalpha({1.0}, spin, empty, empty, 1, 1e-11, "S"); }));
  CHECK(throwsInvalid(
      [&] { solveNalpha({1.0}, sep, empty, empty, 1, 1e-11, "Q"); }));
  CHECK(throwsInvalid([&] { solveA6({0.0}, sep, empty, empty, 1, 1e-11); }));
  CHECK(throwsInvalid([&] { solveA6({1.0}, spin, empty, empty, 1, 1e-11); }));
  return gausscode_test::finish("TestReplayParity");
}
