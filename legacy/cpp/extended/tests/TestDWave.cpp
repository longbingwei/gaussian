// P4b-2 radial orbital Gaussian basis checks: analytic radial moments
// against quadrature, S-wave consistency with the P4a solver, D-wave
// coupling on a manufactured table, the committed fdv2 W2 table and the
// 3P0 control channel.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include <unistd.h>

#include "gausscode/DWave.h"
#include "gausscode/Momentum.h"
#include "gausscode/Solver.h"

using namespace gausscode;

namespace {

double radialTrapQuadrature(double widthA, int lA, double widthB, int lB) {
  // Integration by parts for -nabla_p^2 on u*Y_l:
  // int p^2 dp [uA' uB' + l(l+1) uA uB / p^2] (diagonal l only).
  if (lA != lB)
    return 0.0;
  const RadialGrid g = glTailGrid(128, 64, 10.0);
  const double alphaA = 1.0 / widthA;
  const double alphaB = 1.0 / widthB;
  const double NA = radialOrbitalNorm(widthA, lA);
  const double NB = radialOrbitalNorm(widthB, lB);
  double sum = 0.0;
  for (size_t k = 0; k < g.p.size(); ++k) {
    const double p = g.p[k];
    const double uA = lA == 0
                          ? NA * std::exp(-alphaA * p * p)
                          : NA * std::pow(p, lA) * std::exp(-alphaA * p * p);
    const double uB = lB == 0
                          ? NB * std::exp(-alphaB * p * p)
                          : NB * std::pow(p, lB) * std::exp(-alphaB * p * p);
    const double duA = lA == 0 ? -2.0 * alphaA * p * uA
                               : NA *
                                     (lA * std::pow(p, lA - 1) -
                                      2.0 * alphaA * std::pow(p, lA + 1)) *
                                     std::exp(-alphaA * p * p);
    const double duB = lB == 0 ? -2.0 * alphaB * p * uB
                               : NB *
                                     (lB * std::pow(p, lB - 1) -
                                      2.0 * alphaB * std::pow(p, lB + 1)) *
                                     std::exp(-alphaB * p * p);
    const double angular = lA == 0 ? 0.0 : lA * (lA + 1) * uA * uB / (p * p);
    sum += g.w[k] * p * p * (duA * duB + angular);
  }
  return sum;
}

void checkSymmetry(const std::vector<double> &M, int n, const char *what,
                   double tol = 1e-12) {
  double scale = 0.0, asym = 0.0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      scale = std::max(scale, std::fabs(M[(size_t)i * n + j]));
      asym = std::max(asym,
                      std::fabs(M[(size_t)i * n + j] - M[(size_t)j * n + i]));
    }
  CHECK(asym <= tol * std::max(scale, 1e-30));
  if (asym > tol * std::max(scale, 1e-30))
    std::printf("  %s asymmetry %.3e (scale %.3e)\n", what, asym, scale);
}

NNTable manufacturedCoupledTable(const RadialGrid &g, double gMev) {
  NNTable t;
  t.p = g.p;
  t.w = g.w;
  const int n = (int)g.p.size();
  t.s3s1.assign((size_t)n * n, 0.0);
  t.sd.assign((size_t)n * n, 0.0);
  t.ds.assign((size_t)n * n, 0.0);
  t.d3d1.assign((size_t)n * n, 0.0);
  auto f0 = [](double p) { return std::exp(-p * p / 4.0); };
  auto f2 = [](double p) { return p * p * std::exp(-p * p / 4.0); };
  for (int a = 0; a < n; ++a)
    for (int b = 0; b < n; ++b) {
      const double pa = g.p[a], pb = g.p[b];
      t.s3s1[(size_t)a * n + b] = gMev * f0(pa) * f0(pb);
      t.d3d1[(size_t)a * n + b] = gMev * f2(pa) * f2(pb);
      t.sd[(size_t)a * n + b] = gMev * f0(pa) * f2(pb);
      t.ds[(size_t)a * n + b] = gMev * f2(pa) * f0(pb);
    }
  return t;
}

} // namespace

int main() {
  // 1. Analytic radial moments against direct momentum-space quadrature.
  {
    const RadialGrid g = glTailGrid(128, 64, 10.0);
    for (int l : {0, 1, 2}) {
      const double Ba = 0.7, Bb = 1.3;
      double ov = 0.0, kin = 0.0;
      const double K = 41.4674518;
      for (size_t k = 0; k < g.p.size(); ++k) {
        const double p = g.p[k];
        const double ua = radialOrbitalValue(Ba, l, p);
        const double ub = radialOrbitalValue(Bb, l, p);
        ov += g.w[k] * p * p * ua * ub;
        kin += g.w[k] * p * p * ua * ub * K * p * p;
      }
      CHECK_CLOSE(radialOverlap(Ba, l, Bb, l), ov, 1e-10 * std::fabs(ov));
      CHECK_CLOSE(radialKinetic(Ba, l, Bb, l, K), kin, 1e-10 * std::fabs(kin));
      CHECK_CLOSE(radialOverlap(Ba, l, Ba, l), 1.0, 1e-12);
      const double trap = radialTrap(Ba, l, Bb, l);
      const double trapQ = radialTrapQuadrature(Ba, l, Bb, l);
      CHECK_CLOSE(trap, trapQ, 1e-8 * std::max(1.0, std::fabs(trapQ)));
      CHECK_CLOSE(radialTrap(Ba, l, Bb, l), radialTrap(Bb, l, Ba, l), 1e-10);
      if (l != 0)
        CHECK(radialOverlap(Ba, l, Bb, l - 1) == 0.0);
      std::printf("  radial l=%d overlap %.9g kinetic %.9g trap %.9g\n", l,
                  radialOverlap(Ba, l, Bb, l), radialKinetic(Ba, l, Bb, l, K),
                  trap);
    }
  }
  // 2. S-wave limit matches the existing P4a deuteron solver using the
  //    same Gaussian widths and separable NN table.
  {
    const RadialGrid g = glTailGrid(64, 48, 12.0);
    const Interaction force = defaultInteraction("separable");
    const double R = force.rangeFm;
    const std::vector<double> widths = {0.35, 0.6, 1.1};
    // Basis A=2 scalar widths; directions are ignored for L=0.
    Basis basis;
    basis.particles = 2;
    basis.dim = 1;
    basis.shapes = (int)widths.size();
    basis.widths = widths;
    basis.directions.assign(widths.size(), 1.0);
    Interaction f = force;
    f.strengthMev = 0.0;
    const NNTable table = separableTable(g, 1.0, R);
    std::vector<double> extra =
        momentumPairOperator(2, basis, table, NNBlock::S3S1);
    SolveExtras extras;
    extras.extraPotentials[0] = &extra;
    const LevelRow p4a =
        solveNucleus(2, {0.0}, f, basis, 1, 1e-8, "0", 0.0, nullptr, nullptr,
                     nullptr, EigenOptions{}, nullptr, PhysConst{}, extras)
            .levels.at(0);
    std::vector<PairOrbitalState> states;
    for (double b : widths)
      states.push_back({b, 0});
    const auto dlevels =
        solvePairOrbital(states, table, 2, 2, 0, 0.0, 1, 1e-8, PhysConst{});
    CHECK(!dlevels.empty());
    std::printf("  S-wave P4a %.9f vs radial %.9f\n", p4a.energyMev,
                dlevels.at(0).energyMev);
    CHECK_CLOSE(dlevels.at(0).energyMev, p4a.energyMev, 1e-8);
  }
  // 3. Manufactured coupled 3S1-3D1 table: Hermitian potential matrix,
  //    symmetric under SD/DS reverse adjoint, and a finite mixed solve.
  {
    const RadialGrid g = glTailGrid(64, 48, 12.0);
    const NNTable table = manufacturedCoupledTable(g, -2.0);
    std::vector<PairOrbitalState> states = {
        {0.5, 0}, {1.0, 0}, {0.8, 2}, {1.6, 2}};
    const PairOrbitalOperators ops =
        pairOrbitalOperators(states, table, 2, 2, 0);
    CHECK(ops.shapes == 4);
    checkSymmetry(ops.norm, 4, "norm");
    checkSymmetry(ops.kinetic, 4, "kinetic");
    checkSymmetry(ops.rho, 4, "rho");
    checkSymmetry(ops.potential, 4, "potential");
    double offdiag = 0.0;
    for (int i = 0; i < 2; ++i)
      for (int j = 2; j < 4; ++j)
        offdiag =
            std::max(offdiag, std::fabs(ops.potential[(size_t)i * 4 + j]));
    CHECK(offdiag > 1e-10);
    const auto levels =
        solvePairOrbital(states, table, 2, 2, 0, 0.0, 2, 1e-8, PhysConst{});
    CHECK(levels.size() == 2);
    for (const auto &lv : levels) {
      CHECK(std::isfinite(lv.energyMev));
      CHECK(std::isfinite(lv.matterRadiusFm) && lv.matterRadiusFm >= 0.0);
    }
    // Mixed energy differs from the pure S-wave sector.
    std::vector<PairOrbitalState> sStates = {{0.5, 0}, {1.0, 0}};
    const auto sLevels =
        solvePairOrbital(sStates, table, 2, 2, 0, 0.0, 1, 1e-8, PhysConst{});
    CHECK(std::fabs(levels.at(0).energyMev - sLevels.at(0).energyMev) > 1e-8);
    std::printf("  manufactured 3S1-3D1 energies %.9f %.9f (S-only %.9f)\n",
                levels.at(0).energyMev, levels.at(1).energyMev,
                sLevels.at(0).energyMev);
  }
  // 4. Committed fdv2 mmwly_600 W2 table: Hermitian SD/DS radial blocks
  //    and a finite mixed solve.
  {
    const std::filesystem::path path =
        std::filesystem::path(GAUSSCODE_SOURCE_DIR) /
        "cpp/tests/fixtures/nn/mmwly_600_w2.txt";
    const NNTable table = readNNTable(path.string());
    const std::vector<PairOrbitalState> states = {
        {0.5, 0}, {1.0, 0}, {0.8, 2}, {1.6, 2}};
    const PairOrbitalOperators ops =
        pairOrbitalOperators(states, table, 2, 2, 0);
    checkSymmetry(ops.potential, 4, "fdv2 potential", 1e-10);
    const auto levels =
        solvePairOrbital(states, table, 2, 2, 0, 0.0, 2, 1e-8, PhysConst{});
    CHECK(levels.size() == 2);
    for (const auto &lv : levels) {
      CHECK(std::isfinite(lv.energyMev));
      CHECK(std::isfinite(lv.matterRadiusFm) && lv.matterRadiusFm >= 0.0);
    }
    std::printf("  fdv2 3S1-3D1 energies %.9f %.9f\n", levels.at(0).energyMev,
                levels.at(1).energyMev);
  }
  // 5. 3P0 control: a nonzero p30 block changes the l=1 solve.
  {
    const RadialGrid g = glTailGrid(64, 48, 12.0);
    const int np = (int)g.p.size();
    NNTable table;
    table.p = g.p;
    table.w = g.w;
    table.p30.assign((size_t)np * np, 0.0);
    for (int a = 0; a < np; ++a)
      for (int b = 0; b < np; ++b)
        table.p30[(size_t)a * np + b] =
            -0.5 * std::exp(-(g.p[a] * g.p[a] + g.p[b] * g.p[b]) / 4.0);
    const std::vector<PairOrbitalState> states = {{0.5, 1}, {1.0, 1}};
    const PairOrbitalOperators ops =
        pairOrbitalOperators(states, table, 2, 0, 2);
    checkSymmetry(ops.potential, 2, "3P0 potential");
    double vnorm = 0.0;
    for (double v : ops.potential)
      vnorm = std::max(vnorm, std::fabs(v));
    CHECK(vnorm > 1e-12);
    const auto levels =
        solvePairOrbital(states, table, 2, 0, 2, 0.0, 1, 1e-8, PhysConst{});
    NNTable freeTable = table;
    std::fill(freeTable.p30.begin(), freeTable.p30.end(), 0.0);
    const auto freeLevels =
        solvePairOrbital(states, freeTable, 2, 0, 2, 0.0, 1, 1e-8, PhysConst{});
    CHECK(levels.size() == 1 && freeLevels.size() == 1);
    CHECK(std::isfinite(levels[0].energyMev));
    CHECK(std::fabs(levels[0].energyMev - freeLevels[0].energyMev) > 1e-12);
    const std::filesystem::path path =
        std::filesystem::temp_directory_path() /
        ("gausscode_test_dwave_p30_" + std::to_string((long long)getpid()) +
         ".txt");
    writeNNTable(path.string(), table);
    const NNTable back = readNNTable(path.string());
    CHECK(back.p30.size() == table.p30.size());
    if (back.p30.size() == table.p30.size())
      for (size_t k = 0; k < back.p30.size(); ++k)
        CHECK_CLOSE(back.p30[k], table.p30[k], 0.0);
    std::filesystem::remove(path);
    std::printf("  3P0 control E %.9f vs free %.9f\n", levels[0].energyMev,
                freeLevels[0].energyMev);
  }
  return gausscode_test::finish("TestDWave");
}
