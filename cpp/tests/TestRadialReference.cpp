// Independent A=2 references: s-wave radial equation and separable
// resolvent (CG_FewBody [eq:two-body-radial], [eq:separable-resolvent]).
// The reference constants are checked here; when the generated default
// fixtures exist (GAUSSCODE_FIXTURES) the native solver is compared with
// the same references, as test_deuteron_benchmarks does in Python.
#include "TestHarness.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <stdexcept>
#include <vector>

#include <lapacke.h>

#include "gausscode/Fixture.h"
#include "gausscode/Observables.h"
#include "gausscode/Solver.h"

using namespace gausscode;

namespace {

const PhysConst kPc;

struct RadialResult {
  double energy;
  double pointProton;
};

RadialResult radialGround(double strength, double rangeFm, double dx,
                          double xMax) {
  std::vector<double> x;
  for (double v = dx; v < xMax; v += dx)
    x.push_back(v);
  const int n = (int)x.size();
  std::vector<double> d(n), e(n - 1, -kPc.K() / (2.0 * dx * dx));
  for (int i = 0; i < n; ++i)
    d[i] = kPc.K() / (dx * dx) -
           strength * std::exp(-2.0 * x[i] * x[i] / (rangeFm * rangeFm));
  std::vector<double> z(n), w(1);
  std::vector<lapack_int> ifail(n);
  lapack_int m = 0;
  const lapack_int info =
      LAPACKE_dstevx(LAPACK_COL_MAJOR, 'V', 'I', n, d.data(), e.data(), 0.0,
                     0.0, 1, 1, 0.0, &m, w.data(), z.data(), n, ifail.data());
  if (info != 0 || m != 1)
    throw std::runtime_error("LAPACKE_dstevx failed");
  double num = 0.0, den = 0.0;
  for (int i = 0; i < n; ++i) {
    num += z[i] * z[i] * x[i] * x[i];
    den += z[i] * z[i];
  }
  return {w[0], std::sqrt(num / den / 2.0)};
}

// Richardson extrapolation of the two grids of legacy/tests/test_solver.py
// (dx = 0.005 and 0.0025 fm on (0, 60) fm).
RadialResult radialReference(double strength, double rangeFm) {
  const RadialResult a = radialGround(strength, rangeFm, 0.005, 60.0);
  const RadialResult b = radialGround(strength, rangeFm, 0.0025, 60.0);
  return {(4.0 * b.energy - a.energy) / 3.0,
          (4.0 * b.pointProton - a.pointProton) / 3.0};
}

double resolventIntegral(double energy, double rangeFm) {
  // I(E) = R^3/(2 sqrt(pi)) int_0^inf k^2 exp(-R^2 k^2/4)/(E - K k^2/2) dk
  // composite Simpson on [0, 12].
  const int n = 6000; // even
  const double kmax = 12.0, h = kmax / n;
  auto f = [&](double k) {
    const double r2 = rangeFm * rangeFm;
    return k * k * std::exp(-r2 * k * k / 4.0) /
           (energy - kPc.K() * k * k / 2.0);
  };
  double sum = f(0.0) + f(kmax);
  for (int i = 1; i < n; ++i)
    sum += (i % 2 ? 4.0 : 2.0) * f(i * h);
  const double integral = sum * h / 3.0;
  return rangeFm * rangeFm * rangeFm / (2.0 * std::sqrt(M_PI)) * integral;
}

double resolventRoot(double rangeFm, double g) {
  double lo = -5.0, hi = -1e-6;
  const double target = 1.0 / g;
  for (int it = 0; it < 100; ++it) {
    const double mid = 0.5 * (lo + hi);
    const double value = resolventIntegral(mid, rangeFm) - target;
    if (value > 0.0)
      lo = mid;
    else
      hi = mid;
  }
  return 0.5 * (lo + hi);
}

} // namespace

int main() {
  // Local default force: independent finite-difference reference.
  const double strength = 33.801424, rangeFm = 2.06472;
  const RadialResult localRef = radialReference(strength, rangeFm);
  CHECK_CLOSE(localRef.energy, -0.57768785, 2e-6);
  CHECK_CLOSE(localRef.pointProton, 3.54907, 1e-3);

  // Separable default force: resolvent root 1/g = <phi|(E-T)^-1|phi>.
  const double sepRange = 1.77479439, sepG = -16.95832788;
  const double sepEnergy = resolventRoot(sepRange, sepG);
  CHECK_CLOSE(sepEnergy, -0.57686125, 1e-6);

  // Native solver versus the independent references on the default
  // 160-shape fixtures (written by ExportFixtures).
  if (const char *dir = std::getenv("GAUSSCODE_FIXTURES")) {
    const std::filesystem::path root(dir);
    auto solve = [&](const char *name) {
      const Fixture fx = readFixture((root / name).string());
      CHECK(fx.particles == 2);
      return solveNucleus(fx.particles, fx.traps, fx.kernelForce, fx.basis,
                          fx.levels, fx.overlapTolerance, fx.channel,
                          fx.diagonalFloor)
          .levels.at(0);
    };
    // The radial references are continuum limits; the default overlap
    // tolerance (1e-8) leaves the variational level 4.7e-6 MeV and the
    // diffuse deuteron radius 1.3e-3 fm from them.
    const LevelRow local = solve("deuteron_local.txt");
    CHECK_CLOSE(local.energyMev, localRef.energy, 1e-5);
    CHECK(local.pointProtonRadiusFm.has_value());
    if (local.pointProtonRadiusFm)
      CHECK_CLOSE(*local.pointProtonRadiusFm, localRef.pointProton, 2e-3);
    CHECK_CLOSE(local.matterRadiusFm, localRef.pointProton, 2e-3);

    const LevelRow sep = solve("deuteron_separable.txt");
    CHECK_CLOSE(sep.energyMev, sepEnergy, 1e-5);

    // Spin-local 3S1 is the central V_c + V_sigma local well.
    const RadialResult tripletRef = radialReference(43.827792, rangeFm);
    const LevelRow triplet = solve("deuteron_spin_3S1.txt");
    CHECK_CLOSE(triplet.energyMev, tripletRef.energy, 2e-5);
  }
  return gausscode_test::finish("TestRadialReference");
}
