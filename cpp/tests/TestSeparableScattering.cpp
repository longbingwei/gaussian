// Separable Gaussian scattering observables and target resolution
// (Physics [eq:sep-pair-a], [eq:sep-pair-re]). The reference numbers come
// from the one-off Wolfram checks under scripts/oneoff.
#include "TestHarness.h"

#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/PhysConst.h"
#include "gausscode/SeparableScattering.h"

using namespace gausscode;

namespace {

bool throwsInvalid(const std::function<void()> &fn) {
  try {
    fn();
  } catch (const std::invalid_argument &) {
    return true;
  }
  return false;
}

} // namespace

int main() {
  const PhysConst pc;
  const double K = separableK(pc);

  // 1. Forward reference values (default hbarC/mN = 197.3269804 / 939).
  CHECK_CLOSE(separableScatteringLength(-17.0, 2.0, K), 6.424212294744347,
              1e-13);
  CHECK_CLOSE(separableEffectiveRange(-17.0, 2.0, K), 2.568893813594401, 1e-13);
  CHECK_CLOSE(separableScatteringLength(-12.0, 1.7, K), -10.886322436605914,
              1e-13);
  CHECK_CLOSE(separableEffectiveRange(-12.0, 1.7, K), 2.978278240012655, 1e-13);
  CHECK_CLOSE(separableScatteringLength(-10.0, 2.0, K), -68.32601545265842,
              1e-10);
  // Alternate constants: K depends on hbarC^2/mN.
  PhysConst alt;
  alt.hbarC = 197.3;
  alt.massN = 940.0;
  CHECK_CLOSE(separableScatteringLength(-17.0, 2.0, separableK(alt)),
              6.410816566687389, 1e-13);

  // 2. Round-trips: (g, R) -> (a, r_e) -> (g, R).
  const std::vector<std::pair<double, double>> pairs = {
      {-17.0, 2.0},           {-12.0, 1.7}, {-6.0, 1.7},
      {-20.0, 2.0},           {-11.0, 2.0}, {5.0, 1.8},
      {-1.05 * K / 4.0, 2.0}, {1.5, 0.8},   {-50.0, 3.0}};
  for (const auto &p : pairs) {
    const double g = p.first;
    const double R = p.second;
    const double a = separableScatteringLength(g, R, K);
    const double re = separableEffectiveRange(g, R, K);
    SeparableScatteringTarget target;
    target.aFm = a;
    target.reFm = re;
    target.repulsiveBranch = g > 0.0;
    const SeparablePairSolution sol = resolveSeparableTargets(target, K);
    CHECK_CLOSE(sol.strengthMev, g, 1e-9);
    CHECK_CLOSE(sol.rangeFm, R, 1e-9);
  }

  // 3. Fixed-R inversions.
  {
    SeparableScatteringTarget t;
    t.aFm = -10.886322436605914;
    t.rangeFm = 1.7;
    const SeparablePairSolution s = resolveSeparableTargets(t, K);
    CHECK_CLOSE(s.strengthMev, -12.0, 1e-9);
    CHECK_CLOSE(s.rangeFm, 1.7, 0.0);
    SeparableScatteringTarget u;
    u.reFm = 2.978278240012655;
    u.rangeFm = 1.7;
    const SeparablePairSolution su = resolveSeparableTargets(u, K);
    CHECK_CLOSE(su.strengthMev, -12.0, 1e-9);
    // a = 0 is rejected (free pair, r_e undefined).
    SeparableScatteringTarget v;
    v.aFm = 0.0;
    v.rangeFm = 2.0;
    CHECK(throwsInvalid([&] { (void)resolveSeparableTargets(v, K); }));
  }

  // 4. Special/feasibility cases.
  std::string lastMessage;
  auto captureThrow = [&](const std::function<void()> &fn) {
    lastMessage.clear();
    try {
      fn();
      return false;
    } catch (const std::invalid_argument &e) {
      lastMessage = e.what();
      return true;
    }
  };
  {
    // r_e = 0 with a > 0 is a repulsive-branch-only solution.
    SeparableScatteringTarget t;
    t.aFm = 1.0;
    t.reFm = 0.0;
    CHECK(captureThrow([&] { (void)resolveSeparableTargets(t, K); }));
    CHECK(lastMessage.find("repulsive-branch") != std::string::npos);
    CHECK(lastMessage.find("set branch") == std::string::npos);
    t.repulsiveBranch = true;
    const SeparablePairSolution s = resolveSeparableTargets(t, K);
    CHECK_CLOSE(separableScatteringLength(s.strengthMev, s.rangeFm, K), 1.0,
                1e-9);
    CHECK_CLOSE(separableEffectiveRange(s.strengthMev, s.rangeFm, K), 0.0,
                1e-9);
  }
  {
    // a > 0 with r_e < 0 needs the repulsive branch.
    SeparableScatteringTarget t;
    t.aFm = 1.0;
    t.reFm = -1.0;
    CHECK(captureThrow([&] { (void)resolveSeparableTargets(t, K); }));
    CHECK(lastMessage.find("repulsive-branch") != std::string::npos);
    CHECK(lastMessage.find("set branch") == std::string::npos);
    t.repulsiveBranch = true;
    const SeparablePairSolution s = resolveSeparableTargets(t, K);
    CHECK(s.strengthMev > 0.0);
  }
  {
    // Wrong number of targets, singular fixed-R points, a=0 + finite r_e,
    // and the infeasible band 0 < 2a/(pi r_e) < 1.
    SeparableScatteringTarget one;
    one.aFm = 1.0;
    CHECK(throwsInvalid([&] { (void)resolveSeparableTargets(one, K); }));
    SeparableScatteringTarget three;
    three.aFm = 1.0;
    three.reFm = 2.0;
    three.rangeFm = 2.0;
    CHECK(throwsInvalid([&] { (void)resolveSeparableTargets(three, K); }));
    SeparableScatteringTarget singularA;
    singularA.aFm = std::sqrt(3.14159265358979323846 / 2.0) * 2.0;
    singularA.rangeFm = 2.0;
    CHECK(throwsInvalid([&] { (void)resolveSeparableTargets(singularA, K); }));
    SeparableScatteringTarget singularRe;
    singularRe.reFm = std::sqrt(2.0 / 3.14159265358979323846) * 2.0;
    singularRe.rangeFm = 2.0;
    CHECK(throwsInvalid([&] { (void)resolveSeparableTargets(singularRe, K); }));
    SeparableScatteringTarget zeroA;
    zeroA.aFm = 0.0;
    zeroA.reFm = 2.0;
    CHECK(captureThrow([&] { (void)resolveSeparableTargets(zeroA, K); }));
    CHECK(lastMessage.find("free pair") != std::string::npos);
    SeparableScatteringTarget infeasible;
    infeasible.aFm = 1.0;
    infeasible.reFm = 10.0;
    CHECK(throwsInvalid([&] { (void)resolveSeparableTargets(infeasible, K); }));
  }

  return gausscode_test::finish("TestSeparableScattering");
}
