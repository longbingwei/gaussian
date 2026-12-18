#ifndef GAUSSCODE_TEST_HARNESS_H
#define GAUSSCODE_TEST_HARNESS_H

#include <cmath>
#include <cstdio>

namespace gausscode_test {

inline int failures = 0;

inline void check(bool ok, const char *what, const char *file, int line) {
  if (!ok) {
    ++failures;
    std::printf("FAIL %s:%d: %s\n", file, line, what);
  }
}

inline void close(double got, double want, double tol, const char *what,
                  const char *file, int line) {
  if (!(std::fabs(got - want) <= tol)) {
    ++failures;
    std::printf("FAIL %s:%d: %s: got %.17g want %.17g (tol %.3g)\n", file, line,
                what, got, want, tol);
  }
}

// Native replay acceptance of docs/testing.md ("Native replay"): bound
// levels (E < 0) at 1e-6 MeV and 1e-6 fm; positive-energy Ritz
// pseudostates at 1e-5 MeV and 1e-6 relative radius. Their radii are
// limited when a retained overlap direction sits near the overlap tolerance.
inline double energyTolerance(double expectedEnergyMev) {
  return expectedEnergyMev < 0.0 ? 1e-6 : 1e-5;
}

inline double radiusTolerance(double expectedEnergyMev,
                              double expectedRadiusFm) {
  if (expectedEnergyMev < 0.0)
    return 1e-6;
  const double relative = 1e-6 * std::fabs(expectedRadiusFm);
  return relative > 1e-6 ? relative : 1e-6;
}

inline int finish(const char *name) {
  std::printf("%s: %s (%d failures)\n", name, failures ? "FAILED" : "ok",
              failures);
  return failures ? 1 : 0;
}

} // namespace gausscode_test

#define CHECK(cond) ::gausscode_test::check((cond), #cond, __FILE__, __LINE__)
#define CHECK_CLOSE(got, want, tol)                                            \
  ::gausscode_test::close((got), (want), (tol), #got, __FILE__, __LINE__)

#endif
