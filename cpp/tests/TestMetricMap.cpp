// Canonical orthogonalization map (CG_FewBody [eq:canonical-transform]):
// C^T N C = I, c = C z, transformed operators, spectrum, floors, tolerance
// and the primitive scaling F (with a deleted row).
#include "TestHarness.h"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "gausscode/MetricMap.h"

using namespace gausscode;

namespace {

double dotNorm(const std::vector<double> &N, int n,
               const std::vector<double> &x) {
  double s = 0.0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      s += x[i] * N[(size_t)i * n + j] * x[j];
  return s;
}

// C^T M C with the naive triple sum; sym is the transformed operator.
double congruence(const std::vector<double> &C, int rank,
                  const std::vector<double> &M, int n, int a, int b) {
  double sum = 0.0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      sum += C[(size_t)i * rank + a] * M[(size_t)i * n + j] *
             C[(size_t)j * rank + b];
  return sum;
}

} // namespace

int main() {
  // Orthogonal matrix V (4x4 Hadamard / 2), rank-3 symmetric overlap.
  const int n = 4;
  const double V[4][4] = {{0.5, 0.5, 0.5, 0.5},
                          {0.5, -0.5, 0.5, -0.5},
                          {0.5, 0.5, -0.5, -0.5},
                          {0.5, -0.5, -0.5, 0.5}};
  const double s[4] = {1.0, 0.4, 0.05, 1e-13};
  std::vector<double> N((size_t)n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      for (int k = 0; k < n; ++k)
        N[(size_t)i * n + j] += V[i][k] * s[k] * V[j][k];
  std::vector<double> M((size_t)n * n);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      M[(size_t)i * n + j] = 0.7 * V[i][0] * V[j][0] + 0.3 * V[i][1] * V[j][1] +
                             0.1 * V[i][2] * V[j][2];

  const CanonicalResult can = canonicalize(N, {M}, 1e-11);
  const MetricMap &map = can.map;
  CHECK(map.inputShapes == n);
  CHECK(map.selected == 4);
  CHECK(map.rank == 3);
  CHECK(map.overlapTolerance == 1e-11 && map.diagonalFloor == 0.0);
  CHECK(can.operators.size() == 1);

  // Spectrum (ascending): the discarded eigenvalue next to the tolerance
  // stays available for reporting the tolerance neighborhood.
  CHECK(map.spectrum.size() == 4);
  if (map.spectrum.size() == 4) {
    // Eigenvalues of D N D (equal diagonals divide all s by diag(N)).
    const double sMax = map.spectrum[3];
    CHECK(sMax > 0.0);
    CHECK_CLOSE(map.spectrum[0] / sMax, 1e-13, 1e-14);
    CHECK_CLOSE(map.spectrum[1] / sMax, 0.05, 1e-12);
    CHECK_CLOSE(map.spectrum[2] / sMax, 0.4, 1e-12);
  }
  CHECK(map.ids == std::vector<int>({0, 1, 2, 3}));

  // C^T N C = I
  for (int a = 0; a < map.rank; ++a)
    for (int b = 0; b < map.rank; ++b)
      CHECK_CLOSE(congruence(map.C, map.rank, N, n, a, b), a == b ? 1.0 : 0.0,
                  1e-10);
  // Transformed operator equals C^T M C.
  for (int a = 0; a < map.rank; ++a)
    for (int b = 0; b < map.rank; ++b)
      CHECK_CLOSE(can.operators[0][(size_t)a * map.rank + b],
                  congruence(map.C, map.rank, M, n, a, b), 1e-10);
  // Back-transform: c = C z preserves the norm, c^T N c = z^T z.
  std::vector<double> z = {0.6, -0.3, 0.74};
  std::vector<double> c(n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int a = 0; a < map.rank; ++a)
      c[i] += map.C[(size_t)i * map.rank + a] * z[a];
  const double zNorm = z[0] * z[0] + z[1] * z[1] + z[2] * z[2];
  CHECK_CLOSE(dotNorm(N, n, c), zNorm, 1e-10);

  // Primitive scaling F: C^T N C = I with the input metric before F, and
  // the transformed operator is C^T M C with the unscaled M.
  const std::vector<double> F = {1.0, 2.0, 0.5, 1.5};
  const CanonicalResult scaled = canonicalize(N, {M}, 1e-11, 0.0, &F);
  CHECK(scaled.map.rank == 3);
  for (int a = 0; a < scaled.map.rank; ++a)
    for (int b = 0; b < scaled.map.rank; ++b) {
      CHECK_CLOSE(congruence(scaled.map.C, scaled.map.rank, N, n, a, b),
                  a == b ? 1.0 : 0.0, 1e-10);
      CHECK_CLOSE(scaled.operators[0][(size_t)a * scaled.map.rank + b],
                  congruence(scaled.map.C, scaled.map.rank, M, n, a, b), 1e-10);
    }

  // Diagonal floor removes tiny diagonals before the eigensolve.
  std::vector<double> diagN = {1.0, 0.0, 0.0, 0.0, 1e-20, 0.0, 0.0, 0.0, 0.5};
  std::vector<double> diagM(9, 0.0);
  CanonicalResult floored = canonicalize(diagN, {diagM}, 1e-11);
  CHECK(floored.map.selected == 2);
  CHECK(floored.map.rank == 2);

  // Scaling F and the floor together, with a deleted row in the middle
  // (index 1): the A=6 path of the plan. Selected rows are {0, 2, 3, 4}.
  const int n5 = 5;
  const int pos[4] = {0, 2, 3, 4};
  std::vector<double> N5((size_t)n5 * n5, 0.0), M5((size_t)n5 * n5, 0.0);
  for (int a = 0; a < 4; ++a)
    for (int b = 0; b < 4; ++b) {
      N5[(size_t)pos[a] * n5 + pos[b]] = N[(size_t)a * n + b];
      M5[(size_t)pos[a] * n5 + pos[b]] = M[(size_t)a * n + b];
    }
  N5[(size_t)1 * n5 + 1] = 1e-10;
  const std::vector<double> F5 = {1.0, 2.0, 0.5, 1.5, 1.2};
  const CanonicalResult dropped = canonicalize(N5, {M5}, 1e-11, 1e-8, &F5);
  CHECK(dropped.map.selected == 4);
  CHECK(dropped.map.rank == 3);
  CHECK(dropped.map.ids == std::vector<int>({0, 2, 3, 4}));
  CHECK(dropped.map.diagonalFloor == 1e-8);
  CHECK(dropped.map.spectrum.size() == 4);
  if (dropped.map.spectrum.size() == 4) {
    // One eigenvalue is below the overlap tolerance, the next one is above.
    const double threshold = dropped.map.spectrum[3] * 1e-11;
    CHECK(dropped.map.spectrum[0] <= threshold);
    CHECK(dropped.map.spectrum[1] > threshold);
  }
  for (int i = 0; i < n5; ++i)
    for (int a = 0; a < dropped.map.rank; ++a)
      if (i == 1)
        CHECK(dropped.map.C[(size_t)i * dropped.map.rank + a] == 0.0);
  for (int a = 0; a < dropped.map.rank; ++a)
    for (int b = 0; b < dropped.map.rank; ++b) {
      CHECK_CLOSE(congruence(dropped.map.C, dropped.map.rank, N5, n5, a, b),
                  a == b ? 1.0 : 0.0, 1e-10);
      CHECK_CLOSE(dropped.operators[0][(size_t)a * dropped.map.rank + b],
                  congruence(dropped.map.C, dropped.map.rank, M5, n5, a, b),
                  1e-9);
    }

  // An empty basis raises.
  bool threw = false;
  try {
    const std::vector<double> zero(4, 0.0);
    canonicalize(zero, {zero}, 1e-11);
  } catch (const std::runtime_error &) {
    threw = true;
  }
  CHECK(threw);
  return gausscode_test::finish("TestMetricMap");
}
