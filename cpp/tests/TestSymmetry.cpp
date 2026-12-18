// Spatial permutation weights and ket lists: the [42] pair projector
// ([eq:projector-42], [eq:pair-incidence]) and the A=6 valence-exchange
// reduction ([eq:valence-exchange], ports of test_six_body_projector and
// test_six_body_valence_exchange).
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <utility>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/Geometry.h"
#include "gausscode/Interaction.h"
#include "gausscode/Observables.h"
#include "gausscode/Solver.h"
#include "gausscode/Symmetry.h"

using namespace gausscode;

int main() {
  // Weights: uniform 1/A! for A=2..4, the [41]/[42] lines for A=5,6
  // (their projector traces vanish); the identity permutation is first.
  for (int A = 2; A <= 6; ++A) {
    const SpatialWeights sw = spatialWeights(A);
    int fact = 1;
    for (int i = 2; i <= A; ++i)
      fact *= i;
    CHECK((int)sw.labels.size() == fact);
    CHECK((int)sw.weights.size() == fact);
    double sum = 0.0;
    for (double w : sw.weights)
      sum += w;
    CHECK_CLOSE(sum, A <= 4 ? 1.0 : 0.0, 1e-12);
    if (A <= 4)
      for (double w : sw.weights)
        CHECK_CLOSE(w, 1.0 / fact, 1e-15);
    bool identity = true;
    for (int i = 0; i < A; ++i)
      identity = identity && sw.labels[0][i] == i;
    CHECK(identity);
    // Lexicographic order matches next_permutation.
    for (size_t p = 1; p < sw.labels.size(); ++p)
      CHECK(std::lexicographical_compare(
          sw.labels[p - 1].begin(), sw.labels[p - 1].end(),
          sw.labels[p].begin(), sw.labels[p].end()));
  }

  // The [42] projector on the 15 unordered pairs is the rank-one
  // projector onto the line fixed by S4 x S2 and annihilates the
  // incidence map.
  const SpatialWeights sw6 = spatialWeights(6);
  std::vector<std::pair<int, int>> pairs;
  for (int i = 0; i < 6; ++i)
    for (int j = i + 1; j < 6; ++j)
      pairs.push_back({i, j});
  auto pairIndex = [&](int a, int b) {
    if (a > b)
      std::swap(a, b);
    for (int k = 0; k < 15; ++k)
      if (pairs[k].first == a && pairs[k].second == b)
        return k;
    return -1;
  };
  double P[15][15] = {};
  for (size_t p = 0; p < sw6.labels.size(); ++p) {
    const double w = sw6.weights[p];
    for (int k = 0; k < 15; ++k) {
      const int a = sw6.labels[p][pairs[k].first];
      const int b = sw6.labels[p][pairs[k].second];
      P[pairIndex(a, b)][k] += w;
    }
  }
  double trace = 0.0, maxIdem = 0.0;
  for (int a = 0; a < 15; ++a)
    trace += P[a][a];
  for (int a = 0; a < 15; ++a)
    for (int b = 0; b < 15; ++b) {
      double s = 0.0;
      for (int k = 0; k < 15; ++k)
        s += P[a][k] * P[k][b];
      maxIdem = std::max(maxIdem, std::fabs(s - P[a][b]));
    }
  CHECK_CLOSE(trace, 1.0, 1e-12);
  CHECK(maxIdem < 2e-14);
  for (int a = 0; a < 15; ++a)
    for (int i = 0; i < 6; ++i) {
      double s = 0.0;
      for (int b = 0; b < 15; ++b)
        if (pairs[b].first == i || pairs[b].second == i)
          s += P[a][b];
      CHECK(std::fabs(s) < 2e-14);
    }

  // A=6 ket lists: shapes invariant under the valence exchange tau=(5 6)
  // keep 360 representatives, general shapes keep 720; the reduced slots
  // agree with the unreduced path ([eq:valence-exchange]).
  const Geometry geo6(6);
  const int d = 5;
  const auto &J = geo6.jacobiT();
  double nv[5], nc[5];
  for (int k = 0; k < d; ++k) {
    nv[k] = (J[(size_t)4 * d + k] - J[(size_t)5 * d + k]) / std::sqrt(2.0);
    double core = 0.0, val = 0.0;
    for (int i = 0; i < 4; ++i)
      core += J[(size_t)i * d + k] / 4.0;
    for (int i = 4; i < 6; ++i)
      val += J[(size_t)i * d + k] / 2.0;
    nc[k] = std::sqrt(4.0 / 3.0) * (val - core);
  }
  double vv[25], cc[25];
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b) {
      vv[a * d + b] = nv[a] * nv[b];
      cc[a * d + b] = nc[a] * nc[b];
    }
  std::vector<double> widths;
  // Two invariant oscillator-type seeds: h0/K (I +- 0.03 nv nv^T).
  for (double shift : {-0.03, 0.03}) {
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b)
        widths.push_back(((a == b ? 1.0 : 0.0) + shift * vv[a * d + b]) *
                         (2.0 / PhysConst{}.K()));
  }
  // Two invariant cluster products diag(B_core, c*cc + v*vv).
  for (double c : {0.2, 0.5}) {
    double B[25] = {};
    for (int a = 0; a < 3; ++a)
      B[a * d + a] = 0.35 + 0.05 * a;
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b)
        B[a * d + b] += c * cc[a * d + b] + 0.4 * vv[a * d + b];
    widths.insert(widths.end(), B, B + 25);
  }
  // Two general shapes: diagonal and a positive pair sum.
  {
    double B[25] = {};
    for (int a = 0; a < d; ++a)
      B[a * d + a] = 0.2 + 0.07 * a;
    widths.insert(widths.end(), B, B + 25);
    double C[25] = {};
    for (int k = 0; k < geo6.nPairs(); ++k) {
      const double *n = &geo6.directions()[(size_t)k * d];
      const double wk = 0.1 + 0.03 * k;
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b)
          C[a * d + b] += wk * n[a] * n[b];
    }
    for (int a = 0; a < d; ++a)
      C[a * d + a] += 0.15;
    widths.insert(widths.end(), C, C + 25);
  }
  const int n6 = (int)widths.size() / 25;
  CHECK(n6 == 6);
  const KetLists kl = ketLists(6, n6, widths);
  CHECK(kl.offsets.size() == (size_t)n6 + 1);
  CHECK(kl.offsets[0] == 0);
  CHECK((int)kl.entries.size() == kl.offsets[n6]);
  CHECK(kl.weights.size() == kl.entries.size());
  for (int j = 0; j < n6; ++j) {
    const int count = kl.offsets[j + 1] - kl.offsets[j];
    CHECK(count == (j < 4 ? 360 : 720));
  }
  Basis basis;
  basis.particles = 6;
  basis.dim = d;
  basis.shapes = n6;
  basis.widths = widths;
  basis.directions.assign((size_t)n6 * d, 0.0);
  for (const std::string kind : {"separable", "local"}) {
    const Interaction f = defaultInteraction(kind);
    const Slots full = spatialMatrices(6, basis, f, false);
    const Slots reduced = spatialMatrices(6, basis, f, true);
    double maxRel = 0.0;
    for (size_t k = 0; k < full.data.size(); ++k) {
      const double a = full.data[k], b = reduced.data[k];
      const double diff = std::fabs(a - b);
      const double scale = std::max(std::fabs(a), std::fabs(b));
      if (scale > 1e-12)
        maxRel = std::max(maxRel, diff / scale);
      else
        CHECK(diff <= 1e-12);
    }
    CHECK(maxRel < 1e-9);
  }
  return gausscode_test::finish("TestSymmetry");
}
