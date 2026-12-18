// P4b-1 sector metadata and explicit spin-isospin basis checks.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "gausscode/Sector.h"

using namespace gausscode;

namespace {

double maxAbsDifference(const std::vector<double> &a,
                        const std::vector<double> &b) {
  CHECK(a.size() == b.size());
  double d = 0.0;
  for (size_t i = 0; i < std::min(a.size(), b.size()); ++i)
    d = std::max(d, std::fabs(a[i] - b[i]));
  return d;
}

std::vector<double> identityMatrix(int n) {
  std::vector<double> out((size_t)n * n, 0.0);
  for (int i = 0; i < n; ++i)
    out[(size_t)i * n + i] = 1.0;
  return out;
}

std::vector<double> multiply(const std::vector<double> &a,
                             const std::vector<double> &b, int n) {
  std::vector<double> out((size_t)n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int k = 0; k < n; ++k)
      for (int j = 0; j < n; ++j)
        out[(size_t)i * n + j] += a[(size_t)i * n + k] * b[(size_t)k * n + j];
  return out;
}

} // namespace

int main() {
  // Sector validation for the P4b target channels.
  {
    const Sector deuteronS{2, 0, 2, 2, 0, 1}; // 3S1, j=1
    const Sector deuteronD{2, 2, 2, 2, 0, 1}; // 3D1, j=1
    const Sector deuteron1S0{2, 0, 0, 0, 2, 1};
    const Sector tritonS{3, 0, 1, 1, 1, 1};
    const Sector tritonD{3, 2, 3, 1, 1, 1};
    const Sector alphaS{4, 0, 0, 0, 0, 1};
    const Sector alphaD{4, 2, 4, 0, 0, 1};
    for (const Sector *s : {&deuteronS, &deuteronD, &deuteron1S0, &tritonS,
                            &tritonD, &alphaS, &alphaD})
      CHECK(validSector(*s));
    CHECK(!validSector(Sector{2, 1, 2, 2, 0, 1})); // wrong parity
    CHECK(!validSector(Sector{2, 0, 1, 1, 0, 1})); // S parity for A=2
    CHECK(!validSector(Sector{2, 0, 2, 0, 0, 1})); // J triangle
    bool threw = false;
    try {
      validateSector(Sector{2, 1, 2, 2, 0, 1});
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    std::printf("  sector label: %s\n", sectorLabel(tritonS).c_str());
  }
  // Spin-isospin spaces: dimensions and orthonormal bases.
  {
    const SpinIsospinSpace tri = spinIsospinSpace(3, 1, 1);
    CHECK(tri.dim == 4);
    CHECK(tri.wordCount == 8);
    const SpinIsospinSpace alpha = spinIsospinSpace(4, 0, 0);
    CHECK(alpha.dim == 4);
    CHECK(alpha.wordCount == 16);
    const SpinIsospinSpace alphaD = spinIsospinSpace(4, 4, 0); // S=2, T=0
    CHECK(alphaD.dim == 2);
    for (const SpinIsospinSpace *sp : {&tri, &alpha, &alphaD}) {
      for (int a = 0; a < sp->dim; ++a) {
        for (int b = 0; b < sp->dim; ++b) {
          double dot = 0.0;
          for (size_t k = 0; k < sp->basis[a].size(); ++k)
            dot += sp->basis[a][k] * sp->basis[b][k];
          CHECK_CLOSE(dot, a == b ? 1.0 : 0.0, 1e-12);
        }
      }
    }
  }
  // Pair projectors: complete decomposition of identity, orthogonality,
  // idempotence and pair-swap invariance.
  {
    const SpinIsospinSpace deuteron = spinIsospinSpace(2, 2, 0);
    CHECK(deuteron.dim == 1);
    const SpinIsospinSpace tri = spinIsospinSpace(3, 1, 1);
    std::vector<double> sum((size_t)tri.dim * tri.dim, 0.0);
    std::vector<std::vector<double>> proj;
    for (int s = 0; s < 2; ++s)
      for (int t = 0; t < 2; ++t) {
        const std::vector<double> p = tri.pairProjector(0, s, t);
        proj.push_back(p);
        for (size_t k = 0; k < sum.size(); ++k)
          sum[k] += p[k];
        // Idempotent.
        const auto p2 = multiply(p, p, tri.dim);
        CHECK(maxAbsDifference(p2, p) < 1e-12);
      }
    CHECK(maxAbsDifference(sum, identityMatrix(tri.dim)) < 1e-12);
    // Distinct pair spin/isospin projectors are orthogonal.
    CHECK(maxAbsDifference(
              multiply(proj[0], proj[3], tri.dim),
              std::vector<double>((size_t)tri.dim * tri.dim, 0.0)) < 1e-12);
    // Pair swap leaves the pair projector invariant.
    const auto swap = tri.permutationMatrix({1, 0, 2}, false);
    const auto p0 = tri.pairProjector(0, 0, 1);
    CHECK(maxAbsDifference(multiply(swap, p0, tri.dim),
                           multiply(p0, swap, tri.dim)) < 1e-12);
    // Signed permutation matrices are orthogonal and differ by the parity
    // sign for an odd permutation.
    const auto transposition = tri.permutationMatrix({1, 0, 2}, true);
    const auto transpositionT = tri.permutationMatrix({1, 0, 2}, false);
    CHECK(maxAbsDifference(transposition,
                           std::vector<double>(transpositionT.begin(),
                                               transpositionT.end())) != 0.0);
    const auto pT = [&](const std::vector<double> &m) {
      std::vector<double> out(m.size(), 0.0);
      for (int i = 0; i < tri.dim; ++i)
        for (int j = 0; j < tri.dim; ++j)
          out[(size_t)j * tri.dim + i] = m[(size_t)i * tri.dim + j];
      return out;
    };
    CHECK(maxAbsDifference(multiply(transposition, pT(transposition), tri.dim),
                           identityMatrix(tri.dim)) < 1e-12);
  }
  // Fully antisymmetric spin-isospin state (the pair spin-isospin sector
  // paired with a totally symmetric spatial L=0 state) has zero 3P0
  // (s=1,t=1) pair weight for A=3,4, and unit total antisymmetric pair
  // weight P_{3S1} + P_{1S0}. The 3P0 source therefore vanishes by pair
  // exchange in the symmetric spatial LO state.
  for (int A : {3, 4}) {
    const SpinIsospinSpace sp =
        A == 3 ? spinIsospinSpace(3, 1, 1) : spinIsospinSpace(4, 0, 0);
    std::vector<double> anti((size_t)sp.dim * sp.dim, 0.0);
    std::vector<int> p(A);
    std::iota(p.begin(), p.end(), 0);
    do {
      int inv = 0;
      for (int i = 0; i < A; ++i)
        for (int j = i + 1; j < A; ++j)
          if (p[i] > p[j])
            ++inv;
      const double sign = (inv % 2) ? -1.0 : 1.0;
      const auto M = sp.permutationMatrix(p, false);
      for (size_t k = 0; k < anti.size(); ++k)
        anti[k] += sign * M[k];
    } while (std::next_permutation(p.begin(), p.end()));
    std::vector<double> v(sp.dim, 0.0);
    double norm2 = 0.0;
    for (int col = 0; col < sp.dim; ++col) {
      double n2 = 0.0;
      for (int i = 0; i < sp.dim; ++i)
        n2 += anti[(size_t)i * sp.dim + col] * anti[(size_t)i * sp.dim + col];
      if (n2 > norm2) {
        norm2 = n2;
        for (int i = 0; i < sp.dim; ++i)
          v[i] = anti[(size_t)i * sp.dim + col];
      }
    }
    CHECK(norm2 > 1e-12);
    if (norm2 > 0.0) {
      const double inv = 1.0 / std::sqrt(norm2);
      for (double &x : v)
        x *= inv;
      const auto p31 = sp.pairProjector(0, 1, 1);
      const auto p30 = sp.pairProjector(0, 1, 0);
      const auto p10 = sp.pairProjector(0, 0, 1);
      double e31 = 0.0, eAllowed = 0.0;
      for (int i = 0; i < sp.dim; ++i)
        for (int j = 0; j < sp.dim; ++j) {
          const double vv = v[i] * v[j];
          e31 += vv * p31[(size_t)i * sp.dim + j];
          eAllowed +=
              vv * (p30[(size_t)i * sp.dim + j] + p10[(size_t)i * sp.dim + j]);
        }
      CHECK_CLOSE(e31, 0.0, 1e-12);
      CHECK_CLOSE(eAllowed, 1.0, 1e-12);
    }
  }
  return gausscode_test::finish("TestSector");
}
