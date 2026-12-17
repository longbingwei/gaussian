// P3 checks (plan sec. 5): Gaussian many-body separable projectors for
// b = 2,3,4. Reduced overlap form against the independent J_* integration,
// b=2 against the legacy pair kernel (L=0 and the A=5 L=1 block), Gram
// positive semidefiniteness, one-sided versus explicit two-sided
// permutation sums, and the b=A one-shape analytic energy shift.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <vector>

#include <lapacke.h>

#include "gausscode/Basis.h"
#include "gausscode/Geometry.h"
#include "gausscode/Interaction.h"
#include "gausscode/MultiForce.h"
#include "gausscode/Observables.h"
#include "gausscode/Projector.h"
#include "gausscode/Solver.h"
#include "gausscode/Symmetry.h"

using namespace gausscode;

namespace {

double uniform(std::uint64_t &state) {
  state = state * 6364136223846793005ULL + 1442695040888963407ULL;
  return (double)((state >> 11) & 0xfffff) / 1048576.0 - 0.5;
}

void randomSpd(double *B, int d, std::uint64_t &state) {
  double R[25];
  for (int i = 0; i < d * d; ++i)
    R[i] = uniform(state);
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b) {
      double s = 0.0;
      for (int k = 0; k < d; ++k)
        s += R[a * d + k] * R[b * d + k];
      B[a * d + b] = s + (a == b ? 0.6 : 0.0);
    }
}

void randomVector(double *v, int d, std::uint64_t &state) {
  for (int i = 0; i < d; ++i)
    v[i] = uniform(state);
}

void rotate(const double *O, const double *B, const double *v, int d,
            double *outB, double *outv) {
  double OB[25] = {}, R[25] = {};
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b) {
      double s = 0.0;
      for (int c = 0; c < d; ++c)
        s += O[a * d + c] * B[c * d + b];
      OB[a * d + b] = s;
    }
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b) {
      double s = 0.0;
      for (int c = 0; c < d; ++c)
        s += OB[a * d + c] * O[b * d + c];
      R[a * d + b] = s;
    }
  for (int i = 0; i < d * d; ++i)
    outB[i] = R[i];
  for (int a = 0; a < d; ++a) {
    double s = 0.0;
    for (int b = 0; b < d; ++b)
      s += O[a * d + b] * v[b];
    outv[a] = s;
  }
}

int binomial(int n, int k) {
  int r = 1;
  for (int i = 1; i <= k; ++i)
    r = r * (n - k + i) / i;
  return r;
}

} // namespace

int main() {
  std::uint64_t state = 0x0123456789ABCDEFULL;

  // 1. Subset frames: C(A,b) lexicographic subsets; orthonormal U and L
  // with U orthogonal to L; b=2 matches the pair directions.
  for (int A = 2; A <= 6; ++A) {
    const Geometry geo(A);
    const int d = A - 1;
    for (int b = 2; b <= std::min(4, A); ++b) {
      const SubsetFrames f = subsetFrames(A, b);
      const int r = b - 1, s = d - r;
      const int ns = (int)f.subsets.size();
      CHECK(ns == binomial(A, b));
      for (int ss = 0; ss < ns; ++ss) {
        CHECK((int)f.subsets[ss].size() == b);
        for (int k = 1; k < b; ++k)
          CHECK(f.subsets[ss][k - 1] < f.subsets[ss][k]);
        if (ss > 0)
          CHECK(f.subsets[ss - 1] < f.subsets[ss]);
      }
      for (int ss = 0; ss < ns; ++ss) {
        const double *U = &f.U[((size_t)ss * d) * r];
        const double *L = &f.L[((size_t)ss * d) * s];
        for (int m = 0; m < r; ++m)
          for (int n = 0; n < r; ++n) {
            double sum = 0.0;
            for (int a = 0; a < d; ++a)
              sum += U[a * r + m] * U[a * r + n];
            CHECK_CLOSE(sum, m == n ? 1.0 : 0.0, 1e-13);
          }
        for (int c = 0; c < s; ++c)
          for (int e = 0; e < s; ++e) {
            double sum = 0.0;
            for (int a = 0; a < d; ++a)
              sum += L[a * s + c] * L[a * s + e];
            CHECK_CLOSE(sum, c == e ? 1.0 : 0.0, 1e-13);
          }
        for (int m = 0; m < r; ++m)
          for (int c = 0; c < s; ++c) {
            double sum = 0.0;
            for (int a = 0; a < d; ++a)
              sum += U[a * r + m] * L[a * s + c];
            CHECK_CLOSE(sum, 0.0, 1e-13);
          }
        if (b == 2) {
          const double *nij = &geo.directions()[(size_t)ss * d];
          double dot = 0.0;
          for (int a = 0; a < d; ++a)
            dot += U[a] * nij[a];
          CHECK_CLOSE(std::fabs(dot), 1.0, 1e-13);
        }
      }
    }
  }

  // 2. b = A: B' = kappa I, v' = 0 and A_B = [(2 kappa)^d / det(kappa I +
  // B)]^{3/2}.
  for (int A : {2, 3, 4}) {
    const int d = A - 1;
    const double kappa = 2.0 + 0.3 * A;
    const SubsetFrames f = subsetFrames(A, A);
    CHECK((int)f.subsets.size() == 1);
    CHECK(f.internal == d);
    double B[25] = {}, v[5] = {};
    randomSpd(B, d, state);
    randomVector(v, d, state);
    const double *U = f.U.data();
    const double *L = f.L.data();
    const ProjectedSubset p = projectSubset(B, v, d, U, L, d, kappa);
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b)
        CHECK_CLOSE(p.width[(size_t)a * d + b], a == b ? kappa : 0.0, 1e-12);
    for (int a = 0; a < d; ++a)
      CHECK_CLOSE(p.direction[a], 0.0, 1e-12);
    double KB[25] = {};
    for (int a = 0; a < d * d; ++a)
      KB[a] = B[a] + (a % (d + 1) == 0 ? kappa : 0.0);
    const double det = symmetricDeterminant(KB, d);
    const double expected = std::pow(std::pow(2.0 * kappa, d) / det, 1.5);
    CHECK_CLOSE(p.amplitude, expected, 1e-11 * expected);
  }

  // 3. Reduced overlap form against the independent J_* integration
  // (scalar and linear elements) for mixed blocks, rotated frames, b=A
  // and b<A.
  {
    std::uint64_t s2 = 0x9E3779B97F4A7C15ULL;
    const int cases[][2] = {{3, 2}, {3, 3}, {4, 2}, {4, 3}, {4, 4}, {5, 2},
                            {5, 3}, {5, 4}, {6, 2}, {6, 3}, {6, 4}};
    for (const auto &cs : cases) {
      const int A = cs[0], b = cs[1], d = A - 1;
      const SubsetFrames f = subsetFrames(A, b);
      double Bk[25], Bl[25], vk[5], vl[5];
      randomSpd(Bk, d, s2);
      randomSpd(Bl, d, s2);
      randomVector(vk, d, s2);
      randomVector(vl, d, s2);
      const double kappa = 3.7;
      for (int ss = 0; ss < (int)f.subsets.size(); ++ss) {
        const SubsetElement red =
            subsetElement(Bk, vk, Bl, vl, d, f, ss, kappa, true);
        const SubsetElement dir =
            directElement(Bk, vk, Bl, vl, d, f, ss, kappa, true);
        CHECK(std::fabs(red.scalar - dir.scalar) <=
              1e-11 * (std::fabs(red.scalar) + std::fabs(dir.scalar) + 1e-12));
        CHECK(std::fabs(red.linear - dir.linear) <=
              1e-11 * (std::fabs(red.linear) + std::fabs(dir.linear) + 1e-12));
        if (b == A) {
          CHECK(red.linear == 0.0 && dir.linear == 0.0);
        }
      }
    }
  }

  // 4. b = 2 reproduces the legacy pair kernel (L=0, and the A=5 L=1
  // block with its linear contraction).
  for (int A = 2; A <= 6; ++A) {
    const int d = A - 1;
    const int n = 3;
    Basis basis;
    basis.particles = A;
    basis.dim = d;
    basis.shapes = n;
    for (int i = 0; i < n; ++i) {
      double B[25];
      randomSpd(B, d, state);
      for (int k = 0; k < d * d; ++k)
        basis.widths.push_back(B[k]);
      double v[5];
      randomVector(v, d, state);
      for (int k = 0; k < d; ++k)
        basis.directions.push_back(v[k]);
    }
    Interaction force = defaultInteraction("separable");
    force.strengthMev = 1.0;
    const double kappa = 4.0 / (force.rangeFm * force.rangeFm);
    const Slots slots = spatialMatrices(A, basis, force);
    Interaction termForce;
    termForce.terms.push_back({2, kappa, 1.0, 1});
    const MultiForceSlots multi = multiForceMatrices(A, basis, termForce);
    for (int ell = 0; ell <= (d == 4 ? 1 : 0); ++ell) {
      const PrimitiveOperators ops = spatialOperators(slots, force, ell);
      const auto &legacy = ops.potential;
      const auto &m = multi.matrices[0][ell];
      double maxAbs = 0.0, maxDiff = 0.0;
      for (size_t k = 0; k < legacy.size(); ++k) {
        maxAbs = std::max(maxAbs, std::fabs(legacy[k]));
        maxDiff = std::max(maxDiff, std::fabs(legacy[k] - m[k]));
      }
      CHECK(maxAbs > 0.0);
      CHECK(maxDiff <= 1e-11 * maxAbs);
    }
  }

  // 5. Positive semidefiniteness of the subset-summed matrix for positive
  // strength (uniform [A], [41] and [42] weights).
  for (const auto &cs :
       std::vector<std::pair<int, int>>{{4, 3}, {5, 3}, {6, 3}, {6, 4}}) {
    const int A = cs.first, b = cs.second, d = A - 1, n = 3;
    Basis basis;
    basis.particles = A;
    basis.dim = d;
    basis.shapes = n;
    for (int i = 0; i < n; ++i) {
      double B[25];
      randomSpd(B, d, state);
      for (int k = 0; k < d * d; ++k)
        basis.widths.push_back(B[k]);
      for (int k = 0; k < d; ++k)
        basis.directions.push_back(0.0);
    }
    Interaction tf;
    tf.terms.push_back({b, 2.3, 1.0, 1});
    const MultiForceSlots multi = multiForceMatrices(A, basis, tf);
    const auto &M = multi.matrices[0][0];
    std::vector<double> Acol((size_t)n * n);
    for (int r = 0; r < n; ++r)
      for (int c = 0; c < n; ++c)
        Acol[(size_t)c * n + r] = M[(size_t)r * n + c];
    std::vector<double> w(n);
    CHECK(LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'N', 'L', n, Acol.data(), n,
                         w.data()) == 0);
    double trace = 0.0;
    for (int i = 0; i < n; ++i)
      trace += std::fabs(w[i]);
    CHECK(trace > 0.0);
    CHECK(w[0] >= -1e-11 * trace);
  }

  // 6. One-sided permutation sum equals the explicit two-sided sum
  // (uniform A=3, [41] A=5 and [42] A=6 weights).
  for (const auto &cs :
       std::vector<std::pair<int, int>>{{3, 3}, {5, 3}, {6, 4}}) {
    const int A = cs.first, b = cs.second, d = A - 1, n = 2;
    const double kappa = 2.0;
    Basis basis;
    basis.particles = A;
    basis.dim = d;
    basis.shapes = n;
    for (int i = 0; i < n; ++i) {
      double B[25], v[5];
      randomSpd(B, d, state);
      randomVector(v, d, state);
      for (int k = 0; k < d * d; ++k)
        basis.widths.push_back(B[k]);
      for (int k = 0; k < d; ++k)
        basis.directions.push_back(v[k]);
    }
    Interaction tf;
    tf.terms.push_back({b, kappa, 1.0, 1});
    const MultiForceSlots multi = multiForceMatrices(A, basis, tf);
    const auto &one = multi.matrices[0][0];
    const SpatialWeights sw = spatialWeights(A);
    const Geometry geo(A);
    const auto transforms = permutationTransforms(geo, sw.labels);
    const SubsetFrames frames = subsetFrames(A, b);
    const int np = (int)sw.labels.size();
    const int ns = (int)frames.subsets.size();
    const int sdim = d - frames.internal;
    std::vector<ReducedSubset> reduced((size_t)n * np * ns);
    for (int i = 0; i < n; ++i)
      for (int p = 0; p < np; ++p) {
        double Bi[25], vi[5];
        rotate(&transforms[((size_t)p * d) * d],
               &basis.widths[(size_t)i * d * d],
               &basis.directions[(size_t)i * d], d, Bi, vi);
        for (int ss = 0; ss < ns; ++ss)
          reduced[((size_t)i * np + p) * ns + ss] =
              reducePrimitive(Bi, vi, d, frames, ss, kappa);
      }
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j) {
        double two = 0.0;
        for (int p = 0; p < np; ++p)
          for (int q = 0; q < np; ++q) {
            double block = 0.0;
            for (int ss = 0; ss < ns; ++ss)
              block += reducedElement(reduced[((size_t)i * np + p) * ns + ss],
                                      reduced[((size_t)j * np + q) * ns + ss],
                                      sdim, false)
                           .scalar;
            two += sw.weights[p] * sw.weights[q] * block;
          }
        const double oneVal = one[(size_t)i * n + j];
        CHECK(std::fabs(oneVal - two) <=
              1e-9 * (std::fabs(oneVal) + std::fabs(two)) + 1e-12);
      }
  }

  // 7. Solver end-to-end: b=A with B = kappa I gives V/g = N, so the
  // level shifts by exactly g (free and trapped), b>A vanishes, g=0 is
  // the no-term limit and spin-local rejects terms.
  for (int A : {3, 4}) {
    const int d = A - 1;
    const double kappa = 2.5, g = -3.0;
    Basis basis;
    basis.particles = A;
    basis.dim = d;
    basis.shapes = 1;
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b)
        basis.widths.push_back(a == b ? kappa : 0.0);
    basis.directions.assign(d, 0.0);
    Interaction base = defaultInteraction("separable");
    base.strengthMev = 0.0;
    Interaction withTerm = base;
    withTerm.terms.push_back({A, kappa, g, 1});
    Interaction zeroTerm = base;
    zeroTerm.terms.push_back({A, kappa, 0.0, 1});
    Interaction tooBig = base;
    if (A == 3)
      tooBig.terms.push_back({4, kappa, g, 1});
    for (double h0 : {0.0, 12.0}) {
      const SolveResult r0 =
          solveNucleus(A, {h0}, base, basis, 1, 1e-11, "0", 0.0);
      const SolveResult rt =
          solveNucleus(A, {h0}, withTerm, basis, 1, 1e-11, "0", 0.0);
      CHECK_CLOSE(rt.levels[0].energyMev - r0.levels[0].energyMev, g, 1e-9);
      const SolveResult rz =
          solveNucleus(A, {h0}, zeroTerm, basis, 1, 1e-11, "0", 0.0);
      CHECK_CLOSE(rz.levels[0].energyMev, r0.levels[0].energyMev, 1e-12);
      if (A == 3) {
        const SolveResult rb =
            solveNucleus(A, {h0}, tooBig, basis, 1, 1e-11, "0", 0.0);
        CHECK_CLOSE(rb.levels[0].energyMev, r0.levels[0].energyMev, 1e-12);
      }
    }
    Interaction spin = defaultInteraction("spin-local");
    spin.terms.push_back({3, kappa, g, 1});
    bool threw = false;
    try {
      solveNucleus(3, {0.0}, spin, basis, 1, 1e-11);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
  }
  return gausscode_test::finish("TestProjector");
}
