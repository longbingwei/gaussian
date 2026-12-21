// Spin-local A=3,4 checks: the coupled spin/isospin algebra
// ([eq:internal-basis], [eq:antisymmetrizer]), the closed-form inverse and
// determinant, and the analytic single-shape trapped ground state.
#include "TestHarness.h"

#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include <lapacke.h>

#include "gausscode/Basis.h"
#include "gausscode/Interaction.h"
#include "gausscode/Internal.h"
#include "gausscode/Observables.h"
#include "gausscode/Solver.h"
#include "gausscode/SpinLocal.h"

using namespace gausscode;

namespace {

double rowDot4(const double *A, const double *B, int i, int j) {
  double s = 0.0;
  for (int k = 0; k < 4; ++k)
    s += A[i * 4 + k] * B[j * 4 + k];
  return s;
}

} // namespace

int main() {
  // InternalAlgebra is A=3,4 only; the A=2 channel path uses the
  // permutation-label helper instead of placeholder internal data.
  {
    bool threw = false;
    try {
      (void)internalAlgebra(2);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    const PermutationLabels perms = particlePermutationLabels(2);
    CHECK(perms.particles == 2 && perms.pairs == 1);
    CHECK(perms.labels.size() == 2 &&
          perms.labels[0] == std::vector<int>({0, 1}) &&
          perms.labels[1] == std::vector<int>({1, 0}));
  }
  // INTERNAL is orthogonal.
  const InternalAlgebra a3 = internalAlgebra(3);
  const InternalAlgebra a4 = internalAlgebra(4);
  {
    const double *T = a3.internal.data();
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j)
        CHECK_CLOSE(rowDot4(T, T, i, j), i == j ? 1.0 : 0.0, 1e-14);
  }

  // Coupled basis: sum of sigma_i . sigma_j = 2[S(S+1) - 3A/4] times I:
  // -3 for the triton (S = 1/2) and -6 for the alpha (S = 0).
  for (const InternalAlgebra *alg : {&a3, &a4}) {
    const int A = alg->particles;
    CHECK(alg->pairs == A * (A - 1) / 2);
    CHECK((int)alg->sigmaPairs.size() == alg->pairs);
    double sum[4] = {0, 0, 0, 0};
    for (const auto &s : alg->sigmaPairs) {
      CHECK_CLOSE(s[1], s[2], 1e-14);
      for (int k = 0; k < 4; ++k)
        sum[k] += s[k];
    }
    const double expected = A == 3 ? -3.0 : -6.0;
    CHECK_CLOSE(sum[0], expected, 1e-12);
    CHECK_CLOSE(sum[3], expected, 1e-12);
    CHECK_CLOSE(sum[1], 0.0, 1e-12);
    CHECK_CLOSE(sum[2], 0.0, 1e-12);

    // Permutation actions U_p are orthogonal, and the signed internal
    // actions are orthogonal with the identity first and half even.
    CHECK((int)alg->labels.size() == (A == 3 ? 6 : 24));
    CHECK(alg->permutationActions.size() == alg->labels.size());
    CHECK(alg->signedActions.size() == alg->labels.size());
    int even = 0;
    for (size_t p = 0; p < alg->labels.size(); ++p) {
      bool identity = true;
      for (int i = 0; i < A; ++i)
        identity = identity && alg->labels[p][i] == i;
      if (p == 0)
        CHECK(identity);
      const auto &U = alg->permutationActions[p];
      CHECK_CLOSE(U[0] * U[0] + U[1] * U[1], 1.0, 1e-13);
      CHECK_CLOSE(U[2] * U[2] + U[3] * U[3], 1.0, 1e-13);
      CHECK_CLOSE(U[0] * U[2] + U[1] * U[3], 0.0, 1e-13);
      if (p == 0) {
        CHECK_CLOSE(U[0], 1.0, 1e-14);
        CHECK_CLOSE(U[3], 1.0, 1e-14);
      }
      const auto &P = alg->signedActions[p];
      for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
          CHECK_CLOSE(rowDot4(P.data(), P.data(), i, j), i == j ? 1.0 : 0.0,
                      1e-13);
      if (p == 0)
        for (int i = 0; i < 4; ++i)
          for (int j = 0; j < 4; ++j)
            CHECK_CLOSE(P[i * 4 + j], i == j ? 1.0 : 0.0, 1e-14);
      if (alg->signs[p] > 0.0)
        ++even;
    }
    CHECK(even * 2 == (int)alg->labels.size());
  }

  // Closed-form inverse and determinant against Cholesky for SPD 2x2/3x3
  // matrices (spin_local.inverse_determinant).
  {
    std::uint64_t state = 88172645463325252ULL;
    auto next = [&]() {
      state = state * 6364136223846793005ULL + 1442695040888963407ULL;
      return ((double)((state >> 11) & 0xfffff) / 1048576.0) - 0.5;
    };
    for (int d : {2, 3}) {
      for (int sample = 0; sample < 50; ++sample) {
        double A[9] = {};
        for (int i = 0; i < d * d; ++i)
          A[i] = next();
        double m[9] = {};
        for (int i = 0; i < d; ++i)
          for (int j = 0; j < d; ++j) {
            double s = i == j ? 1.0 : 0.0;
            for (int k = 0; k < d; ++k)
              s += A[i * d + k] * A[j * d + k];
            m[i * d + j] = s;
          }
        double inv[9] = {};
        const double det = inverseDeterminant(m, d, inv);
        double maxErr = 0.0;
        for (int i = 0; i < d; ++i)
          for (int j = 0; j < d; ++j) {
            double s = 0.0;
            for (int k = 0; k < d; ++k)
              s += m[i * d + k] * inv[k * d + j];
            maxErr = std::max(maxErr, std::fabs(s - (i == j ? 1.0 : 0.0)));
          }
        CHECK(maxErr < 1e-11);
        std::vector<double> L((size_t)d * d, 0.0);
        for (int c = 0; c < d; ++c)
          for (int r = 0; r < d; ++r)
            L[(size_t)c * d + r] = m[r * d + c];
        CHECK(LAPACKE_dpotrf(LAPACK_COL_MAJOR, 'L', d, L.data(), d) == 0);
        double cholDet = 1.0;
        for (int k = 0; k < d; ++k)
          cholDet *= L[(size_t)k * d + k] * L[(size_t)k * d + k];
        CHECK_CLOSE(det, cholDet, 1e-11 * cholDet);
      }
    }
  }

  // Single isotropic width B = R^2 h0/K I with zero force is the exact
  // trap ground state of the allowed internal symmetry ([eq:spin-units]):
  // rank 1, E = 1.5 (A-1) h0 and r_m = r_pp = sqrt(1.5 (A-1) K/(A h0)).
  for (int A : {3, 4}) {
    const int d = A - 1;
    const double h0 = 12.0;
    Interaction free = defaultInteraction("spin-local");
    free.strengthMev = 0.0;
    free.spinMev = 0.0;
    const double R = free.rangeFm;
    Basis basis;
    basis.particles = A;
    basis.dim = d;
    basis.shapes = 1;
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b)
        basis.widths.push_back(a == b ? R * R * h0 / PhysConst{}.K() : 0.0);
    basis.directions.assign(d, 0.0);
    const SolveResult res =
        solveNucleus(A, {h0}, free, basis, 1, 1e-11, "0", 2e-8);
    CHECK(res.levels.size() == 1);
    if (res.levels.size() != 1)
      continue;
    const LevelRow &row = res.levels[0];
    CHECK(row.rank == 1);
    CHECK_CLOSE(row.energyMev, 1.5 * d * h0, 1e-9);
    const double radius = std::sqrt(1.5 * d * PhysConst{}.K() / (A * h0));
    CHECK_CLOSE(row.matterRadiusFm, radius, 1e-9);
    CHECK(row.pointProtonRadiusFm.has_value());
    if (row.pointProtonRadiusFm)
      CHECK_CLOSE(*row.pointProtonRadiusFm, radius, 1e-9);
    // The projected overlap is the rank-one projector (trace 1,
    // trace(S^2) = 1) from the antisymmetrizer normalization.
    const SpinMatrices m = buildSpinMatrices(A, basis);
    const int N = 4;
    double trace = 0.0, trace2 = 0.0;
    for (int i = 0; i < N; ++i) {
      trace += m.overlap[(size_t)i * N + i];
      for (int j = 0; j < N; ++j)
        trace2 += m.overlap[(size_t)i * N + j] * m.overlap[(size_t)j * N + i];
    }
    CHECK_CLOSE(trace, 1.0, 1e-12);
    CHECK_CLOSE(trace2, 1.0, 1e-12);
  }

  // The spin-local A=2 path is rejected (the deuteron uses central
  // combinations) and other dimensions are unsupported.
  {
    bool threw = false;
    try {
      const Basis empty;
      solveNucleus(2, {0.0}, defaultInteraction("spin-local"), empty, 1, 1e-11);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      const Basis empty;
      buildSpinMatrices(5, empty);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
  }
  return gausscode_test::finish("TestSpinLocal");
}
