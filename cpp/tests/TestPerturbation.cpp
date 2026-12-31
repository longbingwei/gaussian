// P6a/P6b perturbation-theory core (plan sec. 8, CG_FewBody
// [eq:cg-perturbation], [eq:response-reduction], [eq:response-solve],
// [eq:pt-finite-difference]): the four plan test vectors in orthonormal
// and nonorthogonally transformed bases, finite-difference checks,
// response-space edge cases, the analytic A=2 3S1-3D1 perturbation, the
// first benchmark on explicit A=3,4 sectors with the P5 tensor operator,
// and the P6b source providers, cache, pi/SD split, E1 path and
// conjugate-gradient solver. Core analytic sections 1-3 run in the default
// suite; table/EFT sections 4-6 compile only for the extended suite.
#include "TestHarness.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Blocks.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/L2Coupled.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Perturbation.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Sector.h"

using namespace gausscode;

namespace {

double dotv(const std::vector<double> &a, const std::vector<double> &b) {
  double s = 0.0;
  for (size_t i = 0; i < a.size(); ++i)
    s += a[i] * b[i];
  return s;
}

double normv(const std::vector<double> &a) { return std::sqrt(dotv(a, a)); }

std::vector<double> matVec(const std::vector<double> &A, int n,
                           const std::vector<double> &x) {
  std::vector<double> y((size_t)n, 0.0);
  for (int i = 0; i < n; ++i) {
    double s = 0.0;
    for (int j = 0; j < n; ++j)
      s += A[(size_t)i * n + j] * x[(size_t)j];
    y[(size_t)i] = s;
  }
  return y;
}

// Row-major n x n products.
std::vector<double> matMul(const std::vector<double> &A,
                           const std::vector<double> &B, int n) {
  std::vector<double> C((size_t)n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      double s = 0.0;
      for (int k = 0; k < n; ++k)
        s += A[(size_t)i * n + k] * B[(size_t)k * n + j];
      C[(size_t)i * n + j] = s;
    }
  return C;
}

std::vector<double> transposeM(const std::vector<double> &A, int n) {
  std::vector<double> T((size_t)n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      T[(size_t)i * n + j] = A[(size_t)j * n + i];
  return T;
}

// Dense n x n linear solve with partial pivoting (row-major).
std::vector<double> solveLinear(std::vector<double> A,
                                const std::vector<double> &b, int n) {
  std::vector<double> x = b;
  for (int c = 0; c < n; ++c) {
    int pivot = c;
    for (int r = c + 1; r < n; ++r)
      if (std::fabs(A[(size_t)r * n + c]) > std::fabs(A[(size_t)pivot * n + c]))
        pivot = r;
    if (std::fabs(A[(size_t)pivot * n + c]) < 1e-14)
      throw std::runtime_error("solveLinear: singular matrix");
    if (pivot != c) {
      for (int j = 0; j < n; ++j)
        std::swap(A[(size_t)c * n + j], A[(size_t)pivot * n + j]);
      std::swap(x[(size_t)c], x[(size_t)pivot]);
    }
    const double d = A[(size_t)c * n + c];
    for (int r = c + 1; r < n; ++r) {
      const double f = A[(size_t)r * n + c] / d;
      if (f == 0.0)
        continue;
      for (int j = c; j < n; ++j)
        A[(size_t)r * n + j] -= f * A[(size_t)c * n + j];
      x[(size_t)r] -= f * x[(size_t)c];
    }
  }
  for (int r = n - 1; r >= 0; --r) {
    double s = x[(size_t)r];
    for (int j = r + 1; j < n; ++j)
      s -= A[(size_t)r * n + j] * x[(size_t)j];
    x[(size_t)r] = s / A[(size_t)r * n + r];
  }
  return x;
}

std::vector<double> diag3(double a, double b, double c) {
  return {a, 0.0, 0.0, 0.0, b, 0.0, 0.0, 0.0, c};
}

// Apply a basis change B (row-major n x n): operator M -> B^T M B, vector
// v -> B^{-1} v, overlap N = B^T B.
struct Congruence {
  int n{3};
  std::vector<double> B, N;
  Congruence(int size, std::vector<double> basis)
      : n(size), B(std::move(basis)), N(matMul(transposeM(B, n), B, n)) {}
  std::vector<double> operatorT(const std::vector<double> &M) const {
    return matMul(transposeM(B, n), matMul(M, B, n), n);
  }
  std::vector<double> vectorT(const std::vector<double> &v) const {
    return solveLinear(B, v, n);
  }
};

} // namespace

int main() {
  // 1. Plan test vectors in an orthonormal retained basis (MeV).
  {
    const PerturbationSource src1{"W1", {0.0, 1.0, 2.0}};
    const std::vector<double> resp = {
        0.0, 0.0, 1.0, 0.0, 0.0, 1.0}; // columns e1, e2 (dim x 2 row-major)
    const PerturbationResult r = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0}, {src1}, resp, 2, 0.25);
    CHECK_CLOSE(r.e0, 0.0, 1e-14);
    CHECK_CLOSE(r.e1, 0.0, 1e-14);
    CHECK_CLOSE(r.e2Direct, 0.25, 1e-14);
    CHECK_CLOSE(r.e2Iter, -1.5, 1e-12);
    CHECK_CLOSE(r.e2, -1.25, 1e-12);
    CHECK_CLOSE(r.e0PlusE1, 0.0, 1e-14);
    CHECK_CLOSE(r.cumulative, -1.25, 1e-12);
    CHECK(r.hasW2 && r.stationary && r.referenceResidual < 1e-14);
    CHECK(r.responseKets == 2 && r.responseDimension == 2);
    CHECK_CLOSE(r.coefficients[0], -0.5, 1e-12);
    CHECK_CLOSE(r.coefficients[1], -0.5, 1e-12);
    CHECK_CLOSE(r.psi1[0], 0.0, 1e-12);
    CHECK_CLOSE(r.psi1[1], -0.5, 1e-12);
    CHECK_CLOSE(r.psi1[2], -0.5, 1e-12);
    CHECK_CLOSE(r.referenceSubtraction, 0.0, 1e-14);
    CHECK_CLOSE(r.sourceNorm2, 5.0, 1e-12);
    CHECK_CLOSE(r.capturedNorm2, 5.0, 1e-12);
    CHECK_CLOSE(r.missedNorm2, 0.0, 1e-12);
    CHECK_CLOSE(r.minGap, 2.0, 1e-12);
    CHECK(r.solveResidual < 1e-12);
    CHECK(!r.symmetryZero && !r.insufficientBasis);
    CHECK(r.sourceSplit.size() == 1);
    CHECK_CLOSE(r.sourceSplit[0], -1.5, 1e-12);
    // Without W2 the result is marked as the iteration of W1 only.
    const PerturbationResult rNoW2 =
        perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0}, {src1},
                           resp, 2, std::nullopt);
    CHECK(!rNoW2.hasW2);
    CHECK_CLOSE(rNoW2.e2Direct, 0.0, 1e-14);
    CHECK_CLOSE(rNoW2.e2, -1.5, 1e-12);
    CHECK_CLOSE(rNoW2.cumulative, -1.5, 1e-12);

    // Missing excitation: response contains only the 2 MeV state; the solve
    // residual is zero yet E2 = -0.5 + 0.25 = -0.25.
    const std::vector<double> respOnly2 = {0.0, 1.0, 0.0};
    const PerturbationResult rm = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0}, {src1}, respOnly2, 1, 0.25);
    CHECK_CLOSE(rm.e2Iter, -0.5, 1e-12);
    CHECK_CLOSE(rm.e2, -0.25, 1e-12);
    CHECK(rm.solveResidual < 1e-12);
    CHECK_CLOSE(rm.capturedNorm2, 1.0, 1e-12);
    CHECK_CLOSE(rm.missedNorm2, 4.0, 1e-12);
    CHECK(!rm.insufficientBasis && !rm.symmetryZero);

    // Signed interference (audit finding 1 / plan vector 4): gap 2,
    // two coherent transitions 1 and -0.5 to the same response state,
    // W2 = 0. Combined E2 = -(1 - 0.5)^2/2 = -0.125; reversing the second
    // sign gives -(1 + 0.5)^2/2 = -1.125.
    const PerturbationResult ri = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0},
        {{"tensor", {0.0, 1.0, 0.0}}, {"contact", {0.0, -0.5, 0.0}}},
        {0.0, 1.0, 0.0}, 1, std::nullopt);
    CHECK_CLOSE(ri.e2Iter, -0.125, 1e-12);
    CHECK_CLOSE(ri.e2, -0.125, 1e-12);
    CHECK(ri.sourceSplit.size() == 4);
    CHECK_CLOSE(ri.sourceSplit[0], -0.5, 1e-12); // T_AA
    CHECK_CLOSE(ri.sourceSplit[1], 0.25, 1e-12); // T_AB = T_BA
    CHECK_CLOSE(ri.sourceSplit[2], 0.25, 1e-12);
    CHECK_CLOSE(ri.sourceSplit[3], -0.125, 1e-12); // T_BB
    const PerturbationResult rirev = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0},
        {{"tensor", {0.0, 1.0, 0.0}}, {"contact", {0.0, 0.5, 0.0}}},
        {0.0, 1.0, 0.0}, 1, std::nullopt);
    CHECK_CLOSE(rirev.e2Iter, -1.125, 1e-12);
    CHECK_CLOSE(rirev.sourceSplit[1], -0.25, 1e-12);
    // Combined source gives the same total.
    const PerturbationResult ric = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0},
        {{"combined", {0.0, 0.5, 0.0}}}, {0.0, 1.0, 0.0}, 1, std::nullopt);
    CHECK_CLOSE(ric.e2Iter, -0.125, 1e-12);
    std::printf("  toy vectors: E2 %.3f (W2) / %.3f (iter), interference "
                "%.3f / %.3f, missing %.3f\n",
                r.e2, rNoW2.e2, ri.e2Iter, rirev.e2Iter, rm.e2);
  }

  // 2. Response-space edge cases.
  {
    const PerturbationSource src1{"W1", {0.0, 1.0, 2.0}};
    const std::vector<double> ref = {1.0, 0.0, 0.0};
    // Response containing the ground state itself: the reference-parallel
    // direction is dropped and only e1 contributes.
    const std::vector<double> respRef = {1.0, 0.0, 0.0, 1.0, 0.0, 0.0};
    const PerturbationResult rg = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, respRef, 2, std::nullopt);
    CHECK(rg.responseDimension == 1);
    CHECK_CLOSE(rg.e2Iter, -0.5, 1e-12);
    CHECK_CLOSE(rg.coefficients[0], 0.0, 1e-12);
    CHECK_CLOSE(rg.coefficients[1], -0.5, 1e-12);
    CHECK_CLOSE(rg.psi1[0], 0.0, 1e-12);
    CHECK_CLOSE(rg.psi1[1], -0.5, 1e-12);
    CHECK_CLOSE(rg.psi1[2], 0.0, 1e-12);
    CHECK_CLOSE(rg.referenceSubtraction, 0.0, 1e-12);

    // Empty response: insufficient basis vs exact symmetry zero.
    const PerturbationResult re =
        perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, ref, {src1}, {}, 0, 0.25);
    CHECK(re.responseDimension == 0);
    CHECK(re.e2Iter == 0.0);
    CHECK_CLOSE(re.e2, 0.25, 1e-14);
    CHECK(!re.symmetryZero && re.insufficientBasis);
    CHECK_CLOSE(re.missedNorm2, 5.0, 1e-12);
    const PerturbationSource src0{"W0", {3.0, 0.0, 0.0}};
    const PerturbationResult rz = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src0}, {}, 0, std::nullopt);
    CHECK_CLOSE(rz.e1, 3.0, 1e-14);
    CHECK(rz.symmetryZero && !rz.insufficientBasis);
    CHECK(rz.sourceNorm2 < 1e-28);
    CHECK_CLOSE(rz.e2Iter, 0.0, 1e-14);
    // Response containing only the reference direction: no direction left.
    const PerturbationResult rr = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, {1.0, 0.0, 0.0}, 1, std::nullopt);
    CHECK(rr.responseDimension == 0);
    CHECK(rr.insufficientBasis && !rr.symmetryZero);
    CHECK_CLOSE(rr.missedNorm2, 5.0, 1e-12);

    // Dependent/duplicated response kets: N_Q rank 2, same E2.
    const std::vector<double> dup = {0.0, 0.0, 0.0, 1.0, 1.0,
                                     1.0, 0.0, 0.0, 1.0};
    const PerturbationResult rd = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, dup, 3, std::nullopt);
    CHECK(rd.responseDimension == 2);
    CHECK_CLOSE(rd.e2Iter, -1.5, 1e-12);
    CHECK_CLOSE(rd.psi1[1], -0.5, 1e-12);
    CHECK_CLOSE(rd.psi1[2], -0.5, 1e-12);
    // Unnormalized response kets adapt the coefficients.
    const std::vector<double> unnorm = {0.0, 0.0, 2.0, 0.0, 0.0, 0.5};
    const PerturbationResult ru = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, unnorm, 2, std::nullopt);
    CHECK_CLOSE(ru.e2Iter, -1.5, 1e-12);
    CHECK_CLOSE(ru.coefficients[0], -0.25, 1e-12);
    CHECK_CLOSE(ru.coefficients[1], -1.0, 1e-12);
    CHECK_CLOSE(ru.psi1[1], -0.5, 1e-12);
    CHECK_CLOSE(ru.psi1[2], -0.5, 1e-12);
    // Response scaling invariance: E2 does not depend on the arbitrary norm
    // of a response ket, including columns spanning nine orders of
    // magnitude; the returned coefficients refer to the input columns.
    const std::vector<double> wideScale = {1.0, 0.0, 0.0, 1e-4, 0.0, 0.0};
    const PerturbationResult rw = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, wideScale, 2, std::nullopt);
    CHECK(rw.responseDimension == 1);
    CHECK_CLOSE(rw.e2Iter, -0.5, 1e-12);
    CHECK_CLOSE(rw.psi1[1], -0.5, 1e-12);
    CHECK_CLOSE(rw.coefficients[1], -0.5 / 1e-4, 1e-6);
    const std::vector<double> tinyScale = {0.0, 0.0, 1.0, 0.0, 0.0, 1e-9};
    const PerturbationResult rt = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, tinyScale, 2, std::nullopt);
    CHECK(rt.responseDimension == 2);
    CHECK_CLOSE(rt.e2Iter, -1.5, 1e-12);
    CHECK_CLOSE(rt.psi1[1], -0.5, 1e-12);
    CHECK_CLOSE(rt.psi1[2], -0.5, 1e-12);
    CHECK_CLOSE(rt.coefficients[1], -0.5 / 1e-9, 1e-6 * (0.5 / 1e-9));
    const std::vector<double> tinyBoth = {0.0, 0.0, 1e-9, 0.0, 0.0, 1e-9};
    const PerturbationResult rtb = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, tinyBoth, 2, std::nullopt);
    CHECK_CLOSE(rtb.e2Iter, -1.5, 1e-12);

    // Response with a reference component: x and the subtraction -|0>d^T x
    // are both returned and Q R x is the orthogonal first-order state.
    const std::vector<double> refComp = {0.5, 1.0, 0.0};
    const PerturbationResult rcomp = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, refComp, 1, std::nullopt);
    CHECK_CLOSE(rcomp.coefficients[0], -0.5, 1e-12);
    CHECK_CLOSE(rcomp.referenceSubtraction, -0.25, 1e-12);
    CHECK_CLOSE(rcomp.psi1[0], 0.0, 1e-12);
    CHECK_CLOSE(rcomp.psi1[1], -0.5, 1e-12);
    CHECK_CLOSE(rcomp.psi1[2], 0.0, 1e-12);
    CHECK_CLOSE(rcomp.e2Iter, -0.5, 1e-12);

    // Nested response spaces: R_k collects the first k excited eigenstates
    // e1..ek of H0 = diag(0, 2, 4, 6), so the iterated estimate must follow
    // the exact partial sums -1/2, -1/2 - 1, -1/2 - 1 - 1/6 and decrease
    // monotonically (Hylleraas functional).
    {
      const std::vector<double> h4 = {0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0,
                                      0.0, 0.0, 4.0, 0.0, 0.0, 0.0, 0.0, 6.0};
      const PerturbationSource src4{"W1", {0.0, 1.0, 2.0, 1.0}};
      const std::vector<double> ref4 = {1.0, 0.0, 0.0, 0.0};
      double expected = 0.0;
      double previousNested = 0.0;
      for (int k = 1; k <= 3; ++k) {
        std::vector<double> respK((size_t)4 * k, 0.0);
        for (int j = 0; j < k; ++j)
          respK[(size_t)(j + 1) * k + j] = 1.0;
        const PerturbationResult rk =
            perturbSecondOrder(h4, 4, ref4, {src4}, respK, k, std::nullopt);
        CHECK(rk.responseDimension == k);
        expected -= src4.values[(size_t)k] * src4.values[(size_t)k] /
                    h4[(size_t)k * 4 + k];
        CHECK_CLOSE(rk.e2Iter, expected, 1e-12);
        if (k > 1)
          CHECK(rk.e2Iter <= previousNested + 1e-12);
        previousNested = rk.e2Iter;
      }
      CHECK_CLOSE(previousNested, -5.0 / 3.0, 1e-12);
    }
    std::printf("  response edge cases: ground-state direction dropped, "
                "symmetry zero vs insufficient basis, dependent kets, "
                "nested spaces ok\n");
  }

  // 3. Nonstationary reference, finite differences, congruence and invalid
  //    curvature.
  {
    // Plan vector 3: H0 = [[0, 0.2], [0.2, 2]], reference e0, response e1,
    // W1 off-diagonal 1. Residual 0.2 must be flagged; re-solve H0 in the
    // union before PT; true E1 = -0.2/sqrt(1.04).
    const std::vector<double> h0ns = {0.0, 0.2, 0.2, 2.0};
    const PerturbationSource src{"W1", {0.0, 1.0}};
    bool threw = false;
    try {
      (void)perturbSecondOrder(h0ns, 2, {1.0, 0.0}, {src}, {0.0, 1.0}, 1,
                               std::nullopt);
    } catch (const std::runtime_error &) {
      threw = true;
    }
    CHECK(threw);
    PerturbationOptions inspect;
    inspect.requireStationary = false;
    const PerturbationResult rns = perturbSecondOrder(
        h0ns, 2, {1.0, 0.0}, {src}, {0.0, 1.0}, 1, std::nullopt, inspect);
    CHECK(!rns.stationary);
    CHECK_CLOSE(rns.referenceResidual, 0.2, 1e-12);
    CHECK_CLOSE(rns.e0, 0.0, 1e-14);
    CHECK_CLOSE(rns.e2Iter, -0.5, 1e-12);
    const RetainedEigenSystem eig2 = retainedEigenSystem(h0ns, 2);
    const std::vector<double> refNew = eig2.vectors[0];
    const std::vector<double> respNew = eig2.vectors[1];
    const std::vector<double> srcNew =
        matVec(std::vector<double>{0.0, 1.0, 1.0, 0.0}, 2, refNew);
    const PerturbationResult rnew = perturbSecondOrder(
        h0ns, 2, refNew, {{"W1", srcNew}}, respNew, 1, std::nullopt);
    const double t = 0.2;
    const double e1Exact = -t / std::sqrt(1.0 + t * t);
    const double e2Exact = -1.0 / (2.0 * std::pow(1.0 + t * t, 1.5));
    CHECK(rnew.stationary && rnew.referenceResidual < 1e-14);
    CHECK_CLOSE(rnew.e1, e1Exact, 1e-12);
    CHECK_CLOSE(rnew.e2Iter, e2Exact, 1e-12);
    std::printf("  nonstationary reference: residual %.6f, re-solved E1 "
                "%.9f, E2 %.9f\n",
                rns.referenceResidual, rnew.e1, rnew.e2Iter);

    // Plan vector 1 finite differences: E(h) of the full retained
    // H0 + h W1 + h^2 W2 with central differences.
    const std::vector<double> h0 = diag3(0.0, 2.0, 4.0);
    const std::vector<double> w1 = {0.0, 1.0, 2.0, 1.0, 0.0,
                                    0.0, 2.0, 0.0, 0.0};
    const std::vector<double> w2 = {0.25, 0.0, 0.0, 0.0, 0.0,
                                    0.0,  0.0, 0.0, 0.0};
    const std::vector<double> ident = diag3(1.0, 1.0, 1.0);
    auto energy = [&](double lam) {
      std::vector<double> h = h0;
      for (size_t k = 0; k < h.size(); ++k)
        h[k] += lam * w1[k] + lam * lam * w2[k];
      return generalizedLowestEigenvalue(ident, h, 1e-10);
    };
    const double e0fd = energy(0.0);
    bool stable = false;
    double bestE1 = 1e9, bestE2 = 1e9;
    for (double h : {1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5}) {
      const double e1 = (energy(h) - energy(-h)) / (2.0 * h);
      const double e2 = (energy(h) + energy(-h) - 2.0 * e0fd) / (2.0 * h * h);
      bestE1 = std::min(bestE1, std::fabs(e1));
      bestE2 = std::min(bestE2, std::fabs(e2 - (-1.25)));
      if (std::fabs(e1) < 1e-6 && std::fabs(e2 + 1.25) < 1e-5)
        stable = true;
    }
    CHECK(stable);
    CHECK(bestE1 < 1e-6);
    CHECK(bestE2 < 1e-5);
    // Model Hamiltonian helper agrees with the full diagonalization when W1
    // couples only the reference and W2 is its direct expectation.
    const PerturbationSource src1{"W1", {0.0, 1.0, 2.0}};
    const double model =
        lowestPerturbedEnergy(h0, 3, {1.0, 0.0, 0.0}, {src1}, 0.25, 0.02);
    CHECK_CLOSE(model, energy(0.02), 1e-12);
    std::printf("  finite differences: best |E1| %.2e, best |E2 err| %.2e\n",
                bestE1, bestE2);

    // P6b: conjugate gradients on the toy vector, iteration cap, negative
    // curvature and symmetry-zero source.
    PerturbationOptions cgOpts;
    cgOpts.solver = PerturbationSolver::ConjugateGradient;
    const std::vector<double> respToy = {0.0, 0.0, 1.0, 0.0, 0.0, 1.0};
    const PerturbationResult rcg =
        perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0}, {src1},
                           respToy, 2, 0.25, cgOpts);
    CHECK(rcg.iterations == 2);
    CHECK_CLOSE(rcg.e2Iter, -1.5, 1e-10);
    CHECK_CLOSE(rcg.e2, -1.25, 1e-10);
    CHECK(rcg.solveResidual < 1e-10);
    CHECK_CLOSE(rcg.minGap, 2.0, 1e-8);
    CHECK(rcg.solutionErrorBound >= 0.0 && rcg.solutionErrorBound < 1e-10);
    PerturbationOptions cgOne = cgOpts;
    cgOne.cgMaxIterations = 1;
    cgOne.cgTolerance = 1e-14;
    threw = false;
    try {
      (void)perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0}, {src1},
                               respToy, 2, 0.25, cgOne);
    } catch (const std::runtime_error &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)perturbSecondOrder(
          diag3(0.0, 2.0, 4.0), 3, {0.0, 1.0, 0.0}, {{"W1", {1.0, 1.0, 0.2}}},
          {1.0, 0.0, 0.0, 0.0, 0.0, 1.0}, 2, std::nullopt, cgOpts);
    } catch (const std::runtime_error &) {
      threw = true;
    }
    CHECK(threw);
    {
      const PerturbationSource src0{"W0", {3.0, 0.0, 0.0}};
      const PerturbationResult rzc =
          perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0}, {src0},
                             respToy, 2, std::nullopt, cgOpts);
      CHECK(rzc.symmetryZero && rzc.iterations == 0);
      CHECK(rzc.solveResidual == 0.0 && rzc.e2Iter == 0.0);
    }
    // transposedPrimitiveApply: reverse-adjoint primitive action.
    {
      const PrimitiveApply m = [](const std::vector<double> &c) {
        return std::vector<double>{c[0] + 2.0 * c[1],
                                   3.0 * c[0] + 4.0 * c[1] + 5.0 * c[2]};
      };
      const PrimitiveApply mt = transposedPrimitiveApply(m, 2, 3);
      const std::vector<double> y = mt({1.0, 2.0});
      CHECK_CLOSE(y[0], 7.0, 1e-12);
      CHECK_CLOSE(y[1], 10.0, 1e-12);
      CHECK_CLOSE(y[2], 10.0, 1e-12);
    }
    // Block-wise ground-state certificate and the RetainedSpace overload:
    // CG positivity no longer depends on the Krylov subspace.
    {
      MetricMap toyMap;
      toyMap.inputShapes = 3;
      toyMap.selected = 3;
      toyMap.rank = 3;
      toyMap.ids = {0, 1, 2};
      toyMap.scale = {1.0, 1.0, 1.0};
      toyMap.spectrum = {1.0, 1.0, 1.0};
      toyMap.overlapTolerance = 1e-8;
      toyMap.C = {1, 0, 0, 0, 1, 0, 0, 0, 1};
      RetainedBlock blk;
      blk.label = "block";
      blk.map = toyMap;
      blk.h0 = h0;
      const RetainedSpace toySpace = directSumRetained({blk});
      const std::vector<double> e0v = {1.0, 0.0, 0.0};
      const std::vector<double> e1v = {0.0, 1.0, 0.0};
      CHECK_CLOSE(certifyGroundState(toySpace, e0v), 2.0, 1e-12);
      threw = false;
      try {
        (void)certifyGroundState(toySpace, e1v);
      } catch (const std::runtime_error &) {
        threw = true;
      }
      CHECK(threw);
      // Two blocks: response block below the reference is rejected; above
      // it sets the certified gap.
      MetricMap map2;
      map2.inputShapes = 2;
      map2.rank = 2;
      map2.C = {1, 0, 0, 1};
      MetricMap map1;
      map1.inputShapes = 1;
      map1.rank = 1;
      map1.C = {1.0};
      RetainedBlock rb0;
      rb0.label = "two-ref";
      rb0.map = map2;
      rb0.h0 = {0.0, 0.0, 0.0, 2.0};
      RetainedBlock rb1;
      rb1.label = "two-resp";
      rb1.map = map1;
      rb1.h0 = {1.0};
      const RetainedSpace two = directSumRetained({rb0, rb1});
      CHECK_CLOSE(certifyGroundState(two, {1.0, 0.0, 0.0}), 1.0, 1e-12);
      rb1.h0 = {-1.0};
      const RetainedSpace twoBad = directSumRetained({rb0, rb1});
      threw = false;
      try {
        (void)certifyGroundState(twoBad, {1.0, 0.0, 0.0});
      } catch (const std::runtime_error &) {
        threw = true;
      }
      CHECK(threw);
      // Certified CG overload: agrees with the dense answer and rejects the
      // excited reference (both solvers).
      PerturbationOptions cgCert = cgOpts;
      const PerturbationResult rcert =
          perturbSecondOrder(toySpace, e0v, {src1}, respToy, 2, 0.25, cgCert);
      CHECK_CLOSE(rcert.e2, -1.25, 1e-10);
      CHECK_CLOSE(rcert.certifiedGap, 2.0, 1e-12);
      CHECK(rcert.solutionErrorBound >= 0.0 &&
            rcert.solutionErrorBound < 1e-10);
      const PerturbationResult rcertDense = perturbSecondOrder(
          toySpace, e0v, {src1}, respToy, 2, 0.25, PerturbationOptions{});
      CHECK_CLOSE(rcertDense.e2, -1.25, 1e-12);
      threw = false;
      try {
        (void)perturbSecondOrder(toySpace, e1v, {{"W1", {0.0, 1.0, 1.0}}},
                                 {1.0, 0.0, 0.0, 0.0, 0.0, 1.0}, 2,
                                 std::nullopt, cgCert);
      } catch (const std::runtime_error &) {
        threw = true;
      }
      CHECK(threw);
      threw = false;
      try {
        (void)perturbSecondOrder(toySpace, e1v, {{"W1", {0.0, 1.0, 1.0}}},
                                 {1.0, 0.0, 0.0, 0.0, 0.0, 1.0}, 2,
                                 std::nullopt, PerturbationOptions{});
      } catch (const std::runtime_error &) {
        threw = true;
      }
      CHECK(threw);
    }

    // Congruence transformation: N = B^T M B, vectors B^-1 v; the generalized
    // entry must give identical energies.
    const Congruence cong(3, {1.0, 0.3, -0.2, 0.1, 1.4, 0.25, -0.15, 0.4, 0.9});
    const std::vector<double> refPrim = cong.vectorT({1.0, 0.0, 0.0});
    std::vector<std::vector<double>> respPrim;
    respPrim.push_back(cong.vectorT({0.0, 1.0, 0.0}));
    respPrim.push_back(cong.vectorT({0.0, 0.0, 1.0}));
    const std::vector<double> w2Prim = cong.operatorT(w2);
    const PerturbationResult rg = perturbSecondOrderGeneralized(
        cong.N, cong.operatorT(h0), cong.operatorT(w1), &w2Prim, refPrim,
        respPrim);
    CHECK_CLOSE(rg.e0, 0.0, 1e-12);
    CHECK_CLOSE(rg.e1, 0.0, 1e-12);
    CHECK_CLOSE(rg.e2Direct, 0.25, 1e-12);
    CHECK_CLOSE(rg.e2Iter, -1.5, 1e-12);
    CHECK_CLOSE(rg.e2, -1.25, 1e-12);
    CHECK(rg.responseDimension == 2 && rg.solveResidual < 1e-10);
    CHECK_CLOSE(rg.capturedNorm2, 5.0, 1e-10);
    // Generalized +/-h diagonalization agrees with the orthonormal one.
    auto energyCong = [&](double lam) {
      std::vector<double> wt = cong.operatorT(w1), w2t = cong.operatorT(w2);
      std::vector<double> h = cong.operatorT(h0);
      for (size_t k = 0; k < h.size(); ++k)
        h[k] += lam * wt[k] + lam * lam * w2t[k];
      return generalizedLowestEigenvalue(cong.N, h, 1e-10);
    };
    CHECK_CLOSE(energyCong(0.02), energy(0.02), 1e-11);
    // Toy 4 under a 2x2 congruence (combined source 0.5, gap 2).
    const Congruence cong2(2, {1.0, 0.3, -0.2, 1.1});
    const std::vector<double> h0i = {0.0, 0.0, 0.0, 2.0};
    const std::vector<double> w1i = {0.0, 0.5, 0.5, 0.0};
    const PerturbationResult rgi = perturbSecondOrderGeneralized(
        cong2.N, cong2.operatorT(h0i), cong2.operatorT(w1i), nullptr,
        cong2.vectorT({1.0, 0.0}), {cong2.vectorT({0.0, 1.0})});
    CHECK_CLOSE(rgi.e2Iter, -0.125, 1e-12);
    CHECK(!rgi.hasW2);
    std::printf("  congruence: E2 %.6f (full W2) / %.6f (interference)\n",
                rg.e2, rgi.e2Iter);

    // Invalid curvature: near-zero (degenerate) and negative (excited
    // reference) reduced response operators are rejected.
    threw = false;
    try {
      (void)perturbSecondOrder(diag3(0.0, 2.0, 0.0), 3, {1.0, 0.0, 0.0},
                               {{"W1", {0.0, 1.0, 0.0}}},
                               {0.0, 0.0, 1.0, 0.0, 0.0, 1.0}, 2, std::nullopt);
    } catch (const std::runtime_error &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, {0.0, 1.0, 0.0},
                               {{"W1", {1.0, 1.0, 1.0}}},
                               {1.0, 0.0, 0.0, 0.0, 0.0, 1.0}, 2, std::nullopt);
    } catch (const std::runtime_error &) {
      threw = true;
    }
    CHECK(threw);
    // Generalized entry rejects a reference that is not normalized in the
    // retained metric.
    threw = false;
    try {
      (void)perturbSecondOrderGeneralized(ident, h0, w1, &w2, {2.0, 0.0, 0.0},
                                          {{0.0, 1.0, 0.0}});
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    // Generalized entry rejects a response ket outside the retained overlap
    // range (a numerically null overlap direction).
    threw = false;
    try {
      const std::vector<double> nDeg = {1.0, 0.0, 0.0, 0.0,  1.0,
                                        0.0, 0.0, 0.0, 1e-20};
      (void)perturbSecondOrderGeneralized(nDeg, h0, w1, nullptr,
                                          {1.0, 0.0, 0.0}, {{0.0, 0.0, 1.0}});
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    // Malformed inputs.
    threw = false;
    try {
      (void)perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, {2.0, 0.0, 0.0},
                               {{"W1", {0.0, 1.0, 2.0}}}, {0.0, 1.0, 0.0}, 1,
                               std::nullopt);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0},
                               {{"W1", {0.0, 1.0}}}, {0.0, 1.0, 0.0}, 1,
                               std::nullopt);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    // retainedEigenSystem: ascending values and orthonormal vectors.
    const std::vector<double> sym = {2.0, 0.5, 0.0, 0.5, 2.0,
                                     0.3, 0.0, 0.3, 3.0};
    const RetainedEigenSystem es = retainedEigenSystem(sym, 3);
    CHECK(es.values[0] < es.values[1] && es.values[1] < es.values[2]);
    for (int a = 0; a < 3; ++a) {
      CHECK_CLOSE(normv(es.vectors[(size_t)a]), 1.0, 1e-12);
      const std::vector<double> mv = matVec(sym, 3, es.vectors[(size_t)a]);
      for (int i = 0; i < 3; ++i)
        CHECK_CLOSE(mv[(size_t)i],
                    es.values[(size_t)a] * es.vectors[(size_t)a][(size_t)i],
                    1e-12);
    }
    std::printf("  curvature and input validation ok\n");
  }

  return gausscode_test::finish("TestPerturbation");
}
