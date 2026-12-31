// R38 numerical Taylor expansion (NTE) engine gates: Cauchy-circle
// projection and radius scan on analytic functions, then E1/E2, psi1 and
// r^2 / proton observable coefficients on the toy and triton E1-path
// spaces against the perturbation solves ([eq:taylor-projection]).
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Blocks.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Perturbation.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Sector.h"
#include "gausscode/Taylor.h"

using namespace gausscode;

namespace {

using Complex = std::complex<double>;

std::vector<double> diag3(double a, double b, double c) {
  return {a, 0.0, 0.0, 0.0, b, 0.0, 0.0, 0.0, c};
}


} // namespace

int main() {
  // 1. Engine self-tests on analytic functions.
  {
    const Complex a(0.5, -0.3);
    auto f = [&](Complex x) {
      return std::vector<Complex>{std::exp(a * x), 1.0 / (1.0 - 0.5 * x)};
    };
    TaylorScanOptions opt;
    opt.order = 4;
    opt.radii = {0.25, 0.125};
    const TaylorProjection p = taylorScan(f, opt);
    CHECK(p.settled && p.components == 2 && p.order == 4);
    CHECK(p.radius == 0.25 || p.radius == 0.125);
    double fact = 1.0;
    for (int k = 0; k <= 4; ++k) {
      if (k > 0)
        fact *= k;
      const Complex wantExp = std::pow(a, k) / fact;
      const Complex wantRat = std::pow(0.5, k);
      const double scaleExp = 1.0 + std::abs(wantExp);
      CHECK(std::abs(p.coefficients[(size_t)k][0] - wantExp) <
            1e-10 * scaleExp);
      CHECK(std::abs(p.coefficients[(size_t)k][1] - wantRat) < 1e-10);
      CHECK(p.error[(size_t)k][0] < 1e-9 * scaleExp);
      CHECK(p.error[(size_t)k][1] < 1e-9);
    }
    // A circle enclosing the pole at x = 1 fails the f(0) check; the scan
    // falls through to the radii inside the analyticity disk.
    auto g = [](Complex x) { return std::vector<Complex>{1.0 / (1.0 - x)}; };
    TaylorScanOptions pole;
    pole.order = 3;
    pole.radii = {1.5, 0.4, 0.2};
    const TaylorProjection pg = taylorScan(g, pole);
    CHECK(pg.settled && pg.radius > 0.2 && pg.radius < 1.0);
    for (int k = 0; k <= 3; ++k)
      CHECK(std::abs(pg.coefficients[(size_t)k][0] - 1.0) < 1e-9);
    // Single-rung projection is not settled.
    const TaylorProjection one = taylorProject(f, 2, 0.25, {8}, 1e-10);
    CHECK(!one.settled && one.samples == 8);
    CHECK_CLOSE(one.coefficients[0][0].real(), 1.0, 1e-10);
    // Roundoff-floor settling: at small radius the higher-order coefficients
    // are limited by the floor (sqrt(M) + k + 1) eps max|f| / r^k, below
    // which further rungs cannot improve them; order 4 at r = 0.01 settles
    // at the floor (compiler-dependent rung, bars cover the true error).
    auto ex = [&](Complex x) { return std::vector<Complex>{std::exp(a * x)}; };
    const TaylorProjection floorCase =
        taylorProject(ex, 4, 0.01, {8, 16, 32, 64}, 1e-10);
    CHECK(floorCase.settled && floorCase.samples > 8 &&
          floorCase.samples <= 64);
    CHECK(floorCase.error[4][0] > 1e-8);
    double factF = 1.0;
    bool floorCovers = true;
    for (int k = 0; k <= 4; ++k) {
      if (k > 0)
        factF *= k;
      const Complex want = std::pow(a, k) / factF;
      if (std::abs(floorCase.coefficients[(size_t)k][0] - want) >
          floorCase.error[(size_t)k][0])
        floorCovers = false;
    }
    CHECK(floorCovers);
    std::printf("  floor: exp r=0.01 order 4 settled at M %d, max error "
                "%.2e\n",
                floorCase.samples, floorCase.maxError());
    // Validation and the no-settled-pair error.
    bool threw = false;
    try {
      (void)taylorProject(f, 4, 0.4, {4, 8}, 1e-10);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      TaylorScanOptions single;
      single.order = 2;
      single.radii = {0.25};
      (void)taylorScan(f, single);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      TaylorScanOptions bad;
      bad.order = 2;
      bad.radii = {1.5, 2.0}; // both enclose the pole
      (void)taylorScan(g, bad);
    } catch (const std::runtime_error &) {
      threw = true;
    }
    CHECK(threw);
    std::printf("  engine: exp and rational coefficients to 1e-10, pole "
                "radius scan picked r=%.3g\n",
                pg.radius);
  }

  // 2. Toy model: E, psi1 and an observable against perturbSecondOrder.
  {
    const std::vector<double> h0 = diag3(0.0, 2.0, 4.0);
    const std::vector<double> ref = {1.0, 0.0, 0.0};
    const PerturbationSource src{"W1", {0.0, 1.0, 2.0}};
    const PerturbationResult pt = perturbSecondOrder(
        h0, 3, ref, {src}, {0.0, 0.0, 1.0, 0.0, 0.0, 1.0}, 2, 0.25);
    // O has an off-diagonal (0,1) element so the first-order change of
    // the expectation value is nonzero: delta O = 2 <0|O|psi1> = -1.
    const std::vector<double> obs = {1.0, 1.0, 0.0, 1.0, 2.0,
                                     0.0, 0.0, 0.0, 3.0};
    auto sample = [&](Complex x) {
      const RetainedSample rs = retainedModelSample(h0, 3, ref, {src}, 0.25, x);
      Complex num(0.0, 0.0), den(0.0, 0.0);
      for (int a = 0; a < 3; ++a) {
        den += rs.psi[(size_t)a] * rs.psi[(size_t)a];
        for (int b = 0; b < 3; ++b)
          num += obs[(size_t)a * 3 + (size_t)b] * rs.psi[(size_t)a] *
                 rs.psi[(size_t)b];
      }
      std::vector<Complex> out;
      out.reserve(5);
      out.push_back(rs.energy);
      out.push_back(num / den);
      out.insert(out.end(), rs.psi.begin(), rs.psi.end());
      return out;
    };
    TaylorScanOptions scan;
    scan.order = 2;
    scan.radii = {0.25, 0.125};
    const TaylorProjection p = taylorScan(sample, scan);
    CHECK(p.settled && p.components == 5);
    CHECK_CLOSE(p.coefficients[0][0].real(), pt.e0, 1e-10);
    CHECK_CLOSE(p.coefficients[1][0].real(), pt.e1, 1e-10);
    CHECK_CLOSE(p.coefficients[2][0].real(), pt.e2, 1e-9);
    // psi1 in intermediate normalization.
    double maxPsiDiff = 0.0;
    for (int i = 0; i < 3; ++i) {
      const Complex c1 = p.coefficients[1][(size_t)(2 + i)];
      maxPsiDiff =
          std::max(maxPsiDiff, std::abs(c1 - Complex(pt.psi1[(size_t)i], 0)));
      CHECK(std::abs(c1.imag()) < 1e-9);
    }
    CHECK(maxPsiDiff < 1e-9);
    // Observable: O0 = 1, delta O = 2 <0|O|psi1> = -1.
    CHECK_CLOSE(p.coefficients[0][1].real(), 1.0, 1e-10);
    CHECK_CLOSE(p.coefficients[1][1].real(), -1.0, 1e-8);
    CHECK(std::abs(p.coefficients[1][1].imag()) < 1e-9);
    std::printf("  toy: E2 %.9f, psi1 diff %.1e, O0 %.6f, dO %.6f\n",
                p.coefficients[2][0].real(), maxPsiDiff,
                p.coefficients[0][1].real(), p.coefficients[1][1].real());
  }

  // 2b. Excited-state toy: selected root 1, full H0/W1/W2 matrices, psi1
  // and bilinear observable, plus the retained-model direct-W2 comparison.
  {
    const std::vector<double> h0 = diag3(0.0, 2.0, 5.0);
    const std::vector<double> ref = {0.0, 1.0, 0.0};
    const std::vector<double> w1 = {0.0, 0.6, 0.15, 0.6, 0.3,
                                    0.4, 0.15, 0.4, -0.2};
    const std::vector<double> w2 = diag3(0.5, 0.25, -0.3);
    const std::vector<double> obs = {1.0, 1.0, 0.0, 1.0, 2.0,
                                     0.5, 0.0, 0.5, 3.0};
    auto sampler = [&](Complex x) {
      const RetainedSample rs =
          retainedHamiltonianSample(h0, 3, w1, w2, ref, x);
      Complex num(0.0, 0.0), den(0.0, 0.0);
      for (int a = 0; a < 3; ++a) {
        den += rs.psi[(size_t)a] * rs.psi[(size_t)a];
        for (int b = 0; b < 3; ++b)
          num += obs[(size_t)a * 3 + (size_t)b] * rs.psi[(size_t)a] *
                 rs.psi[(size_t)b];
      }
      std::vector<Complex> out;
      out.reserve(5);
      out.push_back(rs.energy);
      out.push_back(num / den);
      out.insert(out.end(), rs.psi.begin(), rs.psi.end());
      return out;
    };
    TaylorScanOptions scan;
    scan.order = 2;
    scan.radii = {0.25, 0.125};
    const TaylorProjection p = taylorScan(sampler, scan);
    CHECK(p.settled && p.components == 5);
    const double wantE1 = 0.3;
    const double wantE2 =
        0.25 + 0.6 * 0.6 / (2.0 - 0.0) + 0.4 * 0.4 / (2.0 - 5.0);
    CHECK_CLOSE(p.coefficients[0][0].real(), 2.0, 1e-9);
    CHECK_CLOSE(p.coefficients[1][0].real(), wantE1, 1e-9);
    CHECK_CLOSE(p.coefficients[2][0].real(), wantE2, 1e-8);
    for (int k = 0; k <= 2; ++k)
      CHECK(std::abs(p.coefficients[(size_t)k][0].imag()) <
            1e-8 *
                std::max(1.0, std::abs(p.coefficients[(size_t)k][0].real())));
    const std::vector<double> wantPsi1 = {0.3, 0.0, -0.4 / 3.0};
    double maxPsiDiff = 0.0, maxImag = 0.0;
    for (int i = 0; i < 3; ++i) {
      const Complex c1 = p.coefficients[1][(size_t)(2 + i)];
      maxPsiDiff = std::max(maxPsiDiff,
                            std::abs(c1 - Complex(wantPsi1[(size_t)i], 0.0)));
      maxImag = std::max(maxImag, std::abs(c1.imag()));
    }
    CHECK(maxPsiDiff < 1e-8);
    CHECK(maxImag < 1e-8);
    const double wantO0 = 2.0;
    const double wantDO = 2.0 * (1.0 * 0.3 + 0.5 * (-0.4 / 3.0));
    CHECK_CLOSE(p.coefficients[0][1].real(), wantO0, 1e-9);
    CHECK_CLOSE(p.coefficients[1][1].real(), wantDO, 1e-8);
    CHECK(std::abs(p.coefficients[1][1].imag()) < 1e-8);

    // The model sampler keeps W1|ref> and the direct W2 expectation only;
    // it must agree with the full-matrix sampler through second order.
    std::vector<double> v(3, 0.0);
    for (int i = 0; i < 3; ++i)
      v[(size_t)i] = w1[(size_t)i * 3 + 1];
    const PerturbationSource src{"W1", v};
    auto modelSampler = [&](Complex x) {
      const RetainedSample rs =
          retainedModelSample(h0, 3, ref, {src}, 0.25, x);
      Complex num(0.0, 0.0), den(0.0, 0.0);
      for (int a = 0; a < 3; ++a) {
        den += rs.psi[(size_t)a] * rs.psi[(size_t)a];
        for (int b = 0; b < 3; ++b)
          num += obs[(size_t)a * 3 + (size_t)b] * rs.psi[(size_t)a] *
                 rs.psi[(size_t)b];
      }
      std::vector<Complex> out;
      out.reserve(5);
      out.push_back(rs.energy);
      out.push_back(num / den);
      out.insert(out.end(), rs.psi.begin(), rs.psi.end());
      return out;
    };
    const TaylorProjection pm = taylorScan(modelSampler, scan);
    CHECK(pm.settled && pm.components == 5);
    // The model keeps only the reference column/coupling through second
    // order; E0/E1/E2 and the first-order observable/psi coefficients agree
    // (psi2 and second-order observables depend on the dropped blocks).
    for (int k = 0; k <= 2; ++k)
      CHECK(std::abs(p.coefficients[(size_t)k][0] -
                     pm.coefficients[(size_t)k][0]) < 1e-8);
    for (int k = 0; k <= 1; ++k)
      for (int c = 1; c < 5; ++c)
        CHECK(std::abs(p.coefficients[(size_t)k][(size_t)c] -
                       pm.coefficients[(size_t)k][(size_t)c]) < 1e-8);
    std::printf("  excited toy: E1 %.9f, E2 %.9f, psi1 diff %.1e, dO %.6f\n",
                p.coefficients[1][0].real(), p.coefficients[2][0].real(),
                maxPsiDiff, p.coefficients[1][1].real());
  }

  // 2c. Excited 2-level branch/radius check: branch points at |x| = 1;
  // inner circles recover E2 = 1/2 and psi1 = (1/2, 0), outer circles fail.
  {
    const std::vector<double> h0 = {0.0, 0.0, 0.0, 2.0};
    const std::vector<double> ref = {0.0, 1.0};
    const std::vector<double> w1 = {0.0, 1.0, 1.0, 0.0};
    const std::vector<double> w2 = {0.0, 0.0, 0.0, 0.0};
    auto sampler = [&](Complex x) {
      const RetainedSample rs =
          retainedHamiltonianSample(h0, 2, w1, w2, ref, x);
      std::vector<Complex> out;
      out.push_back(rs.energy);
      out.insert(out.end(), rs.psi.begin(), rs.psi.end());
      return out;
    };
    TaylorScanOptions inner;
    inner.order = 2;
    inner.radii = {0.4, 0.2};
    const TaylorProjection p = taylorScan(sampler, inner);
    CHECK(p.settled && p.components == 3);
    CHECK_CLOSE(p.coefficients[1][0].real(), 0.0, 1e-9);
    CHECK_CLOSE(p.coefficients[2][0].real(), 0.5, 1e-8);
    CHECK_CLOSE(p.coefficients[1][1].real(), 0.5, 1e-8);
    CHECK_CLOSE(p.coefficients[1][2].real(), 0.0, 1e-8);
    TaylorScanOptions outer;
    outer.order = 2;
    outer.radii = {1.5, 1.2};
    bool threw = false;
    try {
      (void)taylorScan(sampler, outer);
    } catch (const std::runtime_error &) {
      threw = true;
    }
    CHECK(threw);
    std::printf("  excited branch: inner r=%.3g E2 %.9f psi1 %.6f; "
                "outer circles rejected\n",
                p.radius, p.coefficients[2][0].real(),
                p.coefficients[1][1].real());
  }

  // 2d. Degenerate excited subspace: continuation from |1> is ambiguous.
  {
    const std::vector<double> h0 = diag3(0.0, 2.0, 2.0);
    const std::vector<double> ref = {0.0, 1.0, 0.0};
    const std::vector<double> w1 = {0.0, 0.0, 0.0, 0.0, 0.0,
                                    1.0, 0.0, 1.0, 0.0};
    const std::vector<double> w2(9, 0.0);
    bool directThrew = false, ambiguous = false;
    try {
      (void)retainedHamiltonianSample(h0, 3, w1, w2, ref,
                                      Complex(0.1, 0.05));
    } catch (const std::runtime_error &error) {
      directThrew = true;
      ambiguous =
          std::string(error.what()).find("ambiguous") != std::string::npos;
    }
    CHECK(directThrew && ambiguous);
    auto sampler = [&](Complex x) {
      const RetainedSample rs =
          retainedHamiltonianSample(h0, 3, w1, w2, ref, x);
      std::vector<Complex> out;
      out.push_back(rs.energy);
      out.insert(out.end(), rs.psi.begin(), rs.psi.end());
      return out;
    };
    TaylorScanOptions scan;
    scan.order = 2;
    scan.radii = {0.1, 0.05};
    bool scanThrew = false, scanAmbiguous = false;
    try {
      (void)taylorScan(sampler, scan);
    } catch (const std::runtime_error &error) {
      scanThrew = true;
      scanAmbiguous =
          std::string(error.what()).find("ambiguous") != std::string::npos;
    }
    CHECK(scanThrew && scanAmbiguous);
    std::printf("  degenerate toy: explicit branch-ambiguity diagnostic\n");
  }

  // 2e. Continuation seed follows one analytic sheet through a
  // reference-overlap tie, and deterministic invalid_argument errors are
  // not swallowed by the radius scan.
  {
    const std::vector<double> h0 = {0.0, 0.0, 0.0, 2.0};
    const std::vector<double> ref = {0.0, 1.0};
    const std::vector<double> w1 = {0.0, 1.0, 1.0, 0.0};
    const std::vector<double> w2 = {0.0, 0.0, 0.0, 0.0};
    bool freshThrew = false, freshAmbiguous = false;
    try {
      (void)retainedHamiltonianSample(h0, 2, w1, w2, ref,
                                      Complex(0.0, 1.5));
    } catch (const std::runtime_error &error) {
      freshThrew = true;
      freshAmbiguous =
          std::string(error.what()).find("ambiguous") != std::string::npos;
    }
    CHECK(freshThrew && freshAmbiguous);
    const RetainedSample seed =
        retainedHamiltonianSample(h0, 2, w1, w2, ref, Complex(1.5, 0.0));
    const RetainedSample continued = retainedHamiltonianSample(
        h0, 2, w1, w2, ref, Complex(0.0, 1.5), PerturbationOptions{},
        &seed.psi);
    CHECK_CLOSE(continued.energy.real(), 1.0, 1e-9);
    CHECK_CLOSE(continued.energy.imag(), std::sqrt(1.25), 1e-9);

    bool invalidThrew = false;
    auto badSampler = [](Complex x) {
      if (std::abs(x) > 0.0)
        throw std::invalid_argument("invalid sample");
      return std::vector<Complex>{1.0};
    };
    TaylorScanOptions scan;
    scan.order = 1;
    scan.radii = {0.25, 0.125};
    try {
      (void)taylorScan(badSampler, scan);
    } catch (const std::invalid_argument &) {
      invalidThrew = true;
    }
    CHECK(invalidThrew);
    std::printf("  continuation: branch tie resolved; invalid_argument "
                "propagates\n");
  }

  return gausscode_test::finish("TestTaylor");
}
