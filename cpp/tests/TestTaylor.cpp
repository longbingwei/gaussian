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
#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
#include "gausscode/EftOperators.h"
#include "gausscode/ExplicitMomentum.h"
#include "gausscode/ExplicitTensor.h"
#include "gausscode/Momentum.h"
#endif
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

#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
Basis makeBasis(int A, const std::vector<std::vector<double>> &widths,
                const std::vector<double> &directions) {
  Basis b;
  b.particles = A;
  b.dim = A - 1;
  b.shapes = (int)widths.size();
  for (const auto &w : widths)
    b.widths.insert(b.widths.end(), w.begin(), w.end());
  b.directions = directions;
  return b;
}
#endif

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

#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
  // 3. Triton E1-path space: Taylor E1/E2, psi1, rho and proton insertions.
  {
    const double trap = 20.0, tol = 1e-8;
    const PhysConst pc;
    const EftRegulator reg{600.0, 2, 197.3269804};
    const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
    const NNTable ope =
        eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Tensor, 12);
    const NNTable opeCentral =
        eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Central, 12);
    EftContactCoefficients cc;
    cc.c2sdMevFm5 = 0.5;
    const NNTable contact = eftContactTable(grid, cc, reg);
    const Interaction spinLocal = defaultInteraction("spin-local");
    const std::vector<std::vector<double>> W3 = {{1.1, 0.4, 0.4, 0.9},
                                                 {0.7, -0.25, -0.25, 1.3}};
    const Basis tri0 = makeBasis(3, W3, {0, 0, 0, 0});
    const Basis tri2 = makeBasis(3, W3, {1.0, 0.0, 0.6, 0.8});
    const int twoS = 1, twoT = 1;
    const double R = spinLocal.rangeFm;
    std::vector<std::vector<double>> W3phys = W3;
    for (auto &w : W3phys)
      for (double &v : w)
        v /= (R * R);
    const Basis tri0Phys = makeBasis(3, W3phys, {0, 0, 0, 0});
    const Basis tri2Phys = makeBasis(3, W3phys, {1.0, 0.0, 0.6, 0.8});
    const ExplicitSectorStates refStates =
        explicitSectorStates(3, tri0, spinLocal, twoS, twoT, trap, tol, pc, 0);
    const ExplicitSectorStates ketStates =
        explicitSectorStates(3, tri2, spinLocal, 3, twoT, trap, tol, pc, 2);
    const std::uint64_t hTri0 = basisFingerprint(tri0Phys);
    const std::uint64_t hTri2 = basisFingerprint(tri2Phys);
    RetainedBlock refBlock;
    refBlock.label = "L=0";
    refBlock.map = refStates.map;
    refBlock.map.basisHash = hTri0;
    refBlock.h0 = refStates.h0;
    std::vector<RetainedBlock> blocks = {refBlock};
    const SpinIsospinSpace braSpace = spinIsospinSpace(3, twoS, twoT);
    const ExplicitTensorKernel kOpe =
        buildExplicitTensorKernel(3, tri0Phys, tri2Phys, ope,
                                  {{&ope.sd, 0, 2, 1, 1, 0, 1.0, &ope},
                                   {&ope.ds, 2, 0, 1, 1, 0, 1.0, &ope},
                                   {&ope.d3d1, 2, 2, 1, 1, 0, 1.0, &ope}});
    const ExplicitTensorKernel kSd = buildExplicitTensorKernel(
        3, tri0Phys, tri2Phys, contact,
        {{&contact.sd, 0, 2, 1, 1, 0, 1.0, &contact},
         {&contact.ds, 2, 0, 1, 1, 0, 1.0, &contact}});
    std::vector<SourceTerm> terms;
    const PrimitiveApply centralOp =
        explicitPairApply(3, tri0Phys, braSpace, opeCentral,
                          {{&opeCentral.s1s0, 0, 0, 1, 1.0, &opeCentral},
                           {&opeCentral.s3s1, 0, 1, 0, 1.0, &opeCentral}});
    terms.push_back(
        {"central", 0, 0, centralOp, "central|opeCentral|1", hTri0, hTri0});
    const int rowsL0 = braSpace.dim * tri0.shapes;
    for (int twoMSp = -3; twoMSp <= 3; twoMSp += 2) {
      const SpinIsospinSpace ketSpace =
          spinIsospinSpace(3, 3, twoT, twoMSp, twoT);
      const int colsL2 = ketSpace.dim * tri2.shapes;
      for (int c = 0; c < 5; ++c) {
        RetainedBlock blk;
        blk.label = "L=2";
        blk.map = ketStates.map;
        blk.map.basisHash = hTri2;
        blk.h0 = ketStates.h0;
        blocks.push_back(blk);
        const int b = (int)blocks.size() - 1;
        const PrimitiveApply aOpe = explicitTensorApply(
            kOpe, tri0Phys, braSpace, tri2Phys, ketSpace, c);
        const PrimitiveApply aSd =
            explicitTensorApply(kSd, tri0Phys, braSpace, tri2Phys, ketSpace, c);
        terms.push_back({"tensor_ope", b, 0,
                         transposedPrimitiveApply(aOpe, rowsL0, colsL2),
                         "tensor_ope|ope|1", hTri2, hTri0});
        terms.push_back({"tensor_sd", b, 0,
                         transposedPrimitiveApply(aSd, rowsL0, colsL2),
                         "tensor_sd|contact|1", hTri2, hTri0});
      }
    }
    const RetainedSpace space = directSumRetained(blocks);
    const int dim = space.dim;
    const std::vector<double> refVec = space.embed(0, refStates.vectors[0]);
    const SourceSet sources = buildSources(space, refVec, terms);
    const PerturbationOptions opts;
    const RetainedEigenSystem eig = retainedEigenSystem(space.h0, dim);
    std::vector<double> resp((size_t)dim * (dim - 1), 0.0);
    for (int k = 1; k < dim; ++k)
      for (int i = 0; i < dim; ++i)
        resp[(size_t)i * (dim - 1) + (size_t)(k - 1)] =
            eig.vectors[(size_t)k][(size_t)i];
    const PerturbationResult dense =
        perturbSecondOrder(space.h0, dim, refVec, sources.sources, resp,
                           dim - 1, std::nullopt, opts);
    // Retained rho (X/R) and proton insertions on block 0.
    const ExplicitSectorMatrices m0 =
        buildExplicitSectorMatrices(3, tri0, twoS, twoT, 0);
    const CanonicalResult rhoCan = canonicalize(m0.overlap, {m0.rho}, tol, 0.0);
    const CanonicalResult protCan =
        canonicalize(m0.overlap, {m0.proton}, tol, 0.0);
    const int rank0 = refStates.rank;
    CHECK(rhoCan.map.rank == rank0 && protCan.map.rank == rank0);
    const std::vector<double> zref = refStates.vectors[0];
    auto bilinear = [&](const std::vector<double> &opMat,
                        const std::vector<Complex> &v0,
                        const std::vector<Complex> &v1) {
      Complex s(0.0, 0.0);
      for (int a = 0; a < rank0; ++a)
        for (int b = 0; b < rank0; ++b)
          s += opMat[(size_t)a * rank0 + (size_t)b] * v0[(size_t)a] *
               v1[(size_t)b];
      return s;
    };
    auto sampler = [&](Complex x) {
      const RetainedSample rs = retainedModelSample(
          space.h0, dim, refVec, sources.sources, std::nullopt, x);
      Complex norm2(0.0, 0.0);
      for (int i = 0; i < dim; ++i)
        norm2 += rs.psi[(size_t)i] * rs.psi[(size_t)i];
      std::vector<Complex> psi0(rs.psi.begin(), rs.psi.begin() + rank0);
      const Complex rhoV = bilinear(rhoCan.operators[0], psi0, psi0) / norm2;
      const Complex protV = bilinear(protCan.operators[0], psi0, psi0) / norm2;
      std::vector<Complex> out;
      out.reserve((size_t)(3 + dim));
      out.push_back(rs.energy);
      out.push_back(rhoV);
      out.push_back(protV);
      out.insert(out.end(), rs.psi.begin(), rs.psi.end());
      return out;
    };
    TaylorScanOptions scan;
    scan.order = 2;
    scan.radii = {0.5, 0.25, 0.125};
    const TaylorProjection p = taylorScan(sampler, scan);
    CHECK(p.settled && p.components == 3 + dim);
    std::printf("  triton Taylor: radius %.4g, M %d, max error %.2e\n",
                p.radius, p.samples, p.maxError());
    CHECK(p.maxError() < 1e-6);
    CHECK_CLOSE(p.coefficients[0][0].real(), dense.e0, 1e-6);
    CHECK_CLOSE(p.coefficients[1][0].real(), dense.e1, 1e-6);
    CHECK_CLOSE(p.coefficients[2][0].real(), dense.e2Iter,
                1e-5 * std::fabs(dense.e2Iter));
    CHECK(std::abs(p.coefficients[0][0].imag()) < 1e-6);
    CHECK(std::abs(p.coefficients[1][0].imag()) < 1e-6);
    // psi1 coefficient against the solved first-order state.
    double maxPsiDiff = 0.0, maxImag = 0.0, maxPsi = 0.0;
    for (int i = 0; i < dim; ++i) {
      const Complex c1 = p.coefficients[1][(size_t)(3 + i)];
      maxPsiDiff = std::max(maxPsiDiff,
                            std::abs(c1 - Complex(dense.psi1[(size_t)i], 0.0)));
      maxImag = std::max(maxImag, std::abs(c1.imag()));
      maxPsi = std::max(maxPsi, std::fabs(dense.psi1[(size_t)i]));
    }
    std::printf("    psi1: max |Taylor - solved| %.2e (max |psi1| %.3f), "
                "max imag %.2e\n",
                maxPsiDiff, maxPsi, maxImag);
    CHECK(maxPsiDiff < 1e-6 * maxPsi);
    CHECK(maxImag < 1e-6 * maxPsi);
    // Observable coefficients against 2 Re <0|O|psi1>.
    std::vector<Complex> zc((size_t)rank0), psi1_0((size_t)rank0);
    for (int i = 0; i < rank0; ++i) {
      zc[(size_t)i] = Complex(zref[(size_t)i], 0.0);
      psi1_0[(size_t)i] = Complex(dense.psi1[(size_t)i], 0.0);
    }
    const double rho0v = bilinear(rhoCan.operators[0], zc, zc).real();
    const double prot0v = bilinear(protCan.operators[0], zc, zc).real();
    const double deltaRho =
        2.0 * bilinear(rhoCan.operators[0], zc, psi1_0).real();
    const double deltaProt =
        2.0 * bilinear(protCan.operators[0], zc, psi1_0).real();
    CHECK_CLOSE(p.coefficients[0][1].real(), rho0v,
                1e-6 * std::max(1.0, std::fabs(rho0v)));
    CHECK_CLOSE(p.coefficients[0][2].real(), prot0v,
                1e-6 * std::max(1.0, std::fabs(prot0v)));
    CHECK_CLOSE(p.coefficients[1][1].real(), deltaRho,
                1e-6 * std::max(1.0, std::fabs(deltaRho)));
    CHECK_CLOSE(p.coefficients[1][2].real(), deltaProt,
                1e-6 * std::max(1.0, std::fabs(deltaProt)));
    // First-order radii: delta r = delta <r^2> / (2 r0).
    const double rm0 = std::sqrt(R * R * rho0v / 3.0);
    const double rpp0 = std::sqrt(R * R * prot0v);
    const double deltaRm = (R * R / 3.0) * deltaRho / (2.0 * rm0);
    const double deltaRpp = R * R * deltaProt / (2.0 * rpp0);
    std::printf("    observables: rho %.6f (delta %.6f), proton %.6f (delta "
                "%.6f)\n",
                rho0v, deltaRho, prot0v, deltaProt);
    std::printf("    first-order radii: r_m %.6f -> %.6f fm, r_pp %.6f -> "
                "%.6f fm\n",
                rm0, deltaRm, rpp0, deltaRpp);
    CHECK(std::isfinite(deltaRm) && std::isfinite(deltaRpp));
    CHECK(std::fabs(deltaRm) > 1e-8 && std::fabs(deltaRpp) > 1e-8);
  }
#endif
  return gausscode_test::finish("TestTaylor");
}
