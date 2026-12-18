#ifndef GAUSSCODE_TAYLOR_H
#define GAUSSCODE_TAYLOR_H

#include <complex>
#include <functional>
#include <vector>

namespace gausscode {

// Numerical Taylor expansion (NTE) sampling engine, ported from fdv2's
// script/nte/samples.py and applied to the perturbation model in
// Perturbation.h (CG_FewBody [eq:taylor-projection]).
//
// For an analytic function f (scalar or vector valued), sample on the
// complex circle x_j = r exp(2 pi i j / M) and project with the DFT
//   c_k = (1/M) sum_{j=0}^{M-1} f(x_j) / x_j^k,   k = 0..order,
// which is exact for polynomials of degree < M and spectrally accurate for
// analytic f inside the circle's analyticity disk (aliasing dominated by
// |c_M| r^M). The sample count M is laddered until two successive
// projections agree: every coefficient's rung difference is within
// tolerance * max|c| or that coefficient's roundoff floor
// (sqrt(M) + k + 1) eps max|f| / r^k. The estimate for each coefficient is
// the larger of the last difference and the roundoff floor.
using TaylorSample =
    std::function<std::vector<std::complex<double>>(std::complex<double>)>;

struct TaylorProjection {
  int order{0};
  int components{0};
  double radius{0.0};
  int samples{0};      // M of the accepted rung
  bool settled{false}; // two successive rungs met the tolerance
  // coefficients[k][c] is the x^k coefficient of component c;
  // error[k][c] is its estimated absolute error.
  std::vector<std::vector<std::complex<double>>> coefficients;
  std::vector<std::vector<double>> error;

  double maxError() const;
};

// Projection at one fixed radius. ladder must strictly increase and every
// sample count must exceed order. Returns the first rung whose projection
// agrees with the previous rung within tolerance * max|c| on the global
// coefficient scale or within each coefficient's own roundoff floor; at the
// last rung the result is returned with settled = false. The first rung
// always samples; with a single-rung ladder the error is the roundoff floor
// only.
TaylorProjection taylorProject(const TaylorSample &f, int order, double radius,
                               const std::vector<int> &ladder = {8, 16, 32, 64},
                               double tolerance = 1e-10);

// Relative maximum error max_{k,c} error[k][c] / max(1, |c_kc|).
double relativeMaxError(const TaylorProjection &projection);

// Radius scan around the M ladder. Every radius is projected and must
// (a) settle and (b) reproduce f(0) as its constant coefficient; the
// surviving projections are compared pairwise from the largest radius
// downward, and the largest radius whose coefficients agree with the next
// smaller radius within the cross-radius tolerance is returned with the
// combined error bars. A circle that encloses a singularity (outside the
// analyticity disk) usually fails the f(0) test or disagrees with the inner
// radius. These checks are necessary, not sufficient: a circle enclosing
// poles whose residues in f/z cancel passes both with wrong higher
// coefficients (1 + 2z/(1 - z^2) at radii > 1 returns c = (1, 0, 0, ...)
// with error bars at roundoff). Energy branches of a matrix family are
// algebraic (branch points only) and their contamination depends on the
// radius, and the physics gates cross-validate against the direct solve.
// Throws std::runtime_error when no pair of radii agrees.
struct TaylorScanOptions {
  int order{2};
  std::vector<double> radii{0.5, 0.25, 0.125, 0.0625};
  std::vector<int> ladder{8, 16, 32, 64};
  double tolerance{1e-10};
};

TaylorProjection
taylorScan(const TaylorSample &f,
           const TaylorScanOptions &options = TaylorScanOptions{});

} // namespace gausscode

#endif
