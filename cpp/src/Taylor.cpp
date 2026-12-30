// Numerical Taylor expansion (NTE) sampling engine: Cauchy-circle DFT
// projection with an M ladder and a radius scan (CG_FewBody
// [eq:taylor-projection]), following fdv2's script/nte/samples.py.
#include "gausscode/Taylor.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace gausscode {

namespace {

constexpr double kEps = 2.220446049250313e-16;
constexpr double kPi = 3.14159265358979323846264338327950288;

void validateSample(const std::vector<std::complex<double>> &values,
                    const char *what) {
  if (values.empty())
    throw std::runtime_error(std::string("taylor: empty ") + what);
  for (const std::complex<double> &z : values)
    if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
      throw std::runtime_error(std::string("taylor: non-finite ") + what);
}

} // namespace

double TaylorProjection::maxError() const {
  double m = 0.0;
  for (const auto &row : error)
    for (double e : row)
      m = std::max(m, e);
  return m;
}

TaylorProjection taylorProject(const TaylorSample &f, int order, double radius,
                               const std::vector<int> &ladder,
                               double tolerance) {
  if (!f)
    throw std::invalid_argument("taylorProject: missing sample function");
  if (order < 0)
    throw std::invalid_argument("taylorProject: order must be nonnegative");
  if (!(radius > 0.0) || !std::isfinite(radius))
    throw std::invalid_argument(
        "taylorProject: radius must be positive and finite");
  if (!(tolerance > 0.0 && tolerance < 1.0))
    throw std::invalid_argument("taylorProject: invalid tolerance");
  if (ladder.empty())
    throw std::invalid_argument("taylorProject: empty sample ladder");
  for (size_t rung = 0; rung < ladder.size(); ++rung) {
    if (ladder[rung] <= order)
      throw std::invalid_argument(
          "taylorProject: ladder sample count must exceed the order");
    if (rung > 0 && ladder[rung] <= ladder[rung - 1])
      throw std::invalid_argument("taylorProject: ladder must increase");
  }

  TaylorProjection out;
  out.order = order;
  out.radius = radius;
  std::vector<std::vector<std::complex<double>>> prev;
  bool havePrev = false;
  for (size_t rung = 0; rung < ladder.size(); ++rung) {
    const int m = ladder[rung];
    std::vector<std::vector<std::complex<double>>> vals((size_t)m);
    double maxY = 0.0;
    int components = 0;
    for (int j = 0; j < m; ++j) {
      const double theta = 2.0 * kPi * (double)j / (double)m;
      const std::complex<double> xj(radius * std::cos(theta),
                                    radius * std::sin(theta));
      vals[(size_t)j] = f(xj);
      validateSample(vals[(size_t)j], "sample");
      if (j == 0)
        components = (int)vals[(size_t)j].size();
      else if ((int)vals[(size_t)j].size() != components)
        throw std::runtime_error(
            "taylor: sample vector size changed between circle points");
      for (const std::complex<double> &z : vals[(size_t)j]) {
        maxY = std::max(maxY, std::abs(z));
      }
    }
    out.components = components;
    std::vector<std::vector<std::complex<double>>> coeffs(
        (size_t)order + 1,
        std::vector<std::complex<double>>((size_t)components,
                                          std::complex<double>(0.0, 0.0)));
    for (int j = 0; j < m; ++j) {
      const double theta = 2.0 * kPi * (double)j / (double)m;
      const std::complex<double> xj(radius * std::cos(theta),
                                    radius * std::sin(theta));
      const std::complex<double> inv = 1.0 / xj;
      std::complex<double> power(1.0, 0.0);
      for (int k = 0; k <= order; ++k) {
        for (int c = 0; c < components; ++c)
          coeffs[(size_t)k][(size_t)c] += vals[(size_t)j][(size_t)c] * power;
        power *= inv;
      }
    }
    for (int k = 0; k <= order; ++k)
      for (int c = 0; c < components; ++c)
        coeffs[(size_t)k][(size_t)c] /= (double)m;

    // Roundoff floor per coefficient: (sqrt(M) + k + 1) eps max|f| / r^k,
    // covering the statistical DFT roundoff over M samples and the k
    // multiplications in x^-k.
    std::vector<std::vector<double>> floorErr(
        (size_t)order + 1, std::vector<double>((size_t)components, 0.0));
    double rPower = 1.0;
    for (int k = 0; k <= order; ++k) {
      const double floor =
          kEps * maxY * (std::sqrt((double)m) + (double)k + 1.0) / rPower;
      for (int c = 0; c < components; ++c)
        floorErr[(size_t)k][(size_t)c] = floor;
      rPower *= radius;
    }

    double scale = 0.0;
    for (int k = 0; k <= order; ++k)
      for (int c = 0; c < components; ++c)
        scale = std::max(scale, std::abs(coeffs[(size_t)k][(size_t)c]));
    // A rung settles when every coefficient's rung difference is within the
    // tolerance on the global coefficient scale or that coefficient's own
    // roundoff floor (below the floor further rungs cannot improve it).
    const double tolScale = tolerance * std::max(scale, 1e-300);
    bool settled = havePrev;
    for (int k = 0; k <= order && settled; ++k)
      for (int c = 0; c < components && settled; ++c) {
        const double d =
            std::abs(coeffs[(size_t)k][(size_t)c] - prev[(size_t)k][(size_t)c]);
        if (d > std::max(tolScale, floorErr[(size_t)k][(size_t)c]))
          settled = false;
      }
    if (settled || rung + 1 == ladder.size()) {
      out.samples = m;
      out.settled = settled;
      out.coefficients = coeffs;
      out.error.assign((size_t)order + 1,
                       std::vector<double>((size_t)components, 0.0));
      for (int k = 0; k <= order; ++k)
        for (int c = 0; c < components; ++c) {
          const double lastDiff = havePrev
                                      ? std::abs(coeffs[(size_t)k][(size_t)c] -
                                                 prev[(size_t)k][(size_t)c])
                                      : 0.0;
          out.error[(size_t)k][(size_t)c] =
              std::max(lastDiff, floorErr[(size_t)k][(size_t)c]);
        }
      return out;
    }
    prev = std::move(coeffs);
    havePrev = true;
  }
  throw std::logic_error("taylorProject: unreachable ladder state");
}

double relativeMaxError(const TaylorProjection &projection) {
  double score = 0.0;
  for (int k = 0; k <= projection.order; ++k)
    for (int c = 0; c < projection.components; ++c) {
      const double scale = std::max(
          1.0, std::abs(projection.coefficients[(size_t)k][(size_t)c]));
      score = std::max(score, projection.error[(size_t)k][(size_t)c] / scale);
    }
  return score;
}

TaylorProjection taylorScan(const TaylorSample &f,
                            const TaylorScanOptions &options) {
  if (!f)
    throw std::invalid_argument("taylorScan: missing sample function");
  if (options.order < 0)
    throw std::invalid_argument("taylorScan: order must be nonnegative");
  if (options.radii.size() < 2)
    throw std::invalid_argument(
        "taylorScan: at least two radii are required for the cross-radius "
        "check");
  for (double r : options.radii)
    if (!(r > 0.0) || !std::isfinite(r))
      throw std::invalid_argument(
          "taylorScan: radii must be positive and finite");
  const std::vector<std::complex<double>> f0 =
      f(std::complex<double>(0.0, 0.0));
  validateSample(f0, "f(0)");
  const int components = (int)f0.size();
  double scale0 = 1.0;
  for (const std::complex<double> &z : f0)
    scale0 = std::max(scale0, std::abs(z));
  const double c0Tolerance = 10.0 * options.tolerance * scale0;
  const double crossTolerance = 10.0 * options.tolerance;

  // Try largest radii first; a settled circle must reproduce f(0) as c0 (a
  // circle enclosing a singularity gives Laurent coefficients instead).
  std::vector<double> radii = options.radii;
  std::sort(radii.begin(), radii.end(), std::greater<double>());
  bool havePending = false;
  TaylorProjection pending;
  std::string lastFailure;
  for (double r : radii) {
    TaylorProjection p;
    try {
      p = taylorProject(f, options.order, r, options.ladder,
                        options.tolerance);
    } catch (const std::runtime_error &error) {
      // A failed complex sample at this radius (for example an ambiguous
      // eigenvalue branch or a lost branch near a branch point) rejects the
      // circle, matching the f(0)/cross-radius rejection rule; smaller
      // radii can still supply a valid analytic circle. Deterministic
      // invalid_argument errors propagate immediately.
      lastFailure = error.what();
      continue;
    }
    if (!p.settled || p.components != components)
      continue;
    double c0Diff = 0.0;
    for (int c = 0; c < components; ++c)
      c0Diff = std::max(c0Diff,
                        std::abs(p.coefficients[0][(size_t)c] - f0[(size_t)c]));
    if (c0Diff > c0Tolerance)
      continue;
    for (int c = 0; c < components; ++c)
      p.error[0][(size_t)c] = std::max(p.error[0][(size_t)c], c0Diff);
    if (!havePending) {
      pending = std::move(p);
      havePending = true;
      continue;
    }
    // Compare the pending (larger) radius with this smaller radius on the
    // global coefficient scale, matching the per-rung ladder criterion.
    double diff = 0.0, scale = 1.0;
    for (int k = 0; k <= options.order; ++k)
      for (int c = 0; c < components; ++c) {
        const std::complex<double> a =
            pending.coefficients[(size_t)k][(size_t)c];
        const std::complex<double> b = p.coefficients[(size_t)k][(size_t)c];
        diff = std::max(diff, std::abs(a - b));
        scale = std::max({scale, std::abs(a), std::abs(b)});
      }
    if (diff <= crossTolerance * scale) {
      // Accept the larger radius; the cross-radius difference enters the
      // error bars.
      for (int k = 0; k <= options.order; ++k)
        for (int c = 0; c < components; ++c) {
          const double d = std::abs(pending.coefficients[(size_t)k][(size_t)c] -
                                    p.coefficients[(size_t)k][(size_t)c]);
          pending.error[(size_t)k][(size_t)c] =
              std::max(pending.error[(size_t)k][(size_t)c], d);
        }
      return pending;
    }
    // The larger radius disagreed: discard it and continue with the smaller.
    pending = std::move(p);
  }
  if (!havePending) {
    std::string message =
        "taylorScan: no radius settled inside the analyticity disk";
    if (!lastFailure.empty())
      message += " (" + lastFailure + ")";
    throw std::runtime_error(message);
  }
  {
    std::string message =
        "taylorScan: no pair of radii produced agreeing coefficients";
    if (!lastFailure.empty())
      message += " (" + lastFailure + ")";
    throw std::runtime_error(message);
  }
}

} // namespace gausscode
