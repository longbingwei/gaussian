// Low-energy S-wave scattering observables and the inverse resolution of
// strength/range targets for the normalized Gaussian separable pair
// projector. Physics [eq:sep-pair-a], Physics [eq:sep-pair-re] (validated
// for the operator convention by the one-off Wolfram checks under
// scripts/oneoff and TestSeparableScattering).
#include "gausscode/SeparableScattering.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace gausscode {
namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;
const double kCA = std::sqrt(kPi / 2.0); // sqrt(pi/2)
const double kCE = std::sqrt(2.0 / kPi); // sqrt(2/pi)

bool closeEnough(double got, double want) {
  return std::isfinite(got) &&
         std::fabs(got - want) <= 1e-9 * std::max(1.0, std::fabs(want));
}

void checkForwardInputs(double strengthMev, double rangeFm, double K,
                        const std::string &what) {
  if (!std::isfinite(strengthMev) || !std::isfinite(rangeFm) ||
      !(rangeFm > 0.0) || !std::isfinite(K) || !(K > 0.0))
    throw std::invalid_argument(
        what + ": strength/range/K must be finite, range and K positive");
}

std::string num(double value) {
  std::ostringstream out;
  out.precision(12);
  out << value;
  return out.str();
}

} // namespace

double separableK(const PhysConst &pc) {
  return pc.hbarC * pc.hbarC / pc.massN;
}

double separableScatteringLength(double strengthMev, double rangeFm, double K) {
  checkForwardInputs(strengthMev, rangeFm, K, "separableScatteringLength");
  const double x = strengthMev * rangeFm * rangeFm / K;
  const double numerator = kCA * rangeFm * x;
  const double denominator = 1.0 + x;
  if (denominator == 0.0)
    return std::copysign(std::numeric_limits<double>::infinity(), numerator);
  return numerator / denominator;
}

double separableEffectiveRange(double strengthMev, double rangeFm, double K) {
  checkForwardInputs(strengthMev, rangeFm, K, "separableEffectiveRange");
  const double x = strengthMev * rangeFm * rangeFm / K;
  if (x == 0.0)
    return std::numeric_limits<double>::infinity();
  return kCE * rangeFm * (x - 1.0) / x;
}

SeparablePairSolution
resolveSeparableTargets(const SeparableScatteringTarget &target, double K,
                        const std::string &what) {
  if (!std::isfinite(K) || !(K > 0.0))
    throw std::invalid_argument(what + ": K must be finite and positive");
  const int count =
      (target.aFm ? 1 : 0) + (target.reFm ? 1 : 0) + (target.rangeFm ? 1 : 0);
  if (count != 2)
    throw std::invalid_argument(
        what + ": needs exactly two of a_fm, re_fm, range_fm (got " +
        std::to_string(count) + ")");
  if (target.aFm && !std::isfinite(*target.aFm))
    throw std::invalid_argument(what + ": a_fm must be finite");
  if (target.reFm && !std::isfinite(*target.reFm))
    throw std::invalid_argument(what + ": re_fm must be finite");
  if (target.rangeFm &&
      (!std::isfinite(*target.rangeFm) || !(*target.rangeFm > 0.0)))
    throw std::invalid_argument(what + ": range_fm must be finite and > 0");
  if (target.aFm && *target.aFm == 0.0)
    throw std::invalid_argument(
        what + ": a_fm = 0 gives a free pair (g = 0, r_e undefined); "
               "specify strengths directly");

  auto finish = [&](double g, double R) {
    if (!std::isfinite(g) || !std::isfinite(R) || !(R > 0.0))
      throw std::invalid_argument(
          what + ": no finite separable Gaussian pair for the targets");
    if (target.aFm) {
      const double got = separableScatteringLength(g, R, K);
      if (!closeEnough(got, *target.aFm))
        throw std::invalid_argument(what + ": target a_fm=" + num(*target.aFm) +
                                    " is not reproduced (got " + num(got) +
                                    ")");
    }
    if (target.reFm) {
      const double got = separableEffectiveRange(g, R, K);
      if (!closeEnough(got, *target.reFm))
        throw std::invalid_argument(
            what + ": target re_fm=" + num(*target.reFm) +
            " is not reproduced (got " + num(got) + ")");
    }
    return SeparablePairSolution{g, R};
  };

  if (target.rangeFm && target.aFm) {
    // R fixed, target a: x = a/(c_a R - a).
    const double R = *target.rangeFm;
    const double a = *target.aFm;
    const double denominator = kCA * R - a;
    if (std::fabs(denominator) <= 1e-14 * std::max(1.0, kCA * R))
      throw std::invalid_argument(
          what + ": a_fm = sqrt(pi/2) R has no finite strength");
    const double x = a / denominator;
    const double g = x * K / (R * R);
    return finish(g, R);
  }
  if (target.rangeFm && target.reFm) {
    // R fixed, target r_e: x = 1/(1 - r_e/(c_e R)).
    const double R = *target.rangeFm;
    const double re = *target.reFm;
    const double y = re / (kCE * R);
    const double denominator = 1.0 - y;
    if (std::fabs(denominator) <= 1e-14)
      throw std::invalid_argument(
          what + ": re_fm = sqrt(2/pi) R has no finite strength");
    const double x = 1.0 / denominator;
    const double g = x * K / (R * R);
    return finish(g, R);
  }

  // Free R from (a, r_e).
  const double a = *target.aFm;
  const double re = *target.reFm;
  if (re == 0.0) {
    // r_e = 0 implies x = 1 (g > 0), a = c_a R/2: a repulsive-branch
    // solution only, so the default attractive branch rejects it.
    if (a > 0.0) {
      if (!target.repulsiveBranch)
        throw std::invalid_argument(
            what + ": targets have only a repulsive-branch solution "
                   "(g > 0)");
      const double R = 2.0 * a / kCA;
      const double g = K / (R * R);
      return finish(g, R);
    }
    throw std::invalid_argument(
        what + ": no separable Gaussian pair reproduces a_fm=" + num(a) +
        ", re_fm=0");
  }
  const double q = 2.0 * a / (kPi * re);
  if (!std::isfinite(q))
    throw std::invalid_argument(what +
                                ": targets give a non-finite branch parameter");
  if (!(q > 1.0 || q < 0.0))
    throw std::invalid_argument(
        what + ": no separable Gaussian pair reproduces a_fm=" + num(a) +
        ", re_fm=" + num(re) + " (requires 2 a/(pi r_e) > 1 or < 0; got " +
        num(q) + ")");
  const double x2 = q / (q - 1.0);
  if (!std::isfinite(x2) || !(x2 > 0.0))
    throw std::invalid_argument(
        what + ": targets have no finite separable Gaussian solution");
  const double root = std::sqrt(x2);

  auto attempt = [&](bool repulsive) {
    const double x = repulsive ? root : -root;
    const double R = a * (1.0 + x) / (kCA * x);
    const double g = x * K / (R * R);
    return finish(g, R);
  };
  if (!target.repulsiveBranch) {
    try {
      return attempt(false);
    } catch (const std::invalid_argument &) {
      try {
        (void)attempt(true);
      } catch (const std::invalid_argument &) {
        throw std::invalid_argument(
            what + ": no separable Gaussian pair reproduces a_fm=" + num(a) +
            ", re_fm=" + num(re));
      }
      throw std::invalid_argument(
          what + ": targets have only a repulsive-branch solution (g > 0)");
    }
  }
  try {
    return attempt(true);
  } catch (const std::invalid_argument &) {
    throw std::invalid_argument(
        what +
        ": no repulsive-branch separable Gaussian pair reproduces "
        "a_fm=" +
        num(a) + ", re_fm=" + num(re));
  }
}

} // namespace gausscode
