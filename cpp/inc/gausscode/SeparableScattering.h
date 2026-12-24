#ifndef GAUSSCODE_SEPARABLE_SCATTERING_H
#define GAUSSCODE_SEPARABLE_SCATTERING_H

#include <optional>
#include <string>

#include "PhysConst.h"

namespace gausscode {

// Low-energy S-wave observables of the normalized Gaussian separable pair
// projector ([eq:sep-pair-projector]) with strength g (MeV) and range R (fm).
// Physics [eq:sep-pair-a]: a = sqrt(pi/2) R^3 g / (K + g R^2);
// Physics [eq:sep-pair-re]: r_e = sqrt(2/pi) (R - K/(g R));
// with K = hbar^2/m_N = (hbarC)^2/mN (MeV fm^2) and the convention
// k cot(delta_0) = -1/a + r_e k^2 / 2 + O(k^4).
double separableK(const PhysConst &pc);
double separableScatteringLength(double strengthMev, double rangeFm, double K);
double separableEffectiveRange(double strengthMev, double rangeFm, double K);

// Inverse of the two formulas. Exactly two of {aFm, reFm, rangeFm} must be
// given. The free-range (a, r_e) case has two branches when
// q = 2 a / (pi r_e) > 1; the attractive branch (g < 0) is the default and
// repulsiveBranch selects g > 0. Throws std::invalid_argument when no
// Gaussian separable pair reproduces the targets.
struct SeparableScatteringTarget {
  std::optional<double> aFm;
  std::optional<double> reFm;
  std::optional<double> rangeFm;
  bool repulsiveBranch{false};
};

struct SeparablePairSolution {
  double strengthMev{0.0};
  double rangeFm{0.0};
};

SeparablePairSolution
resolveSeparableTargets(const SeparableScatteringTarget &target, double K,
                        const std::string &what = "separable pair");

} // namespace gausscode

#endif
