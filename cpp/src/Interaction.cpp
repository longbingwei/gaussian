// Pair-force construction and validation. Defaults mirror the legacy
// model.DEFAULT_FORCES; units are fm (range) and MeV (strengths).
#include "gausscode/Interaction.h"

#include <cmath>
#include <stdexcept>

namespace gausscode {

// Built-in parameter sets tuned for A=3,4; the deuteron values are not
// physical (calibration overrides range/strength explicitly).
Interaction defaultInteraction(const std::string &kind) {
  Interaction f;
  f.kind = kind;
  if (kind == "separable") {
    f.rangeFm = 1.77479439;
    f.strengthMev = -16.95832788;
    f.spinMev = 0.0;
  } else if (kind == "local") {
    f.rangeFm = 2.06472;
    f.strengthMev = -33.801424;
    f.spinMev = 0.0;
  } else if (kind == "spin-local") {
    f.rangeFm = 2.06472;
    f.strengthMev = -38.814608;
    f.spinMev = -5.013184;
  } else {
    throw std::invalid_argument("Unknown force: " + kind);
  }
  return f;
}

// Start from the built-in kind, apply only the parameters that were explicitly
// supplied (has* flags), then validate finiteness, positivity and kind rules.
Interaction makeInteraction(const std::string &kind, double rangeFm,
                            double strengthMev, double spinMev, bool hasRange,
                            bool hasStrength, bool hasSpin) {
  Interaction f = defaultInteraction(kind);
  if (hasRange)
    f.rangeFm = rangeFm;
  if (hasStrength)
    f.strengthMev = strengthMev;
  if (hasSpin)
    f.spinMev = spinMev;
  for (double v : {f.rangeFm, f.strengthMev, f.spinMev})
    if (!std::isfinite(v))
      throw std::invalid_argument("force parameters must be finite");
  if (f.rangeFm <= 0)
    throw std::invalid_argument("The range must be positive");
  if (f.kind != "spin-local" && f.spinMev != 0.0)
    throw std::invalid_argument(
        "A spin strength requires the spin-local force");
  if (f.separablePair)
    validateSeparablePairForce(*f.separablePair);
  return f;
}

// Many-body Gaussian separable projector term (plan sec. 5 P3): rank b=2..4,
// positive projector kappa=Lambda^2 in fm^-2 and finite strength.
void validateForceTerm(const ForceTerm &term) {
  if (term.bodyRank < 2 || term.bodyRank > 4)
    throw std::invalid_argument("a many-body term has body rank 2..4");
  if (!std::isfinite(term.kappa) || term.kappa <= 0.0)
    throw std::invalid_argument("the projector kappa must be positive");
  if (!std::isfinite(term.strengthMev))
    throw std::invalid_argument("force parameters must be finite");
}

void validateSeparablePairForce(const SeparablePairForce &separable) {
  for (double v : {separable.singletMev, separable.singletRangeFm,
                   separable.tripletMev, separable.tripletRangeFm})
    if (!std::isfinite(v))
      throw std::invalid_argument(
          "separable pair force parameters must be finite");
  if (separable.singletMev != 0.0 && !(separable.singletRangeFm > 0.0))
    throw std::invalid_argument("separable pair force: invalid singlet range");
  if (separable.tripletMev != 0.0 && !(separable.tripletRangeFm > 0.0))
    throw std::invalid_argument("separable pair force: invalid triplet range");
}

void validateDerivativePairForce(const DerivativePairForce &derivative) {
  for (double v : {derivative.singletC2MevFm2, derivative.tripletC2MevFm2,
                   derivative.rangeFm})
    if (!std::isfinite(v))
      throw std::invalid_argument(
          "derivative pair force parameters must be finite");
  if (!(derivative.rangeFm > 0.0))
    throw std::invalid_argument("derivative pair force: range must be > 0");
}

// The kernel treats the separable rank-one SU(4) projector differently from
// the local multiplicative Gaussian.
bool isSeparable(const Interaction &force) { return force.kind == "separable"; }

} // namespace gausscode
