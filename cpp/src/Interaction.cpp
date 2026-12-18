#include "gausscode/Interaction.h"

#include <cmath>
#include <stdexcept>

namespace gausscode {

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
  return f;
}

void validateForceTerm(const ForceTerm &term) {
  if (term.bodyRank < 2 || term.bodyRank > 4)
    throw std::invalid_argument("a many-body term has body rank 2..4");
  if (!std::isfinite(term.kappa) || term.kappa <= 0.0)
    throw std::invalid_argument("the projector kappa must be positive");
  if (!std::isfinite(term.strengthMev))
    throw std::invalid_argument("force parameters must be finite");
  if (term.order < 1)
    throw std::invalid_argument("the perturbative order must be positive");
}

bool isSeparable(const Interaction &force) { return force.kind == "separable"; }

} // namespace gausscode
