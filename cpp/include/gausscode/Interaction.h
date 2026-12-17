#ifndef GAUSSCODE_INTERACTION_H
#define GAUSSCODE_INTERACTION_H

#include <string>

namespace gausscode {

// Pair force of CG_FewBody [eq:separable-force] / [eq:local-force].
struct Interaction {
  std::string kind{"separable"};
  double rangeFm{1.77479439};
  double strengthMev{-16.95832788};
  double spinMev{0.0};
};

// Default parameters of the three built-in kinds (model.DEFAULT_FORCES).
Interaction defaultInteraction(const std::string &kind);

// Resolve optional overrides; validates as model.Interaction.
Interaction makeInteraction(const std::string &kind, double rangeFm,
                            double strengthMev, double spinMev, bool hasRange,
                            bool hasStrength, bool hasSpin);

bool isSeparable(const Interaction &force);

} // namespace gausscode

#endif
