#ifndef GAUSSCODE_INTERACTION_H
#define GAUSSCODE_INTERACTION_H

#include <memory>
#include <string>
#include <vector>

#include "Momentum.h"

namespace gausscode {

// Many-body Gaussian separable projector term (plan sec. 5 P3,
// CG_FewBody [eq:multi-sep-force]): bodyRank b in 2..4, kappa = Lambda^2
// in fm^-2 and strength g in MeV; order is a perturbative-order label
// carried for provenance (body rank and EFT order are independent).
struct ForceTerm {
  int bodyRank{2};
  double kappa{0.0};
  double strengthMev{0.0};
  int order{1};
};

// Pair force of CG_FewBody [eq:separable-force] / [eq:local-force], with
// the optional many-body projector terms added to the potential (SU(4)
// path only).
struct Interaction {
  std::string kind{"separable"};
  double rangeFm{1.77479439};
  double strengthMev{-16.95832788};
  double spinMev{0.0};
  std::vector<ForceTerm> terms;
  // Optional momentum-space NN partial-wave table (P4a): a file path
  // (loaded by the solver) or an in-memory table attached directly. Only
  // the pair S-wave (l = 0) channel blocks enter an L=0 solve; D-wave
  // mixing is deferred to P4b.
  std::string nnTable;
  std::shared_ptr<const NNTable> nn;
};

// Default parameters of the three built-in kinds (model.DEFAULT_FORCES).
Interaction defaultInteraction(const std::string &kind);

// Resolve optional overrides; validates as model.Interaction.
Interaction makeInteraction(const std::string &kind, double rangeFm,
                            double strengthMev, double spinMev, bool hasRange,
                            bool hasStrength, bool hasSpin);

// Validate a many-body projector term (throws std::invalid_argument).
void validateForceTerm(const ForceTerm &term);

bool isSeparable(const Interaction &force);

} // namespace gausscode

#endif
