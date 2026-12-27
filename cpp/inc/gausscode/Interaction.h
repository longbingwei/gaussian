#ifndef GAUSSCODE_INTERACTION_H
#define GAUSSCODE_INTERACTION_H

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "Momentum.h"

namespace gausscode {

// Many-body Gaussian separable projector term (plan sec. 5 P3):
// bodyRank b in 2..4, kappa = Lambda^2 in fm^-2 and strength g in MeV.
// Physics [eq:sep-many-force]: scalar separable b-body projector.
// Placement in H0, W1 or W2 is carried by the operator inventory /
// driver group, not by this term.
struct ForceTerm {
  int bodyRank{2};
  double kappa{0.0};
  double strengthMev{0.0};
};

// PPI-inspired separable NN pair force: normalized Gaussian pair
// projectors |phi_R><phi_R| with phi_R(r) = (2/(pi R^2))^{3/4}
// exp(-r^2/R^2) in the pair separation r_ij.
// Physics [eq:sep-pair-projector]: normalized Gaussian pair projector.
// Physics [eq:sep-pair-channels]: independent singlet/triplet channels.
// Independent strengths (MeV) and ranges (fm) in the singlet (P^{0,1}) and
// triplet (P^{1,0}) channels; zero strength disables a channel. The
// equal-strength/equal-range case recovers the SU(4) common-strength
// separable force on the SU(4)-singlet spatial band.
struct SeparablePairForce {
  double singletMev{0.0};
  double singletRangeFm{0.0};
  double tripletMev{0.0};
  double tripletRangeFm{0.0};
};

// R269: analytic S-wave two-derivative pair force (Physics
// [eq:sep-s-derivative-coordinate], CG_FewBody
// [eq:coord-ct-physical], [eq:coord-ct-form-factors],
// [eq:coord-ct-operators], [eq:coord-ct-a5p-projector]). Strengths are the
// normalized couplings c2 in MeV fm^2 for the singlet (P^{0,1}) and
// triplet (P^{1,0}) channels with a common range R in fm. The kernel is
// the S^(2) cross projector |chi_R><phi_R| + |phi_R><chi_R| with
// chi_R = -nabla_r^2 phi_R.
struct DerivativePairForce {
  double singletC2MevFm2{0.0};
  double tripletC2MevFm2{0.0};
  double rangeFm{0.0};
};

// Validate a separable singlet/triplet pair force (finite, positive ranges
// when a channel is enabled).
void validateSeparablePairForce(const SeparablePairForce &separable);

// Validate an analytic derivative pair force (finite strengths, range > 0).
void validateDerivativePairForce(const DerivativePairForce &derivative);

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
  // O30/R99: optional analytic separable singlet/triplet pair H0 added in
  // the A=5,6 cluster and explicit-sector paths; it is independent of the
  // local spin-local strength/spin parameters and can be combined with
  // scalar terms and an NN table.
  std::optional<SeparablePairForce> separablePair;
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
