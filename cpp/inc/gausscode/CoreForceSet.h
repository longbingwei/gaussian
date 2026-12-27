#ifndef GAUSSCODE_CORE_FORCE_SET_H
#define GAUSSCODE_CORE_FORCE_SET_H

// R265/R266: gausscode-owned reader for the two-runner profile=core Set-0
// force-set inventories (derivative-free baseline plus optional R269 W1
// DerivativePair). It covers the core schema subset without depending on
// the cgv2 legacy force-set library:
//   - inventory keys force_set=0, profile=core, parameter_set,
//     h0_model=su4-common (or Su4Common) and optional pieces=incremental;
//   - H0 NNCommon from strength/range_fm or common a_fm/re_fm scattering
//     targets (plus optional range_fm);
//   - W1 SeparablePair from singlet_strength/triplet_strength or vc/vsigma,
//     with a common range_fm;
//   - optional W1 DerivativePair with derivative_singlet_strength,
//     derivative_triplet_strength (MeV fm^2) and common range_fm (fm);
//   - H0/W1 scalar Scalar3NF and Model4NF terms.
// Standard profiles, Set 1/2 core files, legacy table DerivativeContact /
// NNTablePotential terms, W1 tables and per-channel target fields are
// rejected explicitly.

#include <optional>
#include <string>

#include "gausscode/PhysConst.h"

namespace gausscode {

struct CorePairForce {
  std::string label;
  double singletMev{0.0};
  double tripletMev{0.0};
  double singletRangeFm{0.0};
  double tripletRangeFm{0.0};
  std::string regulator;
  std::string source;
};

struct CoreDerivativePair {
  std::string label;
  double singletC2MevFm2{0.0};
  double tripletC2MevFm2{0.0};
  double rangeFm{0.0};
  std::string regulator;
  std::string source;
};

struct CoreManyBodyForce {
  std::string label;
  int bodyRank{3};
  double kappaFm2{0.0};
  double strengthMev{0.0};
  std::string regulator;
  std::string source;
};

struct CoreForceSet {
  bool coreProfile{false};
  std::string forceSetName; // "0" for the supported Set 0 core profile.
  std::string h0ModelName;  // "su4-common".
  std::string parameterSet;
  CorePairForce h0Pair;
  CorePairForce w1Pair;
  std::optional<CoreDerivativePair> w1Derivative;
  std::optional<CoreManyBodyForce> h0ThreeNf;
  std::optional<CoreManyBodyForce> h0FourNf;
  std::optional<CoreManyBodyForce> w1ThreeNf;
  std::optional<CoreManyBodyForce> w1FourNf;
};

struct CoreForceSetReadOptions {
  std::optional<int> expectedSet;
  bool disableH0ThreeNf{false};
  bool disableH0FourNf{false};
  bool disableW1ThreeNf{false};
  bool disableW1FourNf{false};
  PhysConst physConst{};
};

// Read a profile=core Set-0 inventory. expectedSet is checked first (against
// the parsed force_set); a non-core file returns coreProfile=false for the
// caller's profile=core diagnostic, while non-Set-0 core files, contacts,
// W1 tables and unsupported kinds/fields throw explicit errors.
CoreForceSet
readCoreForceSetInventory(const std::string &path,
                          const CoreForceSetReadOptions &options = {});

// H0 pair scattering observables record for the core Set-0 common pair
// (`h0:common:a=...,re=...`), matching the historical cgv2 display format.
std::string corePairObservablesRecord(const CoreForceSet &spec,
                                      const PhysConst &physConst = PhysConst{});

} // namespace gausscode

#endif
