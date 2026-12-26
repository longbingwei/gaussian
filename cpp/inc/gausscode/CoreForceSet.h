#ifndef GAUSSCODE_CORE_FORCE_SET_H
#define GAUSSCODE_CORE_FORCE_SET_H

// R265: gausscode-owned reader for the two-runner profile=core Set-0
// force-set inventories. It covers the derivative-free core schema
// (H0 NNCommon, W1 SeparablePair, scalar 3NF/4NF) without depending on the
// cgv2 legacy force-set library.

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
};

// Read a profile=core Set-0 inventory. A non-core or non-Set-0 file returns
// or throws an explicit profile=core error; contacts, W1 tables and other
// unsupported kinds are rejected.
CoreForceSet
readCoreForceSetInventory(const std::string &path,
                          const CoreForceSetReadOptions &options = {});

// H0 pair scattering observables record for the core Set-0 common pair
// (`h0:common:a=...,re=...`), matching the historical cgv2 display format.
std::string corePairObservablesRecord(const CoreForceSet &spec,
                                      const PhysConst &physConst = PhysConst{});

} // namespace gausscode

#endif
