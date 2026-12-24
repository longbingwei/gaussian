#ifndef GAUSSCODE_FORCESETMATERIALIZE_H
#define GAUSSCODE_FORCESETMATERIALIZE_H

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "Momentum.h"
#include "PerturbativeSector.h"

namespace gausscode {

// Neutral Set 0/1/2 force-set materialization seam shared by the cgv1
// inventory translator and the cgv2 F3 adapter. The structs carry only
// canonicalized force-set data; they deliberately do not depend on
// OperatorInventory or any legacy prescription type.
enum class ForceSetMaterialKind { Set0, Set1, Set2 };

struct ForceSetPairMaterial {
  std::string label;
  double singletMev{0.0};
  double tripletMev{0.0};
  double singletRangeFm{0.0};
  double tripletRangeFm{0.0};
  std::string regulator;
  std::string source;
};

struct ForceSetManyBodyMaterial {
  std::string label;
  int bodyRank{3};
  double kappaFm2{0.0};
  double strengthMev{0.0};
  std::string regulator;
  std::string source;
};

struct ForceSetContactMaterial {
  std::string label;
  std::string channel; // "1S0" or "3S1"
  double strengthMev{0.0};
  std::shared_ptr<const NNTable> table;
  std::string regulator;
  std::string source;
};

struct ForceSetTableMaterial {
  std::string label;
  std::shared_ptr<const NNTable> table;
  std::string regulator;
  std::string source;
};

struct ForceSetMaterialization {
  ForceSetMaterialKind set{ForceSetMaterialKind::Set0};
  ForceSetPairMaterial h0Pair;
  std::vector<ForceSetManyBodyMaterial> h0ManyBody;
  ForceSetPairMaterial w1Pair;
  std::vector<ForceSetManyBodyMaterial> w1ManyBody;
  std::vector<ForceSetContactMaterial> w1Contacts;
  std::optional<ForceSetTableMaterial> w1Table;
};

// Materialize a validated Set 0/1/2 force set into the perturbation
// driver spec. `spec` supplies run configuration (bases, zero-strength
// spin-local basis force, trap, quantum-number sector, tolerances and
// options); the force-set fields (separableH0, tableW1, w1/w2 groups) are
// replaced. H0 many-body terms in `spec.force.terms` must match
// material.h0ManyBody. Contaminated base configuration is rejected with
// std::invalid_argument: spec.tables, spec.iterateTensor, spec.force.nn,
// non-empty spec.force.nnTable and spec.force.separablePair are not part
// of the Set 0/1/2 materialization contract.
PerturbativeSectorSpec
materializeForceSet(const ForceSetMaterialization &material,
                    PerturbativeSectorSpec spec);

} // namespace gausscode

#endif
