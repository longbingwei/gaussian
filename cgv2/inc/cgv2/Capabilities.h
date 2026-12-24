#ifndef CGV2_CAPABILITIES_H
#define CGV2_CAPABILITIES_H

#include <optional>
#include <string>

#include "cgv2/ForceSet.h"

namespace cgv2 {

// System/mode context for force-set capability checks.
// A=5 uses orbitalL 0 (S) or 1 (P) with an empty clusterChannel, or
// clusterChannel "SD" for the coupled S-D response. A=6 uses orbitalL 0
// with an empty clusterChannel or "SD". A=3,4 use orbitalL 0, 1 or 2 for
// the explicit reference sector; L>0 currently accepts only central
// S-wave W1 sources (L'=L response). A=2 has no orbital or cluster mode.
// For A=5 with clusterChannel "SD", orbitalL is ignored by the capability
// check (as in the cgv1 capability snapshot); A=6 still requires
// orbitalL=0. The SD response itself uses the L=0 reference.
struct SystemContext {
  int particles{0};
  int orbitalL{0};
  std::string clusterChannel;
};

// Validate schema and then the resolved Set 0/1/2 force set against the
// current system/mode capability snapshot. Throws std::invalid_argument
// with schema or "cgv2 capability: ..." messages for invalid schemas,
// unsupported systems/modes, absent required contacts, forbidden A=2
// many-body terms or malformed/unsupported Set-1 W1 table blocks.
void validateForceSetCapabilities(const ResolvedForceSet &spec,
                                  const SystemContext &context);

// Minimal conservative symmetry/conservation inquiry contract (O48/O50).
// Basis labels (L,S,J,T,M_T, parity) are kinematic; this character
// describes what the force-set contributions preserve by construction.
// It is derived from the contribution kind/table block metadata, never
// stored redundantly in ResolvedForceSet.
enum class RotationalCharacter { Scalar, NonScalar };
enum class ParityCharacter { Even, Odd, Mixed };
enum class IsospinCharacter { Scalar, TzConserving, Breaking };
enum class ObservableKind { Proton, Neutron };

struct OperatorCharacter {
  // Scalar means the contribution preserves total J (table tensor blocks
  // are scalar in this total-J sense); NonScalar flags a contribution that
  // does not preserve total J.
  RotationalCharacter rotation{RotationalCharacter::Scalar};
  ParityCharacter parity{ParityCharacter::Even};
  // Scalar means isospin-invariant/conserving for the force contribution;
  // Breaking is reserved for isospin-nonconserving content.
  IsospinCharacter isospin{IsospinCharacter::Scalar};
  bool permutationSymmetric{true};
  // True only when L and S are known to be conserved separately; generic
  // table blocks are conservatively reported false.
  bool separatesLS{true};
};

struct ObservableCharacter {
  ObservableKind kind{ObservableKind::Proton};
  IsospinCharacter isospin{IsospinCharacter::TzConserving};
  bool conservesTz{true};
};

struct QuantumContext {
  int particles{0};
  int orbitalL{0};
  std::string clusterChannel;
  // Physical observable twice-M_T projection for A=3/4 explicit sectors
  // (unset keeps the legacy triton charge-conjugate insertion). The
  // underlying reference coefficients stay in the highest-weight
  // (M_S=S, M_T=T) space; the M_T combination is exact for isospin-scalar
  // force sets, which every schema-valid Set 0/1/2 force contribution
  // currently is (forceSetCharacter(...).isospin == Scalar).
  std::optional<int> twoMT;
  std::optional<int> clusterComponent;
};

struct BackendCapabilities {
  bool supportsExplicitMT{false};
  bool supportsClusterComponent{true};
  bool supportsStateExport{false};
};

struct CapabilityResult {
  bool ok{true};
  std::string message;
  explicit operator bool() const { return ok; }
};

// Table provenance for the row/record fields (mirrors the cgv1 force-set
// path): the Set-1 W1 table is always incremental, and its block coverage is
// derived for the selected system/channel mode. Sets without a W1 table
// return empty pieces/fingerprint and "none" consumed/ignored blocks.
struct TableProvenance {
  std::string pieces;
  std::string w1TableSha256;
  std::string consumedBlocks;
  std::string ignoredBlocks;
};

OperatorCharacter operatorCharacter(const PairTerm &pair);
OperatorCharacter operatorCharacter(const ManyBodyTerm &manyBody);
OperatorCharacter operatorCharacter(const ContactTerm &contact);
OperatorCharacter operatorCharacter(const TableTerm &table);
OperatorCharacter forceSetCharacter(const ResolvedForceSet &spec);
ObservableCharacter observableCharacter(ObservableKind kind);
std::string quantumContextRecord(const QuantumContext &context);
TableProvenance tableProvenance(const ResolvedForceSet &spec,
                                const SystemContext &context);

BackendCapabilities cgv1BackendCapabilities();
SystemContext systemContext(const QuantumContext &context);

// Backend state-export capability query. The cgv1 descriptor advertises
// true for the Stage A single-reference-block perturbative path exported
// through perturbativeReferenceExport/writeStateFile (used by
// `gausscode-cgv2 run --state`); coupled Stage B and multi-block retained
// maps are rejected by the exporter itself. checkStateExportCapability is
// the conservative gate callers check before requesting an export.
CapabilityResult checkStateExportCapability(
    const BackendCapabilities &caps = cgv1BackendCapabilities());

// Check force-set mode compatibility plus the additional quantum context
// fields. `twoT` is the reference sector twice-isospin (needed when
// twoMT is present). Explicit `twoMT` is rejected for A=2/A=5/A=6 and,
// under the conservative cgv1 adapter, rejected whenever the backend
// capability does not advertise it.
CapabilityResult checkForceSetContext(
    const ResolvedForceSet &spec, const QuantumContext &context, int twoT,
    const BackendCapabilities &caps = cgv1BackendCapabilities());

} // namespace cgv2

#endif
