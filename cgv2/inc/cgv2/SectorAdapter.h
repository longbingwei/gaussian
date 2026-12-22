#ifndef CGV2_SECTORADAPTER_H
#define CGV2_SECTORADAPTER_H

#include "cgv2/Capabilities.h"
#include "gausscode/ForceSetMaterialize.h"
#include "gausscode/PerturbativeSector.h"

namespace cgv2 {

// Translate a resolved Set 0/1/2 force set into the neutral cgv1
// materialization seam (no OperatorInventory prescription types).
gausscode::ForceSetMaterialization
forceSetMaterialization(const ResolvedForceSet &spec);

// Validate force-set mode compatibility and the quantum context against
// the conservative cgv1 backend capability descriptor. Returns a
// structured result; no exception is thrown for capability mismatches.
CapabilityResult checkAdapterCapability(
    const ResolvedForceSet &spec, const QuantumContext &context,
    const gausscode::PerturbativeSectorSpec &base,
    const BackendCapabilities &caps = cgv1BackendCapabilities());

// F3 adapter: materialize the force-set fields into a run spec, preserving
// the base run configuration (bases, basis force, trap, sector, options).
// Throws std::invalid_argument with the capability message on mismatch.
gausscode::PerturbativeSectorSpec
adaptForceSet(const ResolvedForceSet &spec, const QuantumContext &context,
              gausscode::PerturbativeSectorSpec base,
              const BackendCapabilities &caps = cgv1BackendCapabilities());

} // namespace cgv2

#endif
