#ifndef CGV2_CAPABILITIES_H
#define CGV2_CAPABILITIES_H

#include <string>

#include "cgv2/ForceSet.h"

namespace cgv2 {

// System/mode context for force-set capability checks.
// A=5 uses orbitalL 0 (S) or 1 (P) with an empty clusterChannel, or
// clusterChannel "SD" for the coupled S-D response. A=6 uses orbitalL 0
// with an empty clusterChannel or "SD". A=2..4 have no extra mode fields.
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

} // namespace cgv2

#endif
