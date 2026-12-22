#ifndef CGV2_CAPABILITIES_H
#define CGV2_CAPABILITIES_H

#include <string>

#include "cgv2/ForceSet.h"

namespace cgv2 {

// System/mode context for force-set capability checks.
// A=5 uses orbitalL 0 (S) or 1 (P) with an empty clusterChannel, or
// clusterChannel "SD" for the coupled S-D response. A=6 uses orbitalL 0
// with an empty clusterChannel or "SD". A=2..4 have no extra mode fields.
struct SystemContext {
  int particles{0};
  int orbitalL{0};
  std::string clusterChannel;
};

// Validate a resolved Set 0/1/2 force set against the current system/mode
// capability snapshot. The caller is expected to have run
// validateForceSetSchema(spec) first. Throws std::invalid_argument with
// "cgv2 capability: ..." messages for unsupported systems/modes, absent
// required contacts, forbidden A=2 many-body terms or malformed/unsupported
// Set-1 W1 table blocks.
void validateForceSetCapabilities(const ResolvedForceSet &spec,
                                  const SystemContext &context);

} // namespace cgv2

#endif
