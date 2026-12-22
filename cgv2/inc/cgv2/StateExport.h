#ifndef CGV2_STATEEXPORT_H
#define CGV2_STATEEXPORT_H

#include <string>

#include "cgv2/Capabilities.h"
#include "gausscode/Basis.h"
#include "gausscode/Solver.h"

namespace cgv2 {

// O51 coefficient-level wavefunction output. A bare coefficient vector is
// ambiguous without the basis and quantum context, so the export carries
// the retained state, basis definition, quantum context and sector labels.
struct StateExport {
  gausscode::RetainedState state;
  gausscode::Basis basis;
  QuantumContext context;
  int twoS{0};
  int twoT{0};
  int twoJ{0};
  int parity{1};
};

struct StateExportFile {
  std::string path;
  std::string sha256;
};

// Deterministic text serialization of one retained state; no CSV columns
// are affected. Coordinate-space evaluation is intentionally deferred.
std::string stateExportText(const StateExport &state);

// Write the state file and return its path plus SHA-256 for the run record.
StateExportFile writeStateFile(const std::string &path,
                               const StateExport &state);

// Record-only pointer/hash line for the exported state.
std::string stateExportRecord(const StateExportFile &file);

} // namespace cgv2

#endif
