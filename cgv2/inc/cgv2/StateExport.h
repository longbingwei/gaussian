#ifndef CGV2_STATEEXPORT_H
#define CGV2_STATEEXPORT_H

#include <string>

#include "cgv2/Capabilities.h"
#include "gausscode/Basis.h"
#include "gausscode/Solver.h"

namespace cgv2 {

// O51 coefficient-level wavefunction output. A bare coefficient vector is
// ambiguous without the basis, retained metric map and conventions, so the
// export carries the retained state (z/c, map, energy/residuals), basis
// definition, quantum context, sector labels and convention tokens. The
// tokens name the conventions; they do not encode permutation weights or
// spin-isospin component ordering, so consumers must know the named
// convention. This is a serializer for a caller-provided retained state
// with one basis; combined L=0+L=2 cluster bases, the alpha-core reference
// basis, explicit-sector/perturbative retrieval, a reconstruction reader
// and coordinate-space evaluation remain follow-ups under O51.
struct StateExport {
  gausscode::RetainedState state;
  gausscode::Basis basis;
  QuantumContext context;
  int twoS{0};
  int twoT{0};
  int twoJ{0};
  int parity{1};
  // Single-token convention labels needed to interpret z/c ordering:
  // permutation/projector convention (e.g. "su4-exchange") and
  // spin-isospin ordering (e.g. "su4"). Required and validated.
  std::string permutationConvention;
  std::string spinIsospinConvention;
  // A=5/6 cluster internal-component/alpha-core convention token; required
  // for A=5/6 and optional otherwise.
  std::string clusterConvention;
};

struct StateExportFile {
  std::string path;
  std::string sha256;
};

// Validate dimensions, finite values, map invariants (positive scale and
// ascending positive spectrum, tolerance/floor), normalized z, c = C z,
// non-empty single-line system/channel, nonnegative index/residuals,
// S-L twoJ triangle and parity/orbitalL consistency, basis fingerprint and
// quantum-context/convention completeness. Enforces the full Basis
// invariant including directions even for L=0; throws std::invalid_argument
// naming the inconsistent field.
void validateStateExport(const StateExport &state);

// Deterministic text serialization of one retained state; validates first
// and writes no CSV columns. Coordinate-space evaluation is intentionally
// deferred.
std::string stateExportText(const StateExport &state);

// Write the state file and return its path plus SHA-256 for the run record.
StateExportFile writeStateFile(const std::string &path,
                               const StateExport &state);

// Parse a state file text (v2 for now) into a validated StateExport; the
// round-trip stateExportText(parseStateExportText(text)) reproduces the
// canonical text. Throws std::invalid_argument naming malformed, unknown,
// duplicate or missing fields and validation failures. readStateFile reads
// the file and throws std::runtime_error on I/O failure.
StateExport parseStateExportText(const std::string &text);
StateExport readStateFile(const std::string &path);

// Record-only pointer/hash line for the exported state; paths containing
// whitespace/quote/backslash characters are quoted and escaped.
std::string stateExportRecord(const StateExportFile &file);

} // namespace cgv2

#endif
