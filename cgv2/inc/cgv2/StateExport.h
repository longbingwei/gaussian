#ifndef CGV2_STATEEXPORT_H
#define CGV2_STATEEXPORT_H

#include <cstdint>
#include <string>
#include <vector>

#include "cgv2/Capabilities.h"
#include "gausscode/Basis.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/Solver.h"

namespace cgv2 {

// O51 coefficient-level wavefunction output. A bare coefficient vector is
// ambiguous without the basis, retained metric map and conventions, so the
// export carries the retained state (z/c, map, energy/residuals), basis
// definition, quantum context, sector labels and convention tokens. The
// tokens name the conventions; they do not encode permutation weights or
// spin-isospin component ordering, so consumers must know the named
// convention. Current vocabulary (free-form single tokens, documented for
// interoperable exports): permutationConvention "explicit-sector" /
// "cluster-internal" (R174/R180 retrieval) or "perturbative-reference"
// (generic perturbative default); spinIsospinConvention "highest-weight"
// (explicit (M_S=S, M_T=T) reference space), "cluster" (Cluster.h
// component) or "spin-local" (generic perturbative default);
// clusterConvention "Cluster.h" for A=5/6 cluster exports.
// QuantumContext::twoMT is the physical observable M_T projection when
// set (A=3/4); the exported z/psi1 coefficients are always those of the
// highest-weight reference space, so a triton export labeled twoMT -1
// carries the 3He-like highest-weight coefficients that are combined for
// the M_T projection (R178/R180).
// State file v3 carries combined L=0+L=2 / alpha-core basis blocks,
// perturbative psi1 (reference-block slice, dimension = map rank) and
// strict v2/v3 parsing; multi-block retained maps and per-block psi1,
// explicit ordering metadata beyond the convention tokens and
// coordinate-space evaluation remain follow-ups under O51.
// One block of a combined primitive basis (state file v3): the block
// label is a single token (for example "L0", "L2" or "alpha-core"),
// basis carries the widths/directions and components is the multiplicity
// of that basis in the combined primitive space (for example the cluster
// internal-component count).
struct BasisBlock {
  std::string label;
  gausscode::Basis basis;
  int components{1};
};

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
  // v3 combined cluster/alpha-core basis metadata (optional; A=5/6
  // only when non-empty). Blocks describe the full primitive space in
  // order: basisBlocks[0].basis must equal `basis`, later blocks carry
  // the combined L=2 cluster basis or the alpha-core reference basis
  // (label "alpha-core" with particles 4, dim 3). The sum of
  // basis.shapes * components over the blocks must equal
  // state.map.inputShapes; combinedBasisConvention is a required token
  // when blocks are present.
  std::vector<BasisBlock> basisBlocks;
  std::string combinedBasisConvention;
  // v3 perturbative first-order response (optional): psi1 in the retained
  // reference-block space is stored as a nonnegative scale times a
  // normalized direction; psi1Dimension == 0 means absent, otherwise it
  // equals the exported map rank (reference-block components only).
  int psi1Dimension{0};
  double psi1Scale{0.0};
  std::vector<double> psi1Direction;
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

// Parse a state file text (v2 or v3) into a validated StateExport; the
// round-trip stateExportText(parseStateExportText(text)) reproduces the
// canonical text. Throws std::invalid_argument naming malformed, unknown,
// duplicate or missing fields and validation failures. Pre-R182 v3 files
// carrying a multi-block psi1 (psi1Dimension != map rank) are rejected;
// single-block exports (psi1Dimension == rank) are unaffected. readStateFile
// reads the file and throws std::runtime_error on I/O failure.
StateExport parseStateExportText(const std::string &text);
StateExport readStateFile(const std::string &path);

// O51 perturbative reference/psi1 export: build a StateExport skeleton from
// the reference eigenstate of a gausscode perturbative system
// (referenceStates map/eigenpairs, c = C z, retained residual, E0) and,
// when `level` is given, attach the first-order response level.pt.psi1 as
// normalized direction plus scale after slicing it to the reference block
// (block 0, length rank; components in L=2 response blocks have no
// exported map and are dropped; state file v3 when psi1 or basis blocks
// are present, v2 otherwise). Only single reference-block Stage A systems
// (`referenceBlock == 0`) are supported; coupled Stage B systems throw
// std::invalid_argument. The reference coefficients live in the
// highest-weight (M_S=S, M_T=T) space; system.twoMT is copied into the
// export context as the observable projection. `orbitalL` sets
// context.orbitalL and parity (-1)^orbitalL; the defaults twoJ = twoS and
// the caller-filled basis/context/labels/convention tokens must be
// completed for non-L=0 or non-default references. `basis` must match the
// reference map's basisHash (for the perturbative drivers this is the
// physical-width basis B/R^2 used to tag the map).
StateExport
perturbativeReferenceExport(const gausscode::PerturbativeSystem &system,
                            const gausscode::PerturbativeLevel *level = nullptr,
                            int orbitalL = 0);

// Record-only pointer/hash line for the exported state; paths containing
// whitespace/quote/backslash characters are quoted and escaped.
std::string stateExportRecord(const StateExportFile &file);

} // namespace cgv2

#endif
