#ifndef GAUSSCODE_FIXTURE_H
#define GAUSSCODE_FIXTURE_H

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "Basis.h"
#include "Interaction.h"
#include "PhysConst.h"
#include "Sector.h"

namespace gausscode {

// Expected Level row stored in a replay fixture; unset optional fields
// are written as "nan" by legacy/scripts/export_basis.py.
struct ExpectedRow {
  double h0Mev{0.0};
  int index{0};
  int rank{0};
  int shapes{0};
  double energyMev{0.0};
  double matterRadiusFm{0.0};
  std::optional<double> pointProtonRadiusFm;
  std::optional<double> chargeRadiusFm;
  std::optional<double> alphaEnergyMev;
  std::optional<double> relativeEnergyMev;
  std::string channel{"0"};
};

// Basis replay fixture v3/v4/v5/v6 (legacy/scripts/export_basis.py writes
// v3; text, shortest round-trip floats). v4 additionally accepts optional
// `sector` metadata for the explicit spin-isospin P4b path; v5 additionally
// accepts optional separate L=2 quadratic-response basis blocks (required
// for Stage B iterated-tensor runs); v6 additionally accepts optional
// separate L=1 linear-response basis blocks:
//
//   # fewbody-cg basis fixture v3   (or v4)
//   system <deuteron|triton|alpha|n-alpha|a6>
//   A <particles>
//   channel <0|S|P|both|0+ [42]>
//   sector <L> <twoS> <twoJ> <twoT> <parity>   (optional, v4: A=3,4
//                explicit sectors, or allowed A=5,6 cluster partners)
//   force <kind> <range_fm> <strength_mev> <spin_mev>          (CSV values)
//   kernel_force <kind> <range_fm> <strength_mev> <spin_mev>   (assembly)
//   physconst hbarC= mN= mpi= gA= fpi= massP= r_proton= r2_neutron=
//   overlap_tolerance <tol>  diagonal_floor <floor>
//   traps <h0 ...>           levels <count>          shapes <n>
//   perm_weights <w_0 ...>   (checked in TestReplayParity)
//   term <b> <kappa> <g> [order]   (repeated; many-body projector terms)
//   generator <id>           (optional v4 native-basis provenance)
//   generator_family <name>  generator_seed <n>  generator_requested <n>
//   basis_hash <hex>         (sha256 of widths then directions, LE doubles)
//   expected <count>
//   <h0> <index> <rank> <shapes> <energy> <matter> <ppr> <charge>
//       <alpha> <relative> <channel>   (nan for unset optional fields)
//   widths
//   <shapes lines of d*d numbers>
//   directions
//   <shapes lines of d numbers>
//   checks <count>            (optional fixed raw kernel-slot samples)
//   <slot> <i> <j> <value>    (slots 0..3, checked in TestReplayParity)
//   alpha_shapes <m>          (A=4 reference basis for n-alpha and a6)
//   alpha_widths
//   <m lines of 9 numbers>
//   alpha_directions
//   <m lines of 3 numbers>
//   l2_shapes <n>            (optional v5: L=2 quadratic basis; absent ->
//   l2_widths                 basis2 = widths + directions legacy)
//   <n lines of d*d numbers>
//   l2_directions
//   <n lines of d numbers>
//   l1_shapes <n>            (optional v6: L=1 linear basis)
//   l1_widths
//   <n lines of d*d numbers>
//   l1_directions
//   <n lines of d numbers>
//
// Other '#' lines (for example '# core_indices ...' written by the
// exporter for n-alpha and a6 alpha_selection provenance) are metadata.

// Fixed raw kernel-slot sample stored in a fixture.
struct SlotSample {
  int slot{0};
  int i{0};
  int j{0};
  double value{0.0};
};

struct Fixture {
  std::string system;
  int schemaVersion{3}; // fixture schema version read from the header
  int particles{0};
  int dim{0};
  int shapes{0};
  std::string channel{"0"};
  bool hasSector{false};
  Sector sector;
  Interaction force;       // rows of the CSV (display force)
  Interaction kernelForce; // force used in the matrix elements
  PhysConst physConst;     // constants the fixture was generated with
  double overlapTolerance{1e-8};
  double diagonalFloor{0.0};
  std::vector<double> traps;
  int levels{1};
  std::vector<double> permWeights;
  std::vector<ForceTerm> terms; // many-body projector terms (P3)
  std::string generator;        // optional native basis generator id (v4)
  std::string generatorFamily;  // optional generator family name
  std::uint64_t generatorSeed{0};
  bool hasGeneratorSeed{false}; // seed 0 is a valid generator seed
  int generatorRequested{0};    // optional requested shape count
  std::string basisHash;        // sha256 of widths then directions (LE doubles)
  Basis basis;
  bool hasL2Basis{false};
  Basis l2Basis; // optional v5 L=2 quadratic reference/response basis
  bool hasL1Basis{false};
  Basis l1Basis; // optional v6 L=1 linear reference/response basis
  bool hasAlphaBasis{false};
  Basis alphaBasis; // A=4 alpha reference basis of n-alpha and a6
  std::vector<ExpectedRow> expected;
  std::vector<SlotSample> checks; // fixed raw kernel-slot samples
};

Fixture readFixture(const std::string &path);

// SHA-256 of the widths then directions arrays as little-endian f8; matches
// the legacy exporter's `basis_hash` convention. For schema v5 with a
// separate L=2 basis, its widths then directions are appended; for schema v6
// the optional L=1 basis widths then directions are appended last. Null
// pointers preserve the legacy v3/v4 hash.
std::string fixtureBasisHash(const Basis &basis, const Basis *l2Basis = nullptr,
                             const Basis *l1Basis = nullptr);

} // namespace gausscode

#endif
