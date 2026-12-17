#ifndef GAUSSCODE_FIXTURE_H
#define GAUSSCODE_FIXTURE_H

#include <optional>
#include <string>
#include <vector>

#include "Basis.h"
#include "Interaction.h"

namespace gausscode {

// Expected Level row stored in a replay fixture; unset optional fields
// are written as "nan" by scripts/export_basis.py.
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

// Basis replay fixture v2 (scripts/export_basis.py writes the format;
// text, shortest round-trip floats):
//
//   # fewbody-cg basis fixture v2
//   system <deuteron|triton|alpha|n-alpha|a6>
//   A <particles>
//   channel <0|S|P|both|0+ [42]>
//   force <kind> <range_fm> <strength_mev> <spin_mev>          (CSV values)
//   kernel_force <kind> <range_fm> <strength_mev> <spin_mev>   (assembly)
//   cutoff <cutoff>          diagonal_floor <floor>
//   traps <h0 ...>           levels <count>          shapes <n>
//   perm_weights <w_0 ...>   (checked in TestReplayParity)
//   term <b> <kappa> <g> [order]   (repeated; many-body projector terms)
//   expected <count>
//   <h0> <index> <rank> <shapes> <energy> <matter> <ppr> <charge>
//       <alpha> <relative> <channel>   (nan for unset optional fields)
//   widths
//   <shapes lines of d*d numbers>
//   directions
//   <shapes lines of d numbers>
//   alpha_shapes <m>          (A=4 reference basis for n-alpha and a6)
//   alpha_widths
//   <m lines of 9 numbers>
//   alpha_directions
//   <m lines of 3 numbers>
struct Fixture {
  std::string system;
  int particles{0};
  int dim{0};
  int shapes{0};
  std::string channel{"0"};
  Interaction force;       // rows of the CSV (display force)
  Interaction kernelForce; // force used in the matrix elements
  double cutoff{1e-11};
  double diagonalFloor{0.0};
  std::vector<double> traps;
  int levels{1};
  std::vector<double> permWeights;
  std::vector<ForceTerm> terms; // many-body projector terms (P3)
  Basis basis;
  bool hasAlphaBasis{false};
  Basis alphaBasis; // A=4 alpha reference basis of n-alpha and a6
  std::vector<ExpectedRow> expected;
};

Fixture readFixture(const std::string &path);

} // namespace gausscode

#endif
