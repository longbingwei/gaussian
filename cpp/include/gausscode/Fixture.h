#ifndef GAUSSCODE_FIXTURE_H
#define GAUSSCODE_FIXTURE_H

#include <string>
#include <vector>

#include "Basis.h"
#include "Interaction.h"

namespace gausscode {

// Expected Level row stored in a replay fixture.
struct ExpectedRow {
  double h0Mev{0.0};
  int index{0};
  int rank{0};
  int shapes{0};
  double energyMev{0.0};
  double matterRadiusFm{0.0};
  double pointProtonRadiusFm{0.0};
  double chargeRadiusFm{0.0};
};

// Basis replay fixture (scripts/export_basis.py writes the format;
// schema v1 text, 17-significant-digit floats):
//
//   A <particles>
//   channel <name>
//   force <kind> <range_fm> <strength_mev> <spin_mev>          (CSV values)
//   kernel_force <kind> <range_fm> <strength_mev> <spin_mev>   (assembly)
//   cutoff <cutoff>          diagonal_floor <floor>
//   traps <h0 ...>           levels <count>          shapes <n>
//   perm_weights <w_0 ...>   (checked in TestDeuteronParity)
//   expected <count>
//   <h0> <index> <rank> <shapes> <energy> <matter> <point_proton> <charge>
//   widths
//   <shapes lines of d*d numbers>
//   directions
//   <shapes lines of d numbers>
struct Fixture {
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
  Basis basis;
  std::vector<ExpectedRow> expected;
};

Fixture readFixture(const std::string &path);

} // namespace gausscode

#endif
