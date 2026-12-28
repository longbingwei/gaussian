// Extended table-driven H0 overload of explicitSectorStates (R297): builds
// the momentum-space pair operator from a designated H0 TablePotentialSet and
// passes it through the core extraPotential seam.
#include "gausscode/extended/ExplicitSpinTable.h"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "gausscode/ExplicitMomentum.h"
#include "gausscode/Momentum.h"
#include "gausscode/Sector.h"

namespace gausscode {

ExplicitSectorStates explicitSectorStates(
    int particles, const Basis &basis, const Interaction &force,
    const TablePotentialSet &tables, int twoS, int twoT, double h0Mev,
    double overlapTolerance, const PhysConst &pc, int orbitalL, bool energyOnly,
    double diagonalFloor, const std::vector<double> *extraPotential) {
  if (!tables.table[0])
    throw std::invalid_argument(
        "explicitSectorStates: table H0 needs the H0 table");
  if (force.kind != "spin-local")
    throw std::invalid_argument(
        "explicitSectorStates: table H0 needs the spin-local convention "
        "force");
  const double r2 = force.rangeFm * force.rangeFm;
  if (!(r2 > 0.0) || !std::isfinite(r2))
    throw std::invalid_argument(
        "explicitSectorStates: table H0 needs a positive range scale");
  const NNTable &h0Table = *tables.table[0];
  Basis phys = basis;
  for (double &w : phys.widths)
    w /= r2;
  const SpinIsospinSpace space = spinIsospinSpace(particles, twoS, twoT);
  std::vector<ExplicitPairTerm> terms;
  if (!h0Table.s1s0.empty())
    terms.push_back({&h0Table.s1s0, 0, 0, 1, 1.0, &h0Table});
  if (!h0Table.s3s1.empty())
    terms.push_back({&h0Table.s3s1, 0, 1, 0, 1.0, &h0Table});
  if (terms.empty())
    throw std::invalid_argument(
        "explicitSectorStates: H0 table has no 1S0 or 3S1 block");
  std::vector<double> v;
  if (orbitalL == 0)
    v = momentumExplicitPairOperator(particles, phys, space, h0Table, terms);
  else if (orbitalL == 1)
    v = momentumExplicitLinearPairOperator(particles, phys, space, h0Table,
                                           terms);
  else
    v = momentumExplicitQuadraticPairOperator(particles, phys, space, h0Table,
                                              terms);
  if (extraPotential != nullptr) {
    if (extraPotential->size() != v.size())
      throw std::logic_error(
          "explicitSectorStates: extra potential size mismatch");
    for (size_t k = 0; k < v.size(); ++k)
      v[k] += (*extraPotential)[k];
  }
  return explicitSectorStates(particles, basis, force, twoS, twoT, h0Mev,
                              overlapTolerance, pc, orbitalL, energyOnly,
                              diagonalFloor, &v);
}

} // namespace gausscode
