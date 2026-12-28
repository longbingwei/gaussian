#ifndef GAUSSCODE_EXTENDED_TABLESOLVER_H
#define GAUSSCODE_EXTENDED_TABLESOLVER_H

// Extended table-potential assembly helpers. They compute the primitive
// matrices that core solvers receive through SolveExtras, keeping NNTable
// types out of default core paths.

#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/Interaction.h"
#include "gausscode/PhysConst.h"
#include "gausscode/extended/TableForce.h"

namespace gausscode {

std::vector<double> su4TablePotential(int particles, const Basis &basis,
                                      const NNTable &table);
std::vector<double> spinLocalTablePotential(int particles, const Basis &basis,
                                            const NNTable &table,
                                            double rangeFm);
std::vector<double> clusterTablePotential(int particles, const Basis &basis,
                                          const NNTable &table, int ell);
std::vector<double> clusterOrbitalTablePotential(int particles,
                                                 const Basis &basis0,
                                                 const Basis &basis2,
                                                 const NNTable &table,
                                                 bool includeL0);
std::vector<double> explicitSectorTablePotential(int particles,
                                                 const Basis &basis,
                                                 const Interaction &force,
                                                 const NNTable &table, int twoS,
                                                 int twoT, int orbitalL,
                                                 const PhysConst &physConst);
std::vector<double>
tableAlphaGrounds(const std::vector<double> &traps, const Interaction &force,
                  const Basis &alphaBasis, const NNTable &table,
                  double overlapTolerance, const PhysConst &physConst,
                  double diagonalFloor, bool trapWidths);

} // namespace gausscode

#endif
