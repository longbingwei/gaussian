#ifndef GAUSSCODE_SOLVER_H
#define GAUSSCODE_SOLVER_H

#include <optional>
#include <string>
#include <vector>

#include "Basis.h"
#include "Interaction.h"
#include "Kernel.h"

namespace gausscode {

// One intrinsic Ritz level (solver.Level fields; alpha/relative energies
// are carried for the five- and six-body solvers of P1b).
struct LevelRow {
  std::string system;
  std::string channel;
  double h0Mev{0.0};
  int index{0};
  int shapes{0};
  int rank{0};
  double energyMev{0.0};
  double matterRadiusFm{0.0};
  std::optional<double> alphaEnergyMev;
  std::optional<double> relativeEnergyMev;
  std::optional<double> pointProtonRadiusFm;
  std::optional<double> chargeRadiusFm;
};

struct SolveResult {
  std::vector<LevelRow> levels;
  int rank{0};
};

// Spatial matrices of the SU(4) path (solver.spatial_matrices): builds
// rotated ket buffers and ket permutation lists, calls the kernel.
Slots spatialMatrices(int particles, const Basis &basis,
                      const Interaction &force);

// Restore physical units of the L=0 block (solver.spatial_operators):
// returns (norm N, kinetic K*(T/K), potential g*(V/g), rho^2).
struct PrimitiveOperators {
  std::vector<double> norm;
  std::vector<double> kinetic;
  std::vector<double> potential;
  std::vector<double> rho;
};

PrimitiveOperators spatialOperators(const Slots &slots,
                                    const Interaction &force);

// Wall-clock phases of solveNucleus in milliseconds (for --profile).
struct SolveTimings {
  double assemblyMs{0.0};
  double operatorsMs{0.0};
  double metricMs{0.0};
  double solveMs{0.0};
};

// Dense A=2 nucleus solver (deuteron). Traps are hbar*omega0 values in
// MeV; the interaction is the potential used in the kernel (for the
// spin-local deuteron channels the caller supplies the central
// combination); channel labels the rows ("0", "3S1", "1S0").
SolveResult solveNucleus(int particles, const std::vector<double> &traps,
                         const Interaction &force, const Basis &basis,
                         int levels, double cutoff,
                         const std::string &channel = "0",
                         double diagonalFloor = 0.0,
                         const std::vector<double> *primitiveScale = nullptr,
                         SolveTimings *timings = nullptr);

} // namespace gausscode

#endif
