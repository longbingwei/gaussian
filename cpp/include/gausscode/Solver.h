#ifndef GAUSSCODE_SOLVER_H
#define GAUSSCODE_SOLVER_H

#include <optional>
#include <string>
#include <vector>

#include "Basis.h"
#include "Interaction.h"
#include "Kernel.h"
#include "MetricMap.h"

namespace gausscode {

// One intrinsic Ritz level (solver.Level fields). The n-alpha and a6
// rows carry alpha/relative energies; the nucleus rows (A=2..4) carry
// point-proton and charge radii.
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
// rotated ket buffers and ket permutation lists, calls the kernel. With
// reducePermutations false every ket shape keeps all A! permutations
// (the unreduced comparison path of [eq:valence-exchange]).
Slots spatialMatrices(int particles, const Basis &basis,
                      const Interaction &force, bool reducePermutations = true);

// Restore physical units of the L=ell block (solver.spatial_operators):
// slots 4*ell..4*ell+3; returns (norm N, kinetic K*(T/K),
// potential g*(V/g), rho^2).
struct PrimitiveOperators {
  std::vector<double> norm;
  std::vector<double> kinetic;
  std::vector<double> potential;
  std::vector<double> rho;
};

PrimitiveOperators spatialOperators(const Slots &slots,
                                    const Interaction &force, int ell = 0);

// Wall-clock phases of the solve functions in milliseconds (for
// --profile); alphaMs is the alpha reference solve of n-alpha and a6.
struct SolveTimings {
  double assemblyMs{0.0};
  double operatorsMs{0.0};
  double metricMs{0.0};
  double alphaMs{0.0};
  double solveMs{0.0};
};

// One retained Ritz state in the primitive basis: c = C z with the map C
// of [eq:canonical-transform]; residual is the relative generalized
// residual ||H c - E N c|| / (||H c|| + |E| ||N c||) of [eq:ritz].
struct RetainedState {
  std::string system;
  std::string channel;
  double h0Mev{0.0};
  int index{0};
  double energyMev{0.0};
  double residual{0.0};
  MetricMap map;
  std::vector<double> z; // retained eigenvector (rank)
  std::vector<double> c; // physical coefficients (input shapes)
};

// Dense nucleus solver A=2..4 (deuteron, triton, alpha; L=0).
// Traps are hbar*omega0 values in MeV; channel labels the rows. A=3,4
// with a spin-local force select the spin-isospin assembly of
// spin_local.build_matrices (X/R widths); the deuteron spin-local
// channels use the central combinations as local forces.
SolveResult solveNucleus(int particles, const std::vector<double> &traps,
                         const Interaction &force, const Basis &basis,
                         int levels, double cutoff,
                         const std::string &channel = "0",
                         double diagonalFloor = 0.0,
                         const std::vector<double> *primitiveScale = nullptr,
                         SolveTimings *timings = nullptr,
                         std::vector<RetainedState> *states = nullptr);

// Trapped n-alpha S/P levels (A=5 SU(4), slots of L=0 or L=1),
// referenced to the alpha ground of the same trap from alphaBasis
// ([eq:relative-level]). channel is "S", "P" or "both"; requires
// positive traps and an SU(4) force.
SolveResult solveNalpha(const std::vector<double> &traps,
                        const Interaction &force, const Basis &basis,
                        const Basis &alphaBasis, int levels, double cutoff,
                        const std::string &channel = "both",
                        SolveTimings *timings = nullptr,
                        std::vector<RetainedState> *states = nullptr);

// Trapped A=6 L=0 [42] levels, positive traps only, referenced to the
// alpha ground from alphaBasis with trap-matched widths h0/K I appended
// ([eq:six-trap], [eq:relative-level]). Unit primitive norms
// F = det(2B)^(3/4) and a 1e-8 diagonal floor ([eq:primitive-norm]).
SolveResult solveA6(const std::vector<double> &traps, const Interaction &force,
                    const Basis &basis, const Basis &alphaBasis, int levels,
                    double cutoff, SolveTimings *timings = nullptr,
                    std::vector<RetainedState> *states = nullptr);

} // namespace gausscode

#endif
