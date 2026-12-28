#ifndef GAUSSCODE_SOLVER_H
#define GAUSSCODE_SOLVER_H

#include <array>
#include <optional>
#include <string>
#include <vector>

#include "Basis.h"
#include "Interaction.h"
#include "Kernel.h"
#include "MetricMap.h"
#include "PhysConst.h"
#include "Sector.h"

namespace gausscode {

struct SeparablePairForce;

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

// R296/R297: generic extra-potential seam for extended table/EFT callers.
// Core never sees NNTable/TableForce types; callers supply assembled
// primitive matrices matching the solve basis layout. alphaGroundsOverride
// is the per-trap alpha reference spectrum for table-aware alpha solves.
struct SolveExtras {
  // Primitive extra-potential matrices indexed by orbital L (0 or 1).
  // Inputs are MeV matrices matching the solve basis.
  std::array<const std::vector<double> *, 2> extraPotentials{};
  // Coupled A=5,6 cluster-orbital block-layout matrix (L=0/L=2 or L=2
  // only, depending on the channel), matching clusterOrbitalProblem.
  const std::vector<double> *clusterOrbitalPotential{nullptr};
  const std::vector<double> *alphaGroundsOverride{nullptr};
};

// Spatial matrices of the SU(4) path (solver.spatial_matrices): builds
// rotated ket buffers and ket permutation lists, calls the kernel. With
// reducePermutations false every ket shape keeps all A! permutations
// (the unreduced comparison path of [eq:valence-exchange]).
Slots spatialMatrices(int particles, const Basis &basis,
                      const Interaction &force, bool reducePermutations = true,
                      const std::vector<double> *weights = nullptr);

// Rotated ket widths and stored permutation weights of the SU(4) assembly
// (the buffers handed to the kernel); P4a reuses them for the momentum
// pair kernel. offsets[j]..offsets[j+1]-1 are the stored entries of ket j.
struct KetBuffers {
  int particles{0}, shapes{0}, dim{0};
  std::vector<int> offsets;
  std::vector<double> widths;     // entries x d x d, row-major
  std::vector<double> directions; // entries x d
  std::vector<double> weights;    // entries
};
KetBuffers ketBuffers(int particles, const Basis &basis,
                      bool reducePermutations = true,
                      const std::vector<double> *weights = nullptr);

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
                                    const Interaction &force, int ell = 0,
                                    const PhysConst &physConst = PhysConst{});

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
// of [eq:canonical-transform]. residual is the full generalized residual
// ||H c - E N c|| / (||H c|| + |E| ||N c||); retainedResidual is its
// projection C^T (H c - E N c) and discardedResidual the part outside the
// retained range, reported separately (plan sec. 4 P2).
struct RetainedState {
  std::string system;
  std::string channel;
  double h0Mev{0.0};
  int index{0};
  double energyMev{0.0};
  double residual{0.0};
  double retainedResidual{0.0};
  double discardedResidual{0.0};
  MetricMap map;
  std::vector<double> z; // retained eigenvector (rank)
  std::vector<double> c; // physical coefficients (input shapes)
};

// Streamed product of the retained Hamiltonian on a vector: out = T z +
// V z + cTrap rho z without forming the combined matrix (plan sec. 4 P2).
void applyRetained(const std::vector<double> &kinetic,
                   const std::vector<double> &potential,
                   const std::vector<double> &rho, double cTrap,
                   const std::vector<double> &z, std::vector<double> &out);

enum class EigenSolver { Dense, Lanczos };

// Retained-space eigensolver options (plan sec. 4 P2).
struct EigenOptions {
  EigenSolver solver{EigenSolver::Dense};
  double tolerance{1e-10}; // relative Lanczos residual
  int maxRestarts{20};
  int restartDimension{0}; // 0: automatic
  int maxProducts{0};      // 0: automatic
};

// Diagnostics of the retained-space eigensolve across traps/channels.
struct EigensolveInfo {
  int products{0};
  int restarts{0};
  bool converged{true};
  bool fellBackToDense{false};
  double totalMs{0.0};           // Lanczos wall time
  std::vector<double> residuals; // worst relative residual per root
  double msPerProduct() const {
    return products > 0 ? totalMs / products : 0.0;
  }
};

// Dense nucleus solver A=2..4 (deuteron, triton, alpha; L=0).
// Traps are hbar*omega0 values in MeV; channel labels the rows. A=3,4
// with a spin-local force select the spin-isospin assembly of
// spin_local.build_matrices (X/R widths); the deuteron spin-local
// channels use the central combinations as local forces.
// det(2B)^(3/4) of a d x d SPD width (CG_FewBody [eq:primitive-norm]): the
// A=6 primitive scale F (Cholesky of 2B). Public wrapper for the SVM path.
double primitiveNormalization(const double *B, int d);

SolveResult solveNucleus(int particles, const std::vector<double> &traps,
                         const Interaction &force, const Basis &basis,
                         int levels, double overlapTolerance,
                         const std::string &channel = "0",
                         double diagonalFloor = 0.0,
                         const std::vector<double> *primitiveScale = nullptr,
                         SolveTimings *timings = nullptr,
                         std::vector<RetainedState> *states = nullptr,
                         const EigenOptions &eigen = EigenOptions{},
                         EigensolveInfo *info = nullptr,
                         const PhysConst &physConst = PhysConst{},
                         const SolveExtras &extras = SolveExtras{});

// Explicit A=3,4 spin-isospin sector solve (P4b-3) with a spin-local
// force on dimensionless X/R spin-local widths. L=0 scalar primitives and
// L=2 quadratic global-vector primitives (basis directions) are
// supported; A=5,6 preserve the SU(4) paths and are rejected here. When
// `states` is non-null, the retained states of every trap and level are
// appended (system/channel from the Sector label) for state export (O51).
SolveResult solveExplicitSector(int particles, const Basis &basis,
                                const Interaction &force,
                                const std::vector<double> &traps, int levels,
                                double overlapTolerance, const Sector &sector,
                                SolveTimings *timings = nullptr,
                                const PhysConst &physConst = PhysConst{},
                                std::vector<RetainedState> *states = nullptr,
                                double diagonalFloor = 0.0);

// Trapped n-alpha S/P levels (A=5 SU(4), slots of L=0 or L=1),
// referenced to the alpha ground of the same trap from alphaBasis
// ([eq:relative-level]). channel is "S", "P" or "both"; requires
// positive traps and an SU(4) force.
// The optional ketWeights override (CG_FewBody [eq:cluster-weights])
// replaces the [41] spatial projector weights with the explicit cluster
// weights (plain SU(4) pair forces only); it must give the same levels as
// the default weights.
SolveResult solveNalpha(
    const std::vector<double> &traps, const Interaction &force,
    const Basis &basis, const Basis &alphaBasis, int levels,
    double overlapTolerance, const std::string &channel = "both",
    SolveTimings *timings = nullptr,
    std::vector<RetainedState> *states = nullptr,
    const EigenOptions &eigen = EigenOptions{}, EigensolveInfo *info = nullptr,
    const PhysConst &physConst = PhysConst{},
    const std::vector<double> *ketWeights = nullptr, double diagonalFloor = 0.0,
    const SolveExtras &extras = SolveExtras{});

// O30/C: retained spin-local cluster reference states for A=5,6 (physical
// fm^-2 widths, ell=0; ell=1 A=5 only) in the same canonical/retained
// convention as explicitSectorStates (ExplicitSpin.h), including the trap
// h0_mev^2/(2K) rho^2. Used by the A=5,6 spin-local reference SVM.
struct ExplicitSectorStates;
ExplicitSectorStates
clusterSpinReferenceStates(int particles, const Basis &basis,
                           const Interaction &force, int ell, double h0Mev,
                           double overlapTolerance, double diagonalFloor,
                           const PhysConst &physConst = PhysConst{},
                           const SolveExtras &extras = SolveExtras{});

// O30 R93: retained cluster orbital states (L=2 alone or coupled L=0+L=2)
// with the trap included, shared by solveClusterOrbital diagnostics and
// the cluster perturbative/SVM drivers. basis0 is the scalar L=0 basis
// (used when includeL0 is true) and basis2 the quadratic basis with
// directions; the returned map/basisHash span the same primitive layout as
// clusterOrbitalProblem (component-major L=2 blocks). Positive trap
// h0Mev > 0 is required by callers; this helper accepts h0Mev >= 0.
struct ExplicitSectorStates;
ExplicitSectorStates clusterOrbitalReferenceStates(
    int particles, const Basis &basis0, const Basis &basis2,
    const Interaction &force, bool includeL0, double h0Mev,
    double overlapTolerance, const PhysConst &physConst = PhysConst{},
    const SeparablePairForce *separable = nullptr, double diagonalFloor = 0.0,
    const SolveExtras &extras = SolveExtras{});

// O30: trapped A=5,6 spin-local cluster L=2 orbital sector.
// channel = "D" solves the five-component quadratic L=2 sector alone;
// channel = "SD" solves the coupled L=0 + L=2 space (with S-D table
// blocks). basis0 is the scalar L=0 basis (used by SD) and basis2 the
// quadratic basis with directions; extended table blocks enter through
// SolveExtras::clusterOrbitalPotential using the generic scalar<->quadratic and
// quadratic<->quadratic cluster pair-wave layout. Positive traps only;
// alpha-reference subtraction matches solveNalpha/solveA6.
SolveResult solveClusterOrbital(
    int particles, const std::vector<double> &traps, const Interaction &force,
    const Basis &basis0, const Basis &basis2, const Basis &alphaBasis,
    int levels, double overlapTolerance, const std::string &channel,
    SolveTimings *timings = nullptr,
    std::vector<RetainedState> *states = nullptr,
    const EigenOptions &eigen = EigenOptions{}, EigensolveInfo *info = nullptr,
    const PhysConst &physConst = PhysConst{}, double diagonalFloor = 0.0,
    const SolveExtras &extras = SolveExtras{});

// Trapped A=6 L=0 [42] levels, positive traps only, referenced to the
// alpha ground from alphaBasis with trap-matched widths h0/K I appended
// ([eq:six-trap], [eq:relative-level]). Unit primitive norms
// F = det(2B)^(3/4) and a 1e-8 diagonal floor ([eq:primitive-norm]).
SolveResult solveA6(const std::vector<double> &traps, const Interaction &force,
                    const Basis &basis, const Basis &alphaBasis, int levels,
                    double overlapTolerance, SolveTimings *timings = nullptr,
                    std::vector<RetainedState> *states = nullptr,
                    const EigenOptions &eigen = EigenOptions{},
                    EigensolveInfo *info = nullptr,
                    const PhysConst &physConst = PhysConst{},
                    const std::vector<double> *ketWeights = nullptr,
                    double diagonalFloor = 0.0,
                    const SolveExtras &extras = SolveExtras{});

} // namespace gausscode

#endif
