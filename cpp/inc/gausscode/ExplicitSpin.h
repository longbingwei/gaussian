#ifndef GAUSSCODE_EXPLICITSPIN_H
#define GAUSSCODE_EXPLICITSPIN_H

#include <array>
#include <complex>
#include <optional>
#include <vector>

#include "Basis.h"
#include "Interaction.h"
#include "MetricMap.h"
#include "Orbital.h"
#include "PhysConst.h"
#include "Sector.h"
#include "Solver.h"
#include "TablePotential.h"

namespace gausscode {

// Explicit A=3,4 spin-isospin sector matrices in the highest-weight
// SpinIsospinSpace basis (P4b-3). orbitalL = 0 uses scalar primitives;
// orbitalL = 1 uses the linear global-vector primitive
// sqrt(3/(4 pi)) (u^T X)_0 G_B(X) with u = basis.directions (R64c);
// orbitalL = 2 uses the quadratic global-vector primitive
//   Q_{u,w}(X) G_B(X),  Q_{u,w} = sum_{kl} sum_{ab} u_k u_l w_{ab} X_{ka}
//   X_{lb}
// with the M=0 solid harmonic w = solidHarmonicWeight(0) and the global
// vector u = basis.directions of each shape (P4b-3b, CG_FewBody
// [eq:quadratic-primitive]). Widths are
// dimensionless X/R matrices (the spin-local convention); each
// (dim*shapes) x (dim*shapes) matrix is row-major with index
// dim*shape + internal component. Slots follow SpinMatrices: overlap,
// T/K, rho^2, central sum and spin sum in X/R units. The spin-local
// force is a product of orbital and spin scalars, so the L=2 matrices are
// independent of total J (the sector J only validates the sector).
struct ExplicitSectorMatrices {
  int particles{0};
  int orbitalL{0};
  int shapes{0};
  int internalDim{0};
  std::vector<double> overlap, kinetic, rho, central, spin;
  // Legacy A=3 T=1/2 physical-triton point-proton insertion
  // ([eq:point-proton]) by charge symmetry: the neutron projector (bit 1)
  // of the highest-weight space, empty for other isospin sectors.
  std::vector<double> proton;
  // Unnormalized one-body nucleon projectors sum_{i in p/n} r_i^2 (X/R
  // units) in the current (twoMS, twoMT) space, filled when
  // directProton=true (O50/R178). The perturbative driver combines them
  // for the requested physical M_T.
  std::vector<double> protonProjector;
  std::vector<double> neutronProjector;
};

ExplicitSectorMatrices buildExplicitSectorMatrices(int particles,
                                                   const Basis &basis, int twoS,
                                                   int twoT, int orbitalL = 0);
ExplicitSectorMatrices buildExplicitSectorMatrices(int particles,
                                                   const Basis &basis, int twoS,
                                                   int twoT, int orbitalL,
                                                   int twoMS, int twoMT,
                                                   bool directProton = false);

// Canonical metric map of an explicit sector (overlap only), for the
// rectangular Blocks transition API of plan sec. 2.
MetricMap explicitSectorMap(int particles, const Basis &basis, int twoS,
                            int twoT, double overlapTolerance, int orbitalL = 0,
                            double diagonalFloor = 0.0);

// P6c-2b: SeparablePairForce is defined in Interaction.h.

// P6c-2b: primitive H0 matrix (dim*shapes)^2 in MeV of an explicit (S,T)
// sector, orbitalL 0, 1 or 2 for the primitive matrices, with the
// spin-local convention (dimensionless X/R widths, R = force.rangeFm):
//   K/R^2 * T/K + V_c central + V_sigma spin + h0^2/(2K) R^2 rho^2
//   + separable singlet/triplet NN pair force (when separable != nullptr;
//     evaluated analytically in position space with no momentum grid and
//     with the pair separable form factors of range R_s and R_t)
//   + scalar separable many-body projectors force.terms, body rank 2..4
//     (kappa dimensionless = kappa_fm2 * R^2, [eq:multi-sep-force]).
// The separable channels use [eq:separable-force]; the L=2 quadratic
// primitives use the solid harmonic w = solidHarmonicWeight(0) and the
// Wick-moment evaluation of [eq:wick-moment]. Terms with body rank > A
// contribute zero.
std::vector<double> explicitSectorHamiltonian(
    int particles, const Basis &basis, const Interaction &force,
    const SeparablePairForce *separable, int twoS, int twoT, double h0Mev,
    const PhysConst &pc, int orbitalL);

// O44: primitive matrix (MeV) of a standalone separable singlet/triplet
// pair force in an explicit (S,T) sector, orbitalL 0, 1 or 2. This is the
// same separable-pair kernel used by explicitSectorHamiltonian for the H0
// separable model; forcePair source preserves the H0 X/R width convention
// with rangeScaleFm = Interaction::rangeFm.
std::vector<double> explicitSeparablePairPotential(
    int particles, const Basis &basis, double rangeScaleFm, int twoS, int twoT,
    int orbitalL, const SeparablePairForce &separable);

// R269/R280/R281: primitive matrix (MeV) of the analytic W1 S-wave
// derivative pair force in an explicit (S,T) sector for orbitalL=0, 1 or
// 2. The kernel is S^(2) = (kappa^2 d/dkappa + 3 kappa/2) S^(0) with
// normalized c2 strengths in MeV fm^2 and a common range in fm.
std::vector<double> explicitSectorDerivativePairPotential(
    int particles, const Basis &basis, double rangeScaleFm, int twoS, int twoT,
    int orbitalL, const DerivativePairForce &derivative);

// Scalar separable many-body projector sum (body rank 2..4, kappa in fm^-2,
// strength in MeV) in the explicit (S,T) primitive basis, orbitalL 0, 1 or
// 2 (the same convention and layout as explicitSectorHamiltonian). The
// Gaussian basis widths are in X/R units and rangeScaleFm is the force
// range R (kappa_dimensionless = kappa * R^2). O33 uses this to assemble
// perturbative 3NF/4NF sources and dense W1/W2 operators.
std::vector<double> explicitSectorManyBodyOperator(
    int particles, const Basis &basis, const std::vector<ForceTerm> &terms,
    double rangeScaleFm, int twoS, int twoT, int orbitalL = 0);

// Retained states of one explicit (S,T) sector for the perturbation engine
// (P6a): the canonical map C of the overlap, the retained H0 in MeV
// (row-major rank x rank) and its eigenpairs ascending (vectors[k] is the
// normalized eigenvector of values[k] in retained coordinates). H0 follows
// the spin-local convention of solveExplicitSpinSector:
//   K/range^2 * T/K + V_c central + V_sigma spin
//   + h0^2/(2K) * range^2 * rho^2;
// a zero-strength force with range 1 fm gives the trapped kinetic H0 with
// the basis widths as physical fm^-2 widths. orbitalL = 0, 1 or 2; the
// matrices, map and retained basis are independent of M_S and M_T.
struct ExplicitSectorStates {
  MetricMap map;
  int rank{0};
  std::vector<double> h0;                   // rank x rank row-major (MeV)
  std::vector<double> values;               // rank eigenvalues ascending
  std::vector<std::vector<double>> vectors; // rank eigenvectors
  // Optional canonical rho^2 operator (rank x rank row-major); filled by the
  // A=5,6 cluster spin-local builder for perturbative radius observables.
  std::vector<double> rho;
};

ExplicitSectorStates
explicitSectorStates(int particles, const Basis &basis,
                     const Interaction &force, int twoS, int twoT, double h0Mev,
                     double overlapTolerance, const PhysConst &pc = PhysConst{},
                     int orbitalL = 0, bool energyOnly = false,
                     double diagonalFloor = 0.0,
                     const std::vector<double> *extraPotential = nullptr);
// Same with a separable singlet/triplet NN pair force added to H0
// (P6c-2b). energyOnly skips unused central/spin/proton/zero-trap rho
// primitive operators when the caller only needs the retained eigenstates.
ExplicitSectorStates explicitSectorStates(
    int particles, const Basis &basis, const Interaction &force,
    const SeparablePairForce &separable, int twoS, int twoT, double h0Mev,
    double overlapTolerance, const PhysConst &pc = PhysConst{},
    int orbitalL = 0, bool energyOnly = false, double diagonalFloor = 0.0,
    const std::vector<double> *extraPotential = nullptr);

// P6d-2 (R58): table-driven H0. Adds the designated H0 table's
// S-wave pair operator on the physical widths B/R^2 (R = force.rangeFm) to
// the spin-local H0: orbitalL = 0 uses momentumExplicitPairOperator with
// the 1S0 (s=0,t=1) and 3S1 (s=1,t=0) blocks; orbitalL = 1 uses
// momentumExplicitLinearPairOperator (l = 0 S-wave blocks) on the linear
// global-vector primitives; orbitalL = 2 uses
// momentumExplicitQuadraticPairOperator (l = 0 S-wave blocks) on the
// quadratic global-vector primitives. `tables` supplies the designated
// table set; its w1/w2 pieces are not used here. force must be the
// spin-local zero-strength basis force; force.terms and the trap are
// handled as in the other overloads.
ExplicitSectorStates
explicitSectorStates(int particles, const Basis &basis,
                     const Interaction &force, const TablePotentialSet &tables,
                     int twoS, int twoT, double h0Mev, double overlapTolerance,
                     const PhysConst &pc = PhysConst{}, int orbitalL = 0,
                     bool energyOnly = false, double diagonalFloor = 0.0,
                     const std::vector<double> *extraPotential = nullptr);

struct ExplicitLevel {
  double energyMev{0.0};
  double matterRadiusFm{0.0};
  // Set only for physical isospin content: triton T=1/2 (explicit proton
  // insertion) and alpha T=0 (r_pp = r_m by isospin symmetry); unset for
  // other (S,T) test sectors.
  std::optional<double> pointProtonRadiusFm;
  int rank{0};
};

// Solve the explicit sector with a spin-local force: physical units
// T = K/R^2 * T/K, rho^2 = R^2 * rho^2_dimless and V = V_c*central +
// V_sigma*spin, plus the trap h0^2/(2K) rho^2. The generalized problem is
// canonicalized with overlapTolerance. When `states` is non-null, one
// RetainedState per returned level is appended (map with basisHash, z, c =
// C z, energy, retained eigenproblem residual, discardedResidual = 0
// because the solve is retained-space only; system/channel are filled by
// solveExplicitSector, which knows the Sector label).
std::vector<ExplicitLevel> solveExplicitSpinSector(
    int particles, const Basis &basis, const Interaction &force, int twoS,
    int twoT, double h0Mev, int levels, double overlapTolerance,
    const PhysConst &pc = PhysConst{}, int orbitalL = 0,
    std::vector<RetainedState> *states = nullptr, double diagonalFloor = 0.0);

// Cross-basis spin-isospin blocks between two explicit sector bases of the
// same A (plan sec. 2 rectangular block convention):
//   <bra_i | T | ket_j>
// for the identity, a pair spin-isospin projector P^{s}_{pair}P^{t}_{pair},
// or a signed particle permutation action.
std::vector<double> spinIsospinOverlap(const SpinIsospinSpace &bra,
                                       const SpinIsospinSpace &ket);
std::vector<double> spinIsospinPairProjector(const SpinIsospinSpace &bra,
                                             const SpinIsospinSpace &ket,
                                             int pair, int s, int t);
std::vector<double> spinIsospinPermutation(const SpinIsospinSpace &bra,
                                           const SpinIsospinSpace &ket,
                                           const std::vector<int> &permutation,
                                           bool signedAction);

// Cross-sector pair spin rank-2 tensor (P5-3a, CG_FewBody [eq:pair-tensor]):
//   <bra_a| S^{c}_{pair} |ket_b>  (bra.dim x ket.dim, complex, row-major)
// for the five real solid-harmonic components c = 0..4; the pair index is
// in Geometry's lexicographic order. Valid for arbitrary M_S, M_T sectors
// of the same A; Hermitian across sectors.
std::vector<std::complex<double>>
spinIsospinPairTensor(const SpinIsospinSpace &bra, const SpinIsospinSpace &ket,
                      int pair, int component);

// Pair-local quadratic transition between an L=0 (bra) and an L=2 (ket)
// explicit sector (P4b-3c): the inserted operator is
//   L1(X) L2(X) exp(-kappa (n^T X)^2 / 2)
// with n = pairDirection (Jacobi space) and kappa = 0 disabled (a plain
// quadratic insertion such as the mass quadrupole; kappa = 4 is the local
// pair Gaussian in X/R units). weight is the Cartesian w of the L=2 ket
// (usually solidHarmonicWeight(0)).
struct OrbitalQuadraticInsertion {
  LinearForm first;
  LinearForm second;
  double kappa{0.0};
  std::array<double, 5> pairDirection{};
  CartesianWeight weight{};
};

// Primitive transition matrix between a scalar (L=0) bra sector and a
// quadratic (L=2) ket sector of the same A, row-major
//   (dimBra * braShapes) x (dimKet * ketShapes)
// with the signed A! permutation sum and the same per-shape normalization
// as buildExplicitSectorMatrices (CG_FewBody [eq:quadratic-cross]). The
// one-sided relative sum equals the full antisymmetrized block when the
// insertion belongs to a permutation-invariant total operator (sum the
// returned blocks over pairs/axes before applying the metric maps).
std::vector<double> explicitOrbitalTransition(
    int particles, const Basis &braBasis, const SpinIsospinSpace &braSpace,
    const Basis &ketBasis, const SpinIsospinSpace &ketSpace,
    const OrbitalQuadraticInsertion &insertion);

} // namespace gausscode

#endif
