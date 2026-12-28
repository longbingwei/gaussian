#ifndef GAUSSCODE_DWAVE_H
#define GAUSSCODE_DWAVE_H

#include <vector>

#include "gausscode/Momentum.h"
#include "gausscode/PhysConst.h"

namespace gausscode {

// A=2 radial orbital Gaussian state in momentum space:
//   u_{B,l}(p) = N_{B,l} p^l exp(-p^2/B),
// normalized under the radial measure p^2 dp and multiplied by a unit-
// normalized spherical harmonic Y_{lm}(p_hat). Width B is in fm^-2 (the
// same Gaussian width convention as Basis); p is in fm^-1. l=0,1,2 are the
// P4b orbital channels.
struct PairOrbitalState {
  double width{0.0}; // B in fm^-2
  int l{0};
};

// Primitive radial operator matrices (row-major n x n) of an A=2 pair:
// overlap N, free kinetic T = K p^2, NN potential V (MeV) and rho^2.
struct PairOrbitalOperators {
  int shapes{0};
  std::vector<double> norm, kinetic, potential, rho;
};

struct PairOrbitalLevel {
  double energyMev{0.0};
  double matterRadiusFm{0.0};
};

// Analytic radial Gaussian orbital integrals (CG_FewBody
// [eq:radial-orbital]). They are diagonal in l and use
// I_m(alpha) = int_0^inf p^m exp(-alpha p^2) dp
//           = (1/2) alpha^(-(m+1)/2) Gamma((m+1)/2).
double radialOrbitalNorm(double width, int l);
double radialOrbitalValue(double width, int l, double p);
double radialOverlap(double widthA, int lA, double widthB, int lB);
double radialKinetic(double widthA, int lA, double widthB, int lB, double K);
double radialTrap(double widthA, int lA, double widthB, int lB);

// Build the primitive operators of an A=2 pair channel. Supported channels
// (twoS, twoJ, twoT):
//   (0,0,2) 1S0: l=0, block s1s0;
//   (2,2,0) 3S1-3D1: l in {0,2}, blocks s3s1/sd/ds/d3d1;
//   (2,0,2) 3P0: l=1, block p30 (the P4b control).
// The NN potential is contracted on the table's radial grid:
//   sum_ab w_a p_a^2 w_b p_b^2 u_{B',l'}(p_a) V_{l'l}(p_a,p_b)
//   u_{B,l}(p_b)
// (CG_FewBody [eq:radial-block]) with the table blocks already in the
// coupled radial partial-wave convention of [eq:momentum-contraction] and
// [eq:nn2b-adapter].
PairOrbitalOperators
pairOrbitalOperators(const std::vector<PairOrbitalState> &states,
                     const NNTable &table, int twoS, int twoJ, int twoT,
                     const PhysConst &pc = PhysConst{});

// Solve the retained generalized eigenproblem for one trap strength h0
// (hbar*omega0 in MeV) and return the lowest requested levels. The
// Hamiltonian is T + V + h0^2/(2K) rho^2; canonicalization uses
// overlapTolerance and the [eq:canonical-transform] map. A=2 matter radius
// is sqrt(<rho^2>/2).
std::vector<PairOrbitalLevel>
solvePairOrbital(const std::vector<PairOrbitalState> &states,
                 const NNTable &table, int twoS, int twoJ, int twoT,
                 double h0Mev, int levels, double overlapTolerance,
                 const PhysConst &pc = PhysConst{});

} // namespace gausscode

#endif
