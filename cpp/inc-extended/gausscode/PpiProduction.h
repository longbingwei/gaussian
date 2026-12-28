#ifndef GAUSSCODE_PPIPRODUCTION_H
#define GAUSSCODE_PPIPRODUCTION_H

#include <array>
#include <string>

#include "gausscode/Interaction.h"
#include "gausscode/Momentum.h"
#include "gausscode/OperatorInventory.h"

namespace gausscode {

// Production PPI-inspired fit (Gaussian regulator power 2, cutoff
// Lambda = 400 MeV). The two-body LECs are the legacy PPIG400 fit to
// Nijmegen partial-wave phase shifts stored in
// nnscat/src/pots/chengdu_data.f90 (ppi1s0_400_para, ppi3s1_400_para,
// ppi3p0_400_para); the raw momentum-space coefficients below use the
// fdv2/nnscat convention V_nn2b = C_s f(p') f(p), f(p) = exp(-p^2/Lambda^2),
// p in MeV, and are converted once to the gausscode Y-projected kernel
// convention V_Y = (hbar c)^3/m_N V_nn2b ([eq:nn2b-adapter]).
//
// The separable H0 pair strengths are equivalent to the fitted contacts
// C_s(1) with the normalized Gaussian projector of range
// R = 2 hbarC/Lambda = 0.986634902 fm; the H0 scalar 3NF strength is
// fitted to the triton binding energy B(3H) = 8.4818 MeV on the declared
// production trial basis (trialShapes(3, spin-local range R, 80 shapes,
// seed 38603), free space h0 = 0), with projector kappa = Lambda^2 in
// fm^-2. Its W1 FittedShift is fitted on the same basis so that
// E0 + E1 = -8.4818 MeV (the H0 3NF remains iterated in H0). The W1/W2
// contact arrays are retained verbatim so the production inventory and
// provenance record are self-contained.
struct PpiProductionFit {
  int cutoffMev{400};
  double hbarC{197.3269804};
  double massN{939.0};
  double rangeFm{0.0};
  double singletContactMevFm3{0.0};
  double tripletContactMevFm3{0.0};
  SeparablePairForce pairH0{};
  std::array<double, 6> singletCs{}; // 1S0 fitted Cs1..Cs6
  std::array<double, 9> tripletCs{}; // 3S1-3D1 fitted Cs1..Cs9
  std::array<double, 3> p30Cs{};     // 3P0 fitted Cs1..Cs3
  double threeBodyKappaFm2{0.0};
  double threeBodyStrengthMev{0.0};
  double threeBodyW1ShiftMev{0.0}; // W1 FittedShift delta strength
  std::string source;              // provenance string for inventory terms
};

// The production fit constants described above.
PpiProductionFit ppiProductionFit();

// Complete ordered PPI-inspired production inventory on `grid`:
//   H0: NNSinglet + NNTriplet (fitted PPIG400 separable pair) + Scalar3NF
//       (fitted to triton binding);
//   W1: FittedShift of Scalar3NF (`3nf-w1`, delta strength),
//       OPE central/tensor/3P0 (Gaussian power 2, Lambda = 400 MeV),
//       fitted shifts of the separable pair strengths (Cs2 constants)
//       and derivative contacts (Cs3 1S0/3S1 Q^2, Cs4 SD/3P0);
//   W2: full contact kernels for 1S0, 3S1, SD and 3P0 (Cs4..Cs9).
// Every term is marked fitted with a provenance source/regulator string.
// The returned inventory is ordered and validated; use
// sectorSpecFromInventory with a matching zero-strength spin-local spec
// whose force.terms contain the returned H0 3NF ForceTerm.
OperatorInventory ppiProductionInventory(const RadialGrid &grid,
                                         int angularOrder = 12);

} // namespace gausscode

#endif
