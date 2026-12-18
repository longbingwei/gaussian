#ifndef GAUSSCODE_EFT_H
#define GAUSSCODE_EFT_H

#include "Momentum.h"

namespace gausscode {

// P5 pair-level EFT operators in the Y-projected NNTable convention
// (CG_FewBody [eq:gaussian-leg-regulator], [eq:derivative-contacts],
// [eq:sd-separable], [eq:ope-momentum]).
//
// Regulator: separable Gaussian on each external leg,
//   f_Lambda(p) = exp(-(p / Lambda)^power),  p in fm^-1,
// Lambda = lambdaMev / hbarC in fm^-1. power = 2 is the standard Gaussian
// regulator of the note; power = 4 matches the fdv2 gaussian4 presets and
// is only used to compare with producer tables.
struct EftRegulator {
  double lambdaMev{600.0};
  int power{2};
  double hbarC{197.3269804};
  double lambdaFm() const { return lambdaMev / hbarC; }
};

double eftRegulatorFactor(double pFm, const EftRegulator &regulator);

// Derivative-contact coefficients in the Y-projected kernel convention
// (MeV fm^n with momenta in fm^-1) and the Lyu et al. coefficient signs
// (plan sec. 7):
//   1S0 <- 1S0: C2s (p'^2 + p^2),
//   3S1 <- 3S1: C2t (p'^2 + p^2),
//   3P0 <- 3P0: CP0 p' p,
//   3D1 <- 3S1: -C2SD p'^2,   3S1 <- 3D1: -C2SD p^2.
// The note's [eq:derivative-contacts] and [eq:sd-separable] use the
// opposite mixing sign, C_SD^note = -C2SD, in otherwise identical
// conventions; a supplied matrix element already contains its sign.
struct EftContactCoefficients {
  double c2sMevFm5{0.0};
  double c2tMevFm5{0.0};
  double cp0MevFm4{0.0};
  double c2sdMevFm5{0.0};
};

struct EftOpeConstants {
  double gA{1.29};
  double fpiMev{92.4};
  double mpiMev{138.03};
};

// Derivative-contact table on the grid ([eq:derivative-contacts]): blocks
// 1S0, 3S1, 3P0, SD, DS and the zero D3D1 block; provenance preset
// "analytic-contacts", order 1, regulator "gaussian<power>".
NNTable eftContactTable(const RadialGrid &grid,
                        const EftContactCoefficients &coeff,
                        const EftRegulator &regulator);

// Static one-pion exchange in the Y-projected kernel convention
// ([eq:ope-momentum]):
//   -(hbar c)^3/(2 pi)^3 * gA^2/(4 fpi^2) * tau.tau
//     * (sigma_1.q)(sigma_2.q)/(q^2 + mu^2) * f(p') f(p),  q = p' - p,
// mu = mpi/(hbar c), with tau.tau = +1 (T=1) and -3 (T=0).
// part selects the central (q^2/3) sigma.sigma part, the traceless rank-two
// tensor part, or both. Blocks 1S0, 3S1, SD, DS, D3D1 (3S1-3D1 coupled at
// j=1, m=j); the projection is evaluated by direct angular quadrature with
// angularOrder Gauss-Legendre nodes in each polar cosine and 2*angularOrder
// azimuth nodes. Provenance preset "analytic-ope", order 0.
enum class EftOpePart { Both, Central, Tensor };

NNTable eftOpeTable(const RadialGrid &grid, const EftOpeConstants &constants,
                    const EftRegulator &regulator,
                    EftOpePart part = EftOpePart::Both, int angularOrder = 16);

} // namespace gausscode

#endif
