#ifndef GAUSSCODE_EFT_H
#define GAUSSCODE_EFT_H

#include "gausscode/Angular.h"
#include "gausscode/Momentum.h"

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
// (MeV fm^5: each entry carries two momentum powers, momenta in fm^-1)
// and the Lyu et al. coefficient signs (plan sec. 7):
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
  double cp0MevFm5{0.0};
  double c2sdMevFm5{0.0};
};

struct EftOpeConstants {
  double gA{1.29};
  double fpiMev{92.4};
  double mpiMev{138.03};
};

// Derivative-contact table on the grid ([eq:derivative-contacts]): blocks
// 1S0, 3S1, 3P0, SD, DS and the zero D3D1 block; provenance preset
// "analytic-contacts", regulator "gaussian<power>". Placement in H0, W1
// or W2 is supplied by the operator inventory.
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
// azimuth nodes. Provenance preset "analytic-ope".
enum class EftOpePart { Both, Central, Tensor };

NNTable eftOpeTable(const RadialGrid &grid, const EftOpeConstants &constants,
                    const EftRegulator &regulator,
                    EftOpePart part = EftOpePart::Both, int angularOrder = 16);

// General static-OPE partial-wave projection (P4a-4, CG_FewBody
// [eq:ope-partial-waves]):
//   V^{sjt}_{l'l}(p', p) = int dOmega' dOmega Y^{jm*}_{l's}(p_hat')
//     <p_hat' s t|V_pi|p_hat s t> Y^{jm}_{ls}(p_hat)
// at the highest weight m = j, with unit-normalized spin-angular harmonics
// and tau.tau = +1 (t=1), -3 (t=0). Each requested PairChannel (l, s, j, t)
// automatically includes its tensor partner l +- 2 when the triangle rule
// allows it (components ordered with the smaller l first); an uncoupled
// channel yields one block (l, l), a coupled channel four blocks in the
// order (l0, l0), (l0, l1), (l1, l0), (l1, l1) with the bra first. The
// projection is evaluated by direct angular quadrature with angularOrder
// Gauss-Legendre nodes in each polar cosine and 3*angularOrder gamma nodes
// (the 1S0 and 3S1 l=0 diagonals use the closed form). Part split: Central
// is the (q^2/3) sigma_1.sigma_2 part (diagonal in l; for l=0 it equals
// the singlet), Tensor is Both - Central, Both is the full kernel.
struct EftOpeChannelBlock {
  int lp{0};
  int l{0};
  int s{0};
  int j{0};
  int t{0};
  std::vector<double> values;
};

std::vector<EftOpeChannelBlock>
eftOpeChannelBlocks(const RadialGrid &grid, const EftOpeConstants &constants,
                    const EftRegulator &regulator,
                    const std::vector<PairChannel> &channels,
                    EftOpePart part = EftOpePart::Both, int angularOrder = 16);

} // namespace gausscode

#endif
