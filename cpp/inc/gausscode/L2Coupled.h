#ifndef GAUSSCODE_L2COUPLED_H
#define GAUSSCODE_L2COUPLED_H

#include <complex>
#include <vector>

namespace gausscode {

// P6d-3 (R61a): J-coupled L=2 partner-sector basis for Stage B
// (CG_FewBody [eq:l2-coupled-transform]). The
// product channels are (twoMSp, c) for the maximal partner spin S'=A/2
// (twoSp = particles) and the five real solid-harmonic components c=0..4,
// ordered by twoMSp ascending and then c. The transform coefficients give
// the coupled state |(L=2,S') J' M_J> in that orthonormal real product
// basis, using the complex spherical harmonics Y_{2m} and the standard
// solid-harmonic overlaps R(c,m) = <Y_{2m}|Z_c>.
struct L2ProductChannel {
  int twoSp{0};
  int twoMSp{0}; // doubled spin magnetic quantum number
  int c{0};      // real solid-harmonic component 0..4
};

struct L2CoupledTransform {
  int twoSp{0};
  int twoJ{0};  // doubled total angular momentum J'
  int twoMJ{0}; // doubled M_J (= reference twoMS)
  std::vector<L2ProductChannel> channels;
  // Coefficient of each product channel in the coupled ket
  // |(L=2,S') J' M_J>: u = re + i im.
  std::vector<double> re;
  std::vector<double> im;
};

// R(c,m) = <Y_{2m}|Z_c> = integral Y_{2m}* Z_c dOmega, c=0..4, m=-2..2.
std::complex<double> l2HarmonicOverlap(int component, int m);

// Phase s_c of the stored real L=2 component basis used by ExplicitTensor:
// s_c = i for c=2,4 (the yz and xy real harmonics) and 1 otherwise. In the
// unphased real-harmonic basis the D3D1 primitive matrix is the complex
// conjugate-phase transform M_stored(b,k) = conj(s_b) M_unphased(b,k) s_k.
std::complex<double> l2ComponentPhase(int component);

// Product channels for the maximal partner spin twoSp = particles.
std::vector<L2ProductChannel> l2ProductChannels(int particles, int twoSp);

// All J'-coupled transforms for fixed twoSp and twoMJ (|4-twoSp| <= twoJ
// <= 4+twoSp in steps of 2). Requires twoSp = particles (maximal S'=A/2,
// where each spin magnetic sector has a single spin state, so the
// spin-orbital coupling acts as a scalar on the isospin basis). Throws
// std::invalid_argument otherwise.
std::vector<L2CoupledTransform> l2CoupledTransforms(int particles, int twoSp,
                                                    int twoMJ);

} // namespace gausscode

#endif
