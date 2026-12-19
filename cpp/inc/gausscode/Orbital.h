#ifndef GAUSSCODE_ORBITAL_H
#define GAUSSCODE_ORBITAL_H

#include <array>

namespace gausscode {

// L=2 orbital (global-vector) primitives of P4b-3b: Gaussian moments of
// quadratic polynomial prefactors in the 3d-dimensional intrinsic space
// (d = A - 1 Jacobi axes k, Cartesian components alpha in {0=x,1=y,2=z}).
// CG_FewBody [eq:quadratic-primitive], [eq:wick-moment],
// [eq:quadratic-ops], [eq:quadratic-cross].
//
// A linear form is L(X) = sum_k a_k X_{k,alpha}. A quadratic global-vector
// primitive is
//   g_{B,u,w}(X) = Q_{u,w}(X) exp(-tr(X^T B X)/2),
//   Q_{u,w}(X) = sum_{kl} sum_{ab} u_k u_l w_{ab} X_{ka} X_{lb},
// with symmetric Cartesian weight w; the five real L=2 solid harmonics
// are solidHarmonicWeight(0..4). All Gaussian averages below use the
// scalar-type covariance Sigma((k,alpha),(l,beta)) = delta_{ab} C_{kl}
// with C the inverse of the summed width matrix.
struct LinearForm {
  std::array<double, 5> a{}; // Jacobi-index coefficients (d <= 5)
  int alpha{0};              // Cartesian component 0, 1, 2
};

// Symmetric 3x3 Cartesian weight w, row-major. solidHarmonicWeight(c)
// returns the orthonormal real L=2 harmonics:
//   0: Y_20 ~ 2z^2 - x^2 - y^2
//   1: sqrt(2) Re Y_21 ~ xz,   2: sqrt(2) Im Y_21 ~ yz
//   3: sqrt(2) Re Y_22 ~ x^2-y^2,  4: sqrt(2) Im Y_22 ~ 2xy
using CartesianWeight = std::array<double, 9>;
CartesianWeight solidHarmonicWeight(int component);
CartesianWeight identityWeight();

// Build a linear form from a Jacobi-space vector a (d entries) and a
// Cartesian component alpha.
LinearForm makeLinearForm(const double *a, int alpha, int d);

// Gaussian average <L_1 ... L_m>_C of m linear forms (m even, m <= 6) by
// Wick's theorem over all pairings; odd m returns 0.
double gaussianFormMoment(const LinearForm *forms, int m, const double *C,
                          int d);

// Pair-local Gaussian exp(-(n^T X)^2 * kappa/2) (CG_FewBody
// [eq:local-pair]; kappa = 4 is exp(-r_ij^2/R^2) in X/R units). Writes
// the shifted inverse C' = C - kappa (C n)(C n)^T/(1 + kappa n^T C n) to
// cPrime and returns the determinant ratio (1 + kappa n^T C n)^(-3/2).
double shiftPairInverse(const double *C, const double *n, double kappa, int d,
                        double *cPrime);

// Mean <Q_{u,w}>_C of a quadratic primitive: the scalar (L=0)
// to quadratic (L=2) overlap; vanishes for traceless w (rotational
// orthogonality) and equals 3 u^T C u for w = I.
double quadraticMean(const double *uket, const double *wket, const double *C,
                     int d);

// P4b/Stage C L=1 linear global-vector primitive moment factors:
//   P_a(X) = sqrt(3/(4 pi)) (u^T X)_a G_B(X).
// The returned factors include the 3/(4 pi) harmonic normalization and are
// for one Cartesian component (different components are orthogonal).
double linearOverlap(const double *ubra, const double *uket, const double *C,
                     int d);
double linearKinetic(const double *Bbra, const double *ubra, const double *Bket,
                     const double *uket, const double *C, int d);
double linearRho(const double *ubra, const double *uket, const double *C,
                 int d);
double linearLineRho(const double *ubra, const double *uket, const double *a,
                     const double *C, int d);

// Quadratic primitive moment factors (without the dropped-prefactor
// normalization det(C)^(3/2)); bra = (Bbra, ubra, wbra), ket =
// (Bket, uket, wket), C the inverse of Bbra + Bket or of the pair-shifted
// sum. The kinetic factor is 1/2 sum_mu <d_mu Q' | d_mu Q> after
// integration by parts, i.e. T/(K N) of [eq:quadratic-ops].
double quadraticOverlap(const double *ubra, const double *wbra,
                        const double *uket, const double *wket, const double *C,
                        int d);
double quadraticKinetic(const double *Bbra, const double *ubra,
                        const double *wbra, const double *Bket,
                        const double *uket, const double *wket, const double *C,
                        int d);
double quadraticRho(const double *ubra, const double *wbra, const double *uket,
                    const double *wket, const double *C, int d);

// sum_{alpha} <Q' Q (a^T X_alpha)^2>_C: the one-body insertion of a
// Jacobi row a (e.g. the proton radius weight) in the L=2 sector.
double quadraticLineRho(const double *ubra, const double *wbra,
                        const double *uket, const double *wket, const double *a,
                        const double *C, int d);

// Rectangular scalar-to-quadratic transition factor <L1 L2 Q_{u,w}>_C;
// the bra is a scalar (L=0) primitive, the ket the quadratic primitive.
double scalarQuadraticTransition(const LinearForm &l1, const LinearForm &l2,
                                 const double *uket, const double *wket,
                                 const double *C, int d);

} // namespace gausscode

#endif
