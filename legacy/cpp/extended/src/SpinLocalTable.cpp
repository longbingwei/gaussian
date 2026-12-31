// Extended table kernel: P4a momentum-space NN potential in the A=3,4
// spin-local basis (CG_FewBody [eq:momentum-contraction],
// [eq:spectral-kernel], [eq:nn2b-adapter]).
#include "gausscode/extended/TableKernels.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

#include "gausscode/Geometry.h"
#include "gausscode/Internal.h"
#include "gausscode/Momentum.h"

namespace gausscode {

namespace {

using Mat4 = std::array<double, 16>;

// Transform a 4x4 internal operator to the coupled basis:
// INTERNAL^T (left @ right) INTERNAL, flattened row-major (16 entries).
std::array<double, 16> internalBlock(const double *internal, const double *left,
                                     const double *right) {
  Mat4 lr{};
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j) {
      double s = 0.0;
      for (int k = 0; k < 4; ++k)
        s += left[i * 4 + k] * right[k * 4 + j];
      lr[i * 4 + j] = s;
    }
  std::array<double, 16> out{};
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j) {
      double s = 0.0;
      for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b)
          s += internal[a * 4 + i] * lr[a * 4 + b] * internal[b * 4 + j];
      out[i * 4 + j] = s;
    }
  return out;
}

} // namespace

// P4a momentum-space NN potential in the spin-local basis (A=3,4): contract
// the table's 1S0 and 3S1 S-S blocks with the pair spin-isospin projectors
// P^{s=0}P^{t=1} and P^{s=1}P^{t=0} and the normalized spectral kernel of
// primitives (CG_FewBody [eq:momentum-contraction], [eq:spectral-kernel]).
// The spin-local widths are dimensionless X/R, so both bra and rotated ket
// widths are scaled by 1/rangeFm^2; the antisymmetrizer contributes 1/A!.
std::vector<double> momentumSpinLocalPotential(int particles,
                                               const Basis &basis,
                                               const NNTable &table,
                                               double rangeFm) {
  const int A = particles, d = A - 1, n = basis.shapes;
  if (A != 3 && A != 4)
    throw std::invalid_argument("momentumSpinLocalPotential supports A=3,4");
  if (basis.particles != A || basis.dim != d)
    throw std::invalid_argument("basis dimensions do not match particles");
  if (n < 1 || (int)basis.widths.size() != n * d * d)
    throw std::invalid_argument("basis arrays do not match shapes");
  if (!(rangeFm > 0.0))
    throw std::invalid_argument("range must be positive");
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np ||
      (int)table.s1s0.size() != np * np || (int)table.s3s1.size() != np * np)
    throw std::invalid_argument(
        "momentumSpinLocalPotential: table needs 1S0 and 3S1 blocks on the "
        "declared grid");
  const InternalAlgebra alg = internalAlgebra(A);
  const Geometry geo(A);
  const auto &jac = geo.jacobiT();
  const int npair = alg.pairs;
  const int nperm = (int)alg.labels.size();
  const double *T = alg.internal.data();

  // Pair spin-isospin projectors in the product basis (2*spin + isospin):
  // represent sigma_i.sigma_j and tau_i.tau_j as 4x4 matrices, form their
  // product, and combine with the identity to get the two rank projectors.
  // P^{s=0}P^{t=1} = (1 - sigma)(3 + tau)/16,
  // P^{s=1}P^{t=0} = (3 + sigma)(1 - tau)/16,
  // with sigma = sigma_i.sigma_j and tau = tau_i.tau_j.
  std::vector<Mat4> project1S0(npair), project3S1(npair);
  Mat4 identity{};
  for (int i = 0; i < 4; ++i)
    identity[i * 4 + i] = 1.0;
  for (int p = 0; p < npair; ++p) {
    const auto &s = alg.sigmaPairs[p];
    Mat4 sig{}, tau{};
    for (int a = 0; a < 2; ++a)
      for (int c = 0; c < 2; ++c)
        for (int b = 0; b < 2; ++b)
          for (int dd = 0; dd < 2; ++dd) {
            sig[(2 * a + c) * 4 + (2 * b + dd)] =
                s[a * 2 + b] * (c == dd ? 1.0 : 0.0);
            tau[(2 * a + c) * 4 + (2 * b + dd)] =
                (a == b ? 1.0 : 0.0) * s[c * 2 + dd];
          }
    Mat4 prod{};
    for (int a = 0; a < 4; ++a)
      for (int b = 0; b < 4; ++b) {
        double v = 0.0;
        for (int k = 0; k < 4; ++k)
          v += sig[a * 4 + k] * tau[k * 4 + b];
        prod[a * 4 + b] = v;
      }
    for (int k = 0; k < 16; ++k) {
      project1S0[p][k] =
          (3.0 * identity[k] + tau[k] - 3.0 * sig[k] - prod[k]) / 16.0;
      project3S1[p][k] =
          (3.0 * identity[k] - 3.0 * tau[k] + sig[k] - prod[k]) / 16.0;
    }
  }

  // Physical grid weights w_a p_a^2 and widths in fm^-2 (B/R^2): p and w
  // are in fm^-1/fm, while basis.widths hold the dimensionless X/R matrices.
  const double invR2 = 1.0 / (rangeFm * rangeFm);
  std::vector<double> wd((size_t)np);
  for (int a = 0; a < np; ++a)
    wd[a] = table.w[a] * table.p[a] * table.p[a];

  // Rotated ket widths (physical fm^-2) and projector blocks per permutation
  // and pair: O = J^T P_q J, R = O B O^T / R^2, and the internal projector
  // blocks INTERNAL^T (P_project (x) P_perm) INTERNAL.
  const double factorial = A == 3 ? 6.0 : 24.0;
  std::vector<double> rotated((size_t)nperm * n * d * d);
  std::vector<Mat4> blocks1S0((size_t)nperm * npair),
      blocks3S1((size_t)nperm * npair);
  for (int q = 0; q < nperm; ++q) {
    const auto &lab = alg.labels[q];
    double O[9] = {};
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        double s = 0.0;
        for (int j = 0; j < A; ++j)
          s += jac[(size_t)lab[j] * d + a] * jac[(size_t)j * d + b];
        O[a * d + b] = s;
      }
    for (int k = 0; k < n; ++k) {
      const double *B = &basis.widths[(size_t)k * d * d];
      double OB[9] = {}, R[9] = {};
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double s = 0.0;
          for (int c = 0; c < d; ++c)
            s += O[a * d + c] * B[c * d + b];
          OB[a * d + b] = s;
        }
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double s = 0.0;
          for (int c = 0; c < d; ++c)
            s += OB[a * d + c] * O[b * d + c];
          R[a * d + b] = s;
        }
      double *dst = &rotated[((size_t)q * n + k) * d * d];
      for (int z = 0; z < d * d; ++z)
        dst[z] = R[z] * invR2;
    }
    const Mat4 &P = alg.signedActions[q];
    for (int p = 0; p < npair; ++p) {
      blocks1S0[(size_t)q * npair + p] =
          internalBlock(T, project1S0[p].data(), P.data());
      blocks3S1[(size_t)q * npair + p] =
          internalBlock(T, project3S1[p].data(), P.data());
    }
  }

  // Bra widths in fm^-2; the spectral kernel is evaluated in the pair frame
  // of Geometry with the normalized-primitive convention (det(2B)^(3/4) per
  // side already inside pairSpectralKernel).
  std::vector<double> widthsPhys((size_t)n * d * d);
  for (size_t k = 0; k < widthsPhys.size(); ++k)
    widthsPhys[k] = basis.widths[k] * invR2;
  const auto &frames = geo.frames();
  const int N = 4 * n;
  std::vector<double> out((size_t)N * N, 0.0);

  for (int i = 0; i < n; ++i) {
    for (int j = 0; j <= i; ++j) {
      double b1[16] = {}, b3[16] = {};
      for (int q = 0; q < nperm; ++q) {
        for (int p = 0; p < npair; ++p) {
          // CG_FewBody [eq:spectral-kernel]: K(p',p) = norm * exp(-a p'^2
          // - b p^2 + c p'.p) after eliminating spectator momenta; the
          // diagonal l=0 projection is spectralKernelValue(sk, 0, ...).
          const SpectralKernel sk =
              pairSpectralKernel(&widthsPhys[(size_t)i * d * d],
                                 &rotated[((size_t)q * n + j) * d * d], d,
                                 &frames[(size_t)p * d * d], true);
          // Contract the table blocks with the product quadrature weights
          // d_a = w_a p_a^2 and the l=0 spectral kernel. A zero kernel
          // weight (or zero table value) is skipped for speed.
          double sum1 = 0.0, sum3 = 0.0;
          for (int a = 0; a < np; ++a) {
            const double pa = table.p[a];
            for (int b = 0; b < np; ++b) {
              const double k =
                  wd[a] * wd[b] * spectralKernelValue(sk, 0, pa, table.p[b]);
              if (k == 0.0)
                continue;
              sum1 += k * table.s1s0[(size_t)a * np + b];
              sum3 += k * table.s3s1[(size_t)a * np + b];
            }
          }
          // Weight the projected spin-isospin blocks by the contracted
          // table values and accumulate over stored ket entries and pairs.
          const Mat4 &m1 = blocks1S0[(size_t)q * npair + p];
          const Mat4 &m3 = blocks3S1[(size_t)q * npair + p];
          for (int k = 0; k < 16; ++k) {
            b1[k] += sum1 * m1[k];
            b3[k] += sum3 * m3[k];
          }
        }
      }
      // The normalized spectral kernel already carries the primitive
      // normalization prefactor; the antisymmetrizer gives 1/A!.
      double block[16];
      for (int k = 0; k < 16; ++k)
        block[k] = (b1[k] + b3[k]) / factorial;
      for (int a = 0; a < 4; ++a)
        for (int c = 0; c < 4; ++c) {
          out[(size_t)(4 * i + a) * N + (4 * j + c)] = block[a * 4 + c];
          out[(size_t)(4 * j + a) * N + (4 * i + c)] = block[c * 4 + a];
        }
    }
  }
  // Mirror lower-to-upper blocks and symmetrize roundoff asymmetry.
  for (int r = 0; r < N; ++r)
    for (int c = r + 1; c < N; ++c) {
      const double s = 0.5 * (out[(size_t)r * N + c] + out[(size_t)c * N + r]);
      out[(size_t)r * N + c] = s;
      out[(size_t)c * N + r] = s;
    }
  return out;
}

} // namespace gausscode
