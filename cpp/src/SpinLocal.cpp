// Spin-local (A=3,4) Gaussian matrix elements in X/R units
// (CG_FewBody [eq:spin-units], [eq:internal-basis],
// [eq:antisymmetrizer]) and the P4a momentum-space NN contraction
// (CG_FewBody [eq:momentum-contraction], [eq:nn2b-adapter]).
#include "gausscode/SpinLocal.h"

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
// `left` is a diagonal/pair operator and `right` a permutation action.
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

// Closed-form inverse and determinant of a 2x2 or 3x3 row-major matrix.
// The spin-local assembly calls this in its innermost kernel loop, so it
// avoids LAPACK/Cholesky overhead for d=2,3 (pin against numpy.linalg).
double inverseDeterminant(const double *m, int d, double *inverse) {
  if (d == 2) {
    const double a = m[0], b = m[1], c = m[2], e = m[3];
    const double det = a * e - b * c;
    inverse[0] = e / det;
    inverse[1] = -b / det;
    inverse[2] = -c / det;
    inverse[3] = a / det;
    return det;
  }
  if (d == 3) {
    const double a = m[0], b = m[1], c = m[2];
    const double p = m[3], q = m[4], r = m[5];
    const double s = m[6], t = m[7], u = m[8];
    const double c00 = q * u - r * t;
    const double c01 = r * s - p * u;
    const double c02 = p * t - q * s;
    const double c10 = c * t - b * u;
    const double c11 = a * u - c * s;
    const double c12 = b * s - a * t;
    const double c20 = b * r - c * q;
    const double c21 = c * p - a * r;
    const double c22 = a * q - b * p;
    const double det = a * c00 + b * c01 + c * c02;
    inverse[0] = c00 / det;
    inverse[1] = c10 / det;
    inverse[2] = c20 / det;
    inverse[3] = c01 / det;
    inverse[4] = c11 / det;
    inverse[5] = c21 / det;
    inverse[6] = c02 / det;
    inverse[7] = c12 / det;
    inverse[8] = c22 / det;
    return det;
  }
  throw std::invalid_argument(
      "inverseDeterminant supports 2x2 and 3x3 matrices");
}

// Assemble the spin-local A=3,4 matrices in the 4n-dimensional internal
// basis (index 4*shape+component; see SpinLocal.h). Widths are dimensionless
// X/R matrices; returned overlaps/kinetic/rho/central/spin (and the triton
// proton insertion) are in the legacy spin_local.build_matrices convention.
SpinMatrices buildSpinMatrices(int particles, const Basis &basis) {
  const int A = particles, d = A - 1, n = basis.shapes;
  if (A != 3 && A != 4)
    throw std::invalid_argument("The spin-local assembly supports A=3,4");
  if (basis.particles != A || basis.dim != d)
    throw std::invalid_argument("basis dimensions do not match particles");
  if (n < 1 || (int)basis.widths.size() != n * d * d)
    throw std::invalid_argument("basis arrays do not match shapes");
  const InternalAlgebra alg = internalAlgebra(A);
  const Geometry geo(A);
  const auto &jac = geo.jacobiT(); // row i of the Jacobi matrix J^T
  const int npair = alg.pairs;
  const int nperm = (int)alg.labels.size();
  const double *T = alg.internal.data();

  // Pair factors: 2 n_ij n_ij^T in Jacobi space (edges = roots outer roots
  // with |roots| = sqrt(2)); used for the central Gaussian pair overlap.
  std::vector<double> edges((size_t)npair * d * d);
  for (int p = 0; p < npair; ++p) {
    const double *nn = &geo.directions()[(size_t)p * d];
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b)
        edges[(size_t)p * d * d + a * d + b] = 2.0 * nn[a] * nn[b];
  }

  // Triton proton insertions I_spin x (isospin^T diag(proton) isospin)
  // (CG_FewBody [eq:point-proton]) and the Jacobi weights (J e_i) outer
  // (J e_i) needed for the proton radius expectation.
  std::vector<Mat4> protonOperators;
  std::vector<double> protonWeights((size_t)A * d * d, 0.0);
  if (A == 3) {
    for (int e = 0; e < A; ++e) {
      double iso[4] = {0.0, 0.0, 0.0, 0.0};
      for (size_t code = 0; code < alg.words.size(); ++code) {
        const double mask = 1.0 - alg.words[code][e]; // 0 = proton
        if (mask == 0.0)
          continue;
        const auto &c = alg.coupled[code];
        for (int a = 0; a < 2; ++a)
          for (int b = 0; b < 2; ++b)
            iso[a * 2 + b] += c[a] * mask * c[b];
      }
      Mat4 op{};
      for (int a = 0; a < 2; ++a)
        for (int c = 0; c < 2; ++c)
          for (int b = 0; b < 2; ++b)
            for (int dd = 0; dd < 2; ++dd)
              op[(2 * a + c) * 4 + (2 * b + dd)] =
                  (a == b ? 1.0 : 0.0) * iso[c * 2 + dd];
      protonOperators.push_back(op);
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b)
          protonWeights[(size_t)e * d * d + a * d + b] =
              jac[(size_t)e * d + a] * jac[(size_t)e * d + b];
    }
  }

  // Per-shape determinants, traces and B^2 caches used by the cumulative
  // internal kernels (kinetic, rho^2 and the pair overlaps below).
  std::vector<double> dets(n), traces(n);
  std::vector<double> squares((size_t)n * d * d);
  for (int i = 0; i < n; ++i) {
    const double *B = &basis.widths[(size_t)i * d * d];
    double inv[9];
    dets[i] = inverseDeterminant(B, d, inv);
    double tr = 0.0;
    for (int a = 0; a < d; ++a)
      tr += B[a * d + a];
    traces[i] = tr;
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        double s = 0.0;
        for (int c = 0; c < d; ++c)
          s += B[a * d + c] * B[c * d + b];
        squares[(size_t)i * d * d + a * d + b] = s;
      }
  }
  const double factorial = A == 3 ? 6.0 : 24.0;

  // Rotation and internal kernels per permutation q: rotated widths
  // R = O B O^T, the permutation block, pair-spin blocks and proton blocks.
  std::vector<double> rotated((size_t)nperm * n * d * d);
  std::vector<std::array<double, 16>> blocks(nperm);
  std::vector<std::vector<std::array<double, 16>>> spinBlocks(
      nperm, std::vector<std::array<double, 16>>(npair));
  std::vector<std::vector<std::array<double, 16>>> protonBlocks(
      nperm, std::vector<std::array<double, 16>>(A));
  std::vector<Mat4> spinOperators(npair);
  // Product-basis representation of sigma_i . sigma_j (spin first, isospin
  // second); the isospin factors are analogous c == dd.
  for (int p = 0; p < npair; ++p) {
    Mat4 op{};
    const auto &s = alg.sigmaPairs[p];
    for (int a = 0; a < 2; ++a)
      for (int c = 0; c < 2; ++c)
        for (int b = 0; b < 2; ++b)
          for (int dd = 0; dd < 2; ++dd)
            op[(2 * a + c) * 4 + (2 * b + dd)] =
                s[a * 2 + b] * (c == dd ? 1.0 : 0.0);
    spinOperators[p] = op;
  }
  Mat4 identity{};
  for (int i = 0; i < 4; ++i)
    identity[i * 4 + i] = 1.0;
  for (int q = 0; q < nperm; ++q) {
    const auto &lab = alg.labels[q];
    // O[a][b] = sum_j J[a][p[j]] J[b][j] with J[a][i] = jac[i*d + a], i.e.
    // O = J^T P_q J ([eq:permutation-action]); rotate B by O on both sides.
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
      // Store O B O^T for ket shape k under permutation q.
      double *dst = &rotated[((size_t)q * n + k) * d * d];
      std::copy_n(R, d * d, dst);
    }
    // Project internal operators by INTERNAL^T (.) INTERNAL and tie them to
    // the signed spin x isospin permutation action P = sign * U x U.
    const Mat4 &P = alg.signedActions[q];
    blocks[q] = internalBlock(T, P.data(), identity.data());
    for (int p = 0; p < npair; ++p)
      spinBlocks[q][p] = internalBlock(T, spinOperators[p].data(), P.data());
    for (int e = 0; e < A; ++e)
      protonBlocks[q][e] = internalBlock(
          T,
          protonOperators.empty() ? identity.data() : protonOperators[e].data(),
          P.data());
  }

  const int N = 4 * n;
  const size_t size = (size_t)N * N;
  SpinMatrices out;
  out.particles = A;
  out.shapes = n;
  out.overlap.assign(size, 0.0);
  out.kinetic.assign(size, 0.0);
  out.rho.assign(size, 0.0);
  out.central.assign(size, 0.0);
  out.spin.assign(size, 0.0);
  if (A == 3)
    out.proton.assign(size, 0.0);

  // Only the lower triangle of shape pairs is accumulated; the upper block
  // is stored as the transpose and symmetrized at the end.
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j <= i; ++j) {
      // Primitive normalization prefactor det(2B)^(3/4) from both sides:
      // (2^d sqrt(det_i det_j))^(3/2); the 1/A! comes from the projector.
      const double pref =
          std::pow(std::pow(2.0, d) * std::sqrt(dets[i] * dets[j]), 1.5) /
          factorial;
      double bS[16] = {}, bT[16] = {}, bR[16] = {}, bC[16] = {}, bSpin[16] = {},
             bP[16] = {};
      for (int q = 0; q < nperm; ++q) {
        const double *rot = &rotated[((size_t)q * n + j) * d * d];
        double total[9], inv[9];
        for (int k = 0; k < d * d; ++k)
          total[k] = basis.widths[(size_t)i * d * d + k] + rot[k];
        // Gaussian overlap of bra width B_i and rotated ket B_j:
        // pref * det(B_i + O B_j O^T)^(-3/2); `inv` is the inverse sum used
        // by the kinetic, rho^2 and Gaussian pair factors below.
        const double det = inverseDeterminant(total, d, inv);
        const double ov = pref / std::pow(det, 1.5);
        double trinv = 0.0;
        for (int a = 0; a < d; ++a)
          trinv += inv[a * d + a];
        double sqinv = 0.0;
        for (int a = 0; a < d; ++a)
          for (int b = 0; b < d; ++b)
            sqinv += squares[(size_t)i * d * d + a * d + b] * inv[b * d + a];
        // Kinetic internal (T/K) factor from the Gaussian width trace; the
        // legacy spin-local kernel uses the coefficient 1.5 in the
        // dimensionless X/R variables.
        const double mom = 1.5 * (traces[i] - sqinv);
        double f[6] = {}, sumF = 0.0;
        for (int p = 0; p < npair; ++p) {
          const double *ed = &edges[(size_t)p * d * d];
          double dot = 0.0;
          for (int k = 0; k < d * d; ++k)
            dot += inv[k] * ed[k];
          f[p] = ov * std::pow(1.0 + 2.0 * dot, -1.5);
          sumF += f[p];
        }
        // central = sum_p ov * det_factor_p; rho^2 uses 3 * tr(inv) per
        // pair (s = rho^2/N of [eq:scalar]). Every slot is weighted by the
        // projected internal permutation block Q.
        const double *Q = blocks[q].data();
        for (int k = 0; k < 16; ++k) {
          bS[k] += ov * Q[k];
          bT[k] += (ov * mom) * Q[k];
          bR[k] += (3.0 * ov * trinv) * Q[k];
          bC[k] += sumF * Q[k];
        }
        for (int p = 0; p < npair; ++p) {
          const double *sp = spinBlocks[q][p].data();
          for (int k = 0; k < 16; ++k)
            bSpin[k] += f[p] * sp[k];
        }
        // Triton proton radius insertion: weight ov * 3 * n_e^T inv n_e
        // for each particle, with the internal isospin projector block.
        if (A == 3) {
          for (int e = 0; e < A; ++e) {
            const double *pw = &protonWeights[(size_t)e * d * d];
            double dot = 0.0;
            for (int k = 0; k < d * d; ++k)
              dot += inv[k] * pw[k];
            const double weight = ov * 3.0 * dot;
            const double *pp = protonBlocks[q][e].data();
            for (int k = 0; k < 16; ++k)
              bP[k] += weight * pp[k];
          }
        }
      }
      // Block (i, j) is b; block (j, i) is b^T (sequential for i == j,
      // as in spin_local.build_matrices). Each 4x4 block is indexed by
      // internal components a, c.
      auto store = [&](std::vector<double> &M, const double *b) {
        for (int a = 0; a < 4; ++a)
          for (int c = 0; c < 4; ++c) {
            M[(size_t)(4 * i + a) * N + (4 * j + c)] = b[a * 4 + c];
            M[(size_t)(4 * j + a) * N + (4 * i + c)] = b[c * 4 + a];
          }
      };
      store(out.overlap, bS);
      store(out.kinetic, bT);
      store(out.rho, bR);
      store(out.central, bC);
      store(out.spin, bSpin);
      if (A == 3)
        store(out.proton, bP);
    }
  }
  // Average roundoff-level asymmetry in the upper/lower blocks; the exact
  // matrices are real symmetric because the bra/ket sums are permutation
  // projected.
  auto symmetrize = [&](std::vector<double> &M) {
    for (int r = 0; r < N; ++r)
      for (int c = r + 1; c < N; ++c) {
        const double s = 0.5 * (M[(size_t)r * N + c] + M[(size_t)c * N + r]);
        M[(size_t)r * N + c] = s;
        M[(size_t)c * N + r] = s;
      }
  };
  symmetrize(out.overlap);
  symmetrize(out.kinetic);
  symmetrize(out.rho);
  symmetrize(out.central);
  symmetrize(out.spin);
  if (A == 3)
    symmetrize(out.proton);
  return out;
}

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
  std::vector<double> dets(n);
  for (int i = 0; i < n; ++i) {
    double inv[9];
    dets[i] = inverseDeterminant(&basis.widths[(size_t)i * d * d], d, inv);
  }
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
