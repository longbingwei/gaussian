// P5-2 many-body L=0 matrix elements of momentum-space pair operators in
// the explicit (S,T) sectors: pair spin-isospin projectors, signed
// permutation action and the normalized pair spectral kernel
// (CG_FewBody [eq:sector-momentum], [eq:singlet-pair-weights]).
#include "gausscode/ExplicitMomentum.h"

#include "gausscode/ExplicitTensor.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <tuple>
#include <vector>

#include "gausscode/Angular.h"
#include "gausscode/Cluster.h"
#include "gausscode/Geometry.h"
#include "gausscode/Orbital.h"
#include "gausscode/Projector.h"
#include "gausscode/Symmetry.h"

namespace gausscode {
namespace {

std::vector<double> multiply(const std::vector<double> &a,
                             const std::vector<double> &b, int n) {
  std::vector<double> out((size_t)n * n, 0.0);
  for (int r = 0; r < n; ++r)
    for (int c = 0; c < n; ++c) {
      double sum = 0.0;
      for (int m = 0; m < n; ++m)
        sum += a[(size_t)r * n + m] * b[(size_t)m * n + c];
      out[(size_t)r * n + c] = sum;
    }
  return out;
}

// Spatial rotation O_q of permutation lab: O = J P J^T, the same convention
// as ExplicitSpin.cpp and momentumSpinLocalPotential; the ket width is
// stored as O B O^T.
void permutationRotation(const std::vector<double> &jac,
                         const std::vector<int> &lab, int A, int d, double *O) {
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b) {
      double sum = 0.0;
      for (int j = 0; j < A; ++j)
        sum += jac[(size_t)lab[j] * d + a] * jac[(size_t)j * d + b];
      O[a * d + b] = sum;
    }
}

} // namespace

std::vector<double> momentumExplicitPairOperator(
    int particles, const Basis &basis, const SpinIsospinSpace &space,
    const NNTable &table, const std::vector<ExplicitPairTerm> &terms) {
  const int A = particles, d = A - 1, n = basis.shapes;
  if (A < 2 || A > 4)
    throw std::invalid_argument(
        "momentumExplicitPairOperator supports A=2,3,4");
  if (basis.particles != A || basis.dim != d)
    throw std::invalid_argument(
        "momentumExplicitPairOperator: basis dimensions do not match");
  if (space.particles != A)
    throw std::invalid_argument(
        "momentumExplicitPairOperator: sector particles do not match");
  if (n < 1 || (int)basis.widths.size() != n * d * d)
    throw std::invalid_argument(
        "momentumExplicitPairOperator: basis arrays do not match shapes");
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument(
        "momentumExplicitPairOperator: inconsistent table grid");
  for (int a = 0; a < np; ++a)
    if (!(std::isfinite(table.p[a]) && std::isfinite(table.w[a]) &&
          table.p[a] > 0.0 && table.w[a] > 0.0))
      throw std::invalid_argument(
          "momentumExplicitPairOperator: invalid table grid");

  // Validate every term and keep the active (nonzero-strength) blocks
  // weighted by their strength.
  struct ActiveTerm {
    const std::vector<double> *block;
    int l, s, t;
    std::vector<double> vblock; // strength * block(a, b)
  };
  std::vector<ActiveTerm> active;
  for (const ExplicitPairTerm &term : terms) {
    if (term.s < 0 || term.s > 1 || term.t < 0 || term.t > 1)
      throw std::invalid_argument(
          "momentumExplicitPairOperator: pair spin/isospin must be 0 or 1");
    if (term.l < 0)
      throw std::invalid_argument(
          "momentumExplicitPairOperator: pair angular momentum must be >= 0");
    if (!std::isfinite(term.strength))
      throw std::invalid_argument(
          "momentumExplicitPairOperator: non-finite strength");
    if (!term.table || (int)term.table->p.size() != np ||
        (int)term.table->w.size() != np || term.table->p != table.p ||
        term.table->w != table.w)
      throw std::invalid_argument(
          "momentumExplicitPairOperator: term block grid does not match table");
    if (!term.block || term.block->empty() ||
        (int)term.block->size() != np * np)
      throw std::invalid_argument(
          "momentumExplicitPairOperator: missing table block");
    for (double v : *term.block)
      if (!std::isfinite(v))
        throw std::invalid_argument(
            "momentumExplicitPairOperator: non-finite table value");
    if (term.strength == 0.0)
      continue;
    ActiveTerm a;
    a.block = term.block;
    a.l = term.l;
    a.s = term.s;
    a.t = term.t;
    a.vblock.resize((size_t)np * np);
    for (size_t z = 0; z < a.vblock.size(); ++z)
      a.vblock[z] = term.strength * (*term.block)[z];
    active.push_back(std::move(a));
  }
  const int na = (int)active.size();

  const Geometry geo(A);
  const auto &frames = geo.frames();
  const auto &jac = geo.jacobiT();
  const int npair = geo.nPairs();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const int dim = space.dim;
  const int N = dim * n;
  const int d2 = dim * dim;

  // Rotated ket widths for every permutation q and ket shape j.
  std::vector<double> rotated((size_t)nperm * n * d * d);
  for (int q = 0; q < nperm; ++q) {
    double O[25] = {};
    permutationRotation(jac, sw.labels[q], A, d, O);
    for (int j = 0; j < n; ++j) {
      const double *B = &basis.widths[(size_t)j * d * d];
      double OB[25] = {}, R[25] = {};
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += O[a * d + c] * B[c * d + b];
          OB[a * d + b] = sum;
        }
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += OB[a * d + c] * O[b * d + c];
          R[a * d + b] = sum;
        }
      std::copy_n(R, d * d, &rotated[((size_t)q * n + j) * d * d]);
    }
  }

  // Spin-isospin blocks P^s_k P^t_k * sgn(q) U_q for every active term,
  // permutation and pair (row-major dim x dim).
  std::vector<std::vector<double>> proj((size_t)4 * npair);
  std::vector<bool> haveProj(4, false);
  std::vector<std::vector<double>> permMat(nperm);
  for (int q = 0; q < nperm; ++q)
    permMat[q] = space.permutationMatrix(sw.labels[q], true);
  std::vector<std::vector<double>> blocks((size_t)na * nperm * npair);
  for (int ti = 0; ti < na; ++ti) {
    const int st = active[ti].s * 2 + active[ti].t;
    if (!haveProj[st]) {
      for (int k = 0; k < npair; ++k)
        proj[(size_t)st * npair + k] =
            space.pairProjector(k, active[ti].s, active[ti].t);
      haveProj[st] = true;
    }
    for (int q = 0; q < nperm; ++q)
      for (int k = 0; k < npair; ++k)
        blocks[((size_t)ti * nperm + q) * npair + k] =
            multiply(proj[(size_t)st * npair + k], permMat[q], dim);
  }

  // Radial measure d_a = w_a p_a^2 of the contraction, and the distinct
  // pair partial waves used by the active terms (one kernel buffer each).
  std::vector<double> wd((size_t)np);
  for (int a = 0; a < np; ++a)
    wd[a] = table.w[a] * table.p[a] * table.p[a];
  std::vector<int> ls;
  for (const ActiveTerm &a : active)
    ls.push_back(a.l);
  std::sort(ls.begin(), ls.end());
  ls.erase(std::unique(ls.begin(), ls.end()), ls.end());
  std::vector<int> termSlot((size_t)na);
  for (int ti = 0; ti < na; ++ti)
    termSlot[ti] = (int)(std::lower_bound(ls.begin(), ls.end(), active[ti].l) -
                         ls.begin());

  std::vector<double> out((size_t)N * N, 0.0);
#pragma omp parallel for schedule(dynamic, 1)
  for (int i = 0; i < n; ++i) {
    const double *Bi = &basis.widths[(size_t)i * d * d];
    std::vector<double> kernels((size_t)ls.size() * np * np);
    std::vector<double> acc((size_t)na * d2);
    for (int j = 0; j < n; ++j) {
      std::fill(acc.begin(), acc.end(), 0.0);
      for (int q = 0; q < nperm; ++q) {
        const double wq = sw.weights[q];
        const double *Rq = &rotated[((size_t)q * n + j) * d * d];
        for (int k = 0; k < npair; ++k) {
          // Normalized l-th spectral kernel on the pair grid:
          // d_a d_b N exp(-a p_a^2 - b p_b^2) 4 pi i_l(c p_a p_b)
          // (CG_FewBody [eq:spectral-kernel], [eq:spectral-angular]).
          const SpectralKernel sk =
              pairSpectralKernel(Bi, Rq, d, &frames[(size_t)k * d * d], true);
          for (size_t s = 0; s < ls.size(); ++s) {
            double *dst = &kernels[s * (size_t)np * np];
            for (int a = 0; a < np; ++a)
              for (int b = 0; b < np; ++b)
                dst[(size_t)a * np + b] =
                    wd[a] * wd[b] *
                    spectralKernelValue(sk, ls[s], table.p[a], table.p[b]);
          }
          for (int ti = 0; ti < na; ++ti) {
            const double *kern = &kernels[termSlot[ti] * (size_t)np * np];
            double sum = 0.0;
            for (size_t z = 0; z < (size_t)np * np; ++z)
              sum += active[ti].vblock[z] * kern[z];
            if (sum == 0.0)
              continue;
            const double coeff = wq * (double)(2 * active[ti].l + 1) * sum;
            const double *blk =
                &blocks[((size_t)ti * nperm + q) * npair + k][0];
            double *accT = &acc[(size_t)ti * d2];
            for (int z = 0; z < d2; ++z)
              accT[z] += coeff * blk[z];
          }
        }
      }
      for (int a = 0; a < dim; ++a)
        for (int b = 0; b < dim; ++b) {
          double v = 0.0;
          for (int ti = 0; ti < na; ++ti)
            v += acc[(size_t)ti * d2 + a * dim + b];
          out[(size_t)(dim * i + a) * N + (dim * j + b)] = v;
        }
    }
  }
  // Hermiticity: the pair-summed operator is symmetric; average roundoff
  // asymmetry as buildExplicitSectorMatrices does.
  for (int r = 0; r < N; ++r)
    for (int c = r + 1; c < N; ++c) {
      const double s = 0.5 * (out[(size_t)r * N + c] + out[(size_t)c * N + r]);
      out[(size_t)r * N + c] = s;
      out[(size_t)c * N + r] = s;
    }
  return out;
}

std::vector<double> momentumExplicitLinearPairOperator(
    int particles, const Basis &basis, const SpinIsospinSpace &space,
    const NNTable &table, const std::vector<ExplicitPairTerm> &terms,
    int component) {
  const int A = particles, d = A - 1, n = basis.shapes;
  if (component < 0 || component > 2)
    throw std::invalid_argument(
        "momentumExplicitLinearPairOperator: component must be 0..2");
  if (A < 2 || A > 4)
    throw std::invalid_argument(
        "momentumExplicitLinearPairOperator supports A=2,3,4");
  if (basis.particles != A || basis.dim != d)
    throw std::invalid_argument(
        "momentumExplicitLinearPairOperator: basis dimensions do not match");
  if (space.particles != A)
    throw std::invalid_argument(
        "momentumExplicitLinearPairOperator: sector particles do not match");
  if (n < 1 || (int)basis.widths.size() != n * d * d ||
      (int)basis.directions.size() != n * d)
    throw std::invalid_argument(
        "momentumExplicitLinearPairOperator: L=1 basis requires widths and "
        "directions matching shapes");
  if (terms.empty())
    return std::vector<double>((size_t)(space.dim * n) * (space.dim * n), 0.0);
  std::vector<ExplicitTensorTerm> tensorTerms;
  tensorTerms.reserve(terms.size());
  for (const ExplicitPairTerm &term : terms) {
    if (term.l != 0)
      throw std::invalid_argument(
          "momentumExplicitLinearPairOperator: only l = 0 (S-wave) table "
          "blocks are supported");
    tensorTerms.push_back(
        {term.block, 0, 0, term.s, term.s, term.t, term.strength, term.table});
  }
  std::vector<double> out = explicitPairWavePrimitiveLinearLinear(
      A, basis, space, basis, space, table, tensorTerms, component);
  const int N = space.dim * n;
  for (int r = 0; r < N; ++r)
    for (int c = r + 1; c < N; ++c) {
      const double sym =
          0.5 * (out[(size_t)r * N + c] + out[(size_t)c * N + r]);
      out[(size_t)r * N + c] = sym;
      out[(size_t)c * N + r] = sym;
    }
  return out;
}

PrimitiveApply explicitPairApply(int particles, const Basis &basis,
                                 const SpinIsospinSpace &space,
                                 const NNTable &table,
                                 const std::vector<ExplicitPairTerm> &terms) {
  const std::vector<double> op =
      momentumExplicitPairOperator(particles, basis, space, table, terms);
  const int N = space.dim * basis.shapes;
  return [op, N](const std::vector<double> &c) {
    if ((int)c.size() != N)
      throw std::invalid_argument("explicitPairApply: ket size mismatch");
    std::vector<double> out((size_t)N, 0.0);
    for (int r = 0; r < N; ++r) {
      double acc = 0.0;
      for (int col = 0; col < N; ++col)
        acc += op[(size_t)r * N + col] * c[(size_t)col];
      out[(size_t)r] = acc;
    }
    return out;
  };
}

namespace {

constexpr double kL2Pi = 3.14159265358979323846264338327950288;

// Scaled modified spherical Bessel combinations used by the L=2 diagonal
// quadratic pair kernel. With u = |x| >= 0:
//   s0 = e^{-u} i_0(u), p1 = e^{-u} i_0'(u), p2 = e^{-u} i_0''(u),
//   p1u = p1 / u (limit 1/3 at u = 0).
// Series for u < 0.5 (no cancellation of p2 - p1u at small u); closed forms
// from i_0(u) = (e^u - e^{-u})/(2u) for u >= 0.5 (overflow-safe).
void l2ScaledBessel(double u, double &s0, double &p1, double &p2, double &p1u) {
  if (u < 0.5) {
    const double u2 = u * u, u4 = u2 * u2, u6 = u4 * u2;
    const double em = std::exp(-u);
    s0 = em * (1.0 + u2 / 6.0 + u4 / 120.0 + u6 / 5040.0 + u6 * u2 / 362880.0);
    const double ipu = 1.0 / 3.0 + u2 / 30.0 + u4 / 840.0 + u6 / 45360.0;
    p1 = em * u * ipu;
    p2 = em * (1.0 / 3.0 + u2 / 10.0 + u4 / 168.0 + u6 / 6480.0);
    p1u = em * ipu;
  } else {
    const double e2 = std::exp(-2.0 * u);
    s0 = (1.0 - e2) / (2.0 * u);
    p1 = ((u - 1.0) + (u + 1.0) * e2) / (2.0 * u * u);
    p2 = s0 - 2.0 * p1 / u;
    p1u = p1 / u;
  }
}

// P6d-2 (R60): L=2 diagonal l=2 (D3D1) pair-orbital kernel on quadratic
// primitives. The pair spin-angular kernel of a (l'=l=2, s=1, j=1, t=0)
// block is
//   V(p',p) sum_{m_l'm_l m_s'm_s m} CG(2 m_l' 1 m_s'|1 m)
//     CG(2 m_l 1 m_s|1 m) Y_{2 m_l'}(n') Y*_{2 m_l}(n)
//     |s=1,m_s'><s=1,m_s| P^{t=0}.
// Acting on the quadratic primitives with component-0 weight w20, the
// axisymmetry about z restricts the pair spin transitions to diagonal
// m_s'=m_s (off-diagonal transitions vanish after the double angular
// average).  The orbital angular integrals are reduced to modified
// spherical Bessel functions by expanding the spectral Gaussian
// exp(x n'·n) = 4 pi sum_L i_L(x) Y_LM(n') Y*_LM(n) and projecting the 18
// monomials (1, n_a, n_a n_b, z, z n_a, z^2) against Y_{2m} and Y_{LM}.
// The projection tables are independent of the basis/grid and built once.

void d3d1GaussLegendre(int n, std::vector<double> &nodes,
                       std::vector<double> &weights) {
  nodes.resize((size_t)n);
  weights.resize((size_t)n);
  for (int i = 0; i < n; ++i) {
    double z = std::cos(kL2Pi * (i + 0.75) / (n + 0.5));
    for (int iter = 0; iter < 100; ++iter) {
      double p1 = 1.0, p2 = 0.0;
      for (int j = 1; j <= n; ++j) {
        const double p3 = p2;
        p2 = p1;
        p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
      }
      const double dp = n * (z * p1 - p2) / (z * z - 1.0);
      const double zNew = z - p1 / dp;
      if (std::fabs(zNew - z) < 1e-15) {
        z = zNew;
        break;
      }
      z = zNew;
    }
    double p1 = 1.0, p2 = 0.0;
    for (int j = 1; j <= n; ++j) {
      const double p3 = p2;
      p2 = p1;
      p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
    }
    const double dp = n * (z * p1 - p2) / (z * z - 1.0);
    nodes[(size_t)i] = z;
    weights[(size_t)i] = 2.0 / ((1.0 - z * z) * dp * dp);
  }
}

std::complex<double> d3d1SphericalHarmonic(int l, int m, const double *u) {
  if (l < 0 || l > 10 || std::abs(m) > l)
    throw std::invalid_argument("d3d1SphericalHarmonic: unsupported l or m");
  if (l == 0)
    return std::complex<double>(1.0 / std::sqrt(4.0 * kL2Pi), 0.0);
  if (l <= 2) {
    const std::complex<double> up(u[0], u[1]);
    const std::complex<double> um(u[0], -u[1]);
    if (l == 1) {
      if (m == 0)
        return std::complex<double>(std::sqrt(3.0 / (4.0 * kL2Pi)) * u[2], 0.0);
      if (m == 1)
        return -std::sqrt(3.0 / (8.0 * kL2Pi)) * up;
      return std::sqrt(3.0 / (8.0 * kL2Pi)) * um;
    }
    if (m == 0)
      return std::complex<double>(
          std::sqrt(5.0 / (16.0 * kL2Pi)) * (3.0 * u[2] * u[2] - 1.0), 0.0);
    if (m == 1)
      return -std::sqrt(15.0 / (8.0 * kL2Pi)) * u[2] * up;
    if (m == -1)
      return std::sqrt(15.0 / (8.0 * kL2Pi)) * u[2] * um;
    if (m == 2)
      return std::sqrt(15.0 / (32.0 * kL2Pi)) * up * up;
    return std::sqrt(15.0 / (32.0 * kL2Pi)) * um * um;
  }
  const double z = std::max(-1.0, std::min(1.0, u[2]));
  const double sinTheta = std::sqrt(std::max(0.0, 1.0 - z * z));
  const int am = std::abs(m);
  double pmm = 1.0;
  for (int k = 1; k <= am; ++k)
    pmm *= -(2.0 * k - 1.0) * sinTheta;
  double plm = 0.0;
  if (l == am) {
    plm = pmm;
  } else {
    double prev = pmm;
    double cur = z * (2.0 * am + 1.0) * pmm;
    for (int ll = am + 2; ll <= l; ++ll) {
      const double next =
          ((2.0 * ll - 1.0) * z * cur - (ll + am - 1.0) * prev) /
          (double)(ll - am);
      prev = cur;
      cur = next;
    }
    plm = cur;
  }
  double fact = 1.0;
  for (int k = l - am + 1; k <= l + am; ++k)
    fact /= (double)k;
  const double norm = std::sqrt((2.0 * l + 1.0) / (4.0 * kL2Pi) * fact);
  const double amp = norm * plm;
  const double phi = std::atan2(u[1], u[0]);
  const std::complex<double> pos(amp * std::cos((double)am * phi),
                                 amp * std::sin((double)am * phi));
  return m < 0 ? (am % 2 ? -std::conj(pos) : std::conj(pos)) : pos;
}

struct D3D1OrbitalCache {
  static constexpr int kLMax = 6;
  static constexpr int kMMax = 6;
  static constexpr int kBasis = 18;
  static constexpr int kMWidth = 2 * kMMax + 1;
  CartesianWeight w{};
  // k[((spinPair * (kLMax + 1) + L) * kBasis + p) * kBasis + q]
  // spinPair = spinPrime * 3 + spinKet; spin index 0,1,2 is m_s=+1,0,-1.
  std::array<std::complex<double>, 9 * (kLMax + 1) * kBasis * kBasis> k{};

  static size_t kIndex(int spinPair, int L, int p, int q) {
    return (((size_t)spinPair * (kLMax + 1) + (size_t)L) * kBasis + (size_t)p) *
               kBasis +
           (size_t)q;
  }

  explicit D3D1OrbitalCache(int component) : w(solidHarmonicWeight(component)) {
    const int nCos = 12, nPhi = 24;
    std::vector<double> x, wx;
    d3d1GaussLegendre(nCos, x, wx);
    std::vector<std::array<double, 3>> dirs;
    std::vector<double> weights;
    for (int ix = 0; ix < nCos; ++ix) {
      const double s =
          std::sqrt(std::max(0.0, 1.0 - x[(size_t)ix] * x[(size_t)ix]));
      for (int ip = 0; ip < nPhi; ++ip) {
        const double phi = 2.0 * kL2Pi * ip / nPhi;
        dirs.push_back({s * std::cos(phi), s * std::sin(phi), x[(size_t)ix]});
        weights.push_back(wx[(size_t)ix] * (2.0 * kL2Pi / nPhi));
      }
    }
    const int n = (int)dirs.size();
    std::vector<std::array<double, kBasis>> phi((size_t)n);
    std::vector<std::array<std::complex<double>, 5>> y2m((size_t)n);
    std::vector<std::array<std::complex<double>, (kLMax + 1) * kMWidth>> yL(
        (size_t)n);
    for (int iq = 0; iq < n; ++iq) {
      const double *u = dirs[(size_t)iq].data();
      double z = 0.0;
      for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
          z += w[(size_t)(a * 3 + b)] * u[a] * u[b];
      auto &ph = phi[(size_t)iq];
      ph[0] = 1.0;
      for (int a = 0; a < 3; ++a)
        ph[(size_t)(1 + a)] = u[a];
      for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
          ph[(size_t)(4 + a * 3 + b)] = u[a] * u[b];
      ph[13] = z;
      for (int a = 0; a < 3; ++a)
        ph[(size_t)(14 + a)] = z * u[a];
      ph[17] = z * z;
      for (int ml = -2; ml <= 2; ++ml)
        y2m[(size_t)iq][(size_t)(ml + 2)] = d3d1SphericalHarmonic(2, ml, u);
      for (int L = 0; L <= kLMax; ++L)
        for (int M = -L; M <= L; ++M)
          yL[(size_t)iq][(size_t)(L * kMWidth + M + kMMax)] =
              d3d1SphericalHarmonic(L, M, u);
    }
    // P[p][ml+2][L][M+Mmax] = int dOmega phi_p(n) Y_{2 ml}(n) Y_{L M}(n).
    std::vector<std::complex<double>> proj((size_t)kBasis * 5 * (kLMax + 1) *
                                           kMWidth);
    auto pIndex = [&](int p, int ml, int L, int M) {
      return (((size_t)p * 5 + (size_t)(ml + 2)) * (kLMax + 1) + (size_t)L) *
                 kMWidth +
             (size_t)(M + kMMax);
    };
    for (int iq = 0; iq < n; ++iq) {
      const double wt = weights[(size_t)iq];
      for (int p = 0; p < kBasis; ++p) {
        const double base = wt * phi[(size_t)iq][(size_t)p];
        if (base == 0.0)
          continue;
        for (int ml = -2; ml <= 2; ++ml) {
          const std::complex<double> b1 =
              base * y2m[(size_t)iq][(size_t)(ml + 2)];
          for (int L = 0; L <= kLMax; ++L)
            for (int M = -L; M <= L; ++M) {
              const std::complex<double> y =
                  yL[(size_t)iq][(size_t)(L * kMWidth + M + kMMax)];
              proj[pIndex(p, ml, L, M)] += b1 * y;
            }
        }
      }
    }
    static constexpr int kSpinM[3] = {1, 0, -1};
    for (int sp = 0; sp < 3; ++sp)
      for (int sk = 0; sk < 3; ++sk) {
        const int spinPair = sp * 3 + sk;
        const int msp = kSpinM[sp], msk = kSpinM[sk];
        for (int mlp = -2; mlp <= 2; ++mlp) {
          const int m = mlp + msp;
          if (std::abs(m) > 1)
            continue;
          const double cgb = clebschGordan(4, 2, 2 * mlp, 2 * msp, 2, 2 * m);
          if (cgb == 0.0)
            continue;
          for (int mlk = -2; mlk <= 2; ++mlk) {
            if (mlk + msk != m)
              continue;
            const double cgk = clebschGordan(4, 2, 2 * mlk, 2 * msk, 2, 2 * m);
            if (cgk == 0.0)
              continue;
            const double coeff = cgb * cgk;
            for (int L = 0; L <= kLMax; ++L) {
              for (int M = -L; M <= L; ++M) {
                for (int p = 0; p < kBasis; ++p) {
                  const std::complex<double> a = proj[pIndex(p, mlp, L, M)];
                  for (int q = 0; q < kBasis; ++q) {
                    const std::complex<double> b =
                        std::conj(proj[pIndex(q, mlk, L, M)]);
                    k[kIndex(spinPair, L, p, q)] += coeff * a * b;
                  }
                }
              }
            }
          }
        }
      }
  }
};

const D3D1OrbitalCache &d3d1Cache(int component) {
  static std::array<std::unique_ptr<D3D1OrbitalCache>, 5> cache;
  if (component < 0 || component > 4)
    throw std::invalid_argument("d3d1Cache: component must be 0..4");
  if (!cache[(size_t)component])
    cache[(size_t)component] = std::make_unique<D3D1OrbitalCache>(component);
  return *cache[(size_t)component];
}

// Fill the 18 x 18 coefficient matrix of the quadratic Wick polynomial
//   P_total = Q_i Q_j - 4 cov V_i^T w^2 V_j + 2 cov^2 tr(w^2)
// in the monomial basis (1, n_a, n_a n_b, z, z n_a, z^2) on the bra (p)
// and ket (q) pair directions. The vectors are
//   V_i = UI1 n + UI2 n', V_j = UJ1 n + UJ2 n',
//   Q_a = V_a^T w V_a,  with w = solidHarmonicWeight(0) and n, n' the
// ket/bra pair directions.
void fillD3D1WickPoly(double UI1, double UI2, double UJ1, double UJ2,
                      double cov, const CartesianWeight &w, double C[18][18]) {
  for (int p = 0; p < 18; ++p)
    for (int q = 0; q < 18; ++q)
      C[p][q] = 0.0;
  auto add = [&](int p, int q, double v) { C[p][q] += v; };
  struct QTerm {
    int p, q;
    double v;
  };
  auto qTerms = [&](double x1, double x2) {
    std::array<QTerm, 11> terms{};
    int nt = 0;
    terms[(size_t)nt++] = {0, 13, x1 * x1};
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b) {
        const double wab = w[(size_t)(a * 3 + b)];
        if (wab != 0.0)
          terms[(size_t)nt++] = {1 + a, 1 + b, 2.0 * x1 * x2 * wab};
      }
    terms[(size_t)nt++] = {13, 0, x2 * x2};
    return std::make_pair(terms, nt);
  };
  auto mulBasis = [](int p1, int p2) {
    if (p1 == 0)
      return p2;
    if (p2 == 0)
      return p1;
    if (p1 >= 1 && p1 <= 3 && p2 >= 1 && p2 <= 3)
      return 4 + (p1 - 1) * 3 + (p2 - 1);
    if (p1 == 13 && p2 == 13)
      return 17;
    if (p1 == 13 && p2 >= 1 && p2 <= 3)
      return 13 + p2;
    if (p2 == 13 && p1 >= 1 && p1 <= 3)
      return 13 + p1;
    throw std::logic_error("fillD3D1WickPoly: unsupported monomial product");
  };
  const auto qi = qTerms(UI1, UI2);
  const auto qj = qTerms(UJ1, UJ2);
  for (int a = 0; a < qi.second; ++a)
    for (int b = 0; b < qj.second; ++b) {
      const QTerm &ta = qi.first[(size_t)a];
      const QTerm &tb = qj.first[(size_t)b];
      add(mulBasis(ta.p, tb.p), mulBasis(ta.q, tb.q), ta.v * tb.v);
    }
  double W[9] = {};
  double w2 = 0.0;
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 3; ++b) {
      double s = 0.0;
      for (int c = 0; c < 3; ++c)
        s += w[(size_t)(a * 3 + c)] * w[(size_t)(c * 3 + b)];
      W[a * 3 + b] = s;
      w2 += w[(size_t)(a * 3 + b)] * w[(size_t)(a * 3 + b)];
    }
  const double f1 = -4.0 * cov;
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 3; ++b) {
      const double Wab = W[a * 3 + b];
      if (Wab == 0.0)
        continue;
      add(0, 4 + a * 3 + b, f1 * UI1 * UJ1 * Wab);
      add(4 + a * 3 + b, 0, f1 * UI2 * UJ2 * Wab);
      // n^T W n' = sum_ab n_a W_ab n'_b: bra linear b, ket linear a.
      add(1 + b, 1 + a, f1 * UI1 * UJ2 * Wab);
      // n'^T W n = sum_ab n'_a W_ab n_b: bra linear a, ket linear b.
      add(1 + a, 1 + b, f1 * UI2 * UJ1 * Wab);
    }
  add(0, 0, 2.0 * cov * cov * w2);
}

// The 30 nonzero entries of fillD3D1WickPoly for the fixed w20 weight.
constexpr int kD3D1Support[30][2] = {
    {0, 0},  {0, 4},   {0, 8},  {0, 12}, {0, 13},  {0, 17},  {1, 1},  {1, 14},
    {2, 2},  {2, 15},  {3, 3},  {3, 16}, {4, 0},   {4, 4},   {5, 5},  {6, 6},
    {7, 7},  {8, 0},   {8, 8},  {9, 9},  {10, 10}, {11, 11}, {12, 0}, {12, 12},
    {13, 0}, {13, 13}, {14, 1}, {15, 2}, {16, 3},  {17, 0}};

// Apply the pair spin-1 transition projector |1 m_s'><1 m_s| times the pair
// isospin t=0 projector to a product-basis word vector (spin word outer).
// msPrimeIndex/msIndex 0,1,2 correspond to m_s = +1, 0, -1.
std::vector<double> applyPairSpinIsospinTransition(const std::vector<double> &v,
                                                   int particles, int wc,
                                                   int pair, int msPrimeIndex,
                                                   int msIndex) {
  if ((int)v.size() != wc * wc)
    throw std::invalid_argument(
        "applyPairSpinIsospinTransition: vector size mismatch");
  int pi = -1, pj = -1, index = 0;
  for (int a = 0; a < particles && pi < 0; ++a)
    for (int b = a + 1; b < particles; ++b, ++index)
      if (index == pair) {
        pi = a;
        pj = b;
        break;
      }
  if (pi < 0)
    throw std::invalid_argument("applyPairSpinIsospinTransition: invalid pair");
  const int bitI = 1 << pi, bitJ = 1 << pj;
  std::vector<double> moved((size_t)wc * wc, 0.0);
  for (int sw = 0; sw < wc; ++sw) {
    const int bi = (sw >> pi) & 1, bj = (sw >> pj) & 1;
    int ketMs = -1;
    double ketCoef = 0.0;
    if (bi == 0 && bj == 0) {
      ketMs = 0; // m_s = +1
      ketCoef = 1.0;
    } else if (bi == 1 && bj == 1) {
      ketMs = 2; // m_s = -1
      ketCoef = 1.0;
    } else {
      ketMs = 1; // m_s = 0 (symmetric pair component; singlet killed)
      ketCoef = 1.0 / std::sqrt(2.0);
    }
    if (ketMs != msIndex)
      continue;
    const int bits00 = sw & ~bitI & ~bitJ;
    const int bits11 = bits00 | bitI | bitJ;
    const int bits01 = bits00 | bitJ;
    const int bits10 = bits00 | bitI;
    int sw1 = -1, sw2 = -1;
    double cs1 = 0.0, cs2 = 0.0;
    if (msPrimeIndex == 0) {
      sw1 = bits00;
      cs1 = ketCoef;
    } else if (msPrimeIndex == 2) {
      sw1 = bits11;
      cs1 = ketCoef;
    } else {
      sw1 = bits01;
      cs1 = ketCoef / std::sqrt(2.0);
      sw2 = bits10;
      cs2 = ketCoef / std::sqrt(2.0);
    }
    for (int iw = 0; iw < wc; ++iw) {
      const double a = v[(size_t)sw * wc + (size_t)iw];
      if (a == 0.0)
        continue;
      const int ci = (iw >> pi) & 1, cj = (iw >> pj) & 1;
      if (ci == cj)
        continue;
      const int iwSwap = iw ^ bitI ^ bitJ;
      // P^{t=0} = (|01>-|10>)(<01|-<10|)/2 on one pair.
      if (sw1 >= 0) {
        moved[(size_t)sw1 * wc + (size_t)iw] += a * cs1 * 0.5;
        moved[(size_t)sw1 * wc + (size_t)iwSwap] += a * cs1 * -0.5;
      }
      if (sw2 >= 0) {
        moved[(size_t)sw2 * wc + (size_t)iw] += a * cs2 * 0.5;
        moved[(size_t)sw2 * wc + (size_t)iwSwap] += a * cs2 * -0.5;
      }
    }
  }
  return moved;
}

std::vector<double> pairSpinIsospinBlock(const SpinIsospinSpace &space,
                                         int pair, int msPrimeIndex,
                                         int msIndex) {
  const int A = space.particles, wc = space.wordCount, dim = space.dim;
  if (A < 2 || A > 4 || (int)space.basis.size() != dim)
    throw std::invalid_argument("pairSpinIsospinBlock: invalid space");
  std::vector<double> out((size_t)dim * dim, 0.0);
  for (int col = 0; col < dim; ++col) {
    const std::vector<double> moved = applyPairSpinIsospinTransition(
        space.basis[(size_t)col], A, wc, pair, msPrimeIndex, msIndex);
    for (int row = 0; row < dim; ++row) {
      const std::vector<double> &br = space.basis[(size_t)row];
      double s = 0.0;
      for (int z = 0; z < wc * wc; ++z)
        s += br[(size_t)z] * moved[(size_t)z];
      out[(size_t)row * dim + col] = s;
    }
  }
  return out;
}

// Cross-space pair spin transition matrix rows = bra.dim, cols = ket.dim.
std::vector<double> pairSpinIsospinCrossBlock(const SpinIsospinSpace &bra,
                                              const SpinIsospinSpace &ket,
                                              int pair, int msPrimeIndex,
                                              int msIndex) {
  if (bra.particles != ket.particles || bra.wordCount != ket.wordCount)
    throw std::invalid_argument(
        "pairSpinIsospinCrossBlock: spin-isospin spaces do not match");
  const int A = bra.particles, wc = bra.wordCount;
  if ((int)bra.basis.size() != bra.dim || (int)ket.basis.size() != ket.dim)
    throw std::invalid_argument("pairSpinIsospinCrossBlock: invalid space");
  std::vector<double> out((size_t)bra.dim * ket.dim, 0.0);
  for (int col = 0; col < ket.dim; ++col) {
    const std::vector<double> moved = applyPairSpinIsospinTransition(
        ket.basis[(size_t)col], A, wc, pair, msPrimeIndex, msIndex);
    for (int row = 0; row < bra.dim; ++row) {
      const std::vector<double> &br = bra.basis[(size_t)row];
      double s = 0.0;
      for (int z = 0; z < wc * wc; ++z)
        s += br[(size_t)z] * moved[(size_t)z];
      out[(size_t)row * ket.dim + col] = s;
    }
  }
  return out;
}

// Pair-frame blocks of a width matrix B: a = (F B F^T)_{pair,pair},
// b = spectator-pair column, C = spectator block.
void pairFrameBlocks(const double *B, const double *F, int d, double &a,
                     double *b, double *C) {
  const int dm = d - 1;
  double Bf[25] = {};
  for (int r = 0; r < d; ++r)
    for (int c = 0; c < d; ++c) {
      double s = 0.0;
      for (int p = 0; p < d; ++p)
        for (int q = 0; q < d; ++q)
          s += F[r * d + p] * B[p * d + q] * F[c * d + q];
      Bf[r * d + c] = s;
    }
  a = Bf[(d - 1) * d + (d - 1)];
  for (int r = 0; r < dm; ++r)
    b[r] = Bf[r * d + (d - 1)];
  for (int r = 0; r < dm; ++r)
    for (int c = 0; c < dm; ++c)
      C[r * dm + c] = Bf[r * d + c];
}

// Pair-frame components of a direction vector u: spectator part uz and
// pair component us.
void pairFrameDirection(const double *u, const double *F, int d, double *uz,
                        double &us) {
  double uf[5] = {};
  for (int r = 0; r < d; ++r) {
    double s = 0.0;
    for (int p = 0; p < d; ++p)
      s += F[r * d + p] * u[p];
    uf[r] = s;
  }
  us = uf[d - 1];
  for (int r = 0; r < d - 1; ++r)
    uz[r] = uf[r];
}

} // namespace

std::vector<double> momentumExplicitQuadraticPairOperator(
    int particles, const Basis &basis, const SpinIsospinSpace &space,
    const NNTable &table, const std::vector<ExplicitPairTerm> &terms,
    int component) {
  const int A = particles, d = A - 1, n = basis.shapes;
  if (component < 0 || component > 4)
    throw std::invalid_argument(
        "momentumExplicitQuadraticPairOperator: solid-harmonic component "
        "must be 0..4");
  if (A < 2 || A > 4)
    throw std::invalid_argument(
        "momentumExplicitQuadraticPairOperator supports A=2,3,4");
  if (basis.particles != A || basis.dim != d)
    throw std::invalid_argument(
        "momentumExplicitQuadraticPairOperator: basis dimensions do not "
        "match");
  if (space.particles != A)
    throw std::invalid_argument(
        "momentumExplicitQuadraticPairOperator: sector particles do not "
        "match");
  if (n < 1 || (int)basis.widths.size() != n * d * d)
    throw std::invalid_argument(
        "momentumExplicitQuadraticPairOperator: basis arrays do not match "
        "shapes");
  if ((int)basis.directions.size() != n * d)
    throw std::invalid_argument(
        "momentumExplicitQuadraticPairOperator: L=2 basis requires "
        "directions");
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument(
        "momentumExplicitQuadraticPairOperator: inconsistent table grid");
  for (int a = 0; a < np; ++a)
    if (!(std::isfinite(table.p[a]) && std::isfinite(table.w[a]) &&
          table.p[a] > 0.0 && table.w[a] > 0.0))
      throw std::invalid_argument(
          "momentumExplicitQuadraticPairOperator: invalid table grid");

  // Validate every term and keep the weighted blocks. l = 0 terms are the
  // S-wave pair projectors; l = 2 terms are the diagonal D3D1 channel
  // (s = 1, j = 1, t = 0) with its full spin-angular kernel.
  struct ActiveTerm {
    int l, s, t;
    std::vector<double> vblock;
  };
  std::vector<ActiveTerm> active0, active2;
  for (const ExplicitPairTerm &term : terms) {
    if (term.s < 0 || term.s > 1 || term.t < 0 || term.t > 1)
      throw std::invalid_argument(
          "momentumExplicitQuadraticPairOperator: pair spin/isospin must be "
          "0 or 1");
    if (term.l != 0 && term.l != 2)
      throw std::invalid_argument(
          "momentumExplicitQuadraticPairOperator: only l = 0 (S-wave) and "
          "l = 2 (D3D1) table blocks enter the L=2 diagonal kernel");
    if (term.l == 2 && (term.s != 1 || term.t != 0))
      throw std::invalid_argument(
          "momentumExplicitQuadraticPairOperator: l = 2 requires the D3D1 "
          "channel (s = 1, j = 1, t = 0)");
    if (!std::isfinite(term.strength))
      throw std::invalid_argument(
          "momentumExplicitQuadraticPairOperator: non-finite strength");
    if (!term.table || (int)term.table->p.size() != np ||
        (int)term.table->w.size() != np || term.table->p != table.p ||
        term.table->w != table.w)
      throw std::invalid_argument(
          "momentumExplicitQuadraticPairOperator: term block grid does not "
          "match table");
    if (!term.block || term.block->empty() ||
        (int)term.block->size() != np * np)
      throw std::invalid_argument(
          "momentumExplicitQuadraticPairOperator: missing table block");
    for (double v : *term.block)
      if (!std::isfinite(v))
        throw std::invalid_argument(
            "momentumExplicitQuadraticPairOperator: non-finite table value");
    if (term.strength == 0.0)
      continue;
    ActiveTerm a;
    a.l = term.l;
    a.s = term.s;
    a.t = term.t;
    a.vblock.resize((size_t)np * np);
    for (size_t z = 0; z < a.vblock.size(); ++z)
      a.vblock[z] = term.strength * (*term.block)[z];
    if (term.l == 0)
      active0.push_back(std::move(a));
    else
      active2.push_back(std::move(a));
  }
  const int na0 = (int)active0.size();
  const int na2 = (int)active2.size();

  const Geometry geo(A);
  const auto &frames = geo.frames();
  const auto &jac = geo.jacobiT();
  const int npair = geo.nPairs();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const int dim = space.dim;
  const int N = dim * n;
  const int d2 = dim * dim;
  const int dm = d - 1;

  // Rotated ket widths and directions for every permutation and shape.
  std::vector<double> rotated((size_t)nperm * n * d * d);
  std::vector<double> rotatedU((size_t)nperm * n * d);
  for (int q = 0; q < nperm; ++q) {
    double O[25] = {};
    permutationRotation(jac, sw.labels[q], A, d, O);
    for (int j = 0; j < n; ++j) {
      const double *B = &basis.widths[(size_t)j * d * d];
      double OB[25] = {}, R[25] = {};
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += O[a * d + c] * B[c * d + b];
          OB[a * d + b] = sum;
        }
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += OB[a * d + c] * O[b * d + c];
          R[a * d + b] = sum;
        }
      std::copy_n(R, d * d, &rotated[((size_t)q * n + j) * d * d]);
      const double *u = &basis.directions[(size_t)j * d];
      double *ud = &rotatedU[((size_t)q * n + j) * d];
      for (int a = 0; a < d; ++a) {
        double sum = 0.0;
        for (int b = 0; b < d; ++b)
          sum += O[a * d + b] * u[b];
        ud[a] = sum;
      }
    }
  }

  std::vector<std::vector<double>> permMat(nperm);
  for (int q = 0; q < nperm; ++q)
    permMat[q] = space.permutationMatrix(sw.labels[q], true);

  // S-wave spin-isospin blocks P^s_k P^t_k * sgn(q) U_q for l = 0 terms.
  std::vector<std::vector<double>> proj((size_t)4 * npair);
  std::vector<bool> haveProj(4, false);
  std::vector<std::vector<double>> blocks0((size_t)na0 * nperm * npair);
  for (int ti = 0; ti < na0; ++ti) {
    const int st = active0[(size_t)ti].s * 2 + active0[(size_t)ti].t;
    if (!haveProj[(size_t)st]) {
      for (int k = 0; k < npair; ++k)
        proj[(size_t)st * npair + k] = space.pairProjector(
            k, active0[(size_t)ti].s, active0[(size_t)ti].t);
      haveProj[(size_t)st] = true;
    }
    for (int q = 0; q < nperm; ++q)
      for (int k = 0; k < npair; ++k)
        blocks0[((size_t)ti * nperm + q) * npair + k] =
            multiply(proj[(size_t)st * npair + k], permMat[(size_t)q], dim);
  }

  // D3D1 pair spin transition blocks times isospin t = 0 and the signed
  // permutation action for l = 2 terms. Component 0 is axisymmetric about
  // z, so only diagonal m_s transitions survive; other solid-harmonic
  // components need all nine (m_s' bra, m_s ket) transitions.
  const bool diagSpin = (component == 0);
  int spinPairs[9];
  int nSpinPairs = 0;
  if (diagSpin) {
    spinPairs[0] = 0; // m_s' = m_s = +1
    spinPairs[1] = 4; // m_s' = m_s = 0
    spinPairs[2] = 8; // m_s' = m_s = -1
    nSpinPairs = 3;
  } else {
    for (int i = 0; i < 9; ++i)
      spinPairs[i] = i;
    nSpinPairs = 9;
  }
  std::vector<std::vector<double>> spinDiag((size_t)npair * (size_t)nSpinPairs);
  std::vector<std::vector<double>> blocks2((size_t)na2 * nperm * npair *
                                           (size_t)nSpinPairs);
  if (na2 > 0) {
    for (int k = 0; k < npair; ++k)
      for (int si = 0; si < nSpinPairs; ++si) {
        const int sp = spinPairs[si] / 3, sk = spinPairs[si] % 3;
        spinDiag[(size_t)k * nSpinPairs + si] =
            pairSpinIsospinBlock(space, k, sp, sk);
      }
    for (int ti = 0; ti < na2; ++ti)
      for (int q = 0; q < nperm; ++q)
        for (int k = 0; k < npair; ++k)
          for (int si = 0; si < nSpinPairs; ++si)
            blocks2[(((size_t)ti * nperm + q) * npair + k) * nSpinPairs + si] =
                multiply(spinDiag[(size_t)k * nSpinPairs + si],
                         permMat[(size_t)q], dim);
  }
  const D3D1OrbitalCache *d3cache = nullptr;
  const CartesianWeight wComp =
      na2 > 0 ? solidHarmonicWeight(component) : CartesianWeight{};
  if (na2 > 0)
    d3cache = &d3d1Cache(component);

  // L=2 shape normalization scale sqrt(4 pi/15)/q with
  // q = (1/2) u^T B^-1 u per primitive shape (rotation invariant).
  std::vector<double> shapeScale((size_t)n);
  for (int k = 0; k < n; ++k) {
    const double *B = &basis.widths[(size_t)k * d * d];
    const double *u = &basis.directions[(size_t)k * d];
    double invB[25] = {};
    solveSymmetric(B, d, u, invB);
    double qv = 0.0;
    for (int a = 0; a < d; ++a)
      qv += 0.5 * u[a] * invB[a];
    if (!(qv > 0.0))
      throw std::invalid_argument(
          "momentumExplicitQuadraticPairOperator: degenerate L=2 direction");
    shapeScale[(size_t)k] = std::sqrt(4.0 * kL2Pi / 15.0) / qv;
  }
  std::vector<double> detB((size_t)n);
  for (int k = 0; k < n; ++k)
    detB[(size_t)k] = symmetricDeterminant(&basis.widths[(size_t)k * d * d], d);

  // Solid-harmonic weight w = Y_20 (traceless) and tr(w^2).
  const CartesianWeight w = solidHarmonicWeight(0);
  double w2 = 0.0;
  for (int z = 0; z < 9; ++z)
    w2 += w[z] * w[z];

  std::vector<double> wd((size_t)np);
  for (int a = 0; a < np; ++a)
    wd[a] = table.w[a] * table.p[a] * table.p[a];
  const double sqrt2 = std::sqrt(2.0);

  std::vector<double> out((size_t)N * N, 0.0);
#pragma omp parallel for schedule(dynamic, 1)
  for (int i = 0; i < n; ++i) {
    const double *Bi = &basis.widths[(size_t)i * d * d];
    const double *ui = &basis.directions[(size_t)i * d];
    std::vector<double> kernel((size_t)np * np);
    std::vector<double> acc0((size_t)na0 * d2);
    std::vector<double> acc2((size_t)na2 * d2);
    std::vector<double> acc2sum((size_t)na2 * (size_t)nSpinPairs);
    for (int j = 0; j < n; ++j) {
      std::fill(acc0.begin(), acc0.end(), 0.0);
      std::fill(acc2.begin(), acc2.end(), 0.0);
      for (int q = 0; q < nperm; ++q) {
        const double wq = sw.weights[q];
        const double *Bj = &rotated[((size_t)q * n + j) * d * d];
        const double *uj = &rotatedU[((size_t)q * n + j) * d];
        const double pairNorm =
            std::pow(std::pow(2.0, d) *
                         std::sqrt(detB[(size_t)i] * detB[(size_t)j]),
                     1.5) *
            shapeScale[(size_t)i] * shapeScale[(size_t)j];
        for (int k = 0; k < npair; ++k) {
          const double *F = &frames[(size_t)k * d * d];
          double ai = 0.0, aj = 0.0;
          double bi[5] = {}, bj[5] = {}, Ci[25] = {}, Cj[25] = {};
          double uzi[5] = {}, uzj[5] = {};
          double usi = 0.0, usj = 0.0;
          pairFrameBlocks(Bi, F, d, ai, bi, Ci);
          pairFrameBlocks(Bj, F, d, aj, bj, Cj);
          pairFrameDirection(ui, F, d, uzi, usi);
          pairFrameDirection(uj, F, d, uzj, usj);
          double aEff = 0.0, bEff = 0.0, cEff = 0.0;
          double coefAi = 0.0, coefBi = 0.0, coefAj = 0.0, coefBj = 0.0;
          double cov = 0.0;
          double norm = 0.0;
          if (dm == 0) {
            // A=2: no spectators; the S-wave pair kernel projects the pair
            // relative motion, orthogonal to the pure L=2 primitive.
            aEff = 1.0 / ai;
            bEff = 1.0 / aj;
            cEff = 0.0;
            const double rhoi = usi / ai;
            const double rhoj = usj / aj;
            coefAi = 0.0;
            coefBi = rhoi;
            coefAj = -rhoj;
            coefBj = 0.0;
            cov = 0.0;
            norm = pairNorm * std::pow(kL2Pi, -1.5) * std::pow(ai * aj, -1.5);
          } else {
            double Cri[25] = {}, Crj[25] = {}, Nmat[25] = {};
            for (int r = 0; r < dm; ++r)
              for (int c = 0; c < dm; ++c) {
                Cri[r * dm + c] = Ci[r * dm + c] - bi[r] * bi[c] / ai;
                Crj[r * dm + c] = Cj[r * dm + c] - bj[r] * bj[c] / aj;
                Nmat[r * dm + c] = Cri[r * dm + c] + Crj[r * dm + c];
              }
            const double detN = symmetricDeterminant(Nmat, dm);
            double xi[5] = {}, xj[5] = {};
            solveSymmetric(Nmat, dm, bi, xi);
            solveSymmetric(Nmat, dm, bj, xj);
            const double rhoi = usi / ai;
            const double rhoj = usj / aj;
            double wi[5] = {}, wj[5] = {}, xwi[5] = {}, xwj[5] = {};
            for (int r = 0; r < dm; ++r) {
              wi[r] = uzi[r] - rhoi * bi[r];
              wj[r] = uzj[r] - rhoj * bj[r];
            }
            solveSymmetric(Nmat, dm, wi, xwi);
            solveSymmetric(Nmat, dm, wj, xwj);
            double betaI[5] = {}, betaJ[5] = {};
            for (int r = 0; r < dm; ++r) {
              betaI[r] = xi[r] / ai;
              betaJ[r] = xj[r] / aj;
            }
            double alphaII = 0.0, alphaIJ = 0.0, alphaJJ = 0.0, alphaJI = 0.0;
            for (int r = 0; r < dm; ++r) {
              alphaII += wi[r] * betaI[r];
              alphaIJ += wi[r] * betaJ[r];
              alphaJJ += wj[r] * betaJ[r];
              alphaJI += wj[r] * betaI[r];
            }
            cov = 0.0;
            for (int r = 0; r < dm; ++r)
              cov += wi[r] * xwj[r];
            (void)alphaJJ;
            (void)alphaJI;
            coefAi = alphaIJ;
            coefBi = rhoi - alphaII;
            coefAj = alphaJJ - rhoj;
            coefBj = -alphaJI;
            double bMbI = 0.0, bMbJ = 0.0, bMbIJ = 0.0;
            for (int r = 0; r < dm; ++r) {
              bMbI += bi[r] * xi[r];
              bMbJ += bj[r] * xj[r];
              bMbIJ += bj[r] * xi[r];
            }
            aEff = 1.0 / ai + bMbI / (ai * ai);
            bEff = 1.0 / aj + bMbJ / (aj * aj);
            cEff = 2.0 * bMbIJ / (aj * ai);
            norm = pairNorm * std::pow(kL2Pi, -1.5) *
                   std::pow(ai * aj * detN, -1.5);
          }
          if (na0 > 0) {
            // Contract the S-wave pair kernel with the l = 0 table blocks.
            for (int a = 0; a < np; ++a) {
              const double pp = table.p[a];
              const double kappap = sqrt2 * pp;
              for (int b = 0; b < np; ++b) {
                const double p = table.p[b];
                const double kappa = sqrt2 * p;
                const double x = cEff * pp * p;
                const double u = std::fabs(x);
                double s0 = 0.0, p1 = 0.0, p2 = 0.0, p1u = 0.0;
                l2ScaledBessel(u, s0, p1, p2, p1u);
                const double sgnP1 = (x < 0.0) ? -p1 : p1;
                const double angA = (2.0 / 15.0) * s0;
                const double angB = (2.0 / 15.0) * (p2 - p1u);
                const double angC = (2.0 / 15.0) * sgnP1;
                const double angD = (2.0 / 15.0) * (p2 + 1.5 * p1u);
                const double UI1 = coefAi * kappa;
                const double UI2 = coefBi * kappap;
                const double UJ1 = coefAj * kappa;
                const double UJ2 = coefBj * kappap;
                const double a1 = UI1 * UI1, a2 = UI2 * UI2,
                             a3 = 2.0 * UI1 * UI2;
                const double b1 = UJ1 * UJ1, b2 = UJ2 * UJ2,
                             b3 = 2.0 * UJ1 * UJ2;
                const double c11 = a1 * b1, c22 = a2 * b2, c33 = a3 * b3;
                const double c12 = a1 * b2 + a2 * b1;
                const double c13 = a1 * b3 + a3 * b1;
                const double c23 = a2 * b3 + a3 * b2;
                const double crossW2 = -(4.0 / 3.0) * cov *
                                       ((UI1 * UJ1 + UI2 * UJ2) * s0 +
                                        (UI1 * UJ2 + UI2 * UJ1) * sgnP1);
                const double poly =
                    w2 * ((c11 + c22) * angA + c12 * angB + (c13 + c23) * angC +
                          c33 * angD + 2.0 * cov * cov * s0 + crossW2);
                const double expo = -aEff * pp * pp - bEff * p * p + u;
                kernel[(size_t)a * np + b] = wd[(size_t)a] * wd[(size_t)b] *
                                             4.0 * kL2Pi * norm *
                                             std::exp(expo) * poly;
              }
            }
            for (int ti = 0; ti < na0; ++ti) {
              double sum = 0.0;
              for (size_t z = 0; z < (size_t)np * np; ++z)
                sum += active0[(size_t)ti].vblock[z] * kernel[z];
              if (sum == 0.0)
                continue;
              const double coeff = wq * sum;
              const double *blk =
                  &blocks0[((size_t)ti * nperm + q) * npair + k][0];
              double *accT = &acc0[(size_t)ti * d2];
              for (int z = 0; z < d2; ++z)
                accT[z] += coeff * blk[z];
            }
          }
          if (na2 > 0) {
            // Contract the D3D1 spin-angular kernel with the l = 2 block.
            std::fill(acc2sum.begin(), acc2sum.end(), 0.0);
            for (int a = 0; a < np; ++a) {
              const double pp = table.p[a];
              const double kappap = sqrt2 * pp;
              for (int b = 0; b < np; ++b) {
                const double p = table.p[b];
                const double kappa = sqrt2 * p;
                const double UI1 = coefAi * kappa;
                const double UI2 = coefBi * kappap;
                const double UJ1 = coefAj * kappa;
                const double UJ2 = coefBj * kappap;
                const double x = cEff * pp * p;
                const double u = std::fabs(x);
                double Cmat[18][18];
                fillD3D1WickPoly(UI1, UI2, UJ1, UJ2, cov, wComp, Cmat);
                int supP[324], supQ[324];
                double supV[324];
                int nsup = 0;
                if (diagSpin) {
                  for (int e = 0; e < 30; ++e) {
                    const int pidx = kD3D1Support[e][0];
                    const int qidx = kD3D1Support[e][1];
                    const double ce = Cmat[pidx][qidx];
                    if (ce != 0.0) {
                      supP[nsup] = pidx;
                      supQ[nsup] = qidx;
                      supV[nsup] = ce;
                      ++nsup;
                    }
                  }
                } else {
                  for (int pidx = 0; pidx < 18; ++pidx)
                    for (int qidx = 0; qidx < 18; ++qidx) {
                      const double ce = Cmat[pidx][qidx];
                      if (ce != 0.0) {
                        supP[nsup] = pidx;
                        supQ[nsup] = qidx;
                        supV[nsup] = ce;
                        ++nsup;
                      }
                    }
                }
                std::complex<double> sumC[9] = {};
                for (int L = 0; L <= D3D1OrbitalCache::kLMax; ++L) {
                  const double sL = scaledModifiedSphericalBessel(L, x);
                  if (sL == 0.0)
                    continue;
                  for (int e = 0; e < nsup; ++e) {
                    const double wce = sL * supV[e];
                    for (int si = 0; si < nSpinPairs; ++si) {
                      sumC[si] +=
                          wce * d3cache->k[D3D1OrbitalCache::kIndex(
                                    spinPairs[si], L, supP[e], supQ[e])];
                    }
                  }
                }
                const double expo = -aEff * pp * pp - bEff * p * p + u;
                const double base = wd[(size_t)a] * wd[(size_t)b] * 4.0 *
                                    kL2Pi * norm * std::exp(expo);
                double kv[9];
                for (int si = 0; si < nSpinPairs; ++si)
                  kv[si] = base * sumC[si].real();
                for (int ti = 0; ti < na2; ++ti) {
                  const double vb =
                      active2[(size_t)ti].vblock[(size_t)a * np + b];
                  if (vb == 0.0)
                    continue;
                  for (int si = 0; si < nSpinPairs; ++si)
                    acc2sum[(size_t)ti * nSpinPairs + si] += vb * kv[si];
                }
              }
            }
            for (int ti = 0; ti < na2; ++ti) {
              for (int si = 0; si < nSpinPairs; ++si) {
                const double val = acc2sum[(size_t)ti * nSpinPairs + si];
                if (val == 0.0)
                  continue;
                const double coeff = wq * val;
                const double *blk =
                    &blocks2[(((size_t)ti * nperm + q) * npair + k) *
                                 nSpinPairs +
                             si][0];
                double *accT = &acc2[(size_t)ti * d2];
                for (int z = 0; z < d2; ++z)
                  accT[z] += coeff * blk[z];
              }
            }
          }
        }
      }
      for (int a = 0; a < dim; ++a)
        for (int b = 0; b < dim; ++b) {
          double v = 0.0;
          for (int ti = 0; ti < na0; ++ti)
            v += acc0[(size_t)ti * d2 + a * dim + b];
          for (int ti = 0; ti < na2; ++ti)
            v += acc2[(size_t)ti * d2 + a * dim + b];
          out[(size_t)(dim * i + a) * N + (dim * j + b)] = v;
        }
    }
  }
  // Hermiticity (the one-sided pair-summed operator is symmetric).
  for (int r = 0; r < N; ++r)
    for (int c = r + 1; c < N; ++c) {
      const double s = 0.5 * (out[(size_t)r * N + c] + out[(size_t)c * N + r]);
      out[(size_t)r * N + c] = s;
      out[(size_t)c * N + r] = s;
    }
  return out;
}

namespace {

constexpr int kD3D1MonoBasis = 35;
struct D3D1MonoExp {
  int e[3];
};

const std::array<D3D1MonoExp, kD3D1MonoBasis> &d3d1Monomials() {
  static const std::array<D3D1MonoExp, kD3D1MonoBasis> mons = [] {
    std::array<D3D1MonoExp, kD3D1MonoBasis> out{};
    int idx = 0;
    for (int deg = 0; deg <= 4; ++deg)
      for (int ex = 0; ex <= deg; ++ex)
        for (int ey = 0; ey <= deg - ex; ++ey) {
          const int ez = deg - ex - ey;
          out[(size_t)idx++] = {{ex, ey, ez}};
        }
    if (idx != kD3D1MonoBasis)
      throw std::logic_error("d3d1Monomials: unexpected monomial count");
    return out;
  }();
  return mons;
}

int d3d1MonoIndex(int ex, int ey, int ez) {
  if (ex < 0 || ey < 0 || ez < 0 || ex + ey + ez > 4)
    return -1;
  static const std::array<int, 125> table = [] {
    std::array<int, 125> t{};
    t.fill(-1);
    const auto &mons = d3d1Monomials();
    for (int i = 0; i < kD3D1MonoBasis; ++i)
      t[(size_t)(mons[(size_t)i].e[0] * 25 + mons[(size_t)i].e[1] * 5 +
                 mons[(size_t)i].e[2])] = i;
    return t;
  }();
  return table[(size_t)(ex * 25 + ey * 5 + ez)];
}

int d3d1MonoLinear(int a) {
  int e[3] = {0, 0, 0};
  e[a] = 1;
  const int idx = d3d1MonoIndex(e[0], e[1], e[2]);
  if (idx < 0)
    throw std::logic_error("d3d1MonoLinear: bad index");
  return idx;
}

int d3d1MonoQuad(int a, int b) {
  int e[3] = {0, 0, 0};
  ++e[a];
  ++e[b];
  const int idx = d3d1MonoIndex(e[0], e[1], e[2]);
  if (idx < 0)
    throw std::logic_error("d3d1MonoQuad: bad index");
  return idx;
}

int d3d1MonoMultiply(int p, int q) {
  const auto &mons = d3d1Monomials();
  const D3D1MonoExp &a = mons[(size_t)p];
  const D3D1MonoExp &b = mons[(size_t)q];
  const int idx =
      d3d1MonoIndex(a.e[0] + b.e[0], a.e[1] + b.e[1], a.e[2] + b.e[2]);
  if (idx < 0)
    throw std::logic_error("d3d1MonoMultiply: degree exceeds four");
  return idx;
}

// Universal monomial-basis D3D1 spin-angular projection cache:
//   K[spinPair,L,p,q] = sum_{m_l'm_l m M} CG(2m_l' 1 m_s'|1m)
//     CG(2m_l 1 m_s|1m) P[p,m_l',L,M] conj(P[q,m_l,L,M]),
// with the 35 symmetric monomials of degree <= 4 as single-sphere basis.
// It is independent of the quadratic weights.
struct D3D1MonomialCache {
  static constexpr int kLMax = 6;
  static constexpr int kMMax = 6;
  static constexpr int kMWidth = 2 * kMMax + 1;
  std::array<std::complex<double>,
             9 * (kLMax + 1) * kD3D1MonoBasis * kD3D1MonoBasis>
      k{};

  static size_t kIndex(int spinPair, int L, int p, int q) {
    return (((size_t)spinPair * (kLMax + 1) + (size_t)L) * kD3D1MonoBasis +
            (size_t)p) *
               kD3D1MonoBasis +
           (size_t)q;
  }

  D3D1MonomialCache() {
    const int nCos = 12, nPhi = 24;
    std::vector<double> x, wx;
    d3d1GaussLegendre(nCos, x, wx);
    std::vector<std::array<double, 3>> dirs;
    std::vector<double> weights;
    for (int ix = 0; ix < nCos; ++ix) {
      const double s =
          std::sqrt(std::max(0.0, 1.0 - x[(size_t)ix] * x[(size_t)ix]));
      for (int ip = 0; ip < nPhi; ++ip) {
        const double phi = 2.0 * kL2Pi * ip / nPhi;
        dirs.push_back({s * std::cos(phi), s * std::sin(phi), x[(size_t)ix]});
        weights.push_back(wx[(size_t)ix] * (2.0 * kL2Pi / nPhi));
      }
    }
    const int n = (int)dirs.size();
    const auto &mons = d3d1Monomials();
    std::vector<std::array<double, kD3D1MonoBasis>> phi((size_t)n);
    std::vector<std::array<std::complex<double>, 5>> y2m((size_t)n);
    std::vector<std::array<std::complex<double>, (kLMax + 1) * kMWidth>> yL(
        (size_t)n);
    for (int iq = 0; iq < n; ++iq) {
      const double *u = dirs[(size_t)iq].data();
      auto &ph = phi[(size_t)iq];
      for (int p = 0; p < kD3D1MonoBasis; ++p) {
        const auto &e = mons[(size_t)p].e;
        double v = 1.0;
        for (int c = 0; c < 3; ++c)
          for (int q = 0; q < e[c]; ++q)
            v *= u[c];
        ph[(size_t)p] = v;
      }
      for (int ml = -2; ml <= 2; ++ml)
        y2m[(size_t)iq][(size_t)(ml + 2)] = d3d1SphericalHarmonic(2, ml, u);
      for (int L = 0; L <= kLMax; ++L)
        for (int M = -L; M <= L; ++M)
          yL[(size_t)iq][(size_t)(L * kMWidth + M + kMMax)] =
              d3d1SphericalHarmonic(L, M, u);
    }
    std::vector<std::complex<double>> proj((size_t)kD3D1MonoBasis * 5 *
                                           (kLMax + 1) * kMWidth);
    auto pIndex = [&](int p, int ml, int L, int M) {
      return (((size_t)p * 5 + (size_t)(ml + 2)) * (kLMax + 1) + (size_t)L) *
                 kMWidth +
             (size_t)(M + kMMax);
    };
    for (int iq = 0; iq < n; ++iq) {
      const double wt = weights[(size_t)iq];
      for (int p = 0; p < kD3D1MonoBasis; ++p) {
        const double base = wt * phi[(size_t)iq][(size_t)p];
        if (base == 0.0)
          continue;
        for (int ml = -2; ml <= 2; ++ml) {
          const std::complex<double> b1 =
              base * y2m[(size_t)iq][(size_t)(ml + 2)];
          for (int L = 0; L <= kLMax; ++L)
            for (int M = -L; M <= L; ++M) {
              const std::complex<double> y =
                  yL[(size_t)iq][(size_t)(L * kMWidth + M + kMMax)];
              proj[pIndex(p, ml, L, M)] += b1 * y;
            }
        }
      }
    }
    static constexpr int kSpinM[3] = {1, 0, -1};
    for (int sp = 0; sp < 3; ++sp)
      for (int sk = 0; sk < 3; ++sk) {
        const int spinPair = sp * 3 + sk;
        const int msp = kSpinM[sp], msk = kSpinM[sk];
        for (int mlp = -2; mlp <= 2; ++mlp) {
          const int m = mlp + msp;
          if (std::abs(m) > 1)
            continue;
          const double cgb = clebschGordan(4, 2, 2 * mlp, 2 * msp, 2, 2 * m);
          if (cgb == 0.0)
            continue;
          for (int mlk = -2; mlk <= 2; ++mlk) {
            if (mlk + msk != m)
              continue;
            const double cgk = clebschGordan(4, 2, 2 * mlk, 2 * msk, 2, 2 * m);
            if (cgk == 0.0)
              continue;
            const double coeff = cgb * cgk;
            for (int L = 0; L <= kLMax; ++L)
              for (int M = -L; M <= L; ++M)
                for (int p = 0; p < kD3D1MonoBasis; ++p) {
                  const std::complex<double> a = proj[pIndex(p, mlp, L, M)];
                  for (int q = 0; q < kD3D1MonoBasis; ++q) {
                    const std::complex<double> b =
                        std::conj(proj[pIndex(q, mlk, L, M)]);
                    k[kIndex(spinPair, L, p, q)] += coeff * a * b;
                  }
                }
          }
        }
      }
  }
};

const D3D1MonomialCache &d3d1MonomialCache() {
  static const D3D1MonomialCache cache;
  return cache;
}

std::vector<double> multiplyRect(const std::vector<double> &A, int rows,
                                 int mid, const std::vector<double> &B,
                                 int cols) {
  std::vector<double> out((size_t)rows * cols, 0.0);
  for (int r = 0; r < rows; ++r)
    for (int c = 0; c < cols; ++c) {
      double s = 0.0;
      for (int k = 0; k < mid; ++k)
        s += A[(size_t)r * mid + k] * B[(size_t)k * cols + c];
      out[(size_t)r * cols + c] = s;
    }
  return out;
}

// R61b: bilinear cross-weight D3D1 structure cache. The Wick polynomial of
// momentumExplicitQuadraticD3D1WeightedPrimitive is bilinear in the bra/ket
// 3x3 quadratic weights and expands into 14 fixed structure polynomials
// (9 products of the three quadratic forms (n^T w n, n'^T w n, n'^T w n') of
// the bra and ket weights, 4 cross-term forms built from W = w_bra w_ket and
// the trace scalar). Contracting the universal monomial projection cache with
// these 14 polynomials once per call leaves a 14-term contraction in the
// radial grid loop.
struct CrossFormTerm {
  int p;
  int q;
  std::complex<double> c;
};
using CrossForm = std::vector<CrossFormTerm>;

void crossFormAdd(CrossForm &f, int p, int q, std::complex<double> c) {
  if (c != std::complex<double>(0.0, 0.0))
    f.push_back({p, q, c});
}

CrossForm crossKetQuad(const std::array<std::complex<double>, 9> &w) {
  CrossForm f;
  for (int a = 0; a < 3; ++a) {
    crossFormAdd(f, 0, d3d1MonoQuad(a, a), w[(size_t)(a * 3 + a)]);
    for (int b = a + 1; b < 3; ++b)
      crossFormAdd(f, 0, d3d1MonoQuad(a, b),
                   w[(size_t)(a * 3 + b)] + w[(size_t)(b * 3 + a)]);
  }
  return f;
}

CrossForm crossBraQuad(const std::array<std::complex<double>, 9> &w) {
  CrossForm f;
  for (int a = 0; a < 3; ++a) {
    crossFormAdd(f, d3d1MonoQuad(a, a), 0, w[(size_t)(a * 3 + a)]);
    for (int b = a + 1; b < 3; ++b)
      crossFormAdd(f, d3d1MonoQuad(a, b), 0,
                   w[(size_t)(a * 3 + b)] + w[(size_t)(b * 3 + a)]);
  }
  return f;
}

// n'^T w n = sum_ab w_ab n'_a n_b (p = bra linear a, q = ket linear b).
CrossForm crossBraLinKetLin(const std::array<std::complex<double>, 9> &w) {
  CrossForm f;
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 3; ++b)
      crossFormAdd(f, d3d1MonoLinear(a), d3d1MonoLinear(b),
                   w[(size_t)(a * 3 + b)]);
  return f;
}

// n^T w n' = sum_ab w_ab n_a n'_b (p = bra linear b, q = ket linear a).
CrossForm crossKetLinBraLin(const std::array<std::complex<double>, 9> &w) {
  CrossForm f;
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 3; ++b)
      crossFormAdd(f, d3d1MonoLinear(b), d3d1MonoLinear(a),
                   w[(size_t)(a * 3 + b)]);
  return f;
}

CrossForm crossFormMultiply(const CrossForm &a, const CrossForm &b) {
  CrossForm f;
  f.reserve(a.size() * b.size());
  for (const CrossFormTerm &ta : a)
    for (const CrossFormTerm &tb : b)
      crossFormAdd(f, d3d1MonoMultiply(ta.p, tb.p),
                   d3d1MonoMultiply(ta.q, tb.q), ta.c * tb.c);
  return f;
}

struct CrossStructureCache {
  static constexpr int kStructures = 14;
  static constexpr int kLMax = 6;
  std::array<std::complex<double>, 9 * (kLMax + 1) * kStructures> kc{};

  static size_t index(int spinPair, int L, int structure) {
    return ((size_t)spinPair * (kLMax + 1) + (size_t)L) * kStructures +
           (size_t)structure;
  }

  CrossStructureCache(const std::array<std::complex<double>, 9> &wBra,
                      const std::array<std::complex<double>, 9> &wKet) {
    std::array<CrossForm, 3> A = {crossKetQuad(wBra), crossBraLinKetLin(wBra),
                                  crossBraQuad(wBra)};
    std::array<CrossForm, 3> B = {crossKetQuad(wKet), crossBraLinKetLin(wKet),
                                  crossBraQuad(wKet)};
    std::vector<CrossForm> forms((size_t)kStructures);
    for (int r = 0; r < 3; ++r)
      for (int t = 0; t < 3; ++t)
        forms[(size_t)(r * 3 + t)] =
            crossFormMultiply(A[(size_t)r], B[(size_t)t]);
    std::array<std::complex<double>, 9> W{};
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b) {
        std::complex<double> sum(0.0, 0.0);
        for (int c = 0; c < 3; ++c)
          sum += wBra[(size_t)(a * 3 + c)] * wKet[(size_t)(c * 3 + b)];
        W[(size_t)(a * 3 + b)] = sum;
      }
    forms[9] = crossKetQuad(W);
    forms[10] = crossBraQuad(W);
    forms[11] = crossKetLinBraLin(W);
    forms[12] = crossBraLinKetLin(W);
    std::complex<double> tr(0.0, 0.0);
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b)
        tr += wBra[(size_t)(a * 3 + b)] * wKet[(size_t)(b * 3 + a)];
    forms[13] = {{0, 0, tr}};

    const D3D1MonomialCache &cache = d3d1MonomialCache();
    for (int st = 0; st < kStructures; ++st) {
      for (const CrossFormTerm &term : forms[(size_t)st]) {
        for (int sp = 0; sp < 9; ++sp)
          for (int L = 0; L <= kLMax; ++L)
            kc[index(sp, L, st)] +=
                term.c *
                cache.k[D3D1MonomialCache::kIndex(sp, L, term.p, term.q)];
      }
    }
  }
};

constexpr int kQuadPairMonoBasis = kD3D1MonoBasis;
constexpr int kQuadPairLMax = 10;
constexpr int kQuadPairMWidth = 2 * kQuadPairLMax + 1;

// Single-sphere monomial projections for general pair-wave quadratic
// transitions: P[p,ml,L,M] = int dOmega phi_p(n) Y_{l,ml}(n) Y_{L,M}(n).
// Built lazily per l (0..6); degree-4 monomials and L <= l+4 are needed
// for quadratic-quadratic kernels.
struct QuadraticPairSideProjection {
  int l{0};
  std::vector<std::complex<double>> p;
  explicit QuadraticPairSideProjection(int l_) : l(l_) {
    if (l < 0 || l > 6)
      throw std::invalid_argument(
          "QuadraticPairSideProjection: l must be 0..6");
    const int nCos = l <= 2 ? 12 : (l <= 4 ? 16 : 20);
    const int nPhi = l <= 2 ? 24 : (l <= 4 ? 32 : 40);
    const size_t total = (size_t)kQuadPairMonoBasis * (size_t)(2 * l + 1) *
                         (size_t)(kQuadPairLMax + 1) * (size_t)kQuadPairMWidth;
    p.assign(total, std::complex<double>(0.0, 0.0));
    std::vector<double> x, wx;
    d3d1GaussLegendre(nCos, x, wx);
    std::vector<std::array<double, 3>> dirs;
    std::vector<double> weights;
    for (int ix = 0; ix < nCos; ++ix) {
      const double st =
          std::sqrt(std::max(0.0, 1.0 - x[(size_t)ix] * x[(size_t)ix]));
      for (int ip = 0; ip < nPhi; ++ip) {
        const double phi = 2.0 * kL2Pi * ip / nPhi;
        dirs.push_back({st * std::cos(phi), st * std::sin(phi), x[(size_t)ix]});
        weights.push_back(wx[(size_t)ix] * (2.0 * kL2Pi / nPhi));
      }
    }
    const auto &mons = d3d1Monomials();
    auto idx = [&](int mono, int ml, int L, int M) -> size_t {
      return (((size_t)mono * (size_t)(2 * l + 1) + (size_t)(ml + l)) *
                  (size_t)(kQuadPairLMax + 1) +
              (size_t)L) *
                 (size_t)kQuadPairMWidth +
             (size_t)(M + kQuadPairLMax);
    };
    const int n = (int)dirs.size();
    std::vector<std::vector<std::complex<double>>> ylm(
        (size_t)n, std::vector<std::complex<double>>((size_t)(2 * l + 1)));
    std::vector<std::vector<std::complex<double>>> yL(
        (size_t)n, std::vector<std::complex<double>>(
                       (size_t)(kQuadPairLMax + 1) * (size_t)kQuadPairMWidth));
    std::vector<std::array<double, kQuadPairMonoBasis>> phi((size_t)n);
    for (int iq = 0; iq < n; ++iq) {
      const double *u = dirs[(size_t)iq].data();
      auto &ph = phi[(size_t)iq];
      for (int m = 0; m < kQuadPairMonoBasis; ++m) {
        const auto &e = mons[(size_t)m].e;
        double v = 1.0;
        for (int c = 0; c < 3; ++c)
          for (int q = 0; q < e[c]; ++q)
            v *= u[c];
        ph[(size_t)m] = v;
      }
      for (int ml = -l; ml <= l; ++ml)
        ylm[(size_t)iq][(size_t)(ml + l)] = d3d1SphericalHarmonic(l, ml, u);
      for (int L = 0; L <= kQuadPairLMax; ++L)
        for (int M = -L; M <= L; ++M)
          yL[(size_t)iq][(size_t)(L * kQuadPairMWidth + M + kQuadPairLMax)] =
              d3d1SphericalHarmonic(L, M, u);
    }
    for (int iq = 0; iq < n; ++iq) {
      const double wt = weights[(size_t)iq];
      if (wt == 0.0)
        continue;
      for (int mono = 0; mono < kQuadPairMonoBasis; ++mono) {
        const double base = wt * phi[(size_t)iq][(size_t)mono];
        if (base == 0.0)
          continue;
        for (int ml = -l; ml <= l; ++ml) {
          const std::complex<double> b1 =
              base * ylm[(size_t)iq][(size_t)(ml + l)];
          if (b1 == std::complex<double>(0.0, 0.0))
            continue;
          for (int L = 0; L <= kQuadPairLMax; ++L)
            for (int M = -L; M <= L; ++M)
              p[idx(mono, ml, L, M)] +=
                  b1 * yL[(size_t)iq]
                         [(size_t)(L * kQuadPairMWidth + M + kQuadPairLMax)];
        }
      }
    }
  }
  std::complex<double> at(int mono, int ml, int L, int M) const {
    const size_t z = ((((size_t)mono * (size_t)(2 * l + 1) + (size_t)(ml + l)) *
                           (size_t)(kQuadPairLMax + 1) +
                       (size_t)L) *
                          (size_t)kQuadPairMWidth +
                      (size_t)(M + kQuadPairLMax));
    return p[z];
  }
};

std::shared_ptr<const QuadraticPairSideProjection>
quadraticPairSideProjection(int l) {
  static std::mutex mutex;
  static std::array<std::shared_ptr<const QuadraticPairSideProjection>, 7>
      cache;
  if (l < 0 || l > 6)
    throw std::invalid_argument("quadraticPairSideProjection: l must be 0..6");
  std::lock_guard<std::mutex> lock(mutex);
  if (!cache[(size_t)l])
    cache[(size_t)l] = std::make_shared<QuadraticPairSideProjection>(l);
  return cache[(size_t)l];
}

// Universal quadratic-quadratic pair-wave angular cache for one pair
// channel (lp,l,s,j): K[spinPair,L,p,q] with 35 degree<=4 monomials per
// pair direction and spin transitions sp*sc+sk (sp/brs msPrime, sk/ket ms).
struct QuadraticPairKCache {
  int lp{0}, l{0}, s{0}, j{0}, sc{1}, spinCount{1}, Lmax{0};
  std::vector<std::complex<double>> k;
  QuadraticPairKCache(int lp_, int l_, int s_, int j_)
      : lp(lp_), l(l_), s(s_), j(j_) {
    sc = s == 1 ? 3 : 1;
    spinCount = sc * sc;
    Lmax = std::min(lp, l) + 4;
    if (Lmax > kQuadPairLMax)
      throw std::invalid_argument("QuadraticPairKCache: l too large");
    k.assign((size_t)spinCount * (size_t)(Lmax + 1) *
                 (size_t)kQuadPairMonoBasis * (size_t)kQuadPairMonoBasis,
             std::complex<double>(0.0, 0.0));
    const auto &pb = *quadraticPairSideProjection(lp);
    const auto &pk = *quadraticPairSideProjection(l);
    static constexpr int kSpinM[3] = {1, 0, -1};
    auto kind = [&](int si, int L, int p, int q) -> size_t {
      return ((((size_t)si * (size_t)(Lmax + 1) + (size_t)L) *
                   (size_t)kQuadPairMonoBasis +
               (size_t)p) *
                  (size_t)kQuadPairMonoBasis +
              (size_t)q);
    };
    for (int sp = 0; sp < sc; ++sp) {
      const int ma = s == 1 ? kSpinM[sp] : 0;
      for (int sk = 0; sk < sc; ++sk) {
        const int mb = s == 1 ? kSpinM[sk] : 0;
        const int si = sp * sc + sk;
        for (int mlp = -lp; mlp <= lp; ++mlp) {
          const int m = mlp + ma;
          if (std::abs(m) > j)
            continue;
          const double cgb =
              clebschGordan(2 * lp, 2 * s, 2 * mlp, 2 * ma, 2 * j, 2 * m);
          if (cgb == 0.0)
            continue;
          for (int mlk = -l; mlk <= l; ++mlk) {
            if (mlk + mb != m)
              continue;
            const double cgk =
                clebschGordan(2 * l, 2 * s, 2 * mlk, 2 * mb, 2 * j, 2 * m);
            if (cgk == 0.0)
              continue;
            const double fac = cgb * cgk;
            for (int L = 0; L <= Lmax; ++L) {
              for (int M = -L; M <= L; ++M) {
                std::array<std::complex<double>, kQuadPairMonoBasis> av{};
                std::array<std::complex<double>, kQuadPairMonoBasis> bv{};
                for (int p = 0; p < kQuadPairMonoBasis; ++p)
                  av[(size_t)p] = pb.at(p, mlp, L, M);
                for (int q = 0; q < kQuadPairMonoBasis; ++q)
                  bv[(size_t)q] = std::conj(pk.at(q, mlk, L, M));
                for (int p = 0; p < kQuadPairMonoBasis; ++p) {
                  if (av[(size_t)p] == std::complex<double>(0.0, 0.0))
                    continue;
                  for (int q = 0; q < kQuadPairMonoBasis; ++q) {
                    if (bv[(size_t)q] == std::complex<double>(0.0, 0.0))
                      continue;
                    k[kind(si, L, p, q)] += fac * av[(size_t)p] * bv[(size_t)q];
                  }
                }
              }
            }
          }
        }
      }
    }
  }
};

std::shared_ptr<const QuadraticPairKCache> quadraticPairKCache(int lp, int l,
                                                               int s, int j) {
  static std::mutex mutex;
  static std::map<std::array<int, 4>,
                  std::shared_ptr<const QuadraticPairKCache>>
      cache;
  const std::array<int, 4> key = {lp, l, s, j};
  std::lock_guard<std::mutex> lock(mutex);
  const auto it = cache.find(key);
  if (it != cache.end())
    return it->second;
  auto ptr = std::make_shared<QuadraticPairKCache>(lp, l, s, j);
  cache[key] = ptr;
  return ptr;
}

// The 14 separable quadratic-structure forms used by the weighted
// quadratic-quadratic Wick kernel; same structure as
// CrossStructureCache but independent of the angular cache.
struct QuadraticPairStructureForms {
  static constexpr int kStructures = 14;
  std::array<CrossForm, kStructures> forms;
  QuadraticPairStructureForms(const std::array<std::complex<double>, 9> &wBra,
                              const std::array<std::complex<double>, 9> &wKet) {
    std::array<CrossForm, 3> A = {crossKetQuad(wBra), crossBraLinKetLin(wBra),
                                  crossBraQuad(wBra)};
    std::array<CrossForm, 3> B = {crossKetQuad(wKet), crossBraLinKetLin(wKet),
                                  crossBraQuad(wKet)};
    for (int r = 0; r < 3; ++r)
      for (int t = 0; t < 3; ++t)
        forms[(size_t)(r * 3 + t)] =
            crossFormMultiply(A[(size_t)r], B[(size_t)t]);
    std::array<std::complex<double>, 9> W{};
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b) {
        std::complex<double> sum(0.0, 0.0);
        for (int c = 0; c < 3; ++c)
          sum += wBra[(size_t)(a * 3 + c)] * wKet[(size_t)(c * 3 + b)];
        W[(size_t)(a * 3 + b)] = sum;
      }
    forms[9] = crossKetQuad(W);
    forms[10] = crossBraQuad(W);
    forms[11] = crossKetLinBraLin(W);
    forms[12] = crossBraLinKetLin(W);
    std::complex<double> tr(0.0, 0.0);
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b)
        tr += wBra[(size_t)(a * 3 + b)] * wKet[(size_t)(b * 3 + a)];
    forms[13] = {{0, 0, tr}};
  }
};

} // namespace

std::vector<std::complex<double>>
momentumExplicitQuadraticD3D1WeightedPrimitive(
    int particles, const Basis &braBasis, const SpinIsospinSpace &braSpace,
    const std::array<std::complex<double>, 9> &braWeight, const Basis &ketBasis,
    const SpinIsospinSpace &ketSpace,
    const std::array<std::complex<double>, 9> &ketWeight, const NNTable &table,
    const std::vector<ExplicitPairTerm> &terms) {
  const int A = particles, d = A - 1;
  if (A < 2 || A > 4)
    throw std::invalid_argument(
        "momentumExplicitQuadraticD3D1WeightedPrimitive supports A=2,3,4");
  for (int z = 0; z < 9; ++z) {
    if (!std::isfinite(braWeight[(size_t)z].real()) ||
        !std::isfinite(braWeight[(size_t)z].imag()) ||
        !std::isfinite(ketWeight[(size_t)z].real()) ||
        !std::isfinite(ketWeight[(size_t)z].imag()))
      throw std::invalid_argument(
          "momentumExplicitQuadraticD3D1WeightedPrimitive: non-finite "
          "weight");
  }
  if (braBasis.particles != A || braBasis.dim != d || ketBasis.particles != A ||
      ketBasis.dim != d)
    throw std::invalid_argument(
        "momentumExplicitQuadraticD3D1WeightedPrimitive: basis dimensions do "
        "not match");
  if (braSpace.particles != A || ketSpace.particles != A ||
      braSpace.wordCount != ketSpace.wordCount)
    throw std::invalid_argument("momentumExplicitQuadraticD3D1WeightedPrimitive"
                                ": spin-isospin spaces do not "
                                "match");
  const int nB = braBasis.shapes, nK = ketBasis.shapes;
  if (nB < 1 || nK < 1 || (int)braBasis.widths.size() != nB * d * d ||
      (int)ketBasis.widths.size() != nK * d * d ||
      (int)braBasis.directions.size() != nB * d ||
      (int)ketBasis.directions.size() != nK * d)
    throw std::invalid_argument("momentumExplicitQuadraticD3D1WeightedPrimitive"
                                ": basis arrays do not match "
                                "shapes");
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument("momentumExplicitQuadraticD3D1WeightedPrimitive"
                                ": inconsistent table grid");
  for (int a = 0; a < np; ++a)
    if (!(std::isfinite(table.p[a]) && std::isfinite(table.w[a]) &&
          table.p[a] > 0.0 && table.w[a] > 0.0))
      throw std::invalid_argument(
          "momentumExplicitQuadraticD3D1WeightedPrimitive: invalid table grid");
  std::vector<double> combined((size_t)np * np, 0.0);
  for (const ExplicitPairTerm &term : terms) {
    if (term.l != 2 || term.s != 1 || term.t != 0)
      throw std::invalid_argument(
          "momentumExplicitQuadraticD3D1WeightedPrimitive: only l=2 D3D1 "
          "(s=1,j=1,t=0) terms are accepted");
    if (!std::isfinite(term.strength))
      throw std::invalid_argument("momentumExplicitQuadraticD3D1WeightedPrimiti"
                                  "ve: non-finite strength");
    if (!term.table || (int)term.table->p.size() != np ||
        (int)term.table->w.size() != np || term.table->p != table.p ||
        term.table->w != table.w)
      throw std::invalid_argument("momentumExplicitQuadraticD3D1WeightedPrimiti"
                                  "ve: term block grid does not "
                                  "match table");
    if (!term.block || term.block->empty() ||
        (int)term.block->size() != np * np)
      throw std::invalid_argument("momentumExplicitQuadraticD3D1WeightedPrimiti"
                                  "ve: missing table block");
    for (double v : *term.block)
      if (!std::isfinite(v))
        throw std::invalid_argument("momentumExplicitQuadraticD3D1WeightedPrimi"
                                    "tive: non-finite table value");
    for (size_t z = 0; z < combined.size(); ++z)
      combined[z] += term.strength * (*term.block)[z];
  }
  const int dimB = braSpace.dim, dimK = ketSpace.dim;
  const int rows = dimB * nB, cols = dimK * nK;
  if (terms.empty() || combined.empty())
    return std::vector<std::complex<double>>((size_t)rows * cols,
                                             std::complex<double>(0.0, 0.0));

  const Geometry geo(A);
  const auto &frames = geo.frames();
  const auto &jac = geo.jacobiT();
  const int npair = geo.nPairs();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const int d2B = dimB * dimB;
  (void)d2B;
  const int dm = d - 1;

  const CrossStructureCache structureCache(braWeight, ketWeight);

  // Rotated ket widths and directions.
  std::vector<double> rotated((size_t)nperm * nK * d * d);
  std::vector<double> rotatedU((size_t)nperm * nK * d);
  for (int q = 0; q < nperm; ++q) {
    double O[25] = {};
    permutationRotation(jac, sw.labels[q], A, d, O);
    for (int j = 0; j < nK; ++j) {
      const double *B = &ketBasis.widths[(size_t)j * d * d];
      double OB[25] = {}, R[25] = {};
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += O[a * d + c] * B[c * d + b];
          OB[a * d + b] = sum;
        }
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += OB[a * d + c] * O[b * d + c];
          R[a * d + b] = sum;
        }
      std::copy_n(R, d * d, &rotated[((size_t)q * nK + j) * d * d]);
      const double *u = &ketBasis.directions[(size_t)j * d];
      double *ud = &rotatedU[((size_t)q * nK + j) * d];
      for (int a = 0; a < d; ++a) {
        double sum = 0.0;
        for (int b = 0; b < d; ++b)
          sum += O[a * d + b] * u[b];
        ud[a] = sum;
      }
    }
  }

  // Cross-space spin-transition blocks times signed ket permutations.
  std::vector<std::vector<double>> permMat(nperm);
  for (int q = 0; q < nperm; ++q)
    permMat[(size_t)q] = ketSpace.permutationMatrix(sw.labels[q], true);
  std::vector<std::vector<double>> blocks((size_t)nperm * npair * 9);
  for (int q = 0; q < nperm; ++q)
    for (int k = 0; k < npair; ++k)
      for (int sp = 0; sp < 3; ++sp)
        for (int sk = 0; sk < 3; ++sk) {
          const std::vector<double> cb =
              pairSpinIsospinCrossBlock(braSpace, ketSpace, k, sp, sk);
          const int si = (q * npair + k) * 9 + sp * 3 + sk;
          blocks[(size_t)si] =
              multiplyRect(cb, dimB, dimK, permMat[(size_t)q], dimK);
        }

  std::vector<double> shapeScaleB((size_t)nB), shapeScaleK((size_t)nK);
  for (int k = 0; k < nB; ++k) {
    const double *B = &braBasis.widths[(size_t)k * d * d];
    const double *u = &braBasis.directions[(size_t)k * d];
    double invB[25] = {};
    solveSymmetric(B, d, u, invB);
    double qv = 0.0;
    for (int a = 0; a < d; ++a)
      qv += 0.5 * u[a] * invB[a];
    if (!(qv > 0.0))
      throw std::invalid_argument("momentumExplicitQuadraticD3D1WeightedPrimiti"
                                  "ve: degenerate bra direction");
    shapeScaleB[(size_t)k] = std::sqrt(4.0 * kL2Pi / 15.0) / qv;
  }
  for (int k = 0; k < nK; ++k) {
    const double *B = &ketBasis.widths[(size_t)k * d * d];
    const double *u = &ketBasis.directions[(size_t)k * d];
    double invB[25] = {};
    solveSymmetric(B, d, u, invB);
    double qv = 0.0;
    for (int a = 0; a < d; ++a)
      qv += 0.5 * u[a] * invB[a];
    if (!(qv > 0.0))
      throw std::invalid_argument("momentumExplicitQuadraticD3D1WeightedPrimiti"
                                  "ve: degenerate ket direction");
    shapeScaleK[(size_t)k] = std::sqrt(4.0 * kL2Pi / 15.0) / qv;
  }
  std::vector<double> detB((size_t)nB), detK((size_t)nK);
  for (int k = 0; k < nB; ++k)
    detB[(size_t)k] =
        symmetricDeterminant(&braBasis.widths[(size_t)k * d * d], d);
  for (int k = 0; k < nK; ++k)
    detK[(size_t)k] =
        symmetricDeterminant(&ketBasis.widths[(size_t)k * d * d], d);

  std::vector<double> wd((size_t)np);
  for (int a = 0; a < np; ++a)
    wd[a] = table.w[a] * table.p[a] * table.p[a];
  const double sqrt2 = std::sqrt(2.0);

  std::vector<std::complex<double>> out((size_t)rows * cols,
                                        std::complex<double>(0.0, 0.0));
#pragma omp parallel for schedule(dynamic, 1)
  for (int i = 0; i < nB; ++i) {
    const double *Bi = &braBasis.widths[(size_t)i * d * d];
    const double *ui = &braBasis.directions[(size_t)i * d];
    std::vector<std::complex<double>> acc((size_t)dimB * dimK,
                                          std::complex<double>(0.0, 0.0));
    for (int j = 0; j < nK; ++j) {
      std::fill(acc.begin(), acc.end(), std::complex<double>(0.0, 0.0));
      for (int q = 0; q < nperm; ++q) {
        const double wq = sw.weights[q];
        const double *Bj = &rotated[((size_t)q * nK + j) * d * d];
        const double *uj = &rotatedU[((size_t)q * nK + j) * d];
        const double pairNorm =
            std::pow(std::pow(2.0, d) *
                         std::sqrt(detB[(size_t)i] * detK[(size_t)j]),
                     1.5) *
            shapeScaleB[(size_t)i] * shapeScaleK[(size_t)j];
        for (int k = 0; k < npair; ++k) {
          const double *F = &frames[(size_t)k * d * d];
          double ai = 0.0, aj = 0.0;
          double bi[5] = {}, bj[5] = {}, Ci[25] = {}, Cj[25] = {};
          double uzi[5] = {}, uzj[5] = {};
          double usi = 0.0, usj = 0.0;
          pairFrameBlocks(Bi, F, d, ai, bi, Ci);
          pairFrameBlocks(Bj, F, d, aj, bj, Cj);
          pairFrameDirection(ui, F, d, uzi, usi);
          pairFrameDirection(uj, F, d, uzj, usj);
          double aEff = 0.0, bEff = 0.0, cEff = 0.0;
          double coefAi = 0.0, coefBi = 0.0, coefAj = 0.0, coefBj = 0.0;
          double cov = 0.0, norm = 0.0;
          if (dm == 0) {
            aEff = 1.0 / ai;
            bEff = 1.0 / aj;
            cEff = 0.0;
            const double rhoi = usi / ai;
            const double rhoj = usj / aj;
            coefAi = 0.0;
            coefBi = rhoi;
            coefAj = -rhoj;
            coefBj = 0.0;
            cov = 0.0;
            norm = pairNorm * std::pow(kL2Pi, -1.5) * std::pow(ai * aj, -1.5);
          } else {
            double Cri[25] = {}, Crj[25] = {}, Nmat[25] = {};
            for (int r = 0; r < dm; ++r)
              for (int c = 0; c < dm; ++c) {
                Cri[r * dm + c] = Ci[r * dm + c] - bi[r] * bi[c] / ai;
                Crj[r * dm + c] = Cj[r * dm + c] - bj[r] * bj[c] / aj;
                Nmat[r * dm + c] = Cri[r * dm + c] + Crj[r * dm + c];
              }
            const double detN = symmetricDeterminant(Nmat, dm);
            double xi[5] = {}, xj[5] = {};
            solveSymmetric(Nmat, dm, bi, xi);
            solveSymmetric(Nmat, dm, bj, xj);
            const double rhoi = usi / ai;
            const double rhoj = usj / aj;
            double wi[5] = {}, wj[5] = {}, xwj[5] = {};
            for (int r = 0; r < dm; ++r) {
              wi[r] = uzi[r] - rhoi * bi[r];
              wj[r] = uzj[r] - rhoj * bj[r];
            }
            solveSymmetric(Nmat, dm, wj, xwj);
            double betaI[5] = {}, betaJ[5] = {};
            for (int r = 0; r < dm; ++r) {
              betaI[r] = xi[r] / ai;
              betaJ[r] = xj[r] / aj;
            }
            double alphaII = 0.0, alphaIJ = 0.0, alphaJJ = 0.0, alphaJI = 0.0;
            for (int r = 0; r < dm; ++r) {
              alphaII += wi[r] * betaI[r];
              alphaIJ += wi[r] * betaJ[r];
              alphaJJ += wj[r] * betaJ[r];
              alphaJI += wj[r] * betaI[r];
            }
            cov = 0.0;
            for (int r = 0; r < dm; ++r)
              cov += wi[r] * xwj[r];
            coefAi = alphaIJ;
            coefBi = rhoi - alphaII;
            coefAj = alphaJJ - rhoj;
            coefBj = -alphaJI;
            double bMbI = 0.0, bMbJ = 0.0, bMbIJ = 0.0;
            for (int r = 0; r < dm; ++r) {
              bMbI += bi[r] * xi[r];
              bMbJ += bj[r] * xj[r];
              bMbIJ += bj[r] * xi[r];
            }
            aEff = 1.0 / ai + bMbI / (ai * ai);
            bEff = 1.0 / aj + bMbJ / (aj * aj);
            cEff = 2.0 * bMbIJ / (aj * ai);
            norm = pairNorm * std::pow(kL2Pi, -1.5) *
                   std::pow(ai * aj * detN, -1.5);
          }
          std::vector<std::complex<double>> val((size_t)9,
                                                std::complex<double>(0.0, 0.0));
          for (int a = 0; a < np; ++a) {
            const double pp = table.p[a];
            const double kappap = sqrt2 * pp;
            for (int b = 0; b < np; ++b) {
              const double p = table.p[b];
              const double kappa = sqrt2 * p;
              const double UI1 = coefAi * kappa;
              const double UI2 = coefBi * kappap;
              const double UJ1 = coefAj * kappa;
              const double UJ2 = coefBj * kappap;
              const double x = cEff * pp * p;
              const double u = std::fabs(x);
              const double a0 = UI1 * UI1, a1 = 2.0 * UI1 * UI2, a2 = UI2 * UI2;
              const double b0 = UJ1 * UJ1, b1 = 2.0 * UJ1 * UJ2, b2 = UJ2 * UJ2;
              const double f1 = -4.0 * cov;
              const double coeff[CrossStructureCache::kStructures] = {
                  a0 * b0,        a0 * b1,        a0 * b2,
                  a1 * b0,        a1 * b1,        a1 * b2,
                  a2 * b0,        a2 * b1,        a2 * b2,
                  f1 * UI1 * UJ1, f1 * UI2 * UJ2, f1 * UI1 * UJ2,
                  f1 * UI2 * UJ1, 2.0 * cov * cov};
              std::complex<double> sumC[9] = {};
              for (int L = 0; L <= CrossStructureCache::kLMax; ++L) {
                const double sL = scaledModifiedSphericalBessel(L, x);
                if (sL == 0.0)
                  continue;
                for (int st = 0; st < CrossStructureCache::kStructures; ++st) {
                  const double cf = sL * coeff[st];
                  if (cf == 0.0)
                    continue;
                  for (int sp = 0; sp < 9; ++sp)
                    sumC[sp] +=
                        cf * structureCache
                                 .kc[CrossStructureCache::index(sp, L, st)];
                }
              }
              const double expo = -aEff * pp * pp - bEff * p * p + u;
              const double base = wd[(size_t)a] * wd[(size_t)b] * 4.0 * kL2Pi *
                                  norm * std::exp(expo);
              const double vb = combined[(size_t)a * np + b];
              if (vb == 0.0)
                continue;
              for (int sp = 0; sp < 9; ++sp)
                val[(size_t)sp] += (vb * base) * sumC[sp];
            }
          }
          for (int sp = 0; sp < 9; ++sp) {
            if (val[(size_t)sp] == std::complex<double>(0.0, 0.0))
              continue;
            const std::complex<double> coeff = wq * val[(size_t)sp];
            const std::vector<double> &blk =
                blocks[(size_t)((q * npair + k) * 9 + sp)];
            for (int z = 0; z < dimB * dimK; ++z)
              acc[(size_t)z] += coeff * blk[(size_t)z];
          }
        }
      }
      for (int a = 0; a < dimB; ++a)
        for (int b = 0; b < dimK; ++b)
          out[(size_t)(dimB * i + a) * cols + dimK * j + b] =
              acc[(size_t)a * dimK + b];
    }
  }
  return out;
}

std::vector<std::complex<double>>
buildClusterQuadraticQuadraticPairWavePotential(
    int particles, const Basis &braBasis,
    const std::array<std::complex<double>, 9> &braWeight, const Basis &ketBasis,
    const std::array<std::complex<double>, 9> &ketWeight, const NNTable &table,
    const std::vector<ExplicitTensorTerm> &terms) {
  const int A = particles, d = A - 1;
  if (A != 5 && A != 6)
    throw std::invalid_argument(
        "buildClusterQuadraticQuadraticPairWavePotential supports A=5,6");
  for (int z = 0; z < 9; ++z)
    if (!std::isfinite(braWeight[(size_t)z].real()) ||
        !std::isfinite(braWeight[(size_t)z].imag()) ||
        !std::isfinite(ketWeight[(size_t)z].real()) ||
        !std::isfinite(ketWeight[(size_t)z].imag()))
      throw std::invalid_argument(
          "buildClusterQuadraticQuadraticPairWavePotential: non-finite weight");
  const int nB = braBasis.shapes, nK = ketBasis.shapes;
  if (braBasis.particles != A || braBasis.dim != d || ketBasis.particles != A ||
      ketBasis.dim != d || nB < 1 || nK < 1 ||
      (int)braBasis.widths.size() != nB * d * d ||
      (int)ketBasis.widths.size() != nK * d * d ||
      (int)braBasis.directions.size() != nB * d ||
      (int)ketBasis.directions.size() != nK * d)
    throw std::invalid_argument(
        "buildClusterQuadraticQuadraticPairWavePotential: basis arrays do not "
        "match shapes");
  const auto validateBasisData = [&](const Basis &b, int n) {
    for (int s = 0; s < n; ++s) {
      const double *M = &b.widths[(size_t)s * d * d];
      double scale = 0.0;
      for (int z = 0; z < d * d; ++z) {
        if (!std::isfinite(M[z]))
          throw std::invalid_argument(
              "buildClusterQuadraticQuadraticPairWavePotential: non-finite "
              "widths");
        scale = std::max(scale, std::fabs(M[z]));
      }
      if (!(scale > 0.0))
        throw std::invalid_argument("buildClusterQuadraticQuadraticPairWavePote"
                                    "ntial: positive-definite "
                                    "widths required");
      for (int a = 0; a < d; ++a)
        for (int c = a + 1; c < d; ++c)
          if (std::fabs(M[a * d + c] - M[c * d + a]) > 1e-12 * scale)
            throw std::invalid_argument(
                "buildClusterQuadraticQuadraticPairWavePotential: symmetric "
                "widths required");
      double L[25] = {};
      for (int i = 0; i < d; ++i)
        for (int j = 0; j <= i; ++j) {
          double sum = M[i * d + j];
          for (int k = 0; k < j; ++k)
            sum -= L[i * d + k] * L[j * d + k];
          if (i == j) {
            if (!(sum > 0.0))
              throw std::invalid_argument(
                  "buildClusterQuadraticQuadraticPairWavePotential: "
                  "positive-definite widths required");
            L[i * d + j] = std::sqrt(sum);
          } else {
            L[i * d + j] = sum / L[j * d + j];
          }
        }
      const double *u = &b.directions[(size_t)s * d];
      for (int k = 0; k < d; ++k)
        if (!std::isfinite(u[k]))
          throw std::invalid_argument(
              "buildClusterQuadraticQuadraticPairWavePotential: non-finite "
              "direction");
    }
  };
  validateBasisData(braBasis, nB);
  validateBasisData(ketBasis, nK);
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument("buildClusterQuadraticQuadraticPairWavePotentia"
                                "l: inconsistent table grid");
  for (int a = 0; a < np; ++a)
    if (!(std::isfinite(table.p[a]) && std::isfinite(table.w[a]) &&
          table.p[a] > 0.0 && table.w[a] > 0.0))
      throw std::invalid_argument("buildClusterQuadraticQuadraticPairWavePotent"
                                  "ial: invalid table grid");
  const int dimB = (int)clusterInternalStates(A).size(), dimK = dimB;
  const int rows = dimB * nB, cols = dimK * nK;
  if (terms.empty())
    return std::vector<std::complex<double>>((size_t)rows * cols,
                                             std::complex<double>(0.0, 0.0));

  struct ActiveTerm {
    ExplicitTensorTerm term;
    int sc{1};
    int spinCount{1};
    int Lmax{0};
    std::shared_ptr<const QuadraticPairKCache> cache;
    std::vector<std::complex<double>> kc;
    std::vector<const ClusterPairTransitionBlocks *> blocks;
  };
  std::vector<ActiveTerm> active;
  for (const ExplicitTensorTerm &term : terms) {
    if (term.lp < 0 || term.l < 0 || term.j < 0)
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: invalid pair quantum numbers");
    if (term.s < 0 || term.s > 1 || term.t < 0 || term.t > 1)
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: pair spin/isospin must be 0 "
          "or 1");
    if (term.lp > 6 || term.l > 6)
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: pair orbital l above 6");
    if (std::abs(term.lp - term.s) > term.j || term.j > term.lp + term.s ||
        std::abs(term.l - term.s) > term.j || term.j > term.l + term.s)
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: pair-channel triangle "
          "violation");
    if (((term.lp + term.s + term.t) % 2) != 1 ||
        ((term.l + term.s + term.t) % 2) != 1)
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: pair-channel parity violation");
    if (!std::isfinite(term.strength))
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: non-finite strength");
    if (!term.table || (int)term.table->p.size() != np ||
        (int)term.table->w.size() != np || term.table->p != table.p ||
        term.table->w != table.w)
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: term block grid does not "
          "match table");
    if (!term.block || term.block->empty() ||
        (int)term.block->size() != np * np)
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: missing table block");
    for (double v : *term.block)
      if (!std::isfinite(v))
        throw std::invalid_argument(
            "explicitPairWaveQuadraticQuadratic: non-finite table value");
    if (term.strength == 0.0)
      continue;
    ActiveTerm at;
    at.term = term;
    at.sc = term.s == 1 ? 3 : 1;
    at.spinCount = at.sc * at.sc;
    at.cache = quadraticPairKCache(term.lp, term.l, term.s, term.j);
    at.Lmax = at.cache->Lmax;
    active.push_back(std::move(at));
  }
  if (active.empty())
    return std::vector<std::complex<double>>((size_t)rows * cols,
                                             std::complex<double>(0.0, 0.0));

  const QuadraticPairStructureForms forms(braWeight, ketWeight);
  for (ActiveTerm &at : active) {
    const QuadraticPairKCache &cache = *at.cache;
    at.kc.assign((size_t)at.spinCount * (size_t)(at.Lmax + 1) *
                     (size_t)QuadraticPairStructureForms::kStructures,
                 std::complex<double>(0.0, 0.0));
    for (int st = 0; st < QuadraticPairStructureForms::kStructures; ++st) {
      for (const CrossFormTerm &ft : forms.forms[(size_t)st]) {
        for (int si = 0; si < at.spinCount; ++si) {
          for (int L = 0; L <= at.Lmax; ++L) {
            const size_t ck =
                ((((size_t)si * (size_t)(cache.Lmax + 1) + (size_t)L) *
                      (size_t)kQuadPairMonoBasis +
                  (size_t)ft.p) *
                     (size_t)kQuadPairMonoBasis +
                 (size_t)ft.q);
            at.kc[((size_t)si * (size_t)(at.Lmax + 1) + (size_t)L) *
                      (size_t)QuadraticPairStructureForms::kStructures +
                  (size_t)st] += ft.c * cache.k[ck];
          }
        }
      }
    }
  }

  int maxLTerm = 0;
  for (size_t ti = 0; ti < active.size(); ++ti)
    maxLTerm = std::max(maxLTerm, active[ti].Lmax);

  const Geometry geo(A);
  const auto &frames = geo.frames();
  const auto &jac = geo.jacobiT();
  const int npair = geo.nPairs();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const std::vector<int> pairMap = clusterPairPermutationMap(A);
  const int dm = d - 1;

  std::vector<double> rotated((size_t)nperm * nK * d * d);
  std::vector<double> rotatedU((size_t)nperm * nK * d);
  for (int q = 0; q < nperm; ++q) {
    double O[25] = {};
    permutationRotation(jac, sw.labels[q], A, d, O);
    // Cluster pair transition blocks use the ketBuffers convention
    // T = J^T P J (the transpose of the explicit-sector O above).
    for (int a = 0; a < d; ++a)
      for (int b = a + 1; b < d; ++b)
        std::swap(O[(size_t)a * d + b], O[(size_t)b * d + a]);
    for (int j = 0; j < nK; ++j) {
      const double *B = &ketBasis.widths[(size_t)j * d * d];
      double OB[25] = {}, R[25] = {};
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += O[a * d + c] * B[c * d + b];
          OB[a * d + b] = sum;
        }
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += OB[a * d + c] * O[b * d + c];
          R[a * d + b] = sum;
        }
      std::copy_n(R, d * d, &rotated[((size_t)q * nK + j) * d * d]);
      const double *u = &ketBasis.directions[(size_t)j * d];
      double *ud = &rotatedU[((size_t)q * nK + j) * d];
      for (int a = 0; a < d; ++a) {
        double sum = 0.0;
        for (int b = 0; b < d; ++b)
          sum += O[a * d + b] * u[b];
        ud[a] = sum;
      }
    }
  }

  std::map<std::tuple<int, int, int, int>,
           std::shared_ptr<const ClusterPairTransitionBlocks>>
      blockCache;
  for (ActiveTerm &at : active) {
    at.blocks.resize((size_t)at.spinCount);
    const int sc = at.sc;
    for (int sp = 0; sp < sc; ++sp)
      for (int sk = 0; sk < sc; ++sk) {
        const auto key = std::make_tuple(at.term.s, at.term.t, sp, sk);
        auto it = blockCache.find(key);
        if (it == blockCache.end())
          it = blockCache
                   .emplace(key, clusterPairTransitionBlocksCached(
                                     A, at.term.s, at.term.t, sp, sk))
                   .first;
        at.blocks[(size_t)(sp * sc + sk)] = it->second.get();
      }
  }

  std::vector<double> wd((size_t)np);
  for (int a = 0; a < np; ++a)
    wd[a] = table.w[a] * table.p[a] * table.p[a];
  const double sqrt2 = std::sqrt(2.0);

  std::vector<std::complex<double>> out((size_t)rows * cols,
                                        std::complex<double>(0.0, 0.0));
#pragma omp parallel for schedule(dynamic, 1)
  for (int i = 0; i < nB; ++i) {
    const double *Bi = &braBasis.widths[(size_t)i * d * d];
    const double *ui = &braBasis.directions[(size_t)i * d];
    std::vector<std::complex<double>> acc((size_t)dimB * dimK,
                                          std::complex<double>(0.0, 0.0));
    std::vector<std::complex<double>> sumBy(active.size() * 9,
                                            std::complex<double>(0.0, 0.0));
    std::vector<double> sL((size_t)maxLTerm + 1, 0.0);
    for (int j = 0; j < nK; ++j) {
      std::fill(acc.begin(), acc.end(), std::complex<double>(0.0, 0.0));
      const double pairNorm = 1.0;
      for (int q = 0; q < nperm; ++q) {
        const double *Bj = &rotated[((size_t)q * nK + j) * d * d];
        const double *uj = &rotatedU[((size_t)q * nK + j) * d];
        for (int k = 0; k < npair; ++k) {
          const double *F = &frames[(size_t)k * d * d];
          double ai = 0.0, aj = 0.0;
          double bi[5] = {}, bj[5] = {}, Ci[25] = {}, Cj[25] = {};
          double uzi[5] = {}, uzj[5] = {};
          double usi = 0.0, usj = 0.0;
          pairFrameBlocks(Bi, F, d, ai, bi, Ci);
          pairFrameBlocks(Bj, F, d, aj, bj, Cj);
          pairFrameDirection(ui, F, d, uzi, usi);
          pairFrameDirection(uj, F, d, uzj, usj);
          double aEff = 0.0, bEff = 0.0, cEff = 0.0;
          double coefAi = 0.0, coefBi = 0.0, coefAj = 0.0, coefBj = 0.0;
          double cov = 0.0, norm = 0.0;
          if (dm == 0) {
            aEff = 1.0 / ai;
            bEff = 1.0 / aj;
            cEff = 0.0;
            const double rhoi = usi / ai;
            const double rhoj = usj / aj;
            coefAi = 0.0;
            coefBi = rhoi;
            coefAj = -rhoj;
            coefBj = 0.0;
            cov = 0.0;
            norm = pairNorm * std::pow(kL2Pi, -1.5) * std::pow(ai * aj, -1.5);
          } else {
            double Cri[25] = {}, Crj[25] = {}, Nmat[25] = {};
            for (int r = 0; r < dm; ++r)
              for (int c = 0; c < dm; ++c) {
                Cri[r * dm + c] = Ci[r * dm + c] - bi[r] * bi[c] / ai;
                Crj[r * dm + c] = Cj[r * dm + c] - bj[r] * bj[c] / aj;
                Nmat[r * dm + c] = Cri[r * dm + c] + Crj[r * dm + c];
              }
            const double detN = symmetricDeterminant(Nmat, dm);
            double xi[5] = {}, xj[5] = {};
            solveSymmetric(Nmat, dm, bi, xi);
            solveSymmetric(Nmat, dm, bj, xj);
            const double rhoi = usi / ai;
            const double rhoj = usj / aj;
            double wi[5] = {}, wj[5] = {}, xwj[5] = {};
            for (int r = 0; r < dm; ++r) {
              wi[r] = uzi[r] - rhoi * bi[r];
              wj[r] = uzj[r] - rhoj * bj[r];
            }
            solveSymmetric(Nmat, dm, wj, xwj);
            double betaI[5] = {}, betaJ[5] = {};
            for (int r = 0; r < dm; ++r) {
              betaI[r] = xi[r] / ai;
              betaJ[r] = xj[r] / aj;
            }
            double alphaII = 0.0, alphaIJ = 0.0, alphaJJ = 0.0, alphaJI = 0.0;
            for (int r = 0; r < dm; ++r) {
              alphaII += wi[r] * betaI[r];
              alphaIJ += wi[r] * betaJ[r];
              alphaJJ += wj[r] * betaJ[r];
              alphaJI += wj[r] * betaI[r];
            }
            cov = 0.0;
            for (int r = 0; r < dm; ++r)
              cov += wi[r] * xwj[r];
            coefAi = alphaIJ;
            coefBi = rhoi - alphaII;
            coefAj = alphaJJ - rhoj;
            coefBj = -alphaJI;
            double bMbI = 0.0, bMbJ = 0.0, bMbIJ = 0.0;
            for (int r = 0; r < dm; ++r) {
              bMbI += bi[r] * xi[r];
              bMbJ += bj[r] * xj[r];
              bMbIJ += bj[r] * xi[r];
            }
            aEff = 1.0 / ai + bMbI / (ai * ai);
            bEff = 1.0 / aj + bMbJ / (aj * aj);
            cEff = 2.0 * bMbIJ / (aj * ai);
            norm = pairNorm * std::pow(kL2Pi, -1.5) *
                   std::pow(ai * aj * detN, -1.5);
          }
          std::fill(sumBy.begin(), sumBy.end(), std::complex<double>(0.0, 0.0));
          for (int a = 0; a < np; ++a) {
            const double pp = table.p[a];
            const double kappap = sqrt2 * pp;
            const double wda = wd[(size_t)a];
            for (int b = 0; b < np; ++b) {
              const double p = table.p[b];
              const double kappa = sqrt2 * p;
              const double wdb = wd[(size_t)b];
              const double UI1 = coefAi * kappa;
              const double UI2 = coefBi * kappap;
              const double UJ1 = coefAj * kappa;
              const double UJ2 = coefBj * kappap;
              const double x = cEff * pp * p;
              const double u = std::fabs(x);
              const double a0 = UI1 * UI1, a1 = 2.0 * UI1 * UI2, a2 = UI2 * UI2;
              const double b0 = UJ1 * UJ1, b1 = 2.0 * UJ1 * UJ2, b2 = UJ2 * UJ2;
              const double f1 = -4.0 * cov;
              const double coeff[QuadraticPairStructureForms::kStructures] = {
                  a0 * b0,        a0 * b1,        a0 * b2,
                  a1 * b0,        a1 * b1,        a1 * b2,
                  a2 * b0,        a2 * b1,        a2 * b2,
                  f1 * UI1 * UJ1, f1 * UI2 * UJ2, f1 * UI1 * UJ2,
                  f1 * UI2 * UJ1, 2.0 * cov * cov};
              for (int L = 0; L <= maxLTerm; ++L)
                sL[(size_t)L] = scaledModifiedSphericalBessel(L, x);
              const double expo = -aEff * pp * pp - bEff * p * p + u;
              const double base =
                  wda * wdb * 4.0 * kL2Pi * norm * std::exp(expo);
              for (size_t ti = 0; ti < active.size(); ++ti) {
                const ActiveTerm &at = active[ti];
                const double vb = at.term.strength *
                                  (*at.term.block)[(size_t)a * np + (size_t)b];
                if (vb == 0.0)
                  continue;
                const double factor = base * vb;
                for (int si = 0; si < at.spinCount; ++si) {
                  std::complex<double> val(0.0, 0.0);
                  for (int L = 0; L <= at.Lmax; ++L) {
                    const double sLv = sL[(size_t)L];
                    if (sLv == 0.0)
                      continue;
                    std::complex<double> dot(0.0, 0.0);
                    for (int st = 0;
                         st < QuadraticPairStructureForms::kStructures; ++st) {
                      dot += coeff[st] *
                             at.kc[((size_t)si * (size_t)(at.Lmax + 1) +
                                    (size_t)L) *
                                       (size_t)QuadraticPairStructureForms::
                                           kStructures +
                                   (size_t)st];
                    }
                    val += sLv * dot;
                  }
                  sumBy[ti * 9 + (size_t)si] += factor * val;
                }
              }
            }
          }
          for (size_t ti = 0; ti < active.size(); ++ti) {
            const ActiveTerm &at = active[ti];
            for (int si = 0; si < at.spinCount; ++si) {
              const std::complex<double> val = sumBy[ti * 9 + (size_t)si];
              if (val == std::complex<double>(0.0, 0.0))
                continue;
              const ClusterPairTransitionBlocks &blk = *at.blocks[(size_t)si];
              for (int ca = 0; ca < dimB; ++ca)
                for (int cb = 0; cb < dimK; ++cb) {
                  const double bv =
                      blk.at(q, pairMap[(size_t)q * npair + k], ca, cb);
                  if (bv != 0.0)
                    acc[(size_t)ca * dimK + cb] += val * bv;
                }
            }
          }
        }
      }
      for (int ca = 0; ca < dimB; ++ca)
        for (int cb = 0; cb < dimK; ++cb)
          out[(size_t)(ca * nB + i) * cols + (size_t)(cb * nK + j)] =
              acc[(size_t)ca * dimK + (size_t)cb];
    }
  }
  return out;
}

std::vector<std::complex<double>> explicitPairWavePrimitiveQuadraticQuadratic(
    int particles, const Basis &braBasis, const SpinIsospinSpace &braSpace,
    const std::array<std::complex<double>, 9> &braWeight, const Basis &ketBasis,
    const SpinIsospinSpace &ketSpace,
    const std::array<std::complex<double>, 9> &ketWeight, const NNTable &table,
    const std::vector<ExplicitTensorTerm> &terms) {
  const int A = particles, d = A - 1;
  if (A < 2 || A > 4)
    throw std::invalid_argument(
        "explicitPairWaveQuadraticQuadratic supports A=2,3,4");
  for (int z = 0; z < 9; ++z)
    if (!std::isfinite(braWeight[(size_t)z].real()) ||
        !std::isfinite(braWeight[(size_t)z].imag()) ||
        !std::isfinite(ketWeight[(size_t)z].real()) ||
        !std::isfinite(ketWeight[(size_t)z].imag()))
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: non-finite weight");
  if (braBasis.particles != A || braBasis.dim != d || ketBasis.particles != A ||
      ketBasis.dim != d)
    throw std::invalid_argument(
        "explicitPairWaveQuadraticQuadratic: basis dimensions do not match");
  if (braSpace.particles != A || ketSpace.particles != A ||
      braSpace.wordCount != ketSpace.wordCount)
    throw std::invalid_argument(
        "explicitPairWaveQuadraticQuadratic: spin-isospin spaces do not match");
  const int nB = braBasis.shapes, nK = ketBasis.shapes;
  if (nB < 1 || nK < 1 || (int)braBasis.widths.size() != nB * d * d ||
      (int)ketBasis.widths.size() != nK * d * d ||
      (int)braBasis.directions.size() != nB * d ||
      (int)ketBasis.directions.size() != nK * d)
    throw std::invalid_argument(
        "explicitPairWaveQuadraticQuadratic: basis arrays do not match "
        "shapes");
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument(
        "explicitPairWaveQuadraticQuadratic: inconsistent table grid");
  for (int a = 0; a < np; ++a)
    if (!(std::isfinite(table.p[a]) && std::isfinite(table.w[a]) &&
          table.p[a] > 0.0 && table.w[a] > 0.0))
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: invalid table grid");
  const int dimB = braSpace.dim, dimK = ketSpace.dim;
  const int rows = dimB * nB, cols = dimK * nK;
  if (terms.empty())
    return std::vector<std::complex<double>>((size_t)rows * cols,
                                             std::complex<double>(0.0, 0.0));

  struct ActiveTerm {
    ExplicitTensorTerm term;
    int sc{1};
    int spinCount{1};
    int Lmax{0};
    std::shared_ptr<const QuadraticPairKCache> cache;
    std::vector<std::complex<double>> kc;
  };
  std::vector<ActiveTerm> active;
  for (const ExplicitTensorTerm &term : terms) {
    if (term.lp < 0 || term.l < 0 || term.j < 0)
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: invalid pair quantum numbers");
    if (term.s < 0 || term.s > 1 || term.t < 0 || term.t > 1)
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: pair spin/isospin must be 0 "
          "or 1");
    if (term.lp > 6 || term.l > 6)
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: pair orbital l above 6");
    if (std::abs(term.lp - term.s) > term.j || term.j > term.lp + term.s ||
        std::abs(term.l - term.s) > term.j || term.j > term.l + term.s)
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: pair-channel triangle "
          "violation");
    if (((term.lp + term.s + term.t) % 2) != 1 ||
        ((term.l + term.s + term.t) % 2) != 1)
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: pair-channel parity violation");
    if (!std::isfinite(term.strength))
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: non-finite strength");
    if (!term.table || (int)term.table->p.size() != np ||
        (int)term.table->w.size() != np || term.table->p != table.p ||
        term.table->w != table.w)
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: term block grid does not "
          "match table");
    if (!term.block || term.block->empty() ||
        (int)term.block->size() != np * np)
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: missing table block");
    for (double v : *term.block)
      if (!std::isfinite(v))
        throw std::invalid_argument(
            "explicitPairWaveQuadraticQuadratic: non-finite table value");
    if (term.strength == 0.0)
      continue;
    ActiveTerm at;
    at.term = term;
    at.sc = term.s == 1 ? 3 : 1;
    at.spinCount = at.sc * at.sc;
    at.cache = quadraticPairKCache(term.lp, term.l, term.s, term.j);
    at.Lmax = at.cache->Lmax;
    active.push_back(std::move(at));
  }
  if (active.empty())
    return std::vector<std::complex<double>>((size_t)rows * cols,
                                             std::complex<double>(0.0, 0.0));

  const QuadraticPairStructureForms forms(braWeight, ketWeight);
  for (ActiveTerm &at : active) {
    const QuadraticPairKCache &cache = *at.cache;
    at.kc.assign((size_t)at.spinCount * (size_t)(at.Lmax + 1) *
                     (size_t)QuadraticPairStructureForms::kStructures,
                 std::complex<double>(0.0, 0.0));
    for (int st = 0; st < QuadraticPairStructureForms::kStructures; ++st) {
      for (const CrossFormTerm &ft : forms.forms[(size_t)st]) {
        for (int si = 0; si < at.spinCount; ++si) {
          for (int L = 0; L <= at.Lmax; ++L) {
            const size_t ck =
                ((((size_t)si * (size_t)(cache.Lmax + 1) + (size_t)L) *
                      (size_t)kQuadPairMonoBasis +
                  (size_t)ft.p) *
                     (size_t)kQuadPairMonoBasis +
                 (size_t)ft.q);
            at.kc[((size_t)si * (size_t)(at.Lmax + 1) + (size_t)L) *
                      (size_t)QuadraticPairStructureForms::kStructures +
                  (size_t)st] += ft.c * cache.k[ck];
          }
        }
      }
    }
  }

  int maxLTerm = 0;
  for (size_t ti = 0; ti < active.size(); ++ti)
    maxLTerm = std::max(maxLTerm, active[ti].Lmax);

  const Geometry geo(A);
  const auto &frames = geo.frames();
  const auto &jac = geo.jacobiT();
  const int npair = geo.nPairs();
  const SpatialWeights sw = spatialWeights(A);
  const int nperm = (int)sw.labels.size();
  const int dm = d - 1;

  std::vector<double> rotated((size_t)nperm * nK * d * d);
  std::vector<double> rotatedU((size_t)nperm * nK * d);
  for (int q = 0; q < nperm; ++q) {
    double O[25] = {};
    permutationRotation(jac, sw.labels[q], A, d, O);
    for (int j = 0; j < nK; ++j) {
      const double *B = &ketBasis.widths[(size_t)j * d * d];
      double OB[25] = {}, R[25] = {};
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += O[a * d + c] * B[c * d + b];
          OB[a * d + b] = sum;
        }
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
          double sum = 0.0;
          for (int c = 0; c < d; ++c)
            sum += OB[a * d + c] * O[b * d + c];
          R[a * d + b] = sum;
        }
      std::copy_n(R, d * d, &rotated[((size_t)q * nK + j) * d * d]);
      const double *u = &ketBasis.directions[(size_t)j * d];
      double *ud = &rotatedU[((size_t)q * nK + j) * d];
      for (int a = 0; a < d; ++a) {
        double sum = 0.0;
        for (int b = 0; b < d; ++b)
          sum += O[a * d + b] * u[b];
        ud[a] = sum;
      }
    }
  }

  std::vector<std::vector<double>> permMat((size_t)nperm);
  for (int q = 0; q < nperm; ++q)
    permMat[(size_t)q] = ketSpace.permutationMatrix(sw.labels[q], true);

  std::vector<std::vector<std::vector<double>>> spinBlocks(active.size());
  for (size_t ti = 0; ti < active.size(); ++ti) {
    const ActiveTerm &at = active[ti];
    spinBlocks[ti].resize((size_t)nperm * (size_t)npair * (size_t)at.spinCount);
    for (int q = 0; q < nperm; ++q)
      for (int k = 0; k < npair; ++k)
        for (int sp = 0; sp < at.sc; ++sp)
          for (int sk = 0; sk < at.sc; ++sk) {
            const int si = sp * at.sc + sk;
            const std::vector<double> cb = spinIsospinPairSpinTransition(
                braSpace, ketSpace, k, at.term.s, at.term.t, sp, sk);
            const size_t bi =
                ((size_t)(q * npair + k) * (size_t)at.spinCount + (size_t)si);
            spinBlocks[ti][bi] =
                multiplyRect(cb, dimB, dimK, permMat[(size_t)q], dimK);
          }
  }

  std::vector<double> shapeScaleB((size_t)nB), shapeScaleK((size_t)nK);
  for (int k = 0; k < nB; ++k) {
    const double *B = &braBasis.widths[(size_t)k * d * d];
    const double *u = &braBasis.directions[(size_t)k * d];
    double invB[25] = {};
    solveSymmetric(B, d, u, invB);
    double qv = 0.0;
    for (int a = 0; a < d; ++a)
      qv += 0.5 * u[a] * invB[a];
    if (!(qv > 0.0))
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: degenerate bra direction");
    shapeScaleB[(size_t)k] = std::sqrt(4.0 * kL2Pi / 15.0) / qv;
  }
  for (int k = 0; k < nK; ++k) {
    const double *B = &ketBasis.widths[(size_t)k * d * d];
    const double *u = &ketBasis.directions[(size_t)k * d];
    double invB[25] = {};
    solveSymmetric(B, d, u, invB);
    double qv = 0.0;
    for (int a = 0; a < d; ++a)
      qv += 0.5 * u[a] * invB[a];
    if (!(qv > 0.0))
      throw std::invalid_argument(
          "explicitPairWaveQuadraticQuadratic: degenerate ket direction");
    shapeScaleK[(size_t)k] = std::sqrt(4.0 * kL2Pi / 15.0) / qv;
  }
  std::vector<double> detB((size_t)nB), detK((size_t)nK);
  for (int k = 0; k < nB; ++k)
    detB[(size_t)k] =
        symmetricDeterminant(&braBasis.widths[(size_t)k * d * d], d);
  for (int k = 0; k < nK; ++k)
    detK[(size_t)k] =
        symmetricDeterminant(&ketBasis.widths[(size_t)k * d * d], d);

  std::vector<double> wd((size_t)np);
  for (int a = 0; a < np; ++a)
    wd[a] = table.w[a] * table.p[a] * table.p[a];
  const double sqrt2 = std::sqrt(2.0);

  std::vector<std::complex<double>> out((size_t)rows * cols,
                                        std::complex<double>(0.0, 0.0));
#pragma omp parallel for schedule(dynamic, 1)
  for (int i = 0; i < nB; ++i) {
    const double *Bi = &braBasis.widths[(size_t)i * d * d];
    const double *ui = &braBasis.directions[(size_t)i * d];
    std::vector<std::complex<double>> acc((size_t)dimB * dimK,
                                          std::complex<double>(0.0, 0.0));
    std::vector<std::complex<double>> sumBy(active.size() * 9,
                                            std::complex<double>(0.0, 0.0));
    std::vector<double> sL((size_t)maxLTerm + 1, 0.0);
    for (int j = 0; j < nK; ++j) {
      std::fill(acc.begin(), acc.end(), std::complex<double>(0.0, 0.0));
      const double pairNorm =
          std::pow(std::pow(2.0, d) *
                       std::sqrt(detB[(size_t)i] * detK[(size_t)j]),
                   1.5) *
          shapeScaleB[(size_t)i] * shapeScaleK[(size_t)j];
      for (int q = 0; q < nperm; ++q) {
        const double wq = sw.weights[q];
        const double *Bj = &rotated[((size_t)q * nK + j) * d * d];
        const double *uj = &rotatedU[((size_t)q * nK + j) * d];
        for (int k = 0; k < npair; ++k) {
          const double *F = &frames[(size_t)k * d * d];
          double ai = 0.0, aj = 0.0;
          double bi[5] = {}, bj[5] = {}, Ci[25] = {}, Cj[25] = {};
          double uzi[5] = {}, uzj[5] = {};
          double usi = 0.0, usj = 0.0;
          pairFrameBlocks(Bi, F, d, ai, bi, Ci);
          pairFrameBlocks(Bj, F, d, aj, bj, Cj);
          pairFrameDirection(ui, F, d, uzi, usi);
          pairFrameDirection(uj, F, d, uzj, usj);
          double aEff = 0.0, bEff = 0.0, cEff = 0.0;
          double coefAi = 0.0, coefBi = 0.0, coefAj = 0.0, coefBj = 0.0;
          double cov = 0.0, norm = 0.0;
          if (dm == 0) {
            aEff = 1.0 / ai;
            bEff = 1.0 / aj;
            cEff = 0.0;
            const double rhoi = usi / ai;
            const double rhoj = usj / aj;
            coefAi = 0.0;
            coefBi = rhoi;
            coefAj = -rhoj;
            coefBj = 0.0;
            cov = 0.0;
            norm = pairNorm * std::pow(kL2Pi, -1.5) * std::pow(ai * aj, -1.5);
          } else {
            double Cri[25] = {}, Crj[25] = {}, Nmat[25] = {};
            for (int r = 0; r < dm; ++r)
              for (int c = 0; c < dm; ++c) {
                Cri[r * dm + c] = Ci[r * dm + c] - bi[r] * bi[c] / ai;
                Crj[r * dm + c] = Cj[r * dm + c] - bj[r] * bj[c] / aj;
                Nmat[r * dm + c] = Cri[r * dm + c] + Crj[r * dm + c];
              }
            const double detN = symmetricDeterminant(Nmat, dm);
            double xi[5] = {}, xj[5] = {};
            solveSymmetric(Nmat, dm, bi, xi);
            solveSymmetric(Nmat, dm, bj, xj);
            const double rhoi = usi / ai;
            const double rhoj = usj / aj;
            double wi[5] = {}, wj[5] = {}, xwj[5] = {};
            for (int r = 0; r < dm; ++r) {
              wi[r] = uzi[r] - rhoi * bi[r];
              wj[r] = uzj[r] - rhoj * bj[r];
            }
            solveSymmetric(Nmat, dm, wj, xwj);
            double betaI[5] = {}, betaJ[5] = {};
            for (int r = 0; r < dm; ++r) {
              betaI[r] = xi[r] / ai;
              betaJ[r] = xj[r] / aj;
            }
            double alphaII = 0.0, alphaIJ = 0.0, alphaJJ = 0.0, alphaJI = 0.0;
            for (int r = 0; r < dm; ++r) {
              alphaII += wi[r] * betaI[r];
              alphaIJ += wi[r] * betaJ[r];
              alphaJJ += wj[r] * betaJ[r];
              alphaJI += wj[r] * betaI[r];
            }
            cov = 0.0;
            for (int r = 0; r < dm; ++r)
              cov += wi[r] * xwj[r];
            coefAi = alphaIJ;
            coefBi = rhoi - alphaII;
            coefAj = alphaJJ - rhoj;
            coefBj = -alphaJI;
            double bMbI = 0.0, bMbJ = 0.0, bMbIJ = 0.0;
            for (int r = 0; r < dm; ++r) {
              bMbI += bi[r] * xi[r];
              bMbJ += bj[r] * xj[r];
              bMbIJ += bj[r] * xi[r];
            }
            aEff = 1.0 / ai + bMbI / (ai * ai);
            bEff = 1.0 / aj + bMbJ / (aj * aj);
            cEff = 2.0 * bMbIJ / (aj * ai);
            norm = pairNorm * std::pow(kL2Pi, -1.5) *
                   std::pow(ai * aj * detN, -1.5);
          }
          std::fill(sumBy.begin(), sumBy.end(), std::complex<double>(0.0, 0.0));
          for (int a = 0; a < np; ++a) {
            const double pp = table.p[a];
            const double kappap = sqrt2 * pp;
            const double wda = wd[(size_t)a];
            for (int b = 0; b < np; ++b) {
              const double p = table.p[b];
              const double kappa = sqrt2 * p;
              const double wdb = wd[(size_t)b];
              const double UI1 = coefAi * kappa;
              const double UI2 = coefBi * kappap;
              const double UJ1 = coefAj * kappa;
              const double UJ2 = coefBj * kappap;
              const double x = cEff * pp * p;
              const double u = std::fabs(x);
              const double a0 = UI1 * UI1, a1 = 2.0 * UI1 * UI2, a2 = UI2 * UI2;
              const double b0 = UJ1 * UJ1, b1 = 2.0 * UJ1 * UJ2, b2 = UJ2 * UJ2;
              const double f1 = -4.0 * cov;
              const double coeff[QuadraticPairStructureForms::kStructures] = {
                  a0 * b0,        a0 * b1,        a0 * b2,
                  a1 * b0,        a1 * b1,        a1 * b2,
                  a2 * b0,        a2 * b1,        a2 * b2,
                  f1 * UI1 * UJ1, f1 * UI2 * UJ2, f1 * UI1 * UJ2,
                  f1 * UI2 * UJ1, 2.0 * cov * cov};
              for (int L = 0; L <= maxLTerm; ++L)
                sL[(size_t)L] = scaledModifiedSphericalBessel(L, x);
              const double expo = -aEff * pp * pp - bEff * p * p + u;
              const double base =
                  wda * wdb * 4.0 * kL2Pi * norm * std::exp(expo);
              for (size_t ti = 0; ti < active.size(); ++ti) {
                const ActiveTerm &at = active[ti];
                const double vb = at.term.strength *
                                  (*at.term.block)[(size_t)a * np + (size_t)b];
                if (vb == 0.0)
                  continue;
                const double factor = base * vb;
                for (int si = 0; si < at.spinCount; ++si) {
                  std::complex<double> val(0.0, 0.0);
                  for (int L = 0; L <= at.Lmax; ++L) {
                    const double sLv = sL[(size_t)L];
                    if (sLv == 0.0)
                      continue;
                    std::complex<double> dot(0.0, 0.0);
                    for (int st = 0;
                         st < QuadraticPairStructureForms::kStructures; ++st) {
                      dot += coeff[st] *
                             at.kc[((size_t)si * (size_t)(at.Lmax + 1) +
                                    (size_t)L) *
                                       (size_t)QuadraticPairStructureForms::
                                           kStructures +
                                   (size_t)st];
                    }
                    val += sLv * dot;
                  }
                  sumBy[ti * 9 + (size_t)si] += factor * val;
                }
              }
            }
          }
          for (size_t ti = 0; ti < active.size(); ++ti) {
            const ActiveTerm &at = active[ti];
            for (int si = 0; si < at.spinCount; ++si) {
              const std::complex<double> val = sumBy[ti * 9 + (size_t)si];
              if (val == std::complex<double>(0.0, 0.0))
                continue;
              const std::complex<double> cc = wq * val;
              const std::vector<double> &blk = spinBlocks[ti][(
                  (size_t)(q * npair + k) * (size_t)at.spinCount + (size_t)si)];
              for (int z = 0; z < dimB * dimK; ++z)
                acc[(size_t)z] += cc * blk[(size_t)z];
            }
          }
        }
      }
      for (int a = 0; a < dimB; ++a)
        for (int b = 0; b < dimK; ++b)
          out[(size_t)(dimB * i + a) * cols + (size_t)(dimK * j + b)] =
              acc[(size_t)a * dimK + (size_t)b];
    }
  }
  return out;
}

std::vector<std::complex<double>> momentumExplicitQuadraticD3D1Primitive(
    int particles, const Basis &braBasis, const SpinIsospinSpace &braSpace,
    int braComponent, const Basis &ketBasis, const SpinIsospinSpace &ketSpace,
    int ketComponent, const NNTable &table,
    const std::vector<ExplicitPairTerm> &terms) {
  if (braComponent < 0 || braComponent > 4 || ketComponent < 0 ||
      ketComponent > 4)
    throw std::invalid_argument(
        "momentumExplicitQuadraticD3D1Primitive: component must be 0..4");
  const CartesianWeight wBra = solidHarmonicWeight(braComponent);
  const CartesianWeight wKet = solidHarmonicWeight(ketComponent);
  std::array<std::complex<double>, 9> braWeight{}, ketWeight{};
  for (int z = 0; z < 9; ++z) {
    braWeight[(size_t)z] = std::complex<double>(wBra[(size_t)z], 0.0);
    ketWeight[(size_t)z] = std::complex<double>(wKet[(size_t)z], 0.0);
  }
  return momentumExplicitQuadraticD3D1WeightedPrimitive(
      particles, braBasis, braSpace, braWeight, ketBasis, ketSpace, ketWeight,
      table, terms);
}

} // namespace gausscode
