// P5-2 many-body L=0 matrix elements of momentum-space pair operators in
// the explicit (S,T) sectors: pair spin-isospin projectors, signed
// permutation action and the normalized pair spectral kernel
// (CG_FewBody [eq:sector-momentum], [eq:singlet-pair-weights]).
#include "gausscode/ExplicitMomentum.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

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
    const NNTable &table, const std::vector<ExplicitPairTerm> &terms) {
  const int A = particles, d = A - 1, n = basis.shapes;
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

  // Validate every term (l = 0 blocks only) and keep the weighted blocks.
  struct ActiveTerm {
    int s, t;
    std::vector<double> vblock;
  };
  std::vector<ActiveTerm> active;
  for (const ExplicitPairTerm &term : terms) {
    if (term.s < 0 || term.s > 1 || term.t < 0 || term.t > 1)
      throw std::invalid_argument(
          "momentumExplicitQuadraticPairOperator: pair spin/isospin must be "
          "0 or 1");
    if (term.l != 0)
      throw std::invalid_argument(
          "momentumExplicitQuadraticPairOperator: only l = 0 (S-wave) table "
          "blocks enter the L=2 diagonal kernel");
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

  // Spin-isospin blocks P^s_k P^t_k sgn(q) U_q for every active term,
  // permutation and pair (same structure as the L=0 kernel).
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
    std::vector<double> acc((size_t)na * d2);
    for (int j = 0; j < n; ++j) {
      std::fill(acc.begin(), acc.end(), 0.0);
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
            // Schur-complement corrections w = uz - rho * b and their
            // solves under Nmat^-1.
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
          // Contract the pair kernel with the table blocks on the grid.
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
              const double a1 = UI1 * UI1, a2 = UI2 * UI2, a3 = 2.0 * UI1 * UI2;
              const double b1 = UJ1 * UJ1, b2 = UJ2 * UJ2, b3 = 2.0 * UJ1 * UJ2;
              const double c11 = a1 * b1, c22 = a2 * b2, c33 = a3 * b3;
              const double c12 = a1 * b2 + a2 * b1;
              const double c13 = a1 * b3 + a3 * b1;
              const double c23 = a2 * b3 + a3 * b2;
              // Wick cross term -4 Cov (u_i^T w^2 u_j): the w^2 tensor
              // averages to (tr(w^2)/3) (i_0 on k.k and k'.k', i_0' on
              // k.k'), contributing the crossW2 bracket below.
              const double crossW2 = -(4.0 / 3.0) * cov *
                                     ((UI1 * UJ1 + UI2 * UJ2) * s0 +
                                      (UI1 * UJ2 + UI2 * UJ1) * sgnP1);
              const double poly =
                  w2 * ((c11 + c22) * angA + c12 * angB + (c13 + c23) * angC +
                        c33 * angD + 2.0 * cov * cov * s0 + crossW2);
              const double expo = -aEff * pp * pp - bEff * p * p + u;
              kernel[(size_t)a * np + b] = wd[(size_t)a] * wd[(size_t)b] * 4.0 *
                                           kL2Pi * norm * std::exp(expo) * poly;
            }
          }
          for (int ti = 0; ti < na; ++ti) {
            const double *kern = &kernel[0];
            double sum = 0.0;
            for (size_t z = 0; z < (size_t)np * np; ++z)
              sum += active[ti].vblock[z] * kern[z];
            if (sum == 0.0)
              continue;
            const double coeff = wq * sum;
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
  // Hermiticity (the one-sided pair-summed operator is symmetric).
  for (int r = 0; r < N; ++r)
    for (int c = r + 1; c < N; ++c) {
      const double s = 0.5 * (out[(size_t)r * N + c] + out[(size_t)c * N + r]);
      out[(size_t)r * N + c] = s;
      out[(size_t)c * N + r] = s;
    }
  return out;
}

} // namespace gausscode
