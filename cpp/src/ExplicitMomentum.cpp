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

} // namespace gausscode
