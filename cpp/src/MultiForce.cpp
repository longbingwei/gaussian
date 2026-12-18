// Many-body Gaussian separable projector operators for the SU(4) path
// (plan sec. 5 P3; CG_FewBody [eq:multi-sep-force], [eq:multi-project],
// [eq:multi-element]). Each term is a sum over all b-particle subsets of the
// projected-subsets overlap; the kernel avoids materializing n x n subset
// matrices by reducing each primitive once and contracting reduced spectator
// algebra directly.
#include "gausscode/MultiForce.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

#include "gausscode/Geometry.h"
#include "gausscode/Projector.h"
#include "gausscode/Symmetry.h"

namespace gausscode {

// Evaluate every term in force.terms. The returned matrices[t][ell] are
// symmetric n x n blocks in the legacy reduced convention (ell=0 L=0, ell=1
// L=1 at d=4 only), summed over stored ket permutations with the same
// one-sided projector reduction as the pair kernel.
MultiForceSlots multiForceMatrices(int particles, const Basis &basis,
                                   const Interaction &force,
                                   bool reducePermutations) {
  if (basis.particles != particles || basis.dim != particles - 1)
    throw std::invalid_argument("basis dimensions do not match particles");
  const int A = particles, d = basis.dim, n = basis.shapes;
  if (d < 1 || d > 5)
    throw std::invalid_argument("unsupported intrinsic dimension");
  if ((int)basis.widths.size() != n * d * d ||
      (int)basis.directions.size() != n * d)
    throw std::invalid_argument("basis arrays do not match shapes");
  MultiForceSlots out;
  out.shapes = n;
  out.matrices.resize(force.terms.size());
  // No terms means no work; terms are validated before any rotation.
  if (force.terms.empty())
    return out;
  for (const ForceTerm &term : force.terms)
    validateForceTerm(term);
  const Geometry geo(A);
  const SpatialWeights sw = spatialWeights(A);
  const int np = (int)sw.labels.size();
  const auto transforms = permutationTransforms(geo, sw.labels);
  // Ket lists: reduced lists merge A=6 valence-exchange pairs into one
  // representative with summed weight ([eq:valence-exchange]); the false
  // path keeps all A! permutations for the unreduced comparison tests.
  KetLists kl;
  if (reducePermutations) {
    kl = ketLists(A, n, basis.widths);
  } else {
    kl.offsets.resize((size_t)n + 1);
    for (int j = 0; j <= n; ++j)
      kl.offsets[j] = j * np;
    kl.entries.resize((size_t)n * np);
    std::iota(kl.entries.begin(), kl.entries.end(), 0);
    kl.weights.resize((size_t)n * np);
    for (int j = 0; j < n; ++j)
      for (int p = 0; p < np; ++p)
        kl.weights[(size_t)j * np + p] = sw.weights[p];
  }
  const int entries = (int)kl.entries.size();
  // Rotated ket widths R = T B T^T and directions T v per stored ket entry
  // ([eq:permutation-action]). The bra stays unpermuted; only the ket is
  // conjugated by its permutation transform.
  std::vector<double> rotW((size_t)entries * d * d);
  std::vector<double> rotV((size_t)entries * d);
  for (int t = 0; t < entries; ++t) {
    const int idx = kl.entries[t];
    const int i = idx / np, p = idx % np;
    // T is the d x d permutation transform J^T P_p J for ket permutation p.
    const double *T = &transforms[((size_t)p * d) * d];
    const double *Bi = &basis.widths[(size_t)i * d * d];
    const double *vi = &basis.directions[(size_t)i * d];
    double TB[25] = {}, R[25] = {};
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        double s = 0.0;
        for (int c = 0; c < d; ++c)
          s += T[a * d + c] * Bi[c * d + b];
        TB[a * d + b] = s;
      }
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        double s = 0.0;
        for (int c = 0; c < d; ++c)
          s += TB[a * d + c] * T[b * d + c];
        R[a * d + b] = s;
      }
    double *dst = &rotW[(size_t)t * d * d];
    std::copy_n(R, d * d, dst);
    double *vd = &rotV[(size_t)t * d];
    for (int a = 0; a < d; ++a) {
      double s = 0.0;
      for (int b = 0; b < d; ++b)
        s += T[a * d + b] * vi[b];
      vd[a] = s;
    }
  }
  // L=1 slots exist only for A=5 (d=4); all other systems compute L=0 only.
  const bool withLinear = d == 4;
  for (size_t ti = 0; ti < force.terms.size(); ++ti) {
    const ForceTerm &term = force.terms[ti];
    out.matrices[ti].assign(2, std::vector<double>((size_t)n * n, 0.0));
    if (term.bodyRank > A)
      continue; // b > A contributes zero
    // Frames for all C(A,b) subsets in lexicographic order: r=b-1 internal
    // Jacobi directions U and s=d-r spectator directions L.
    const SubsetFrames frames = subsetFrames(A, term.bodyRank);
    const int ns = (int)frames.subsets.size();
    const int r = frames.internal, s = d - r;
    // Reduced bra data per (shape, subset): spectator overlap S=L^T B' L,
    // linear vector w=L^T v' and scalar prefactor f=A/(2 kappa)^(3r/4)
    // (CG_FewBody [eq:multi-element]). Bra reductions are reused across all
    // ket tiles and rows.
    std::vector<double> braS((size_t)n * ns * s * s, 0.0);
    std::vector<double> braW((size_t)n * ns * s, 0.0);
    std::vector<double> braF((size_t)n * ns, 0.0);
    for (int i = 0; i < n; ++i)
      for (int ss = 0; ss < ns; ++ss) {
        const ReducedSubset red = reducePrimitive(
            &basis.widths[(size_t)i * d * d], &basis.directions[(size_t)i * d],
            d, frames, ss, term.kappa);
        const size_t base = (size_t)i * ns + ss;
        for (int q = 0; q < s * s; ++q)
          braS[base * s * s + q] = red.S[q];
        for (int q = 0; q < s; ++q)
          braW[base * s + q] = red.w[q];
        braF[base] = red.f;
      }
    // Ket tiles: project a tile of stored entries once, then accumulate
    // every bra row i >= j in parallel (rows are exclusive per thread; the
    // tile order keeps the element summation order deterministic). kTile=512
    // bounds the projected-data memory while amortizing reduction cost.
    const int kTile = 512;
    std::vector<double> ketS((size_t)kTile * ns * s * s, 0.0);
    std::vector<double> ketW((size_t)kTile * ns * s, 0.0);
    std::vector<double> ketF((size_t)kTile * ns, 0.0);
    std::vector<int> ketJ(kTile, 0);
    std::vector<double> ketWeight(kTile, 0.0);
    for (int tileStart = 0; tileStart < entries; tileStart += kTile) {
      const int tileCount = std::min(kTile, entries - tileStart);
      for (int u = 0; u < tileCount; ++u) {
        const int t = tileStart + u;
        const int idx = kl.entries[t];
        ketJ[u] = idx / np;
        ketWeight[u] = kl.weights[t];
        for (int ss = 0; ss < ns; ++ss) {
          const ReducedSubset red =
              reducePrimitive(&rotW[(size_t)t * d * d], &rotV[(size_t)t * d], d,
                              frames, ss, term.kappa);
          const size_t base = (size_t)u * ns + ss;
          for (int q = 0; q < s * s; ++q)
            ketS[base * s * s + q] = red.S[q];
          for (int q = 0; q < s; ++q)
            ketW[base * s + q] = red.w[q];
          ketF[base] = red.f;
        }
      }
#pragma omp parallel for schedule(dynamic, 4)
      for (int i = 0; i < n; ++i) {
        double *row0 = &out.matrices[ti][0][(size_t)i * n];
        double *row1 =
            withLinear ? &out.matrices[ti][1][(size_t)i * n] : nullptr;
        for (int u = 0; u < tileCount; ++u) {
          const int j = ketJ[u];
          if (j > i)
            continue;
          const double weight = ketWeight[u];
          double total0 = 0.0, total1 = 0.0;
          for (int ss = 0; ss < ns; ++ss) {
            const double *Sbra =
                s > 0 ? &braS[((size_t)i * ns + ss) * s * s] : nullptr;
            const size_t kbase = (size_t)u * ns + ss;
            const double *Sket = s > 0 ? &ketS[kbase * s * s] : nullptr;
            double sum[16];
            for (int q = 0; q < s * s; ++q)
              sum[q] = Sbra[q] + Sket[q];
            double weightFactor = 1.0;
            if (s > 0) {
              // Scalar subset overlap: f_k f_l det(S_k + S_l)^(-3/2)
              // ([eq:multi-element]); s=0 (b=A) has det=1.
              const double inv = 1.0 / symmetricDeterminant(sum, s);
              weightFactor = inv * std::sqrt(inv);
            }
            const double P =
                ketF[kbase] * braF[(size_t)i * ns + ss] * weightFactor;
            total0 += P;
            // Linear slot: solve (S_k + S_l) x = w_bra, then contract
            // w_ket^T x; zero when there is no spectator space.
            if (withLinear && s > 0) {
              double x[16] = {};
              solveSymmetric(sum, s, &braW[((size_t)i * ns + ss) * s], x);
              double contraction = 0.0;
              for (int q = 0; q < s; ++q)
                contraction += ketW[kbase * s + q] * x[q];
              total1 += P * contraction;
            }
          }
          row0[j] += weight * total0;
          if (withLinear)
            row1[j] += weight * total1;
        }
      }
    }
    // Mirror the lower triangle (the summed operator commutes with the
    // permutation projector, so the one-sided sum is symmetric). Only rows
    // j <= i were accumulated above.
    for (int block = 0; block < 2; ++block) {
      auto &M = out.matrices[ti][block];
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < i; ++j)
          M[(size_t)j * n + i] = M[(size_t)i * n + j];
    }
  }
  return out;
}

} // namespace gausscode
