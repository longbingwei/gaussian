#include "gausscode/MultiForce.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

#include "gausscode/Geometry.h"
#include "gausscode/Projector.h"
#include "gausscode/Symmetry.h"

namespace gausscode {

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
  if (force.terms.empty())
    return out;
  for (const ForceTerm &term : force.terms)
    validateForceTerm(term);
  const Geometry geo(A);
  const SpatialWeights sw = spatialWeights(A);
  const int np = (int)sw.labels.size();
  const auto transforms = permutationTransforms(geo, sw.labels);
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
  // Rotated ket widths and directions per stored entry.
  std::vector<double> rotW((size_t)entries * d * d);
  std::vector<double> rotV((size_t)entries * d);
  for (int t = 0; t < entries; ++t) {
    const int idx = kl.entries[t];
    const int i = idx / np, p = idx % np;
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
  const bool withLinear = d == 4;
  for (size_t ti = 0; ti < force.terms.size(); ++ti) {
    const ForceTerm &term = force.terms[ti];
    out.matrices[ti].assign(2, std::vector<double>((size_t)n * n, 0.0));
    if (term.bodyRank > A)
      continue; // b > A contributes zero
    const SubsetFrames frames = subsetFrames(A, term.bodyRank);
    const int ns = (int)frames.subsets.size();
    const int r = frames.internal, s = d - r;
    // Reduced bra data per (shape, subset).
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
    // Ket loop: project each stored entry once, then all bras i >= j.
    std::vector<double> ketS((size_t)ns * s * s, 0.0);
    std::vector<double> ketW((size_t)ns * s, 0.0);
    std::vector<double> ketF(ns, 0.0);
    for (int t = 0; t < entries; ++t) {
      const int idx = kl.entries[t];
      const int j = idx / np;
      const double weight = kl.weights[t];
      for (int ss = 0; ss < ns; ++ss) {
        const ReducedSubset red =
            reducePrimitive(&rotW[(size_t)t * d * d], &rotV[(size_t)t * d], d,
                            frames, ss, term.kappa);
        for (int q = 0; q < s * s; ++q)
          ketS[(size_t)ss * s * s + q] = red.S[q];
        for (int q = 0; q < s; ++q)
          ketW[(size_t)ss * s + q] = red.w[q];
        ketF[ss] = red.f;
      }
      for (int i = j; i < n; ++i) {
        double total0 = 0.0, total1 = 0.0;
        for (int ss = 0; ss < ns; ++ss) {
          const double *Sbra = &braS[((size_t)i * ns + ss) * s * s];
          const double *Sket = &ketS[(size_t)ss * s * s];
          double sum[25] = {};
          for (int q = 0; q < s * s; ++q)
            sum[q] = Sbra[q] + Sket[q];
          const double det = s > 0 ? symmetricDeterminant(sum, s) : 1.0;
          const double P =
              ketF[ss] * braF[(size_t)i * ns + ss] * std::pow(det, -1.5);
          total0 += P;
          if (withLinear && s > 0) {
            double x[16] = {};
            solveSymmetric(sum, s, &braW[((size_t)i * ns + ss) * s], x);
            double contraction = 0.0;
            for (int q = 0; q < s; ++q)
              contraction += ketW[(size_t)ss * s + q] * x[q];
            total1 += P * contraction;
          }
        }
        out.matrices[ti][0][(size_t)i * n + j] += weight * total0;
        if (withLinear)
          out.matrices[ti][1][(size_t)i * n + j] += weight * total1;
      }
    }
    // Mirror the lower triangle (the summed operator commutes with the
    // permutation projector, so the one-sided sum is symmetric).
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
