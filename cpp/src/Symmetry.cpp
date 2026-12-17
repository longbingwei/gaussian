#include "gausscode/Symmetry.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace gausscode {

namespace {

KetLists fullKetLists(const SpatialWeights &sw, int shapes) {
  const int np = (int)sw.labels.size();
  KetLists k;
  k.offsets.resize((size_t)shapes + 1);
  for (int j = 0; j <= shapes; ++j)
    k.offsets[j] = j * np;
  k.entries.resize((size_t)shapes * np);
  std::iota(k.entries.begin(), k.entries.end(), 0);
  k.weights.resize((size_t)shapes * np);
  for (int j = 0; j < shapes; ++j)
    for (int p = 0; p < np; ++p)
      k.weights[(size_t)j * np + p] = sw.weights[p];
  return k;
}

int permutationCode(const int *perm) {
  int code = 0;
  for (int i = 0; i < 6; ++i)
    code = code * 6 + perm[i];
  return code;
}

} // namespace

SpatialWeights spatialWeights(int particles) {
  if (particles < 2 || particles > 6)
    throw std::invalid_argument("The spatial solver supports A=2,3,4,5,6");
  std::vector<int> perm(particles);
  std::iota(perm.begin(), perm.end(), 0);
  SpatialWeights out;
  do {
    out.labels.push_back(perm);
  } while (std::next_permutation(perm.begin(), perm.end()));
  const double np = (double)out.labels.size();
  out.weights.resize(out.labels.size());
  for (size_t p = 0; p < out.labels.size(); ++p) {
    const auto &label = out.labels[p];
    if (particles == 5) {
      // CG_FewBody [eq:projector-41]: S4 - S5 selects [41] from the space
      // symmetric on the alpha core.
      out.weights[p] = (5.0 * (label[4] == 4 ? 1.0 : 0.0) - 1.0) / np;
    } else if (particles == 6) {
      // CG_FewBody [eq:projector-42], [eq:pair-incidence]: the overlap
      // |b0 cap p(b0)| of the valence pair b0 = {4,5} selects the weights
      // (1.5, -2.25, 9)/6!.
      const int overlap = (label[4] >= 4 ? 1 : 0) + (label[5] >= 4 ? 1 : 0);
      static const double kPairWeight[3] = {1.5, -2.25, 9.0};
      out.weights[p] = kPairWeight[overlap] / np;
    } else {
      out.weights[p] = 1.0 / np;
    }
  }
  return out;
}

std::vector<double>
permutationTransforms(const Geometry &geo,
                      const std::vector<std::vector<int>> &labels) {
  const int A = geo.particles(), d = geo.dim();
  const auto &jac = geo.jacobiT();
  std::vector<double> out(labels.size() * (size_t)d * d, 0.0);
  for (size_t p = 0; p < labels.size(); ++p)
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        double s = 0.0;
        for (int i = 0; i < A; ++i)
          s += jac[(size_t)i * d + a] * jac[(size_t)labels[p][i] * d + b];
        out[(p * d + a) * d + b] = s;
      }
  return out;
}

KetLists ketLists(int particles, int shapes,
                  const std::vector<double> &widths) {
  const SpatialWeights sw = spatialWeights(particles);
  if (particles != 6)
    return fullKetLists(sw, shapes);
  const int d = particles - 1;
  if ((int)widths.size() != shapes * d * d)
    throw std::invalid_argument("ketLists needs shapes*d*d widths");
  const int np = (int)sw.labels.size();
  const Geometry geo(particles);
  const auto transforms = permutationTransforms(geo, sw.labels);
  std::vector<int> index(46656, -1);
  for (int p = 0; p < np; ++p)
    index[permutationCode(sw.labels[p].data())] = p;
  // tau swaps the valence pair (5 6): tau = [0,1,2,3,5,4].
  int tau[6] = {0, 1, 2, 3, 5, 4};
  // A transversal orders the preimages of 4 and 5, identity first.
  std::vector<int> reps;
  for (int p = 0; p < np; ++p) {
    int inverse[6];
    for (int i = 0; i < 6; ++i)
      inverse[sw.labels[p][i]] = i;
    if (inverse[4] < inverse[5])
      reps.push_back(p);
  }
  const size_t nreps = reps.size();
  std::vector<int> partners(nreps);
  for (size_t r = 0; r < nreps; ++r) {
    const auto &label = sw.labels[reps[r]];
    int q[6];
    for (int i = 0; i < 6; ++i)
      q[i] = tau[label[i]];
    partners[r] = index[permutationCode(q)];
  }
  const double *E = &transforms[(size_t)index[permutationCode(tau)] * d * d];
  std::vector<bool> invariant(shapes, false);
  bool any = false;
  for (int j = 0; j < shapes; ++j) {
    const double *B = &widths[(size_t)j * d * d];
    double scale = 0.0;
    for (int a = 0; a < d * d; ++a)
      scale = std::max(scale, std::fabs(B[a]));
    scale = std::max(scale, 1e-300);
    double EB[25] = {0}, R[25] = {0};
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        double s = 0.0;
        for (int c = 0; c < d; ++c)
          s += E[a * d + c] * B[c * d + b];
        EB[a * d + b] = s;
      }
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        double s = 0.0;
        for (int c = 0; c < d; ++c)
          s += EB[a * d + c] * E[b * d + c];
        R[a * d + b] = s;
      }
    bool same = true;
    for (int a = 0; a < d * d && same; ++a)
      if (std::fabs(R[a] - B[a]) > 1e-12 * scale)
        same = false;
    invariant[j] = same;
    any = any || same;
  }
  if (!any)
    return fullKetLists(sw, shapes);

  std::vector<double> repWeights(nreps);
  for (size_t r = 0; r < nreps; ++r)
    repWeights[r] = sw.weights[reps[r]] + sw.weights[partners[r]];
  KetLists k;
  k.offsets.push_back(0);
  for (int j = 0; j < shapes; ++j) {
    if (invariant[j]) {
      for (size_t r = 0; r < nreps; ++r) {
        k.entries.push_back(j * np + reps[r]);
        k.weights.push_back(repWeights[r]);
      }
      k.offsets.push_back((int)k.entries.size());
    } else {
      for (int p = 0; p < np; ++p) {
        k.entries.push_back(j * np + p);
        k.weights.push_back(sw.weights[p]);
      }
      k.offsets.push_back((int)k.entries.size());
    }
  }
  return k;
}

} // namespace gausscode
