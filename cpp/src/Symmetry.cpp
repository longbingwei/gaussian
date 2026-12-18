// Spatial permutation projectors and ket-permutation lists for the SU(4)
// path (CG_FewBody [eq:alpha-basis-function], [eq:permutation-action],
// [eq:projector-41], [eq:projector-42], [eq:pair-incidence],
// [eq:valence-exchange]).
#include "gausscode/Symmetry.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace gausscode {

namespace {

// Every shape keeps all A! permutations in lexicographic order (identity
// first); entries are flat indices j*np + p with the projector weights or
// the optional override.
KetLists fullKetLists(const SpatialWeights &sw, int shapes,
                      const std::vector<double> *weights) {
  const int np = (int)sw.labels.size();
  if (weights && (int)weights->size() != np)
    throw std::invalid_argument(
        "ketLists: weight override must match the permutation count");
  KetLists k;
  k.offsets.resize((size_t)shapes + 1);
  for (int j = 0; j <= shapes; ++j)
    k.offsets[j] = j * np;
  k.entries.resize((size_t)shapes * np);
  std::iota(k.entries.begin(), k.entries.end(), 0);
  k.weights.resize((size_t)shapes * np);
  for (int j = 0; j < shapes; ++j)
    for (int p = 0; p < np; ++p)
      k.weights[(size_t)j * np + p] = weights ? (*weights)[p] : sw.weights[p];
  return k;
}

// Base-6 encoding of an A=6 permutation (values 0..5) for O(1) lookup.
int permutationCode(const int *perm) {
  int code = 0;
  for (int i = 0; i < 6; ++i)
    code = code * 6 + perm[i];
  return code;
}

// Valence-exchange data of A=6: the exchange transform transforms[tau] for
// tau=(5 6) and the transversal of stored permutation pairs: reps have the
// preimage of particle 4 before the preimage of particle 5 (identity first),
// partners are tau composed on the left. See [eq:valence-exchange].
struct ExchangeData {
  const SpatialWeights *sw{nullptr};
  std::vector<double> transforms;
  const double *E{nullptr};
  std::vector<int> reps;
  std::vector<int> partners;
};

// Whether an explicit weight override is invariant under the valence
// exchange (w_{tau p} = w_p), which the A=6 ket reduction relies on.
bool exchangeInvariantWeights(const ExchangeData &ex,
                              const std::vector<double> &weights) {
  double scale = 0.0;
  for (double v : weights)
    scale = std::max(scale, std::fabs(v));
  scale = std::max(scale, 1e-300);
  for (size_t r = 0; r < ex.reps.size(); ++r)
    if (std::fabs(weights[ex.reps[r]] - weights[ex.partners[r]]) >
        1e-12 * scale)
      return false;
  return true;
}

// Build the exchange transform E, the transversal reps and their tau
// partners; index maps permutation codes back to label-list positions.
ExchangeData exchangeData(const SpatialWeights &sw) {
  const int np = (int)sw.labels.size();
  const int d = 5;
  ExchangeData ex;
  ex.sw = &sw;
  const Geometry geo(6);
  ex.transforms = permutationTransforms(geo, sw.labels);
  std::vector<int> index(46656, -1);
  for (int p = 0; p < np; ++p)
    index[permutationCode(sw.labels[p].data())] = p;
  int tau[6] = {0, 1, 2, 3, 5, 4};
  ex.E = &ex.transforms[(size_t)index[permutationCode(tau)] * d * d];
  for (int p = 0; p < np; ++p) {
    int inverse[6];
    for (int i = 0; i < 6; ++i)
      inverse[sw.labels[p][i]] = i;
    if (inverse[4] < inverse[5])
      ex.reps.push_back(p);
  }
  for (int rep : ex.reps) {
    const auto &label = sw.labels[rep];
    int q[6];
    for (int i = 0; i < 6; ++i)
      q[i] = tau[label[i]];
    ex.partners.push_back(index[permutationCode(q)]);
  }
  return ex;
}

// Whether E B E^T = B within 1e-12 max|B| ([eq:valence-exchange]); such a
// shape needs only one representative per {p, tau p} pair because the
// exchange cancels in the ket sum with combined weights.
bool invariantWidth(const double *B, const double *E, int d) {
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
  for (int a = 0; a < d * d; ++a)
    if (std::fabs(R[a] - B[a]) > 1e-12 * scale)
      return false;
  return true;
}

// Validate the width array size before indexing it for A=6 exchange checks.
void requireShapeWidths(int shapes, const std::vector<double> &widths, int d,
                        const char *who) {
  if (shapes < 1 || (int)widths.size() != shapes * d * d)
    throw std::invalid_argument(std::string(who) + " needs shapes*d*d widths");
}

} // namespace

// Lexicographic labels and projector weights: 1/A! for A=2..4 (full
// symmetrizer), [41] weights at A=5 and [42] pair-incidence weights at A=6.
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
      // symmetric on the alpha core; label[4]==4 means particle 5 is fixed.
      out.weights[p] = (5.0 * (label[4] == 4 ? 1.0 : 0.0) - 1.0) / np;
    } else if (particles == 6) {
      // CG_FewBody [eq:projector-42], [eq:pair-incidence]: the overlap of
      // the valence pair {4,5} with its image after the permutation selects
      // the three weights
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

// Row-major nperm x d x d transforms J^T P_p J ([eq:permutation-action]);
// the convention matches the legacy symmetry.spatial_permutations output.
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

// Count ket entries without materializing the lists (memory estimator):
// A=2..5 store shapes*A!; A=6 reduces only shapes invariant under E, else
// falls back to full lists.
int ketEntryCount(int particles, int shapes, const std::vector<double> &widths,
                  const std::vector<double> *weights) {
  const SpatialWeights sw = spatialWeights(particles);
  const int np = (int)sw.labels.size();
  if (weights && (int)weights->size() != np)
    throw std::invalid_argument(
        "ketEntryCount: weight override must match the permutation count");
  if (particles != 6)
    return shapes * np;
  const int d = 5;
  requireShapeWidths(shapes, widths, d, "ketEntryCount");
  const ExchangeData ex = exchangeData(sw);
  if (weights && !exchangeInvariantWeights(ex, *weights))
    return shapes * np;
  const int nreps = (int)ex.reps.size();
  int entries = 0;
  bool any = false;
  for (int j = 0; j < shapes; ++j) {
    if (invariantWidth(&widths[(size_t)j * d * d], ex.E, d)) {
      entries += nreps;
      any = true;
    } else {
      entries += np;
    }
  }
  return any ? entries : shapes * np;
}

// Build stored ket lists for the kernel. At A=6 shapes invariant under the
// valence exchange tau=(5 6) keep one representative of each pair with the
// combined weight w_p + w_{tau p}; other shapes keep all A! permutations.
KetLists ketLists(int particles, int shapes, const std::vector<double> &widths,
                  const std::vector<double> *weights) {
  const SpatialWeights sw = spatialWeights(particles);
  if (particles != 6)
    return fullKetLists(sw, shapes, weights);
  const int d = 5;
  requireShapeWidths(shapes, widths, d, "ketLists");
  const int np = (int)sw.labels.size();
  if (weights && (int)weights->size() != np)
    throw std::invalid_argument(
        "ketLists: weight override must match the permutation count");
  ExchangeData ex = exchangeData(sw);
  if (weights && !exchangeInvariantWeights(ex, *weights))
    return fullKetLists(sw, shapes, weights);
  std::vector<bool> invariant(shapes, false);
  bool any = false;
  for (int j = 0; j < shapes; ++j) {
    invariant[j] = invariantWidth(&widths[(size_t)j * d * d], ex.E, d);
    any = any || invariant[j];
  }
  if (!any)
    return fullKetLists(sw, shapes, weights);
  // Precompute the pairwise combined weights for invariant shapes.
  const size_t nreps = ex.reps.size();
  std::vector<double> repWeights(nreps);
  for (size_t r = 0; r < nreps; ++r) {
    const double wr = weights ? (*weights)[ex.reps[r]] : sw.weights[ex.reps[r]];
    const double wp =
        weights ? (*weights)[ex.partners[r]] : sw.weights[ex.partners[r]];
    repWeights[r] = wr + wp;
  }
  KetLists k;
  k.offsets.push_back(0);
  for (int j = 0; j < shapes; ++j) {
    if (invariant[j]) {
      for (size_t r = 0; r < nreps; ++r) {
        k.entries.push_back(j * np + ex.reps[r]);
        k.weights.push_back(repWeights[r]);
      }
    } else {
      for (int p = 0; p < np; ++p) {
        k.entries.push_back(j * np + p);
        k.weights.push_back(weights ? (*weights)[p] : sw.weights[p]);
      }
    }
    k.offsets.push_back((int)k.entries.size());
  }
  return k;
}

} // namespace gausscode
