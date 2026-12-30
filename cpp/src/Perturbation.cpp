// Perturbation-theory core: retained-space second-order energies
// ([eq:pt-expansion], [eq:pt-spectral]), the independent response-space
// reduction ([eq:response-reduction], [eq:response-solve],
// [eq:pt-hylleraas]) and finite-difference checks
// ([eq:cg-perturbation], [eq:pt-finite-difference]).
#include "gausscode/Perturbation.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>

#include <cblas.h>
#include <lapacke.h>

namespace gausscode {

namespace {

int squareDim(const std::vector<double> &m, const char *what) {
  const int n = (int)std::lround(std::sqrt((double)m.size()));
  if (n < 1 || (size_t)n * n != m.size())
    throw std::invalid_argument(std::string("perturbation: ") + what +
                                " must be a square matrix");
  return n;
}

void requireFinite(const std::vector<double> &v, const char *what) {
  for (double x : v)
    if (!std::isfinite(x))
      throw std::invalid_argument(std::string("perturbation: non-finite ") +
                                  what);
}

double dot(const std::vector<double> &a, const std::vector<double> &b) {
  double s = 0.0;
  for (size_t i = 0; i < a.size(); ++i)
    s += a[i] * b[i];
  return s;
}

double norm(const std::vector<double> &a) { return std::sqrt(dot(a, a)); }

// Row-major n x n matrix times vector.
std::vector<double> matVec(const std::vector<double> &A, int n,
                           const std::vector<double> &x) {
  std::vector<double> y((size_t)n, 0.0);
  for (int i = 0; i < n; ++i) {
    double s = 0.0;
    for (int j = 0; j < n; ++j)
      s += A[(size_t)i * n + j] * x[(size_t)j];
    y[(size_t)i] = s;
  }
  return y;
}

// Symmetric dense eigen-decomposition of a row-major n x n matrix;
// ascending eigenvalues and normalized eigenvectors (vectors[k] length n).
void symmetricEigen(const std::vector<double> &A, int n,
                    std::vector<double> &values,
                    std::vector<std::vector<double>> &vectors) {
  // LAPACKE_dsyevd reads the lower triangle column-major; mirror the
  // symmetric input as in canonicalize.
  std::vector<double> col((size_t)n * n);
  for (int c = 0; c < n; ++c)
    for (int r = 0; r < n; ++r)
      col[(size_t)c * n + r] = A[(size_t)r * n + c];
  values.assign((size_t)n, 0.0);
  if (LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'V', 'L', n, col.data(), n,
                     values.data()) != 0)
    throw std::runtime_error("LAPACKE_dsyevd failed in Perturbation");
  vectors.assign((size_t)n, std::vector<double>((size_t)n, 0.0));
  for (int k = 0; k < n; ++k)
    for (int i = 0; i < n; ++i)
      vectors[(size_t)k][(size_t)i] = col[(size_t)k * n + i];
}

// Symmetric check used for the dense H0 inputs: reject matrices whose
// asymmetry exceeds rounding of their own scale.
void requireSymmetric(const std::vector<double> &A, int n, const char *what) {
  double scale = 0.0;
  for (double x : A)
    scale = std::max(scale, std::fabs(x));
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j)
      if (std::fabs(A[(size_t)i * n + j] - A[(size_t)j * n + i]) >
          1e-10 * std::max(1.0, scale))
        throw std::invalid_argument(std::string("perturbation: ") + what +
                                    " must be symmetric");
}

void validateOptions(const PerturbationOptions &options) {
  if (!(options.overlapTolerance > 0.0 && options.overlapTolerance < 1.0))
    throw std::invalid_argument("perturbation: invalid overlap tolerance");
  if (!(options.stationarityTolerance >= 0.0) || !(options.zeroTolerance > 0.0))
    throw std::invalid_argument("perturbation: invalid tolerances");
  if (!(options.cgTolerance > 0.0 && options.cgTolerance < 1.0))
    throw std::invalid_argument("perturbation: invalid CG tolerance");
  if (options.cgMaxIterations < 0)
    throw std::invalid_argument("perturbation: invalid CG iteration cap");
}

// FNV-1a fingerprint of the retained space layout and a state vector; used
// to refuse a source-cache key reused for a different state.
std::uint64_t stateFingerprint(const RetainedSpace &space,
                               const std::vector<double> &state) {
  std::uint64_t h = 1469598103934665603ULL;
  auto mix = [&](std::uint64_t v) {
    for (int k = 0; k < 8; ++k) {
      h ^= (v >> (8 * k)) & 0xffULL;
      h *= 1099511628211ULL;
    }
  };
  mix((std::uint64_t)space.dim);
  mix((std::uint64_t)space.blockCount);
  for (int b = 0; b <= space.blockCount; ++b)
    mix((std::uint64_t)space.offsets[(size_t)b]);
  for (double x : state) {
    std::uint64_t bits = 0;
    std::memcpy(&bits, &x, sizeof(bits));
    mix(bits);
  }
  return h;
}

} // namespace

std::vector<double> RetainedSpace::embed(int block,
                                         const std::vector<double> &z) const {
  if (block < 0 || block >= blockCount)
    throw std::invalid_argument("RetainedSpace::embed: invalid block");
  const int begin = offsets[(size_t)block];
  const int end = offsets[(size_t)block + 1];
  if ((int)z.size() != end - begin)
    throw std::invalid_argument("RetainedSpace::embed: coefficient size");
  std::vector<double> out((size_t)dim, 0.0);
  for (int i = begin; i < end; ++i)
    out[(size_t)i] = z[(size_t)(i - begin)];
  return out;
}

RetainedSpace directSumRetained(const std::vector<RetainedBlock> &blocks) {
  if (blocks.empty())
    throw std::invalid_argument("directSumRetained: empty block list");
  RetainedSpace out;
  out.blockCount = (int)blocks.size();
  out.offsets.assign((size_t)out.blockCount + 1, 0);
  for (int b = 0; b < out.blockCount; ++b) {
    const RetainedBlock &blk = blocks[(size_t)b];
    if (blk.map.rank < 1 || blk.map.inputShapes < 1)
      throw std::invalid_argument("directSumRetained: invalid metric map");
    const int rank = blk.map.rank;
    if ((int)blk.h0.size() != rank * rank)
      throw std::invalid_argument("directSumRetained: H0 size does not match "
                                  "map rank");
    requireFinite(blk.h0, "block H0");
    requireSymmetric(blk.h0, rank, "block H0");
    out.labels.push_back(blk.label);
    out.maps.push_back(blk.map);
    out.offsets[(size_t)b + 1] = out.offsets[(size_t)b] + rank;
  }
  out.dim = out.offsets.back();
  out.h0.assign((size_t)out.dim * out.dim, 0.0);
  for (int b = 0; b < out.blockCount; ++b) {
    const int begin = out.offsets[(size_t)b];
    const int rank = out.offsets[(size_t)b + 1] - begin;
    const std::vector<double> &h = blocks[(size_t)b].h0;
    for (int i = 0; i < rank; ++i)
      for (int j = 0; j < rank; ++j)
        out.h0[(size_t)(begin + i) * out.dim + (begin + j)] =
            h[(size_t)i * rank + j];
  }
  return out;
}

RetainedEigenSystem retainedEigenSystem(const std::vector<double> &h, int dim) {
  if (dim < 1 || h.size() != (size_t)dim * dim)
    throw std::invalid_argument(
        "retainedEigenSystem: dimension does not match matrix");
  requireFinite(h, "H0");
  requireSymmetric(h, dim, "H0");
  RetainedEigenSystem out;
  out.dim = dim;
  symmetricEigen(h, dim, out.values, out.vectors);
  return out;
}

double generalizedLowestEigenvalue(const std::vector<double> &overlap,
                                   const std::vector<double> &h,
                                   double overlapTolerance) {
  const int n = squareDim(overlap, "overlap");
  if ((int)h.size() != n * n)
    throw std::invalid_argument(
        "generalizedLowestEigenvalue: operator size does not match overlap");
  requireFinite(overlap, "overlap");
  requireFinite(h, "H0");
  const CanonicalResult can = canonicalize(overlap, {h}, overlapTolerance, 0.0);
  std::vector<double> values;
  std::vector<std::vector<double>> vectors;
  symmetricEigen(can.operators[0], can.map.rank, values, vectors);
  return values[0];
}

const std::vector<double> *SourceCache::find(const std::string &key,
                                             std::uint64_t stateHash) const {
  const auto it = entries_.find(key);
  if (it == entries_.end())
    return nullptr;
  if (it->second.stateHash != stateHash)
    throw std::invalid_argument(
        "SourceCache: key reused for a different state vector");
  return &it->second.values;
}

void SourceCache::store(const std::string &key, std::uint64_t stateHash,
                        std::vector<double> values) {
  const auto it = entries_.find(key);
  if (it != entries_.end() && it->second.stateHash != stateHash)
    throw std::invalid_argument(
        "SourceCache: key reused for a different state vector");
  entries_[key] = Entry{stateHash, std::move(values)};
}

void SourceCache::clear() { entries_.clear(); }

int SourceCache::size() const { return (int)entries_.size(); }

SourceSet buildSources(const RetainedSpace &space,
                       const std::vector<double> &state,
                       const std::vector<SourceTerm> &terms,
                       const std::string &cacheKey, SourceCache *cache) {
  if (space.dim < 1 || (int)state.size() != space.dim ||
      (int)space.offsets.size() != space.blockCount + 1 ||
      (int)space.maps.size() != space.blockCount)
    throw std::invalid_argument("buildSources: invalid retained space/state");
  requireFinite(state, "state");
  std::vector<std::string> names;
  std::vector<std::vector<int>> perName;
  for (int t = 0; t < (int)terms.size(); ++t) {
    const SourceTerm &term = terms[(size_t)t];
    if (!term.op)
      throw std::invalid_argument("buildSources: missing source operator");
    if (term.braBlock < 0 || term.braBlock >= space.blockCount ||
        term.ketBlock < 0 || term.ketBlock >= space.blockCount)
      throw std::invalid_argument("buildSources: invalid source block");
    if (cache && term.operatorId.empty())
      throw std::invalid_argument(
          "buildSources: operatorId is required with a source cache");
    const MetricMap &braMap = space.maps[(size_t)term.braBlock];
    const MetricMap &ketMap = space.maps[(size_t)term.ketBlock];
    if (braMap.basisHash != 0 && term.braBasisHash != braMap.basisHash)
      throw std::invalid_argument(
          "buildSources: source term bra basis does not match the retained "
          "block");
    if (ketMap.basisHash != 0 && term.ketBasisHash != ketMap.basisHash)
      throw std::invalid_argument(
          "buildSources: source term ket basis does not match the retained "
          "block");
    int idx = -1;
    for (int k = 0; k < (int)names.size(); ++k)
      if (names[(size_t)k] == term.name) {
        idx = k;
        break;
      }
    if (idx < 0) {
      names.push_back(term.name);
      perName.push_back({});
      idx = (int)names.size() - 1;
    }
    perName[(size_t)idx].push_back(t);
  }
  const std::uint64_t hash = stateFingerprint(space, state);
  SourceSet out;
  out.sources.reserve(names.size());
  for (size_t g = 0; g < names.size(); ++g) {
    // Group signature: operator identity and block routing of every term,
    // so a changed operator cannot reuse a stale cached entry.
    std::string signature;
    for (int ti : perName[g]) {
      const SourceTerm &term = terms[(size_t)ti];
      signature += term.operatorId + "@" + std::to_string(term.braBlock) +
                   "->" + std::to_string(term.ketBlock) + ";";
    }
    const std::string key =
        (cacheKey.empty() ? "" : cacheKey + "/") + names[g] + "#" + signature;
    if (cache) {
      if (const std::vector<double> *hit = cache->find(key, hash)) {
        out.sources.push_back({names[g], *hit});
        ++out.cacheHits;
        continue;
      }
    }
    std::vector<double> total((size_t)space.dim, 0.0);
    for (int ti : perName[g]) {
      const SourceTerm &term = terms[(size_t)ti];
      const MetricMap &bra = space.maps[(size_t)term.braBlock];
      const MetricMap &ket = space.maps[(size_t)term.ketBlock];
      const int kBegin = space.offsets[(size_t)term.ketBlock];
      const int kRank = space.offsets[(size_t)term.ketBlock + 1] - kBegin;
      double z2 = 0.0;
      for (int k = 0; k < kRank; ++k)
        z2 += state[(size_t)(kBegin + k)] * state[(size_t)(kBegin + k)];
      if (z2 == 0.0)
        continue; // vanishing ket slice: no provider call
      std::vector<double> cPrim((size_t)ket.inputShapes, 0.0);
      if (kRank == ket.rank) {
        cblas_dgemv(CblasRowMajor, CblasNoTrans, ket.inputShapes, ket.rank, 1.0,
                    ket.C.data(), ket.rank, state.data() + kBegin, 1, 0.0,
                    cPrim.data(), 1);
      } else {
        for (int a = 0; a < ket.inputShapes; ++a) {
          double acc = 0.0;
          for (int k = 0; k < kRank; ++k)
            acc +=
                ket.C[(size_t)a * ket.rank + k] * state[(size_t)(kBegin + k)];
          cPrim[(size_t)a] = acc;
        }
      }
      const std::vector<double> outc = term.op(cPrim);
      ++out.evaluations;
      if ((int)outc.size() != bra.inputShapes)
        throw std::invalid_argument(
            "buildSources: primitive output size mismatch");
      const int bBegin = space.offsets[(size_t)term.braBlock];
      cblas_dgemv(CblasRowMajor, CblasTrans, bra.inputShapes, bra.rank, 1.0,
                  bra.C.data(), bra.rank, outc.data(), 1, 1.0,
                  total.data() + bBegin, 1);
    }
    if (cache)
      cache->store(key, hash, total);
    out.sources.push_back({names[g], std::move(total)});
  }
  return out;
}

SourceSet buildSources(const RetainedSpace &space,
                       const std::vector<double> &state,
                       const std::vector<DenseSourceTerm> &terms) {
  if (space.dim < 1 || (int)state.size() != space.dim ||
      (int)space.offsets.size() != space.blockCount + 1)
    throw std::invalid_argument("buildSources: invalid retained space/state");
  requireFinite(state, "state");
  std::vector<std::string> names;
  std::vector<std::vector<int>> perName;
  for (int t = 0; t < (int)terms.size(); ++t) {
    const DenseSourceTerm &term = terms[(size_t)t];
    if ((int)term.matrix.size() != space.dim * space.dim)
      throw std::invalid_argument(
          "buildSources: dense source matrix size does not match the "
          "retained space");
    requireFinite(term.matrix, "dense source matrix");
    int idx = -1;
    for (int k = 0; k < (int)names.size(); ++k)
      if (names[(size_t)k] == term.name) {
        idx = k;
        break;
      }
    if (idx < 0) {
      names.push_back(term.name);
      perName.push_back({});
      idx = (int)names.size() - 1;
    }
    perName[(size_t)idx].push_back(t);
  }
  SourceSet out;
  out.sources.reserve(names.size());
  for (size_t g = 0; g < names.size(); ++g) {
    std::vector<double> total((size_t)space.dim, 0.0);
    for (int ti : perName[g]) {
      const DenseSourceTerm &term = terms[(size_t)ti];
      cblas_dgemv(CblasRowMajor, CblasNoTrans, space.dim, space.dim, 1.0,
                  term.matrix.data(), space.dim, state.data(), 1, 1.0,
                  total.data(), 1);
      ++out.evaluations;
    }
    out.sources.push_back({names[g], std::move(total)});
  }
  return out;
}

int trackedBlock(const RetainedSpace &space, const std::vector<double> &state,
                 double *blockWeight) {
  if (space.dim < 1 || (int)state.size() != space.dim ||
      (int)space.offsets.size() != space.blockCount + 1)
    throw std::invalid_argument("trackedBlock: invalid retained space/state");
  requireFinite(state, "state");
  int best = 0;
  double bestW = -1.0;
  for (int b = 0; b < space.blockCount; ++b) {
    double w = 0.0;
    for (int i = space.offsets[(size_t)b]; i < space.offsets[(size_t)b + 1];
         ++i)
      w += state[(size_t)i] * state[(size_t)i];
    if (w > bestW) {
      bestW = w;
      best = b;
    }
  }
  if (blockWeight)
    *blockWeight = bestW;
  return best;
}

GroupedSplit aggregateSourceSplit(const PerturbationResult &result,
                                  const std::vector<std::string> &groups) {
  const int nsrc = (int)result.sourceNames.size();
  if ((int)groups.size() != nsrc ||
      (int)result.sourceSplit.size() != nsrc * nsrc)
    throw std::invalid_argument(
        "aggregateSourceSplit: group count does not match sources");
  GroupedSplit out;
  std::vector<int> groupOf((size_t)nsrc, 0);
  for (int k = 0; k < nsrc; ++k) {
    int idx = -1;
    for (int m = 0; m < (int)out.groups.size(); ++m)
      if (out.groups[(size_t)m] == groups[(size_t)k]) {
        idx = m;
        break;
      }
    if (idx < 0) {
      out.groups.push_back(groups[(size_t)k]);
      idx = (int)out.groups.size() - 1;
    }
    groupOf[(size_t)k] = idx;
  }
  const int ng = (int)out.groups.size();
  out.values.assign((size_t)ng * ng, 0.0);
  for (int a = 0; a < nsrc; ++a)
    for (int b = 0; b < nsrc; ++b)
      out.values[(size_t)groupOf[(size_t)a] * ng + groupOf[(size_t)b]] +=
          result.sourceSplit[(size_t)a * nsrc + b];
  for (double v : out.values)
    out.total += v;
  return out;
}

RadiusValue radiusCorrection(double meanSquare, double deltaMeanSquare) {
  if (!std::isfinite(meanSquare) || !std::isfinite(deltaMeanSquare))
    throw std::invalid_argument("radiusCorrection: non-finite input");
  if (!(meanSquare > 0.0))
    throw std::invalid_argument(
        "radiusCorrection: a positive mean-square radius is required");
  const double r = std::sqrt(meanSquare);
  return {r, deltaMeanSquare / (2.0 * r)};
}

double firstOrderObservable(const RetainedSpace &space,
                            const std::vector<double> &reference,
                            const std::vector<double> &psi1,
                            const std::vector<PerturbationSource> &o0Sources,
                            double o1Expectation) {
  if (space.dim < 1 || (int)reference.size() != space.dim ||
      (int)psi1.size() != space.dim)
    throw std::invalid_argument(
        "firstOrderObservable: invalid retained space or state");
  requireFinite(reference, "reference");
  requireFinite(psi1, "psi1");
  if (std::fabs(dot(reference, reference) - 1.0) > 1e-8)
    throw std::invalid_argument(
        "firstOrderObservable: reference is not normalized");
  if (!std::isfinite(o1Expectation))
    throw std::invalid_argument("firstOrderObservable: non-finite O1 term");
  double mix = 0.0;
  for (const PerturbationSource &src : o0Sources) {
    if ((int)src.values.size() != space.dim)
      throw std::invalid_argument(
          "firstOrderObservable: source size does not match the space");
    requireFinite(src.values, "insertion source");
    mix += dot(src.values, psi1);
  }
  return o1Expectation + 2.0 * mix;
}

namespace {

PerturbationResult
perturbSecondOrderCore(const std::vector<double> &h0, int dim,
                       const std::vector<double> &reference,
                       const std::vector<PerturbationSource> &sources,
                       const std::vector<double> &response, int responseKets,
                       std::optional<double> directW2,
                       const PerturbationOptions &options,
                       double certifiedGap) {
  if (dim < 1 || h0.size() != (size_t)dim * dim)
    throw std::invalid_argument(
        "perturbation: H0 size does not match the retained space");
  if ((int)reference.size() != dim)
    throw std::invalid_argument(
        "perturbation: reference size does not match the retained space");
  if (responseKets < 0 || response.size() != (size_t)dim * (size_t)responseKets)
    throw std::invalid_argument(
        "perturbation: response matrix size does not match kets x dim");
  validateOptions(options);
  requireFinite(h0, "H0");
  requireFinite(reference, "reference");
  requireFinite(response, "response kets");
  requireSymmetric(h0, dim, "H0");
  if (directW2 && !std::isfinite(*directW2))
    throw std::invalid_argument("perturbation: non-finite direct W2 term");
  const double refNorm2 = dot(reference, reference);
  if (std::fabs(refNorm2 - 1.0) > 1e-8)
    throw std::invalid_argument("perturbation: reference is not normalized");
  for (const PerturbationSource &src : sources) {
    if ((int)src.values.size() != dim)
      throw std::invalid_argument(
          "perturbation: source size does not match the retained space");
    requireFinite(src.values, "source");
  }

  PerturbationResult out;
  out.hasW2 = directW2.has_value();
  out.e2Direct = directW2.value_or(0.0);

  // Reference energy E0 = <0|H0|0> and the stationarity residual
  // (H0 - E0)|0> against the retained space (plan sec. 8 P6a).
  const std::vector<double> h0Ref = matVec(h0, dim, reference);
  out.e0 = dot(reference, h0Ref);
  std::vector<double> residual((size_t)dim, 0.0);
  for (int i = 0; i < dim; ++i)
    residual[(size_t)i] = h0Ref[(size_t)i] - out.e0 * reference[(size_t)i];
  out.referenceResidual = norm(residual);
  out.stationary = out.referenceResidual <=
                   options.stationarityTolerance * std::max(1.0, norm(h0Ref));
  if (!out.stationary && options.requireStationary)
    throw std::runtime_error(
        "perturbation: reference is not an eigenstate of H0 in the retained "
        "space (residual " +
        std::to_string(out.referenceResidual) + " MeV)");

  // E1 = sum_k <0|W_k|0> and the combined source W1 |0>.
  const int nsrc = (int)sources.size();
  std::vector<double> v((size_t)dim, 0.0);
  out.sourceNames.reserve((size_t)nsrc);
  out.e1Split.assign((size_t)nsrc, 0.0);
  for (int k = 0; k < nsrc; ++k) {
    out.sourceNames.push_back(sources[(size_t)k].name);
    out.e1Split[(size_t)k] = dot(reference, sources[(size_t)k].values);
    out.e1 += out.e1Split[(size_t)k];
    for (int i = 0; i < dim; ++i)
      v[(size_t)i] += sources[(size_t)k].values[(size_t)i];
  }
  std::vector<double> qv((size_t)dim, 0.0);
  for (int i = 0; i < dim; ++i)
    qv[(size_t)i] = v[(size_t)i] - out.e1 * reference[(size_t)i];
  out.sourceNorm2 = dot(qv, qv);
  const double sourceScale = std::max(1.0, norm(v));
  const double zero2 = options.zeroTolerance * sourceScale;
  out.symmetryZero = out.sourceNorm2 <= zero2 * zero2;

  // Response reduction of plan sec. 8 P6a: d = R^T|0>, r = R^T(H0-E0)|0>,
  // N_Q = R^T R - dd^T, s_k = R^T W_k|0> - d E1_k and
  // A_Q = R^T(H0-E0)R - rd^T - dr^T.
  const int m = responseKets;
  out.responseKets = m;
  out.coefficients.assign((size_t)m, 0.0);
  out.psi1.assign((size_t)dim, 0.0);
  out.sourceSplit.assign((size_t)nsrc * (size_t)nsrc, 0.0);
  if (m > 0) {
    // Normalize each response column to unit norm before the reduction: E2
    // is invariant under rescaling a response ket, but the dependent-
    // direction test and canonicalize's diagonal floor are not. The
    // coefficients are rescaled back to the input columns before returning.
    std::vector<double> colNorm((size_t)m, 0.0);
    std::vector<double> nr = response;
    for (int j = 0; j < m; ++j) {
      double s = 0.0;
      for (int i = 0; i < dim; ++i)
        s += response[(size_t)i * m + (size_t)j] *
             response[(size_t)i * m + (size_t)j];
      colNorm[(size_t)j] = std::sqrt(s);
      if (colNorm[(size_t)j] > 0.0) {
        const double inv = 1.0 / colNorm[(size_t)j];
        for (int i = 0; i < dim; ++i)
          nr[(size_t)i * m + (size_t)j] *= inv;
      }
    }
    std::vector<double> d((size_t)m, 0.0), r((size_t)m, 0.0);
    std::vector<std::vector<double>> wk((size_t)nsrc,
                                        std::vector<double>((size_t)m, 0.0));
    std::vector<double> rr((size_t)m * m, 0.0);
    for (int j = 0; j < m; ++j) {
      double dj = 0.0, rj = 0.0;
      for (int i = 0; i < dim; ++i) {
        const double rij = nr[(size_t)i * m + (size_t)j];
        dj += rij * reference[(size_t)i];
        rj += rij * residual[(size_t)i];
      }
      d[(size_t)j] = dj;
      r[(size_t)j] = rj;
      for (int k = 0; k < nsrc; ++k) {
        double s = 0.0;
        for (int i = 0; i < dim; ++i)
          s += nr[(size_t)i * m + (size_t)j] *
               sources[(size_t)k].values[(size_t)i];
        wk[(size_t)k][(size_t)j] = s;
      }
      for (int b = j; b < m; ++b) {
        double s = 0.0;
        for (int i = 0; i < dim; ++i)
          s += nr[(size_t)i * m + (size_t)j] * nr[(size_t)i * m + (size_t)b];
        rr[(size_t)j * m + (size_t)b] = s;
        rr[(size_t)b * m + (size_t)j] = s;
      }
    }

    // N_Q = R^T R - d d^T; a response space with no direction beyond the
    // reference has no retained response dimension.
    std::vector<double> nq((size_t)m * m, 0.0);
    double maxNqDiag = 0.0, maxRrDiag = 0.0;
    for (int a = 0; a < m; ++a) {
      maxRrDiag = std::max(maxRrDiag, rr[(size_t)a * m + (size_t)a]);
      for (int b = 0; b < m; ++b)
        nq[(size_t)a * m + (size_t)b] =
            rr[(size_t)a * m + (size_t)b] - d[(size_t)a] * d[(size_t)b];
      maxNqDiag = std::max(maxNqDiag, std::fabs(nq[(size_t)a * m + (size_t)a]));
    }
    const bool haveDirections =
        maxRrDiag > 0.0 && maxNqDiag > options.overlapTolerance * maxRrDiag;
    if (haveDirections) {
      const bool useCg =
          options.solver == PerturbationSolver::ConjugateGradient;
      // Apply A_Q to an m-vector of response coordinates:
      //   A_Q x = R^T (H0 - E0)(R x) - r (d^T x) - d (r^T x).
      auto applyAq = [&](const std::vector<double> &x) {
        std::vector<double> rx((size_t)dim, 0.0);
        for (int i = 0; i < dim; ++i) {
          double acc = 0.0;
          for (int j = 0; j < m; ++j)
            acc += nr[(size_t)i * m + (size_t)j] * x[(size_t)j];
          rx[(size_t)i] = acc;
        }
        std::vector<double> z = matVec(h0, dim, rx);
        for (int i = 0; i < dim; ++i)
          z[(size_t)i] -= out.e0 * rx[(size_t)i];
        const double dtx = dot(d, x);
        const double rtx = dot(r, x);
        std::vector<double> y((size_t)m, 0.0);
        for (int j = 0; j < m; ++j) {
          double acc = 0.0;
          for (int i = 0; i < dim; ++i)
            acc += nr[(size_t)i * m + (size_t)j] * z[(size_t)i];
          y[(size_t)j] = acc - r[(size_t)j] * dtx - d[(size_t)j] * rtx;
        }
        return y;
      };

      // Drop dependent directions of N_Q: C_Q^T N_Q C_Q = I; the dense path
      // also forms A' = C_Q^T A_Q C_Q (CG applies A_Q on the fly).
      std::vector<double> aq;
      if (!useCg) {
        aq.assign((size_t)m * m, 0.0);
        for (int b = 0; b < m; ++b) {
          std::vector<double> unit((size_t)m, 0.0);
          unit[(size_t)b] = 1.0;
          const std::vector<double> col = applyAq(unit);
          for (int a = 0; a < m; ++a)
            aq[(size_t)a * m + (size_t)b] = col[(size_t)a];
        }
        for (int a = 0; a < m; ++a)
          for (int b = a + 1; b < m; ++b) {
            const double s = 0.5 * (aq[(size_t)a * m + (size_t)b] +
                                    aq[(size_t)b * m + (size_t)a]);
            aq[(size_t)a * m + (size_t)b] = s;
            aq[(size_t)b * m + (size_t)a] = s;
          }
      }
      const CanonicalResult cq =
          useCg ? canonicalize(nq, {}, options.overlapTolerance, 0.0)
                : canonicalize(nq, {aq}, options.overlapTolerance, 0.0);
      const int mr = cq.map.rank;
      const std::vector<double> &cqMap = cq.map.C; // m x mr row-major
      out.responseDimension = mr;

      // Whitened operator y -> C_Q^T A_Q C_Q y.
      auto applyWhitened = [&](const std::vector<double> &yv) {
        std::vector<double> x((size_t)m, 0.0);
        for (int a = 0; a < m; ++a) {
          double acc = 0.0;
          for (int i = 0; i < mr; ++i)
            acc += cqMap[(size_t)a * mr + (size_t)i] * yv[(size_t)i];
          x[(size_t)a] = acc;
        }
        const std::vector<double> ax = applyAq(x);
        std::vector<double> outv((size_t)mr, 0.0);
        for (int i = 0; i < mr; ++i) {
          double acc = 0.0;
          for (int a = 0; a < m; ++a)
            acc += cqMap[(size_t)a * mr + (size_t)i] * ax[(size_t)a];
          outv[(size_t)i] = acc;
        }
        return outv;
      };

      // Dense path: diagonalize the whitened operator and reject negative
      // or near-zero curvature of the full reduced space.
      std::vector<double> lam;
      std::vector<std::vector<double>> vec;
      if (!useCg) {
        symmetricEigen(cq.operators[0], mr, lam, vec);
        double maxAbs = 0.0;
        for (double x : lam)
          maxAbs = std::max(maxAbs, std::fabs(x));
        const double curvTol = options.zeroTolerance * std::max(1.0, maxAbs);
        int negative = 0;
        double minLam = std::numeric_limits<double>::infinity();
        for (double x : lam) {
          if (x < -curvTol)
            ++negative;
          minLam = std::min(minLam, x);
        }
        if (negative > 0)
          throw std::runtime_error(
              "perturbation: reduced response operator is not positive "
              "definite (" +
              std::to_string(negative) + " negative direction(s), lowest " +
              std::to_string(minLam) +
              " MeV); the reference is not the ground state of the retained "
              "space");
        if (minLam <= curvTol)
          throw std::runtime_error(
              "perturbation: reduced response operator has a near-zero "
              "eigenvalue (" +
              std::to_string(minLam) +
              " MeV): degenerate reference or vanishing response denominator");
        out.minGap = minLam;
        out.iterations = 0;
      }

      // Reduced solve A' y = -rhs: dense eigen-solve or conjugate gradients
      // through applyWhitened (plan sec. 8 P6b). Only the combined source
      // records the iteration and gap diagnostics.
      auto solveReduced = [&](const std::vector<double> &rhs,
                              bool record) -> std::vector<double> {
        const double rhsNorm = norm(rhs);
        if (rhsNorm == 0.0) {
          if (record) {
            out.iterations = 0;
            if (useCg)
              out.minGap = 0.0;
          }
          return std::vector<double>((size_t)mr, 0.0);
        }
        if (!useCg) {
          std::vector<double> y((size_t)mr, 0.0);
          for (int k = 0; k < mr; ++k) {
            double proj = 0.0;
            for (int i = 0; i < mr; ++i)
              proj += vec[(size_t)k][(size_t)i] * rhs[(size_t)i];
            const double coef = -proj / lam[(size_t)k];
            for (int i = 0; i < mr; ++i)
              y[(size_t)i] += coef * vec[(size_t)k][(size_t)i];
          }
          return y;
        }
        // Conjugate gradients on the positive definite whitened operator.
        std::vector<double> y((size_t)mr, 0.0);
        std::vector<double> rvec((size_t)mr, 0.0);
        for (int i = 0; i < mr; ++i)
          rvec[(size_t)i] = -rhs[(size_t)i];
        std::vector<double> p = rvec;
        double rr = dot(rvec, rvec);
        const int maxIter =
            options.cgMaxIterations > 0 ? options.cgMaxIterations : 4 * mr + 32;
        std::vector<double> alpha, beta;
        bool converged = false;
        int it = 0;
        while (!converged && it < maxIter) {
          const std::vector<double> Ap = applyWhitened(p);
          const double pAp = dot(p, Ap);
          if (!(pAp > 0.0))
            throw std::runtime_error(
                "perturbation: reduced response operator is not positive "
                "definite (CG curvature p^T A' p = " +
                std::to_string(pAp) + ")");
          const double a = rr / pAp;
          for (int i = 0; i < mr; ++i) {
            y[(size_t)i] += a * p[(size_t)i];
            rvec[(size_t)i] -= a * Ap[(size_t)i];
          }
          const double rrNew = dot(rvec, rvec);
          alpha.push_back(a);
          ++it;
          if (std::sqrt(rrNew) <= options.cgTolerance * rhsNorm) {
            converged = true;
            break;
          }
          const double b = rrNew / rr;
          beta.push_back(b);
          for (int i = 0; i < mr; ++i)
            p[(size_t)i] = rvec[(size_t)i] + b * p[(size_t)i];
          rr = rrNew;
        }
        if (!converged)
          throw std::runtime_error(
              "perturbation: conjugate gradient did not converge in " +
              std::to_string(maxIter) + " iterations (whitened residual " +
              std::to_string(norm(rvec)) + ")");
        // Smallest Ritz value of the final Krylov tridiagonal: an upper
        // estimate of the true minimum gap.
        std::vector<double> T((size_t)it * it, 0.0);
        for (int j = 0; j < it; ++j) {
          double diag = 1.0 / alpha[(size_t)j];
          if (j > 0)
            diag += beta[(size_t)(j - 1)] / alpha[(size_t)(j - 1)];
          T[(size_t)j * it + (size_t)j] = diag;
          if (j + 1 < it) {
            const double off = std::sqrt(beta[(size_t)j]) / alpha[(size_t)j];
            T[(size_t)j * it + (size_t)(j + 1)] = off;
            T[(size_t)(j + 1) * it + (size_t)j] = off;
          }
        }
        std::vector<double> ritzValues;
        std::vector<std::vector<double>> ritzVectors;
        symmetricEigen(T, it, ritzValues, ritzVectors);
        if (!(ritzValues[0] > 0.0))
          throw std::runtime_error(
              "perturbation: reduced response operator is not positive "
              "definite (CG Ritz value " +
              std::to_string(ritzValues[0]) + " MeV)");
        if (record) {
          out.iterations = it;
          out.minGap = ritzValues[0];
        }
        return y;
      };

      // s_k = w_k - d E1_k and s = sum_k s_k.
      std::vector<std::vector<double>> sk((size_t)nsrc,
                                          std::vector<double>((size_t)m, 0.0));
      std::vector<double> s((size_t)m, 0.0);
      for (int k = 0; k < nsrc; ++k)
        for (int j = 0; j < m; ++j) {
          sk[(size_t)k][(size_t)j] =
              wk[(size_t)k][(size_t)j] - d[(size_t)j] * out.e1Split[(size_t)k];
          s[(size_t)j] += sk[(size_t)k][(size_t)j];
        }

      // Whitened sources chat = C_Q^T s.
      auto whiten = [&](const std::vector<double> &vecM) {
        std::vector<double> chat((size_t)mr, 0.0);
        for (int a = 0; a < mr; ++a) {
          double acc = 0.0;
          for (int j = 0; j < m; ++j)
            acc += cqMap[(size_t)j * mr + a] * vecM[(size_t)j];
          chat[(size_t)a] = acc;
        }
        return chat;
      };
      const std::vector<double> ct = whiten(s);
      out.capturedNorm2 = dot(ct, ct);
      const std::vector<double> y = solveReduced(ct, true);
      const std::vector<double> Ay = applyWhitened(y);
      double res2 = 0.0;
      for (int i = 0; i < mr; ++i) {
        const double e = Ay[(size_t)i] + ct[(size_t)i];
        res2 += e * e;
      }
      const double ctNorm = norm(ct);
      const double eta = std::sqrt(res2);
      out.solveResidual = ctNorm > 0.0 ? eta / ctNorm : eta;
      out.certifiedGap = certifiedGap;
      const double gapForBound = certifiedGap > 0.0 ? certifiedGap : out.minGap;
      out.solutionErrorBound = gapForBound > 0.0 ? eta / gapForBound : 0.0;

      // x = C_Q y; psi1 = Q R x = R x - |0> d^T x.
      std::vector<double> x((size_t)m, 0.0);
      for (int a = 0; a < m; ++a) {
        double acc = 0.0;
        for (int i = 0; i < mr; ++i)
          acc += cqMap[(size_t)a * mr + i] * y[(size_t)i];
        x[(size_t)a] = acc;
      }
      for (int j = 0; j < m; ++j)
        out.coefficients[(size_t)j] =
            colNorm[(size_t)j] > 0.0 ? x[(size_t)j] / colNorm[(size_t)j] : 0.0;
      out.referenceSubtraction = dot(d, x);
      for (int i = 0; i < dim; ++i) {
        double acc = 0.0;
        for (int j = 0; j < m; ++j)
          acc += nr[(size_t)i * m + (size_t)j] * x[(size_t)j];
        out.psi1[(size_t)i] =
            acc - reference[(size_t)i] * out.referenceSubtraction;
      }
      out.e2Iter = dot(s, x);

      // Source split T_ab = s_a^T x_b = chat_a^T y_b; symmetric by
      // reciprocity when the reduced operator is symmetric.
      std::vector<std::vector<double>> chatK(
          (size_t)nsrc, std::vector<double>((size_t)mr, 0.0));
      std::vector<std::vector<double>> yK((size_t)nsrc,
                                          std::vector<double>((size_t)mr, 0.0));
      for (int k = 0; k < nsrc; ++k) {
        chatK[(size_t)k] = whiten(sk[(size_t)k]);
        yK[(size_t)k] = solveReduced(chatK[(size_t)k], false);
      }
      for (int a = 0; a < nsrc; ++a)
        for (int b = 0; b < nsrc; ++b)
          out.sourceSplit[(size_t)a * nsrc + b] =
              dot(chatK[(size_t)a], yK[(size_t)b]);
    }
    out.missedNorm2 = std::max(0.0, out.sourceNorm2 - out.capturedNorm2);
  } else {
    out.missedNorm2 = out.sourceNorm2;
  }
  out.insufficientBasis =
      !out.symmetryZero && out.capturedNorm2 <= zero2 * zero2;
  out.e2 = out.e2Direct + out.e2Iter;
  out.e0PlusE1 = out.e0 + out.e1;
  out.cumulative = out.e0PlusE1 + out.e2;
  return out;
}

} // namespace

double certifyDenseGroundState(const RetainedSpace &space,
                               const std::vector<double> &reference) {
  if (space.dim < 1 || (int)reference.size() != space.dim ||
      (int)space.offsets.size() != space.blockCount + 1)
    throw std::invalid_argument(
        "certifyDenseGroundState: invalid retained space/state");
  requireFinite(reference, "reference");
  if (std::fabs(dot(reference, reference) - 1.0) > 1e-8)
    throw std::invalid_argument(
        "certifyDenseGroundState: reference is not normalized");
  requireFinite(space.h0, "H0");
  const std::vector<double> h0Ref = matVec(space.h0, space.dim, reference);
  const double e0 = dot(reference, h0Ref);
  std::vector<double> residual((size_t)space.dim, 0.0);
  for (int i = 0; i < space.dim; ++i)
    residual[(size_t)i] = h0Ref[(size_t)i] - e0 * reference[(size_t)i];
  if (norm(residual) > 1e-8 * std::max(1.0, norm(h0Ref)))
    throw std::runtime_error(
        "certifyDenseGroundState: reference is not an eigenstate of H0");
  double maxAbsH = 0.0;
  for (double v : space.h0)
    maxAbsH = std::max(maxAbsH, std::fabs(v));
  const double tol = 1e-8 * std::max(1.0, maxAbsH);
  const RetainedEigenSystem eig = retainedEigenSystem(space.h0, space.dim);
  if (e0 - eig.values[0] > tol)
    throw std::runtime_error(
        "certifyDenseGroundState: reference is not the lowest state of the "
        "coupled reference group");
  if (space.dim < 2)
    throw std::runtime_error(
        "certifyDenseGroundState: no response direction above the reference");
  const double gap = eig.values[1] - e0;
  if (gap <= tol)
    throw std::runtime_error(
        "certifyDenseGroundState: degenerate reference in the coupled "
        "reference group");
  return gap;
}

double certifyGroundState(const RetainedSpace &space,
                          const std::vector<double> &reference) {
  if (space.dim < 1 || (int)reference.size() != space.dim ||
      (int)space.offsets.size() != space.blockCount + 1)
    throw std::invalid_argument(
        "certifyGroundState: invalid retained space/state");
  requireFinite(reference, "reference");
  if (std::fabs(dot(reference, reference) - 1.0) > 1e-8)
    throw std::invalid_argument(
        "certifyGroundState: reference is not normalized");

  // P6d-3 (R61b): a coupled reference group has off-block H0 entries and is
  // certified by the dense ground-state certificate.
  for (int b = 0; b < space.blockCount; ++b) {
    const int bBegin = space.offsets[(size_t)b];
    const int bEnd = space.offsets[(size_t)b + 1];
    for (int c = 0; c < space.blockCount; ++c) {
      if (b == c)
        continue;
      const int cBegin = space.offsets[(size_t)c];
      const int cEnd = space.offsets[(size_t)c + 1];
      for (int i = bBegin; i < bEnd; ++i)
        for (int j = cBegin; j < cEnd; ++j)
          if (space.h0[(size_t)i * space.dim + (size_t)j] != 0.0)
            return certifyDenseGroundState(space, reference);
    }
  }

  // The reference must live in exactly one retained block.
  int refBlock = -1;
  for (int b = 0; b < space.blockCount; ++b) {
    double w = 0.0;
    for (int i = space.offsets[(size_t)b]; i < space.offsets[(size_t)b + 1];
         ++i)
      w += reference[(size_t)i] * reference[(size_t)i];
    if (w > 1e-10) {
      if (refBlock >= 0 || w < 1.0 - 1e-8)
        throw std::runtime_error(
            "certifyGroundState: reference must lie in one retained block");
      refBlock = b;
    }
  }
  if (refBlock < 0)
    throw std::runtime_error("certifyGroundState: empty reference");
  const double e0 = dot(reference, matVec(space.h0, space.dim, reference));

  auto blockMatrix = [&](int b) {
    const int begin = space.offsets[(size_t)b];
    const int rank = space.offsets[(size_t)b + 1] - begin;
    std::vector<double> h((size_t)rank * rank, 0.0);
    for (int i = 0; i < rank; ++i)
      for (int j = 0; j < rank; ++j)
        h[(size_t)i * rank + j] =
            space.h0[(size_t)(begin + i) * space.dim + (size_t)(begin + j)];
    return h;
  };
  double maxAbsH = 0.0;
  for (double v : space.h0)
    maxAbsH = std::max(maxAbsH, std::fabs(v));
  const double tol = 1e-8 * std::max(1.0, maxAbsH);

  // The reference block: stationary, lowest, nondegenerate eigenstate.
  double minGap = std::numeric_limits<double>::infinity();
  const int refBegin = space.offsets[(size_t)refBlock];
  const int refRank = space.offsets[(size_t)refBlock + 1] - refBegin;
  {
    const std::vector<double> h = blockMatrix(refBlock);
    std::vector<double> z((size_t)refRank, 0.0);
    for (int i = 0; i < refRank; ++i)
      z[(size_t)i] = reference[(size_t)(refBegin + i)];
    const std::vector<double> hz = matVec(h, refRank, z);
    const double e0b = dot(z, hz);
    double r2 = 0.0;
    for (int i = 0; i < refRank; ++i) {
      const double r = hz[(size_t)i] - e0b * z[(size_t)i];
      r2 += r * r;
    }
    if (std::sqrt(r2) > 1e-8 * std::max(1.0, norm(hz)))
      throw std::runtime_error(
          "certifyGroundState: reference is not an eigenstate of its block");
    std::vector<double> vals;
    std::vector<std::vector<double>> vecs;
    symmetricEigen(h, refRank, vals, vecs);
    if (e0b - vals[0] > tol)
      throw std::runtime_error(
          "certifyGroundState: reference is not the lowest state of its "
          "block");
    if (refRank > 1) {
      const double gap = vals[1] - e0b;
      if (gap <= tol)
        throw std::runtime_error(
            "certifyGroundState: degenerate reference in its block");
      minGap = std::min(minGap, gap);
    }
  }

  // Every distinct response block must lie above the reference. Blocks
  // repeat across channels (identical H0 matrices), so diagonalize once.
  std::vector<std::vector<double>> distinctH;
  std::vector<double> distinctMin;
  const std::vector<double> refH = blockMatrix(refBlock);
  distinctH.push_back(refH);
  {
    std::vector<double> vals;
    std::vector<std::vector<double>> vecs;
    symmetricEigen(refH, refRank, vals, vecs);
    distinctMin.push_back(vals[0]);
  }
  for (int b = 0; b < space.blockCount; ++b) {
    if (b == refBlock)
      continue;
    const std::vector<double> h = blockMatrix(b);
    int k = -1;
    for (int m = 0; m < (int)distinctH.size(); ++m)
      if (distinctH[(size_t)m] == h) {
        k = m;
        break;
      }
    if (k < 0) {
      const int rank = space.offsets[(size_t)b + 1] - space.offsets[(size_t)b];
      std::vector<double> vals;
      std::vector<std::vector<double>> vecs;
      symmetricEigen(h, rank, vals, vecs);
      distinctH.push_back(h);
      distinctMin.push_back(vals[0]);
      k = (int)distinctH.size() - 1;
    }
    const double gap = distinctMin[(size_t)k] - e0;
    if (gap <= tol)
      throw std::runtime_error(
          "certifyGroundState: a response block lies at or below the "
          "reference energy");
    minGap = std::min(minGap, gap);
  }
  if (!std::isfinite(minGap))
    throw std::runtime_error(
        "certifyGroundState: no response block above the reference");
  return minGap;
}

PerturbationResult
perturbSecondOrder(const std::vector<double> &h0, int dim,
                   const std::vector<double> &reference,
                   const std::vector<PerturbationSource> &sources,
                   const std::vector<double> &response, int responseKets,
                   std::optional<double> directW2,
                   const PerturbationOptions &options) {
  return perturbSecondOrderCore(h0, dim, reference, sources, response,
                                responseKets, directW2, options, 0.0);
}

PerturbationResult perturbSecondOrder(
    const RetainedSpace &space, const std::vector<double> &reference,
    const std::vector<PerturbationSource> &sources,
    const std::vector<double> &response, int responseKets,
    std::optional<double> directW2, const PerturbationOptions &options) {
  validateOptions(options);
  double certifiedGap = 0.0;
  if (options.solver == PerturbationSolver::ConjugateGradient)
    certifiedGap = certifyGroundState(space, reference);
  return perturbSecondOrderCore(space.h0, space.dim, reference, sources,
                                response, responseKets, directW2, options,
                                certifiedGap);
}

PerturbationResult perturbSecondOrderGeneralized(
    const std::vector<double> &overlap, const std::vector<double> &h0,
    const std::vector<double> &w1, const std::vector<double> *w2,
    const std::vector<double> &reference,
    const std::vector<std::vector<double>> &response,
    const PerturbationOptions &options) {
  const int n = squareDim(overlap, "overlap");
  if ((int)h0.size() != n * n || (int)w1.size() != n * n)
    throw std::invalid_argument(
        "perturbation: operator size does not match overlap");
  if (w2 && (int)w2->size() != n * n)
    throw std::invalid_argument("perturbation: W2 size does not match overlap");
  if ((int)reference.size() != n)
    throw std::invalid_argument(
        "perturbation: reference size does not match overlap");
  validateOptions(options);
  requireFinite(overlap, "overlap");
  requireFinite(h0, "H0");
  requireFinite(w1, "W1");
  if (w2)
    requireFinite(*w2, "W2");
  requireFinite(reference, "reference");
  for (const std::vector<double> &r : response) {
    if ((int)r.size() != n)
      throw std::invalid_argument(
          "perturbation: response ket size does not match overlap");
    requireFinite(r, "response ket");
  }

  std::vector<std::vector<double>> operands = {h0, w1};
  if (w2)
    operands.push_back(*w2);
  const CanonicalResult can =
      canonicalize(overlap, operands, options.overlapTolerance, 0.0);
  const MetricMap &map = can.map;
  const int rank = map.rank;
  const std::vector<double> &hret = can.operators[0];
  const std::vector<double> &w1ret = can.operators[1];

  // Orthonormal retained coordinates of a physical vector: z = C^T N v.
  auto toRetained = [&](const std::vector<double> &v) {
    std::vector<double> nv((size_t)n, 0.0);
    for (int i = 0; i < n; ++i) {
      double s = 0.0;
      for (int j = 0; j < n; ++j)
        s += overlap[(size_t)i * n + j] * v[(size_t)j];
      nv[(size_t)i] = s;
    }
    std::vector<double> z((size_t)rank, 0.0);
    for (int a = 0; a < rank; ++a) {
      double s = 0.0;
      for (int i = 0; i < n; ++i)
        s += map.C[(size_t)i * rank + a] * nv[(size_t)i];
      z[(size_t)a] = s;
    }
    return z;
  };
  const std::vector<double> zref = toRetained(reference);
  const double zn2 = dot(zref, zref);
  if (std::fabs(zn2 - 1.0) > 1e-8)
    throw std::invalid_argument(
        "perturbation: reference is not normalized in the retained metric");

  // Source W1|0> in retained coordinates and response kets z = C^T N R.
  const std::vector<double> src = matVec(w1ret, rank, zref);
  std::vector<PerturbationSource> sources = {{"W1", src}};
  const int mr = (int)response.size();
  std::vector<double> resp((size_t)rank * (size_t)mr, 0.0);
  for (int j = 0; j < mr; ++j) {
    const std::vector<double> &r = response[(size_t)j];
    double rn2 = 0.0;
    for (int i = 0; i < n; ++i) {
      double acc = 0.0;
      for (int k = 0; k < n; ++k)
        acc += overlap[(size_t)i * n + k] * r[(size_t)k];
      rn2 += r[(size_t)i] * acc;
    }
    const std::vector<double> z = toRetained(r);
    const double zn2 = dot(z, z);
    if (rn2 > 0.0 && std::fabs(zn2 - rn2) > 1e-8 * rn2)
      throw std::invalid_argument(
          "perturbation: response ket has a component outside the retained "
          "overlap range");
    for (int a = 0; a < rank; ++a)
      resp[(size_t)a * mr + (size_t)j] = z[(size_t)a];
  }
  std::optional<double> directW2;
  if (w2) {
    const std::vector<double> w2ref = matVec(can.operators[2], rank, zref);
    directW2 = dot(zref, w2ref);
  }
  return perturbSecondOrder(hret, rank, zref, sources, resp, mr, directW2,
                            options);
}

double lowestPerturbedEnergy(const std::vector<double> &h0, int dim,
                             const std::vector<double> &reference,
                             const std::vector<PerturbationSource> &sources,
                             std::optional<double> directW2, double lambda,
                             const PerturbationOptions &options,
                             std::vector<double> *eigenvector) {
  if (dim < 1 || h0.size() != (size_t)dim * dim)
    throw std::invalid_argument(
        "lowestPerturbedEnergy: H0 size does not match the retained space");
  if ((int)reference.size() != dim)
    throw std::invalid_argument(
        "lowestPerturbedEnergy: reference size does not match the retained "
        "space");
  validateOptions(options);
  requireFinite(h0, "H0");
  requireFinite(reference, "reference");
  requireSymmetric(h0, dim, "H0");
  if (!std::isfinite(lambda))
    throw std::invalid_argument("lowestPerturbedEnergy: non-finite lambda");
  if (directW2 && !std::isfinite(*directW2))
    throw std::invalid_argument(
        "lowestPerturbedEnergy: non-finite direct W2 term");
  if (std::fabs(dot(reference, reference) - 1.0) > 1e-8)
    throw std::invalid_argument(
        "lowestPerturbedEnergy: reference is not normalized");

  // Same stationarity check as the core: the +/-lambda model is only the
  // retained perturbation Hamiltonian when |0> is an H0 eigenstate.
  const std::vector<double> h0Ref = matVec(h0, dim, reference);
  const double e0 = dot(reference, h0Ref);
  std::vector<double> residual((size_t)dim, 0.0);
  for (int i = 0; i < dim; ++i)
    residual[(size_t)i] = h0Ref[(size_t)i] - e0 * reference[(size_t)i];
  const double refResidual = norm(residual);
  if (options.requireStationary &&
      refResidual > options.stationarityTolerance * std::max(1.0, norm(h0Ref)))
    throw std::runtime_error(
        "lowestPerturbedEnergy: reference is not an eigenstate of H0 in the "
        "retained space (residual " +
        std::to_string(refResidual) + " MeV)");

  std::vector<double> v((size_t)dim, 0.0);
  for (const PerturbationSource &src : sources) {
    if ((int)src.values.size() != dim)
      throw std::invalid_argument(
          "lowestPerturbedEnergy: source size does not match the retained "
          "space");
    requireFinite(src.values, "source");
    for (int i = 0; i < dim; ++i)
      v[(size_t)i] += src.values[(size_t)i];
  }
  const double e1 = dot(reference, v);
  const double e2d = directW2.value_or(0.0);

  // H(lambda) = H0 + lambda (|0><v| + |v><0| - E1 |0><0|)
  //             + lambda^2 E2d |0><0|; the O(lambda) reference column
  // carries the full v = W1|0>, the diagonal removes the double-counted
  // E1 and the O(lambda^2) term is the direct W2 expectation. Every W1
  // element not coupling the reference enters the retained energy only at
  // O(lambda^3) or higher.
  std::vector<double> h = h0;
  for (int i = 0; i < dim; ++i)
    for (int j = 0; j < dim; ++j)
      h[(size_t)i * dim + j] +=
          lambda * (reference[(size_t)i] * v[(size_t)j] +
                    v[(size_t)i] * reference[(size_t)j] -
                    e1 * reference[(size_t)i] * reference[(size_t)j]) +
          lambda * lambda * e2d * reference[(size_t)i] * reference[(size_t)j];
  std::vector<double> values;
  std::vector<std::vector<double>> vectors;
  symmetricEigen(h, dim, values, vectors);
  if (eigenvector)
    *eigenvector = vectors[0];
  return values[0];
}

namespace {

RetainedSample retainedComplexBranch(
    std::vector<std::complex<double>> a, int dim,
    const std::vector<double> &reference, const char *where,
    const std::vector<std::complex<double>> *continuation = nullptr) {
  std::vector<std::complex<double>> w((size_t)dim);
  std::vector<std::complex<double>> vr((size_t)dim * dim);
  std::vector<std::complex<double>> vl(1);
  if (LAPACKE_zgeev(LAPACK_COL_MAJOR, 'N', 'V', dim,
                    reinterpret_cast<lapack_complex_double *>(a.data()), dim,
                    reinterpret_cast<lapack_complex_double *>(w.data()),
                    reinterpret_cast<lapack_complex_double *>(vl.data()), 1,
                    reinterpret_cast<lapack_complex_double *>(vr.data()),
                    dim) != 0)
    throw std::runtime_error(std::string(where) + ": LAPACKE_zgeev failed");

  // Analytic branch: the reference component equals 1 at x = 0 and stays
  // the largest in magnitude near it. A tie between the two largest
  // reference overlaps means the reference no longer selects a unique
  // analytic branch (for example an exactly degenerate H0 subspace or a
  // circle crossing a branch point); report it instead of switching sheets.
  // With a continuation vector (the previous sample's eigenvector), select
  // by overlap with that vector instead so one sheet is followed around
  // the circle; a tie there likewise signals a branch crossing.
  int best = -1;
  double bestWeight = -1.0;
  double secondWeight = -1.0;
  for (int k = 0; k < dim; ++k) {
    std::complex<double> comp(0.0, 0.0);
    if (continuation != nullptr) {
      for (int i = 0; i < dim; ++i)
        comp += (*continuation)[(size_t)i] * vr[(size_t)k * dim + i];
    } else {
      for (int i = 0; i < dim; ++i)
        comp += reference[(size_t)i] * vr[(size_t)k * dim + i];
    }
    const double weight = std::abs(comp);
    if (weight > bestWeight) {
      secondWeight = bestWeight;
      bestWeight = weight;
      best = k;
    } else if (weight > secondWeight) {
      secondWeight = weight;
    }
  }
  if (!(bestWeight > 1e-8))
    throw std::runtime_error(std::string(where) + ": eigenvalue branch lost");
  if (secondWeight > 1e-8 &&
      bestWeight - secondWeight <=
          1e-8 * std::max(1.0, bestWeight))
    throw std::runtime_error(
        std::string(where) +
        ": eigenvalue branch is ambiguous (degenerate or crossing "
        "reference)");
  std::complex<double> refComp(0.0, 0.0);
  for (int i = 0; i < dim; ++i)
    refComp += reference[(size_t)i] * vr[(size_t)best * dim + i];
  if (!(std::abs(refComp) > 1e-8))
    throw std::runtime_error(std::string(where) +
                             ": eigenvalue branch lost (reference overlap)");
  RetainedSample out;
  out.energy = w[(size_t)best];
  out.psi.resize((size_t)dim);
  for (int i = 0; i < dim; ++i)
    out.psi[(size_t)i] = vr[(size_t)best * dim + i] / refComp;
  return out;
}

} // namespace

RetainedSample
retainedModelSample(const std::vector<double> &h0, int dim,
                    const std::vector<double> &reference,
                    const std::vector<PerturbationSource> &sources,
                    std::optional<double> directW2, std::complex<double> x,
                    const PerturbationOptions &options) {
  if (dim < 1 || h0.size() != (size_t)dim * dim)
    throw std::invalid_argument(
        "retainedModelSample: H0 size does not match the retained space");
  if ((int)reference.size() != dim)
    throw std::invalid_argument(
        "retainedModelSample: reference size does not match the retained "
        "space");
  validateOptions(options);
  requireFinite(h0, "H0");
  requireFinite(reference, "reference");
  requireSymmetric(h0, dim, "H0");
  if (!std::isfinite(x.real()) || !std::isfinite(x.imag()))
    throw std::invalid_argument("retainedModelSample: non-finite coupling");
  if (directW2 && !std::isfinite(*directW2))
    throw std::invalid_argument(
        "retainedModelSample: non-finite direct W2 term");
  if (std::fabs(dot(reference, reference) - 1.0) > 1e-8)
    throw std::invalid_argument(
        "retainedModelSample: reference is not normalized");
  const std::vector<double> h0Ref = matVec(h0, dim, reference);
  const double e0 = dot(reference, h0Ref);
  std::vector<double> residual((size_t)dim, 0.0);
  for (int i = 0; i < dim; ++i)
    residual[(size_t)i] = h0Ref[(size_t)i] - e0 * reference[(size_t)i];
  const double refResidual = norm(residual);
  if (options.requireStationary &&
      refResidual > options.stationarityTolerance * std::max(1.0, norm(h0Ref)))
    throw std::runtime_error(
        "retainedModelSample: reference is not an eigenstate of H0 in the "
        "retained space (residual " +
        std::to_string(refResidual) + " MeV)");
  std::vector<double> v((size_t)dim, 0.0);
  for (const PerturbationSource &src : sources) {
    if ((int)src.values.size() != dim)
      throw std::invalid_argument(
          "retainedModelSample: source size does not match the retained "
          "space");
    requireFinite(src.values, "source");
    for (int i = 0; i < dim; ++i)
      v[(size_t)i] += src.values[(size_t)i];
  }
  const double e1 = dot(reference, v);
  const double e2d = directW2.value_or(0.0);

  // Column-major complex symmetric H(x) for LAPACKE_zgeev.
  std::vector<std::complex<double>> a((size_t)dim * dim);
  for (int r = 0; r < dim; ++r)
    for (int c = 0; c < dim; ++c) {
      const std::complex<double> hx =
          (double)h0[(size_t)r * dim + c] +
          x * ((double)(reference[(size_t)r] * v[(size_t)c] +
                        v[(size_t)r] * reference[(size_t)c]) -
               e1 * reference[(size_t)r] * reference[(size_t)c]) +
          x * x * (e2d * reference[(size_t)r] * reference[(size_t)c]);
      a[(size_t)c * dim + r] = hx;
    }
  return retainedComplexBranch(std::move(a), dim, reference,
                               "retainedModelSample");
}

RetainedSample retainedHamiltonianSample(
    const std::vector<double> &h0, int dim, const std::vector<double> &w1,
    const std::vector<double> &w2, const std::vector<double> &reference,
    std::complex<double> x, const PerturbationOptions &options,
    const std::vector<std::complex<double>> *continuation) {
  if (dim < 1 || h0.size() != (size_t)dim * dim ||
      w1.size() != (size_t)dim * dim || w2.size() != (size_t)dim * dim)
    throw std::invalid_argument(
        "retainedHamiltonianSample: H0/W1/W2 size does not match the "
        "retained space");
  if ((int)reference.size() != dim)
    throw std::invalid_argument(
        "retainedHamiltonianSample: reference size does not match the "
        "retained space");
  if (continuation != nullptr) {
    if ((int)continuation->size() != dim)
      throw std::invalid_argument(
          "retainedHamiltonianSample: continuation size does not match the "
          "retained space");
    for (const std::complex<double> &z : *continuation)
      if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
        throw std::invalid_argument(
            "retainedHamiltonianSample: non-finite continuation");
  }
  validateOptions(options);
  requireFinite(h0, "H0");
  requireFinite(w1, "W1");
  requireFinite(w2, "W2");
  requireFinite(reference, "reference");
  requireSymmetric(h0, dim, "H0");
  requireSymmetric(w1, dim, "W1");
  requireSymmetric(w2, dim, "W2");
  if (!std::isfinite(x.real()) || !std::isfinite(x.imag()))
    throw std::invalid_argument("retainedHamiltonianSample: non-finite x");
  if (std::fabs(dot(reference, reference) - 1.0) > 1e-8)
    throw std::invalid_argument(
        "retainedHamiltonianSample: reference is not normalized");
  const std::vector<double> h0Ref = matVec(h0, dim, reference);
  const double e0 = dot(reference, h0Ref);
  std::vector<double> residual((size_t)dim, 0.0);
  for (int i = 0; i < dim; ++i)
    residual[(size_t)i] = h0Ref[(size_t)i] - e0 * reference[(size_t)i];
  const double refResidual = norm(residual);
  if (options.requireStationary &&
      refResidual > options.stationarityTolerance * std::max(1.0, norm(h0Ref)))
    throw std::runtime_error(
        "retainedHamiltonianSample: reference is not an eigenstate of H0 in "
        "the retained space (residual " +
        std::to_string(refResidual) + " MeV)");

  std::vector<std::complex<double>> a((size_t)dim * dim);
  for (int r = 0; r < dim; ++r)
    for (int c = 0; c < dim; ++c) {
      const size_t idx = (size_t)r * dim + c;
      a[(size_t)c * dim + r] =
          (double)h0[idx] + x * (double)w1[idx] + x * x * (double)w2[idx];
    }
  return retainedComplexBranch(std::move(a), dim, reference,
                               "retainedHamiltonianSample", continuation);
}

} // namespace gausscode
