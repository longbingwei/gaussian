// Perturbation-theory core: retained-space second-order energies
// ([eq:pt-expansion], [eq:pt-spectral]), the independent response-space
// reduction ([eq:response-reduction], [eq:response-solve],
// [eq:pt-hylleraas]) and finite-difference checks
// ([eq:cg-perturbation], [eq:pt-finite-difference]).
#include "gausscode/Perturbation.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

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

PerturbationResult
perturbSecondOrder(const std::vector<double> &h0, int dim,
                   const std::vector<double> &reference,
                   const std::vector<PerturbationSource> &sources,
                   const std::vector<double> &response, int responseKets,
                   std::optional<double> directW2,
                   const PerturbationOptions &options) {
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
      // A_Q via H0 R (R is dim x m row-major).
      std::vector<double> h0r((size_t)dim * m, 0.0);
      for (int i = 0; i < dim; ++i)
        for (int j = 0; j < m; ++j) {
          double s = 0.0;
          for (int k = 0; k < dim; ++k)
            s +=
                h0[(size_t)i * dim + (size_t)k] * nr[(size_t)k * m + (size_t)j];
          h0r[(size_t)i * m + (size_t)j] = s;
        }
      std::vector<double> aq((size_t)m * m, 0.0);
      for (int a = 0; a < m; ++a)
        for (int b = 0; b < m; ++b) {
          double s = 0.0;
          for (int i = 0; i < dim; ++i)
            s += nr[(size_t)i * m + (size_t)a] * h0r[(size_t)i * m + (size_t)b];
          const double val = s - out.e0 * rr[(size_t)a * m + (size_t)b] -
                             r[(size_t)a] * d[(size_t)b] -
                             d[(size_t)a] * r[(size_t)b];
          aq[(size_t)a * m + (size_t)b] = val;
        }
      for (int a = 0; a < m; ++a)
        for (int b = a + 1; b < m; ++b) {
          const double s = 0.5 * (aq[(size_t)a * m + (size_t)b] +
                                  aq[(size_t)b * m + (size_t)a]);
          aq[(size_t)a * m + (size_t)b] = s;
          aq[(size_t)b * m + (size_t)a] = s;
        }

      // Drop dependent directions of N_Q: C_Q^T N_Q C_Q = I and
      // A' = C_Q^T A_Q C_Q.
      const CanonicalResult cq =
          canonicalize(nq, {aq}, options.overlapTolerance, 0.0);
      const int mr = cq.map.rank;
      const std::vector<double> &cqMap = cq.map.C; // m x mr row-major
      const std::vector<double> &ap = cq.operators[0];
      std::vector<double> lam;
      std::vector<std::vector<double>> vec;
      symmetricEigen(ap, mr, lam, vec);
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
      out.responseDimension = mr;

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
      // Dense solve y = -A'^{-1} rhs through the eigen-decomposition of the
      // positive definite reduced operator (plan sec. 8 P6a retained solve).
      auto solveReduced = [&](const std::vector<double> &rhs) {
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
      };
      const std::vector<double> ct = whiten(s);
      out.capturedNorm2 = dot(ct, ct);
      const std::vector<double> y = solveReduced(ct);
      std::vector<double> rred = matVec(ap, mr, y);
      for (int i = 0; i < mr; ++i)
        rred[(size_t)i] += ct[(size_t)i];
      const double ctNorm = norm(ct);
      out.solveResidual = ctNorm > 0.0 ? norm(rred) / ctNorm : norm(rred);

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
        yK[(size_t)k] = solveReduced(chatK[(size_t)k]);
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

} // namespace gausscode
