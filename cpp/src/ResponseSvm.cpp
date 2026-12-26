// P8b-1 response SVM: candidate extraction from the retained response
// blocks (CG_FewBody [eq:response-reduction]), exact rank-one Hylleraas
// gain formula (CG_FewBody [eq:svm-response-gain], [eq:pt-hylleraas]; the
// formula is compared with direct minimization at every accept), greedy
// selection (per-source gain criterion; the combined-source functional is
// checked) and optional full-space comparison.
#include "gausscode/ResponseSvm.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace gausscode {
namespace {

double dotv(const std::vector<double> &a, const std::vector<double> &b) {
  double s = 0.0;
  for (size_t i = 0; i < a.size(); ++i)
    s += a[i] * b[i];
  return s;
}

std::vector<double> matVec(const std::vector<double> &m, int n,
                           const std::vector<double> &v) {
  std::vector<double> out((size_t)n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      out[(size_t)i] += m[(size_t)i * n + j] * v[(size_t)j];
  return out;
}

// Incremental lower-triangular Cholesky factor of the selected operator
// A_sel. append() adds the new last row/column (col = A[selected][j],
// diag = A[j][j]) in O(k^2); solve() applies L L^T x = b in O(k^2).
// Reusing the factor makes one greedy sweep O(M k^2) instead of O(M k^3).
struct CholeskyFactor {
  int n{0};
  std::vector<double> L; // n x n row-major lower triangle

  double append(const std::vector<double> &col, double diag) {
    std::vector<double> m((size_t)n, 0.0);
    for (int i = 0; i < n; ++i) {
      double s = col[(size_t)i];
      for (int j = 0; j < i; ++j)
        s -= L[(size_t)i * n + j] * m[(size_t)j];
      m[(size_t)i] = s / L[(size_t)i * n + i];
    }
    double d = diag;
    for (int i = 0; i < n; ++i)
      d -= m[(size_t)i] * m[(size_t)i];
    if (!(d > 0.0))
      throw std::invalid_argument("response SVM: non-positive curvature");
    const int m2 = n + 1;
    std::vector<double> L2((size_t)m2 * m2, 0.0);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j <= i; ++j)
        L2[(size_t)i * m2 + j] = L[(size_t)i * n + j];
    for (int j = 0; j < n; ++j)
      L2[(size_t)n * m2 + j] = m[(size_t)j];
    L2[(size_t)n * m2 + n] = std::sqrt(d);
    L.swap(L2);
    n = m2;
    return d;
  }

  std::vector<double> solve(const std::vector<double> &b) const {
    std::vector<double> y((size_t)n, 0.0), x((size_t)n, 0.0);
    for (int i = 0; i < n; ++i) {
      double s = b[(size_t)i];
      for (int j = 0; j < i; ++j)
        s -= L[(size_t)i * n + j] * y[(size_t)j];
      y[(size_t)i] = s / L[(size_t)i * n + i];
    }
    for (int i = n - 1; i >= 0; --i) {
      double s = y[(size_t)i];
      for (int j = i + 1; j < n; ++j)
        s -= L[(size_t)j * n + i] * x[(size_t)j];
      x[(size_t)i] = s / L[(size_t)i * n + i];
    }
    return x;
  }
};

Basis singleShapeBasis(const Basis &src, int idx) {
  Basis out;
  out.particles = src.particles;
  out.dim = src.dim;
  out.shapes = 1;
  const int d = src.dim;
  out.widths.insert(out.widths.end(), src.widths.begin() + (size_t)idx * d * d,
                    src.widths.begin() + (size_t)(idx + 1) * d * d);
  out.directions.insert(out.directions.end(),
                        src.directions.begin() + (size_t)idx * d,
                        src.directions.begin() + (size_t)(idx + 1) * d);
  return out;
}

} // namespace

std::vector<std::vector<double>>
responseCandidatesFromBlocks(const ResponseSvmView &view,
                             bool includeReferenceSectorExcited) {
  if (!view.space || !view.reference)
    throw std::invalid_argument("responseCandidatesFromBlocks: malformed view");
  const RetainedSpace &space = *view.space;
  const std::vector<double> &reference = *view.reference;
  const int dim = space.dim;
  const int blocks = space.blockCount;
  if (blocks < 1 || (int)reference.size() != dim)
    throw std::invalid_argument(
        "responseCandidatesFromBlocks: malformed system");
  // Same relative cutoff as the P6 response reduction: a direction whose
  // residual squared norm (relative to the unit input vector) is not above
  // overlapTolerance is treated as dependent on the reference. In Stage B
  // the reference spans the L=0 block and the J_ref L=2 block, so every
  // block's candidates are orthogonalized against the reference and the
  // previously accepted candidates (Stage A's disjoint blocks are unchanged
  // because the dot products are exactly zero there).
  const double overlapTol = view.overlapTolerance;
  std::vector<std::vector<double>> out;
  for (int b = 0; b < blocks; ++b) {
    const int begin = space.offsets[(size_t)b];
    const int end = space.offsets[(size_t)b + 1];
    if (b == 0 && !includeReferenceSectorExcited)
      continue;
    for (int i = begin; i < end; ++i) {
      std::vector<double> v((size_t)dim, 0.0);
      v[(size_t)i] = 1.0;
      // Two reorthogonalization passes (reference then accepted candidates)
      // keep the residual orthogonal to rounding noise.
      for (int pass = 0; pass < 2; ++pass) {
        const double c = dotv(v, reference);
        for (int k = 0; k < dim; ++k)
          v[(size_t)k] -= c * reference[(size_t)k];
        for (const auto &q : out) {
          const double d = dotv(q, v);
          for (int k = 0; k < dim; ++k)
            v[(size_t)k] -= d * q[(size_t)k];
        }
      }
      const double n2 = dotv(v, v);
      if (!(n2 > overlapTol))
        continue;
      const double inv = 1.0 / std::sqrt(n2);
      for (double &x : v)
        x *= inv;
      out.push_back(std::move(v));
    }
  }
  return out;
}

std::vector<std::vector<double>>
responseCandidatesFromBlocks(const PerturbativeSystem &system,
                             bool includeReferenceSectorExcited) {
  const ResponseSvmView view{&system.space, &system.reference,
                             &system.w1.sources, system.responseKets,
                             system.ptOptions.overlapTolerance};
  return responseCandidatesFromBlocks(view, includeReferenceSectorExcited);
}

namespace {

ResponseSvmResult
selectResponseSvmImpl(const ResponseSvmView &view,
                      const ResponseSvmOptions &options,
                      const std::vector<std::vector<double>> *candidatesIn,
                      const PerturbativeSystem *fullSystem) {
  if (!view.space || !view.reference || !view.sources)
    throw std::invalid_argument("selectResponseSvm: malformed view");
  const RetainedSpace &space = *view.space;
  const std::vector<double> &reference = *view.reference;
  const std::vector<PerturbationSource> &sources = *view.sources;
  const int dim = space.dim;
  const std::vector<std::vector<double>> candidates =
      candidatesIn ? *candidatesIn
                   : responseCandidatesFromBlocks(
                         view, options.includeReferenceSectorExcited);
  const int M = (int)candidates.size();
  if ((int)reference.size() != dim)
    throw std::invalid_argument("selectResponseSvm: malformed system");
  if (sources.empty())
    throw std::invalid_argument(
        "selectResponseSvm: no W1 sources (response selection requires at "
        "least one source)");
  std::vector<double> sVec((size_t)dim, 0.0);
  for (const auto &src : sources) {
    if ((int)src.values.size() != dim)
      throw std::invalid_argument("selectResponseSvm: source size mismatch");
    for (int i = 0; i < dim; ++i)
      sVec[(size_t)i] += src.values[(size_t)i];
  }
  // A = c^T (H0 - E0) c and s = c . sum_a W1_a|0> for orthonormal response
  // candidates orthogonal to the reference (CG_FewBody [eq:svm-response-gain],
  // [eq:response-solve]; E0 is the retained Rayleigh quotient).
  const double E0 = dotv(reference, matVec(space.h0, dim, reference));
  // The rank-one gain formula and A = c^T H0 c - E0 delta assume unit,
  // mutually orthogonal candidates orthogonal to the reference.
  const double orthoTol = 1e-8;
  std::vector<std::vector<double>> Hc((size_t)M);
  for (int j = 0; j < M; ++j) {
    if ((int)candidates[(size_t)j].size() != dim)
      throw std::invalid_argument("selectResponseSvm: candidate size mismatch");
    const std::vector<double> &cj = candidates[(size_t)j];
    if (std::fabs(dotv(cj, cj) - 1.0) > orthoTol ||
        std::fabs(dotv(cj, reference)) > orthoTol)
      throw std::invalid_argument(
          "selectResponseSvm: candidates must be unit and orthogonal to the "
          "reference");
    for (int b = 0; b < j; ++b)
      if (std::fabs(dotv(cj, candidates[(size_t)b])) > orthoTol)
        throw std::invalid_argument(
            "selectResponseSvm: candidates must be mutually orthogonal");
    Hc[(size_t)j] = matVec(space.h0, dim, cj);
  }
  std::vector<double> A((size_t)M * M, 0.0);
  for (int a = 0; a < M; ++a)
    for (int b = 0; b < M; ++b)
      A[(size_t)a * M + b] =
          dotv(candidates[(size_t)a], Hc[(size_t)b]) - (a == b ? E0 : 0.0);
  const int nsrc = (int)sources.size();
  // Per-source projections s_a[j] = c_j . (W1_a |0>); the total source
  // projection is their sum. With several sources the greedy score is the
  // sum of per-source gains so every component converges, not only the
  // (possibly cancelling) total.
  std::vector<std::vector<double>> sK((size_t)nsrc,
                                      std::vector<double>((size_t)M, 0.0));
  std::vector<double> sTot((size_t)M, 0.0);
  for (int a = 0; a < nsrc; ++a)
    for (int j = 0; j < M; ++j) {
      sK[(size_t)a][(size_t)j] =
          dotv(candidates[(size_t)j], sources[(size_t)a].values);
      sTot[(size_t)j] += sK[(size_t)a][(size_t)j];
    }
  ResponseSvmResult res;
  res.fullResponseKets = view.responseKets;
  if (options.compareWithFull) {
    if (!fullSystem)
      throw std::invalid_argument(
          "selectResponseSvm: compareWithFull requires a full system");
    res.fullE2Iter = solvePerturbativeSystem(*fullSystem).e2Iter;
  }
  res.initialE2Iter = 0.0;
  if (M == 0) {
    res.status = SvmStatus::Converged;
    return res;
  }
  const int maxKets = options.maxKets > 0 ? std::min(options.maxKets, M) : M;
  std::vector<int> selected;
  CholeskyFactor factor;
  std::vector<std::vector<double>> xSel((size_t)nsrc);
  double currentFComp = 0.0;
  double minPivot = std::numeric_limits<double>::infinity();
  while ((int)selected.size() < maxKets) {
    const int k = (int)selected.size();
    if (k > 0)
      for (int a = 0; a < nsrc; ++a) {
        std::vector<double> rhs((size_t)k);
        for (int i = 0; i < k; ++i)
          rhs[(size_t)i] = sK[(size_t)a][(size_t)selected[(size_t)i]];
        xSel[(size_t)a] = factor.solve(rhs);
      }
    int best = -1;
    double bestGain = options.gainTolerance;
    for (int j = 0; j < M; ++j) {
      if (std::find(selected.begin(), selected.end(), j) != selected.end())
        continue;
      std::vector<double> b;
      double denom = A[(size_t)j * M + j];
      if (k > 0) {
        b.resize((size_t)k);
        for (int i = 0; i < k; ++i)
          b[(size_t)i] = A[(size_t)selected[(size_t)i] * M + j];
        const std::vector<double> y = factor.solve(b);
        denom -= dotv(b, y);
      }
      if (!(denom > options.pivotTolerance))
        continue;
      double gain = 0.0;
      for (int a = 0; a < nsrc; ++a) {
        double num = sK[(size_t)a][(size_t)j];
        if (k > 0)
          num -= dotv(b, xSel[(size_t)a]);
        gain += num * num / denom;
      }
      if (gain > bestGain) {
        best = j;
        bestGain = gain;
      }
    }
    if (best < 0) {
      // A finite pool exhausted to tolerance is convergence; nothing
      // improved at all is stagnation.
      res.status =
          selected.empty() ? SvmStatus::Stagnated : SvmStatus::Converged;
      break;
    }
    std::vector<double> col;
    if (k > 0) {
      col.resize((size_t)k);
      for (int i = 0; i < k; ++i)
        col[(size_t)i] = A[(size_t)selected[(size_t)i] * M + best];
    }
    const double pivot = factor.append(col, A[(size_t)best * M + best]);
    minPivot = std::min(minPivot, pivot);
    selected.push_back(best);
    res.selectedGains.push_back(bestGain);
    const int k2 = k + 1;
    double newFComp = 0.0;
    for (int a = 0; a < nsrc; ++a) {
      std::vector<double> rhs((size_t)k2);
      for (int i = 0; i < k2; ++i)
        rhs[(size_t)i] = sK[(size_t)a][(size_t)selected[(size_t)i]];
      xSel[(size_t)a] = factor.solve(rhs);
      newFComp -= dotv(rhs, xSel[(size_t)a]);
    }
    if (std::fabs((newFComp - currentFComp) + bestGain) >
        1e-8 * std::max(1.0, std::fabs(newFComp))) {
      throw std::logic_error("selectResponseSvm: gain formula mismatch");
    }
    currentFComp = newFComp;
    if ((int)selected.size() == maxKets) {
      res.status = (int)selected.size() == M ? SvmStatus::Converged
                                             : SvmStatus::BudgetExhausted;
      break;
    }
  }
  res.selected = selected;
  res.accepted = (int)selected.size();
  res.rejected = M - res.accepted;
  res.responseKets = res.accepted;
  res.minPivot = selected.empty() ? 0.0 : minPivot;
  // Total iterated second-order energy in the selected space: the combined
  // source projection with cross terms (CG_FewBody [eq:pt-hylleraas],
  // [eq:response-solve]), equal to the full driver value when the selected
  // span captures the response solution.
  double finalF = 0.0;
  if (!selected.empty()) {
    std::vector<double> st((size_t)selected.size());
    for (size_t i = 0; i < selected.size(); ++i)
      st[i] = sTot[(size_t)selected[i]];
    const std::vector<double> xt = factor.solve(st);
    finalF = -dotv(st, xt);
  }
  res.finalE2Iter = finalF;
  res.response.assign((size_t)dim * res.responseKets, 0.0);
  for (int j = 0; j < res.responseKets; ++j)
    for (int i = 0; i < dim; ++i)
      res.response[(size_t)i * res.responseKets + (size_t)j] =
          candidates[(size_t)selected[(size_t)j]][(size_t)i];
  return res;
}

} // namespace

ResponseSvmResult
selectResponseSvm(const ResponseSvmView &view,
                  const ResponseSvmOptions &options,
                  const std::vector<std::vector<double>> *candidatesIn) {
  if (options.compareWithFull)
    throw std::invalid_argument(
        "selectResponseSvm: compareWithFull requires a full system");
  return selectResponseSvmImpl(view, options, candidatesIn, nullptr);
}

ResponseSvmResult
selectResponseSvm(const PerturbativeSystem &system,
                  const ResponseSvmOptions &options,
                  const std::vector<std::vector<double>> *candidatesIn) {
  const ResponseSvmView view{&system.space, &system.reference,
                             &system.w1.sources, system.responseKets,
                             system.ptOptions.overlapTolerance};
  return selectResponseSvmImpl(view, options, candidatesIn,
                               options.compareWithFull ? &system : nullptr);
}

ResponseShapeSvmResult
selectResponseShapes(const PerturbativeSectorSpec &baseSpec,
                     const Basis &candidates,
                     const ResponseShapeSvmOptions &options) {
  const int A = baseSpec.particles;
  const int d = A - 1;
  if (candidates.particles != A || candidates.dim != d ||
      candidates.shapes < 1 ||
      (int)candidates.widths.size() != candidates.shapes * d * d ||
      (int)candidates.directions.size() != candidates.shapes * d)
    throw std::invalid_argument(
        "selectResponseShapes: candidate basis does not match the sector");
  PerturbativeSystem currentSystem = buildPerturbativeSystem(baseSpec);
  PerturbativeLevel currentLevel = solvePerturbativeSystem(currentSystem);
  ResponseShapeSvmResult res;
  res.initialE2Iter = currentLevel.e2Iter;
  res.basis2 = baseSpec.basis2;
  const int M = candidates.shapes;
  const int maxShapes =
      options.maxShapes > 0 ? std::min(options.maxShapes, M) : M;
  std::vector<int> selected;
  double currentE2 = currentLevel.e2Iter;
  while ((int)selected.size() < maxShapes) {
    int best = -1;
    double bestGain = options.gainTolerance;
    double bestE2 = 0.0;
    Basis bestBasis2;
    PerturbativeSystem bestSystem;
    PerturbativeLevel bestLevel;
    for (int c = 0; c < M; ++c) {
      if (std::find(selected.begin(), selected.end(), c) != selected.end())
        continue;
      Basis trialBasis2 =
          concatBasis(res.basis2, singleShapeBasis(candidates, c));
      PerturbativeSectorSpec trialSpec = baseSpec;
      trialSpec.basis2 = trialBasis2;
      PerturbativeSystem trialSystem = buildPerturbativeSystem(trialSpec);
      PerturbativeLevel trialLevel = solvePerturbativeSystem(trialSystem);
      const double gain = currentE2 - trialLevel.e2Iter;
      if (gain > bestGain) {
        best = c;
        bestGain = gain;
        bestE2 = trialLevel.e2Iter;
        bestBasis2 = std::move(trialBasis2);
        bestSystem = std::move(trialSystem);
        bestLevel = std::move(trialLevel);
      }
    }
    if (best < 0) {
      res.status =
          selected.empty() ? SvmStatus::Stagnated : SvmStatus::Converged;
      break;
    }
    selected.push_back(best);
    res.selectedGains.push_back(bestGain);
    res.basis2 = std::move(bestBasis2);
    currentSystem = std::move(bestSystem);
    currentLevel = std::move(bestLevel);
    currentE2 = bestE2;
    if ((int)selected.size() == maxShapes) {
      res.status = (int)selected.size() == M ? SvmStatus::Converged
                                             : SvmStatus::BudgetExhausted;
      break;
    }
  }
  res.selected = selected;
  res.system = std::move(currentSystem);
  // Retained-ket selection in the final (enlarged) response space.
  res.ketSelection = selectResponseSvm(res.system, options.ketOptions);
  res.level = solvePerturbativeSystemWithResponse(
      res.system, res.ketSelection.response, res.ketSelection.responseKets);
  res.finalE2Iter = res.ketSelection.finalE2Iter;
  if (options.compareWithFull) {
    PerturbativeSectorSpec fullSpec = baseSpec;
    fullSpec.basis2 = concatBasis(baseSpec.basis2, candidates);
    const PerturbativeSystem fullSystem = buildPerturbativeSystem(fullSpec);
    res.fullE2Iter = solvePerturbativeSystem(fullSystem).e2Iter;
  }
  return res;
}
} // namespace gausscode
