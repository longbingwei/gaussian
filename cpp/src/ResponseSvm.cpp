// P8b-1 response SVM: candidate extraction from retained blocks, exact
// Hylleraas gain formula (compared with direct minimization at every accept),
// deterministic greedy selection and full-space comparison.
#include "gausscode/ResponseSvm.h"
#include <algorithm>
#include <cmath>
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
void solveSpd(const std::vector<double> &A, int n, const std::vector<double> &b,
              std::vector<double> &x) {
  if (n == 0) {
    x.clear();
    return;
  }
  std::vector<double> L((size_t)n * n, 0.0);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j <= i; ++j) {
      double sum = A[(size_t)i * n + j];
      for (int k = 0; k < j; ++k)
        sum -= L[(size_t)i * n + k] * L[(size_t)j * n + k];
      if (i == j) {
        if (!(sum > 0.0))
          throw std::invalid_argument("response SVM: non-positive curvature");
        L[(size_t)i * n + j] = std::sqrt(sum);
      } else {
        L[(size_t)i * n + j] = sum / L[(size_t)j * n + j];
      }
    }
  }
  std::vector<double> y((size_t)n, 0.0);
  for (int i = 0; i < n; ++i) {
    double sum = b[(size_t)i];
    for (int k = 0; k < i; ++k)
      sum -= L[(size_t)i * n + k] * y[(size_t)k];
    y[(size_t)i] = sum / L[(size_t)i * n + i];
  }
  x.assign((size_t)n, 0.0);
  for (int i = n - 1; i >= 0; --i) {
    double sum = y[(size_t)i];
    for (int k = i + 1; k < n; ++k)
      sum -= L[(size_t)k * n + i] * x[(size_t)k];
    x[(size_t)i] = sum / L[(size_t)i * n + i];
  }
}
double solveFunctional(const std::vector<double> &A,
                       const std::vector<double> &s) {
  const int n = (int)s.size();
  if (n == 0)
    return 0.0;
  std::vector<double> x;
  solveSpd(A, n, s, x);
  return -dotv(s, x);
}
} // namespace
std::vector<std::vector<double>>
responseCandidatesFromBlocks(const PerturbativeSystem &system,
                             bool includeReferenceSectorExcited) {
  const int dim = system.space.dim;
  const int blocks = system.space.blockCount;
  std::vector<std::vector<double>> out;
  if (blocks < 1 || (int)system.reference.size() != dim)
    throw std::invalid_argument(
        "responseCandidatesFromBlocks: malformed system");
  for (int b = 0; b < blocks; ++b) {
    const int begin = system.space.offsets[(size_t)b];
    const int end = system.space.offsets[(size_t)b + 1];
    if (b == 0 && !includeReferenceSectorExcited)
      continue;
    for (int i = begin; i < end; ++i) {
      std::vector<double> v((size_t)dim, 0.0);
      v[(size_t)i] = 1.0;
      if (b == 0) {
        const double c = dotv(v, system.reference);
        for (int k = 0; k < dim; ++k)
          v[(size_t)k] -= c * system.reference[(size_t)k];
        // Reorthogonalize against previously accepted block-0 candidates.
        for (const auto &q : out) {
          const double d = dotv(q, v);
          for (int k = 0; k < dim; ++k)
            v[(size_t)k] -= d * q[(size_t)k];
        }
        double n2 = dotv(v, v);
        if (!(n2 > 1e-20))
          continue;
        const double inv = 1.0 / std::sqrt(n2);
        for (double &x : v)
          x *= inv;
      }
      out.push_back(std::move(v));
    }
  }
  return out;
}
ResponseSvmResult
selectResponseSvm(const PerturbativeSystem &system,
                  const ResponseSvmOptions &options,
                  const std::vector<std::vector<double>> *candidatesIn) {
  const int dim = system.space.dim;
  const std::vector<std::vector<double>> candidates =
      candidatesIn ? *candidatesIn
                   : responseCandidatesFromBlocks(
                         system, options.includeReferenceSectorExcited);
  const int M = (int)candidates.size();
  if ((int)system.reference.size() != dim || system.w1.sources.empty())
    throw std::invalid_argument("selectResponseSvm: malformed system");
  std::vector<double> sVec((size_t)dim, 0.0);
  for (const auto &src : system.w1.sources) {
    if ((int)src.values.size() != dim)
      throw std::invalid_argument("selectResponseSvm: source size mismatch");
    for (int i = 0; i < dim; ++i)
      sVec[(size_t)i] += src.values[(size_t)i];
  }
  const std::vector<double> ref = system.reference;
  const double E0 = dotv(ref, matVec(system.space.h0, dim, ref));
  std::vector<std::vector<double>> Hc((size_t)M);
  for (int j = 0; j < M; ++j) {
    if ((int)candidates[(size_t)j].size() != dim)
      throw std::invalid_argument("selectResponseSvm: candidate size mismatch");
    Hc[(size_t)j] = matVec(system.space.h0, dim, candidates[(size_t)j]);
  }
  std::vector<double> A((size_t)M * M, 0.0), s((size_t)M, 0.0);
  for (int a = 0; a < M; ++a) {
    s[(size_t)a] = dotv(candidates[(size_t)a], sVec);
    for (int b = 0; b < M; ++b)
      A[(size_t)a * M + b] =
          dotv(candidates[(size_t)a], Hc[(size_t)b]) - (a == b ? E0 : 0.0);
  }
  ResponseSvmResult res;
  res.fullResponseKets = (int)system.responseKets;
  res.fullE2Iter = solvePerturbativeSystem(system).e2Iter;
  res.initialE2Iter = 0.0;
  const int maxKets = options.maxKets > 0 ? std::min(options.maxKets, M) : M;
  std::vector<int> selected;
  double currentF = 0.0;
  while ((int)selected.size() < maxKets) {
    int best = -1;
    double bestGain = options.gainTolerance;
    const int k = (int)selected.size();
    std::vector<double> Asel((size_t)k * k, 0.0), ssel((size_t)k, 0.0);
    for (int a = 0; a < k; ++a) {
      ssel[(size_t)a] = s[(size_t)selected[(size_t)a]];
      for (int b = 0; b < k; ++b)
        Asel[(size_t)a * k + b] =
            A[(size_t)selected[(size_t)a] * M + selected[(size_t)b]];
    }
    std::vector<double> x((size_t)k, 0.0);
    if (k > 0)
      solveSpd(Asel, k, ssel, x);
    for (int j = 0; j < M; ++j) {
      if (std::find(selected.begin(), selected.end(), j) != selected.end())
        continue;
      const double a = A[(size_t)j * M + j];
      const double u = s[(size_t)j];
      double num = u, denom = a;
      if (k > 0) {
        std::vector<double> b((size_t)k);
        for (int i = 0; i < k; ++i)
          b[(size_t)i] = A[(size_t)selected[(size_t)i] * M + j];
        double bx = dotv(b, x);
        num = u - bx;
        std::vector<double> y((size_t)k, 0.0);
        solveSpd(Asel, k, b, y);
        denom = a - dotv(b, y);
      }
      if (!(denom > options.pivotTolerance)) {
        ++res.rejected;
        continue;
      }
      const double gain = num * num / denom;
      if (gain > bestGain) {
        best = j;
        bestGain = gain;
      } else {
        ++res.rejected;
      }
    }
    if (best < 0) {
      res.status = (int)selected.size() == M ? SvmStatus::Converged
                                             : SvmStatus::Stagnated;
      break;
    }
    selected.push_back(best);
    res.selectedGains.push_back(bestGain);
    const int k2 = (int)selected.size();
    std::vector<double> A2((size_t)k2 * k2), s2((size_t)k2);
    for (int a = 0; a < k2; ++a) {
      s2[(size_t)a] = s[(size_t)selected[(size_t)a]];
      for (int b = 0; b < k2; ++b)
        A2[(size_t)a * k2 + b] =
            A[(size_t)selected[(size_t)a] * M + selected[(size_t)b]];
    }
    const double newF = solveFunctional(A2, s2);
    if (std::fabs((newF - currentF) + bestGain) >
        1e-8 * std::max(1.0, std::fabs(newF))) {
      throw std::logic_error("selectResponseSvm: gain formula mismatch");
    }
    currentF = newF;
    if ((int)selected.size() == maxKets) {
      res.status = (int)selected.size() == M ? SvmStatus::Converged
                                             : SvmStatus::BudgetExhausted;
      break;
    }
  }
  if (M == 0) {
    res.status = SvmStatus::Converged;
  }
  res.selected = selected;
  res.accepted = (int)selected.size();
  res.responseKets = res.accepted;
  res.finalE2Iter = currentF;
  res.response.assign((size_t)dim * res.responseKets, 0.0);
  for (int j = 0; j < res.responseKets; ++j)
    for (int i = 0; i < dim; ++i)
      res.response[(size_t)i * res.responseKets + (size_t)j] =
          candidates[(size_t)selected[(size_t)j]][(size_t)i];
  return res;
}
} // namespace gausscode
