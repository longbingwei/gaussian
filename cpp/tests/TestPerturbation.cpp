// P6a/P6b perturbation-theory core (plan sec. 8, CG_FewBody
// [eq:cg-perturbation], [eq:response-reduction], [eq:response-solve],
// [eq:pt-finite-difference]): the four plan test vectors in orthonormal
// and nonorthogonally transformed bases, finite-difference checks,
// response-space edge cases, the analytic A=2 3S1-3D1 perturbation, the
// first benchmark on explicit A=3,4 sectors with the P5 tensor operator,
// and the P6b source providers, cache, pi/SD split, E1 path and
// conjugate-gradient solver. Core analytic sections 1-3 run in the default
// suite; table/EFT sections 4-6 compile only for the extended suite.
#include "TestHarness.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Blocks.h"
#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
#include "gausscode/DWave.h"
#include "gausscode/EftOperators.h"
#include "gausscode/ExplicitMomentum.h"
#include "gausscode/ExplicitTensor.h"
#include "gausscode/Momentum.h"
#endif
#include "gausscode/ExplicitSpin.h"
#include "gausscode/L2Coupled.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Perturbation.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Sector.h"

using namespace gausscode;

namespace {

double dotv(const std::vector<double> &a, const std::vector<double> &b) {
  double s = 0.0;
  for (size_t i = 0; i < a.size(); ++i)
    s += a[i] * b[i];
  return s;
}

double normv(const std::vector<double> &a) { return std::sqrt(dotv(a, a)); }

double maxAbs(const std::vector<double> &a) {
  double m = 0.0;
  for (double v : a)
    m = std::max(m, std::fabs(v));
  return m;
}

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

// Row-major n x n products.
std::vector<double> matMul(const std::vector<double> &A,
                           const std::vector<double> &B, int n) {
  std::vector<double> C((size_t)n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      double s = 0.0;
      for (int k = 0; k < n; ++k)
        s += A[(size_t)i * n + k] * B[(size_t)k * n + j];
      C[(size_t)i * n + j] = s;
    }
  return C;
}

std::vector<double> transposeM(const std::vector<double> &A, int n) {
  std::vector<double> T((size_t)n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      T[(size_t)i * n + j] = A[(size_t)j * n + i];
  return T;
}

// Dense n x n linear solve with partial pivoting (row-major).
std::vector<double> solveLinear(std::vector<double> A,
                                const std::vector<double> &b, int n) {
  std::vector<double> x = b;
  for (int c = 0; c < n; ++c) {
    int pivot = c;
    for (int r = c + 1; r < n; ++r)
      if (std::fabs(A[(size_t)r * n + c]) > std::fabs(A[(size_t)pivot * n + c]))
        pivot = r;
    if (std::fabs(A[(size_t)pivot * n + c]) < 1e-14)
      throw std::runtime_error("solveLinear: singular matrix");
    if (pivot != c) {
      for (int j = 0; j < n; ++j)
        std::swap(A[(size_t)c * n + j], A[(size_t)pivot * n + j]);
      std::swap(x[(size_t)c], x[(size_t)pivot]);
    }
    const double d = A[(size_t)c * n + c];
    for (int r = c + 1; r < n; ++r) {
      const double f = A[(size_t)r * n + c] / d;
      if (f == 0.0)
        continue;
      for (int j = c; j < n; ++j)
        A[(size_t)r * n + j] -= f * A[(size_t)c * n + j];
      x[(size_t)r] -= f * x[(size_t)c];
    }
  }
  for (int r = n - 1; r >= 0; --r) {
    double s = x[(size_t)r];
    for (int j = r + 1; j < n; ++j)
      s -= A[(size_t)r * n + j] * x[(size_t)j];
    x[(size_t)r] = s / A[(size_t)r * n + r];
  }
  return x;
}

std::vector<double> diag3(double a, double b, double c) {
  return {a, 0.0, 0.0, 0.0, b, 0.0, 0.0, 0.0, c};
}

// Apply a basis change B (row-major n x n): operator M -> B^T M B, vector
// v -> B^{-1} v, overlap N = B^T B.
struct Congruence {
  int n{3};
  std::vector<double> B, N;
  Congruence(int size, std::vector<double> basis)
      : n(size), B(std::move(basis)), N(matMul(transposeM(B, n), B, n)) {}
  std::vector<double> operatorT(const std::vector<double> &M) const {
    return matMul(transposeM(B, n), matMul(M, B, n), n);
  }
  std::vector<double> vectorT(const std::vector<double> &v) const {
    return solveLinear(B, v, n);
  }
};

#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
// ------------------------------------------------------- tensor benchmark
Basis makeBasis(int A, const std::vector<std::vector<double>> &widths,
                const std::vector<double> &directions) {
  Basis b;
  b.particles = A;
  b.dim = A - 1;
  b.shapes = (int)widths.size();
  for (const auto &w : widths)
    b.widths.insert(b.widths.end(), w.begin(), w.end());
  b.directions = directions;
  return b;
}

// Direct sum of the reference L=0 retained sector and the allowed L=2
// response channels (S', M_S', solid-harmonic component c), with the source
// vector <n|W_T|0> of every channel built through the Blocks API.
struct TensorBenchmark {
  RetainedSpace space;
  std::vector<ExplicitSectorStates> sectors; // 0 = reference L=0 sector
  std::vector<int> channelBlock;
  std::vector<int> channelSector;
  std::vector<double> refVec;
  std::vector<PerturbationSource> sources;
};

TensorBenchmark
buildTensorBenchmark(int A, const Basis &braBasis, const Basis &ketBasis,
                     const NNTable &table,
                     const std::vector<ExplicitTensorTerm> &terms, double trap,
                     double tol, const Interaction &force) {
  const PhysConst pc;
  const int twoS = A == 3 ? 1 : 0;
  const int twoT = A == 3 ? 1 : 0;
  TensorBenchmark bm;
  bm.sectors.push_back(
      explicitSectorStates(A, braBasis, force, twoS, twoT, trap, tol, pc, 0));
  const std::vector<double> refZ = bm.sectors[0].vectors[0];
  std::vector<RetainedBlock> blocks;
  RetainedBlock refBlock;
  refBlock.label = "L=0";
  refBlock.map = bm.sectors[0].map;
  refBlock.h0 = bm.sectors[0].h0;
  blocks.push_back(refBlock);
  const ExplicitTensorKernel kernel =
      buildExplicitTensorKernel(A, braBasis, ketBasis, table, terms);
  const SpinIsospinSpace braSpace = spinIsospinSpace(A, twoS, twoT);
  // Rank-2 spin tensor selection: triton S=1/2 -> S'=3/2, alpha 0 -> 2.
  const int twoSp = A == 3 ? 3 : 4;
  bm.sectors.push_back(
      explicitSectorStates(A, ketBasis, force, twoSp, twoT, trap, tol, pc, 2));
  std::vector<std::vector<double>> rawSources;
  std::vector<std::string> rawLabels;
  for (int twoMSp = -twoSp; twoMSp <= twoSp; twoMSp += 2) {
    const SpinIsospinSpace ketSpace =
        spinIsospinSpace(A, twoSp, twoT, twoMSp, twoT);
    for (int c = 0; c < 5; ++c) {
      RetainedBlock blk;
      blk.label = "L=2,S'=" + std::to_string(twoSp) +
                  "/2,M'=" + std::to_string(twoMSp) +
                  "/2,c=" + std::to_string(c);
      blk.map = bm.sectors[1].map;
      blk.h0 = bm.sectors[1].h0;
      blocks.push_back(blk);
      bm.channelBlock.push_back((int)blocks.size() - 1);
      bm.channelSector.push_back(1);
      const PrimitiveApply apply = explicitTensorApply(
          kernel, braBasis, braSpace, ketBasis, ketSpace, c);
      const BlockMatrix block =
          blockMatrix(blocks[0].map, blocks.back().map, apply);
      std::vector<double> src((size_t)block.cols, 0.0);
      for (int n = 0; n < block.cols; ++n) {
        double acc = 0.0;
        for (int a = 0; a < block.rows; ++a)
          acc += block.at(a, n) * refZ[(size_t)a];
        src[(size_t)n] = acc;
      }
      rawSources.push_back(src);
      rawLabels.push_back(blk.label);
    }
  }
  bm.space = directSumRetained(blocks);
  bm.refVec = bm.space.embed(0, refZ);
  for (size_t ch = 0; ch < rawSources.size(); ++ch)
    bm.sources.push_back(
        {rawLabels[ch], bm.space.embed(bm.channelBlock[ch], rawSources[ch])});
  return bm;
}

// Retained orthogonal complement response: all L=0 excited states plus the
// lowest keep eigenvectors of every L=2 channel block.
std::vector<double> assembleResponse(const TensorBenchmark &bm, int keep) {
  std::vector<std::vector<double>> cols;
  const ExplicitSectorStates &ref = bm.sectors[0];
  for (int k = 1; k < ref.rank; ++k)
    cols.push_back(bm.space.embed(0, ref.vectors[(size_t)k]));
  for (size_t ch = 0; ch < bm.channelBlock.size(); ++ch) {
    const ExplicitSectorStates &st = bm.sectors[(size_t)bm.channelSector[ch]];
    const int kkeep = std::min(keep, st.rank);
    for (int k = 0; k < kkeep; ++k)
      cols.push_back(
          bm.space.embed(bm.channelBlock[ch], st.vectors[(size_t)k]));
  }
  const int m = (int)cols.size();
  std::vector<double> resp((size_t)bm.space.dim * (size_t)m, 0.0);
  for (int j = 0; j < m; ++j)
    for (int i = 0; i < bm.space.dim; ++i)
      resp[(size_t)i * m + (size_t)j] = cols[(size_t)j][(size_t)i];
  return resp;
}

double spectralE2(const TensorBenchmark &bm) {
  const int dim = bm.space.dim;
  const RetainedEigenSystem eig = retainedEigenSystem(bm.space.h0, dim);
  double overlap = 0.0;
  for (int i = 0; i < dim; ++i)
    overlap += eig.vectors[0][(size_t)i] * bm.refVec[(size_t)i];
  CHECK(std::fabs(std::fabs(overlap) - 1.0) < 1e-10);
  std::vector<double> v((size_t)dim, 0.0);
  for (const PerturbationSource &src : bm.sources)
    for (int i = 0; i < dim; ++i)
      v[(size_t)i] += src.values[(size_t)i];
  const double e0 = eig.values[0];
  double sum = 0.0;
  for (int k = 1; k < dim; ++k) {
    const double amp = dotv(eig.vectors[(size_t)k], v);
    sum += amp * amp / (e0 - eig.values[(size_t)k]);
  }
  return sum;
}

struct BenchmarkCheck {
  PerturbationResult full;
  double spectral{0.0};
};

BenchmarkCheck checkTensorBenchmark(const char *name, const TensorBenchmark &bm,
                                    double expectedE2) {
  const int dim = bm.space.dim;
  const PerturbationOptions opts;
  const std::vector<double> respFull = assembleResponse(bm, 1000);
  const int mFull = (int)respFull.size() / dim;
  const PerturbationResult full =
      perturbSecondOrder(bm.space.h0, dim, bm.refVec, bm.sources, respFull,
                         mFull, std::nullopt, opts);
  std::printf("  %s: dim %d, response %d, E0 %.6f MeV, E1 %.3e, E2 %.6f MeV\n",
              name, dim, mFull, full.e0, full.e1, full.e2Iter);
  CHECK(full.stationary);
  CHECK(full.referenceResidual < 1e-8);
  // E1 = 0 is structural here: every source vector lives on an L=2
  // response block, so it has no component along the L=0 reference.
  CHECK(std::fabs(full.e1) < 1e-10);
  CHECK(full.e2Direct == 0.0 && !full.hasW2);
  CHECK(full.e2 == full.e2Iter);
  CHECK_CLOSE(full.e0PlusE1, full.e0, 1e-12);
  CHECK_CLOSE(full.cumulative, full.e0 + full.e2, 1e-12);
  CHECK(full.responseDimension == mFull);
  CHECK(full.minGap > 0.0);
  CHECK(full.solveResidual < 1e-10);
  CHECK(full.capturedNorm2 > 0.0 && full.missedNorm2 < 1e-9 * full.sourceNorm2);
  CHECK(full.capturedNorm2 <= full.sourceNorm2 * (1.0 + 1e-12));
  CHECK(!full.symmetryZero && !full.insufficientBasis);

  // Combined source and the source split: reciprocity and sum rule.
  std::vector<double> v((size_t)dim, 0.0);
  for (const PerturbationSource &src : bm.sources)
    for (int i = 0; i < dim; ++i)
      v[(size_t)i] += src.values[(size_t)i];
  const double e1 = dotv(bm.refVec, v);
  std::vector<double> qv((size_t)dim, 0.0);
  for (int i = 0; i < dim; ++i)
    qv[(size_t)i] = v[(size_t)i] - e1 * bm.refVec[(size_t)i];
  CHECK_CLOSE(full.sourceNorm2, dotv(qv, qv),
              1e-9 * std::max(1.0, dotv(qv, qv)));
  const int nsrc = (int)bm.sources.size();
  CHECK((int)full.sourceSplit.size() == nsrc * nsrc);
  double asym = 0.0, splitSum = 0.0;
  for (int a = 0; a < nsrc; ++a)
    for (int b = 0; b < nsrc; ++b) {
      const double tab = full.sourceSplit[(size_t)a * nsrc + b];
      asym = std::max(asym,
                      std::fabs(tab - full.sourceSplit[(size_t)b * nsrc + a]));
      splitSum += tab;
    }
  CHECK(asym < 1e-8 * std::max(1.0, maxAbs(full.sourceSplit)));
  CHECK_CLOSE(splitSum, full.e2Iter,
              1e-8 * std::max(1.0, std::fabs(full.e2Iter)));

  // Spectral sum in the same retained space equals the projected solve.
  const double spec = spectralE2(bm);
  CHECK_CLOSE(full.e2Iter, spec, 1e-10 * std::max(1.0, std::fabs(spec)));
  CHECK(std::fabs(dotv(full.psi1, bm.refVec)) < 1e-12);
  if (expectedE2 != 0.0)
    CHECK_CLOSE(full.e2Iter, expectedE2,
                2e-5 * std::max(1.0, std::fabs(expectedE2)));

  // Full diagonalization at +/-lambda in the same space: the off-diagonal
  // L=0/L=2 coupling gives the O(lambda^2) coefficient (the R32 check).
  const double lam1 = 0.02, lam2 = 0.01;
  std::vector<double> psi1, psi2;
  const double E1 = lowestPerturbedEnergy(
      bm.space.h0, dim, bm.refVec, bm.sources, std::nullopt, lam1, opts, &psi1);
  const double E2 = lowestPerturbedEnergy(
      bm.space.h0, dim, bm.refVec, bm.sources, std::nullopt, lam2, opts, &psi2);
  const double d1 = (E1 - full.e0 - lam1 * full.e1) / (lam1 * lam1);
  const double d2 = (E2 - full.e0 - lam2 * full.e1) / (lam2 * lam2);
  const double err1 = std::fabs(d1 - full.e2Iter);
  const double err2 = std::fabs(d2 - full.e2Iter);
  const double ov1 = std::fabs(dotv(psi1, bm.refVec));
  const double ov2 = std::fabs(dotv(psi2, bm.refVec));
  std::printf("    +/-lambda: lambda=0.02 -> %.6f (err %.2e), lambda=0.01 -> "
              "%.6f (err %.2e), overlap %.6f/%.6f\n",
              d1, err1, d2, err2, ov1, ov2);
  CHECK(err2 < 5e-3 * std::fabs(full.e2Iter) + 1e-8);
  CHECK(err2 < 0.5 * err1 + 1e-9);
  CHECK(ov1 > 0.99 && ov2 > 0.99);
  // Tracked state block: the +/-lambda ground state remains in the
  // reference block.
  double trackedWeight = 0.0;
  CHECK(trackedBlock(bm.space, psi1, &trackedWeight) == 0);
  CHECK(trackedWeight > 0.99);
  CHECK(trackedBlock(bm.space, bm.refVec) == 0);

  // P6b: conjugate gradients reproduce the dense solve; at a loose
  // tolerance the E2 difference respects the eta/gap bound.
  PerturbationOptions cgOpts;
  cgOpts.solver = PerturbationSolver::ConjugateGradient;
  const PerturbationResult cg = perturbSecondOrder(
      bm.space, bm.refVec, bm.sources, respFull, mFull, std::nullopt, cgOpts);
  CHECK(cg.iterations > 0 && cg.iterations <= 4 * mFull + 32);
  CHECK(cg.solveResidual <= 1e-10);
  CHECK_CLOSE(cg.e2Iter, full.e2Iter,
              1e-8 * std::max(1.0, std::fabs(full.e2Iter)));
  CHECK(cg.minGap > 0.0);
  // The smallest Ritz value of the Krylov subspace is an upper estimate of
  // the true minimum gap; the block certificate is a lower bound.
  CHECK(cg.minGap >= full.minGap * (1.0 - 1e-6) - 1e-9);
  CHECK(cg.certifiedGap > 0.0);
  CHECK(cg.certifiedGap <= full.minGap * (1.0 + 1e-6) + 1e-9);
  CHECK(cg.solutionErrorBound > 0.0);
  PerturbationOptions loose = cgOpts;
  loose.cgTolerance = 1e-6;
  const PerturbationResult cgl = perturbSecondOrder(
      bm.space, bm.refVec, bm.sources, respFull, mFull, std::nullopt, loose);
  CHECK(cgl.iterations <= cg.iterations);
  CHECK(cgl.certifiedGap > 0.0);
  const double etaBound =
      full.capturedNorm2 * cgl.solveResidual / cgl.certifiedGap;
  CHECK(std::fabs(cgl.e2Iter - full.e2Iter) <= etaBound * (1.0 + 1e-6) + 1e-12);
  std::printf("    CG: %d iterations (dense gap %.6f, Ritz %.6f, certified "
              "%.6f MeV), loose %d iterations, |dE2| %.2e <= bound %.2e\n",
              cg.iterations, full.minGap, cg.minGap, cg.certifiedGap,
              cgl.iterations, std::fabs(cgl.e2Iter - full.e2Iter), etaBound);

  // Independent response spaces: truncating each L=2 channel to its lowest
  // keep eigenvectors gives a Galerkin estimate, monotone toward the full
  // value, with the uncaptured source weight reported.
  const int maxRank = bm.sectors[1].rank;
  double previous = 0.0;
  double prevCaptured = 0.0;
  bool first = true;
  double e2AtKeep1 = 0.0;
  for (int keep = 1; keep <= maxRank; ++keep) {
    const std::vector<double> resp = assembleResponse(bm, keep);
    const int m = (int)resp.size() / dim;
    const PerturbationResult tr = perturbSecondOrder(
        bm.space.h0, dim, bm.refVec, bm.sources, resp, m, std::nullopt, opts);
    CHECK(tr.solveResidual < 1e-10);
    CHECK(tr.capturedNorm2 > 0.0 &&
          tr.capturedNorm2 <= tr.sourceNorm2 * (1.0 + 1e-12));
    if (first) {
      e2AtKeep1 = tr.e2Iter;
      CHECK(tr.missedNorm2 > 1e-6 * tr.sourceNorm2);
      first = false;
    } else {
      CHECK(tr.e2Iter <= previous + 1e-9 * std::max(1.0, std::fabs(previous)));
      CHECK(tr.capturedNorm2 >= prevCaptured - 1e-9 * tr.sourceNorm2);
    }
    previous = tr.e2Iter;
    prevCaptured = tr.capturedNorm2;
  }
  CHECK_CLOSE(previous, full.e2Iter,
              1e-8 * std::max(1.0, std::fabs(full.e2Iter)));
  CHECK(e2AtKeep1 > full.e2Iter + 1e-6 * std::fabs(full.e2Iter));
  std::printf("    truncated response: keep=1 E2 %.6f MeV, full %.6f MeV, "
              "keep=%d recovered\n",
              e2AtKeep1, full.e2Iter, maxRank);
  return {full, spec};
}

#endif
} // namespace

int main() {
  // 1. Plan test vectors in an orthonormal retained basis (MeV).
  {
    const PerturbationSource src1{"W1", {0.0, 1.0, 2.0}};
    const std::vector<double> resp = {
        0.0, 0.0, 1.0, 0.0, 0.0, 1.0}; // columns e1, e2 (dim x 2 row-major)
    const PerturbationResult r = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0}, {src1}, resp, 2, 0.25);
    CHECK_CLOSE(r.e0, 0.0, 1e-14);
    CHECK_CLOSE(r.e1, 0.0, 1e-14);
    CHECK_CLOSE(r.e2Direct, 0.25, 1e-14);
    CHECK_CLOSE(r.e2Iter, -1.5, 1e-12);
    CHECK_CLOSE(r.e2, -1.25, 1e-12);
    CHECK_CLOSE(r.e0PlusE1, 0.0, 1e-14);
    CHECK_CLOSE(r.cumulative, -1.25, 1e-12);
    CHECK(r.hasW2 && r.stationary && r.referenceResidual < 1e-14);
    CHECK(r.responseKets == 2 && r.responseDimension == 2);
    CHECK_CLOSE(r.coefficients[0], -0.5, 1e-12);
    CHECK_CLOSE(r.coefficients[1], -0.5, 1e-12);
    CHECK_CLOSE(r.psi1[0], 0.0, 1e-12);
    CHECK_CLOSE(r.psi1[1], -0.5, 1e-12);
    CHECK_CLOSE(r.psi1[2], -0.5, 1e-12);
    CHECK_CLOSE(r.referenceSubtraction, 0.0, 1e-14);
    CHECK_CLOSE(r.sourceNorm2, 5.0, 1e-12);
    CHECK_CLOSE(r.capturedNorm2, 5.0, 1e-12);
    CHECK_CLOSE(r.missedNorm2, 0.0, 1e-12);
    CHECK_CLOSE(r.minGap, 2.0, 1e-12);
    CHECK(r.solveResidual < 1e-12);
    CHECK(!r.symmetryZero && !r.insufficientBasis);
    CHECK(r.sourceSplit.size() == 1);
    CHECK_CLOSE(r.sourceSplit[0], -1.5, 1e-12);
    // Without W2 the result is marked as the iteration of W1 only.
    const PerturbationResult rNoW2 =
        perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0}, {src1},
                           resp, 2, std::nullopt);
    CHECK(!rNoW2.hasW2);
    CHECK_CLOSE(rNoW2.e2Direct, 0.0, 1e-14);
    CHECK_CLOSE(rNoW2.e2, -1.5, 1e-12);
    CHECK_CLOSE(rNoW2.cumulative, -1.5, 1e-12);

    // Missing excitation: response contains only the 2 MeV state; the solve
    // residual is zero yet E2 = -0.5 + 0.25 = -0.25.
    const std::vector<double> respOnly2 = {0.0, 1.0, 0.0};
    const PerturbationResult rm = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0}, {src1}, respOnly2, 1, 0.25);
    CHECK_CLOSE(rm.e2Iter, -0.5, 1e-12);
    CHECK_CLOSE(rm.e2, -0.25, 1e-12);
    CHECK(rm.solveResidual < 1e-12);
    CHECK_CLOSE(rm.capturedNorm2, 1.0, 1e-12);
    CHECK_CLOSE(rm.missedNorm2, 4.0, 1e-12);
    CHECK(!rm.insufficientBasis && !rm.symmetryZero);

    // Signed interference (audit finding 1 / plan vector 4): gap 2,
    // two coherent transitions 1 and -0.5 to the same response state,
    // W2 = 0. Combined E2 = -(1 - 0.5)^2/2 = -0.125; reversing the second
    // sign gives -(1 + 0.5)^2/2 = -1.125.
    const PerturbationResult ri = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0},
        {{"tensor", {0.0, 1.0, 0.0}}, {"contact", {0.0, -0.5, 0.0}}},
        {0.0, 1.0, 0.0}, 1, std::nullopt);
    CHECK_CLOSE(ri.e2Iter, -0.125, 1e-12);
    CHECK_CLOSE(ri.e2, -0.125, 1e-12);
    CHECK(ri.sourceSplit.size() == 4);
    CHECK_CLOSE(ri.sourceSplit[0], -0.5, 1e-12); // T_AA
    CHECK_CLOSE(ri.sourceSplit[1], 0.25, 1e-12); // T_AB = T_BA
    CHECK_CLOSE(ri.sourceSplit[2], 0.25, 1e-12);
    CHECK_CLOSE(ri.sourceSplit[3], -0.125, 1e-12); // T_BB
    const PerturbationResult rirev = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0},
        {{"tensor", {0.0, 1.0, 0.0}}, {"contact", {0.0, 0.5, 0.0}}},
        {0.0, 1.0, 0.0}, 1, std::nullopt);
    CHECK_CLOSE(rirev.e2Iter, -1.125, 1e-12);
    CHECK_CLOSE(rirev.sourceSplit[1], -0.25, 1e-12);
    // Combined source gives the same total.
    const PerturbationResult ric = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0},
        {{"combined", {0.0, 0.5, 0.0}}}, {0.0, 1.0, 0.0}, 1, std::nullopt);
    CHECK_CLOSE(ric.e2Iter, -0.125, 1e-12);
    std::printf("  toy vectors: E2 %.3f (W2) / %.3f (iter), interference "
                "%.3f / %.3f, missing %.3f\n",
                r.e2, rNoW2.e2, ri.e2Iter, rirev.e2Iter, rm.e2);
  }

  // 2. Response-space edge cases.
  {
    const PerturbationSource src1{"W1", {0.0, 1.0, 2.0}};
    const std::vector<double> ref = {1.0, 0.0, 0.0};
    // Response containing the ground state itself: the reference-parallel
    // direction is dropped and only e1 contributes.
    const std::vector<double> respRef = {1.0, 0.0, 0.0, 1.0, 0.0, 0.0};
    const PerturbationResult rg = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, respRef, 2, std::nullopt);
    CHECK(rg.responseDimension == 1);
    CHECK_CLOSE(rg.e2Iter, -0.5, 1e-12);
    CHECK_CLOSE(rg.coefficients[0], 0.0, 1e-12);
    CHECK_CLOSE(rg.coefficients[1], -0.5, 1e-12);
    CHECK_CLOSE(rg.psi1[0], 0.0, 1e-12);
    CHECK_CLOSE(rg.psi1[1], -0.5, 1e-12);
    CHECK_CLOSE(rg.psi1[2], 0.0, 1e-12);
    CHECK_CLOSE(rg.referenceSubtraction, 0.0, 1e-12);

    // Empty response: insufficient basis vs exact symmetry zero.
    const PerturbationResult re =
        perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, ref, {src1}, {}, 0, 0.25);
    CHECK(re.responseDimension == 0);
    CHECK(re.e2Iter == 0.0);
    CHECK_CLOSE(re.e2, 0.25, 1e-14);
    CHECK(!re.symmetryZero && re.insufficientBasis);
    CHECK_CLOSE(re.missedNorm2, 5.0, 1e-12);
    const PerturbationSource src0{"W0", {3.0, 0.0, 0.0}};
    const PerturbationResult rz = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src0}, {}, 0, std::nullopt);
    CHECK_CLOSE(rz.e1, 3.0, 1e-14);
    CHECK(rz.symmetryZero && !rz.insufficientBasis);
    CHECK(rz.sourceNorm2 < 1e-28);
    CHECK_CLOSE(rz.e2Iter, 0.0, 1e-14);
    // Response containing only the reference direction: no direction left.
    const PerturbationResult rr = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, {1.0, 0.0, 0.0}, 1, std::nullopt);
    CHECK(rr.responseDimension == 0);
    CHECK(rr.insufficientBasis && !rr.symmetryZero);
    CHECK_CLOSE(rr.missedNorm2, 5.0, 1e-12);

    // Dependent/duplicated response kets: N_Q rank 2, same E2.
    const std::vector<double> dup = {0.0, 0.0, 0.0, 1.0, 1.0,
                                     1.0, 0.0, 0.0, 1.0};
    const PerturbationResult rd = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, dup, 3, std::nullopt);
    CHECK(rd.responseDimension == 2);
    CHECK_CLOSE(rd.e2Iter, -1.5, 1e-12);
    CHECK_CLOSE(rd.psi1[1], -0.5, 1e-12);
    CHECK_CLOSE(rd.psi1[2], -0.5, 1e-12);
    // Unnormalized response kets adapt the coefficients.
    const std::vector<double> unnorm = {0.0, 0.0, 2.0, 0.0, 0.0, 0.5};
    const PerturbationResult ru = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, unnorm, 2, std::nullopt);
    CHECK_CLOSE(ru.e2Iter, -1.5, 1e-12);
    CHECK_CLOSE(ru.coefficients[0], -0.25, 1e-12);
    CHECK_CLOSE(ru.coefficients[1], -1.0, 1e-12);
    CHECK_CLOSE(ru.psi1[1], -0.5, 1e-12);
    CHECK_CLOSE(ru.psi1[2], -0.5, 1e-12);
    // Response scaling invariance: E2 does not depend on the arbitrary norm
    // of a response ket, including columns spanning nine orders of
    // magnitude; the returned coefficients refer to the input columns.
    const std::vector<double> wideScale = {1.0, 0.0, 0.0, 1e-4, 0.0, 0.0};
    const PerturbationResult rw = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, wideScale, 2, std::nullopt);
    CHECK(rw.responseDimension == 1);
    CHECK_CLOSE(rw.e2Iter, -0.5, 1e-12);
    CHECK_CLOSE(rw.psi1[1], -0.5, 1e-12);
    CHECK_CLOSE(rw.coefficients[1], -0.5 / 1e-4, 1e-6);
    const std::vector<double> tinyScale = {0.0, 0.0, 1.0, 0.0, 0.0, 1e-9};
    const PerturbationResult rt = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, tinyScale, 2, std::nullopt);
    CHECK(rt.responseDimension == 2);
    CHECK_CLOSE(rt.e2Iter, -1.5, 1e-12);
    CHECK_CLOSE(rt.psi1[1], -0.5, 1e-12);
    CHECK_CLOSE(rt.psi1[2], -0.5, 1e-12);
    CHECK_CLOSE(rt.coefficients[1], -0.5 / 1e-9, 1e-6 * (0.5 / 1e-9));
    const std::vector<double> tinyBoth = {0.0, 0.0, 1e-9, 0.0, 0.0, 1e-9};
    const PerturbationResult rtb = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, tinyBoth, 2, std::nullopt);
    CHECK_CLOSE(rtb.e2Iter, -1.5, 1e-12);

    // Response with a reference component: x and the subtraction -|0>d^T x
    // are both returned and Q R x is the orthogonal first-order state.
    const std::vector<double> refComp = {0.5, 1.0, 0.0};
    const PerturbationResult rcomp = perturbSecondOrder(
        diag3(0.0, 2.0, 4.0), 3, ref, {src1}, refComp, 1, std::nullopt);
    CHECK_CLOSE(rcomp.coefficients[0], -0.5, 1e-12);
    CHECK_CLOSE(rcomp.referenceSubtraction, -0.25, 1e-12);
    CHECK_CLOSE(rcomp.psi1[0], 0.0, 1e-12);
    CHECK_CLOSE(rcomp.psi1[1], -0.5, 1e-12);
    CHECK_CLOSE(rcomp.psi1[2], 0.0, 1e-12);
    CHECK_CLOSE(rcomp.e2Iter, -0.5, 1e-12);

    // Nested response spaces: R_k collects the first k excited eigenstates
    // e1..ek of H0 = diag(0, 2, 4, 6), so the iterated estimate must follow
    // the exact partial sums -1/2, -1/2 - 1, -1/2 - 1 - 1/6 and decrease
    // monotonically (Hylleraas functional).
    {
      const std::vector<double> h4 = {0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0,
                                      0.0, 0.0, 4.0, 0.0, 0.0, 0.0, 0.0, 6.0};
      const PerturbationSource src4{"W1", {0.0, 1.0, 2.0, 1.0}};
      const std::vector<double> ref4 = {1.0, 0.0, 0.0, 0.0};
      double expected = 0.0;
      double previousNested = 0.0;
      for (int k = 1; k <= 3; ++k) {
        std::vector<double> respK((size_t)4 * k, 0.0);
        for (int j = 0; j < k; ++j)
          respK[(size_t)(j + 1) * k + j] = 1.0;
        const PerturbationResult rk =
            perturbSecondOrder(h4, 4, ref4, {src4}, respK, k, std::nullopt);
        CHECK(rk.responseDimension == k);
        expected -= src4.values[(size_t)k] * src4.values[(size_t)k] /
                    h4[(size_t)k * 4 + k];
        CHECK_CLOSE(rk.e2Iter, expected, 1e-12);
        if (k > 1)
          CHECK(rk.e2Iter <= previousNested + 1e-12);
        previousNested = rk.e2Iter;
      }
      CHECK_CLOSE(previousNested, -5.0 / 3.0, 1e-12);
    }
    std::printf("  response edge cases: ground-state direction dropped, "
                "symmetry zero vs insufficient basis, dependent kets, "
                "nested spaces ok\n");
  }

  // 3. Nonstationary reference, finite differences, congruence and invalid
  //    curvature.
  {
    // Plan vector 3: H0 = [[0, 0.2], [0.2, 2]], reference e0, response e1,
    // W1 off-diagonal 1. Residual 0.2 must be flagged; re-solve H0 in the
    // union before PT; true E1 = -0.2/sqrt(1.04).
    const std::vector<double> h0ns = {0.0, 0.2, 0.2, 2.0};
    const PerturbationSource src{"W1", {0.0, 1.0}};
    bool threw = false;
    try {
      (void)perturbSecondOrder(h0ns, 2, {1.0, 0.0}, {src}, {0.0, 1.0}, 1,
                               std::nullopt);
    } catch (const std::runtime_error &) {
      threw = true;
    }
    CHECK(threw);
    PerturbationOptions inspect;
    inspect.requireStationary = false;
    const PerturbationResult rns = perturbSecondOrder(
        h0ns, 2, {1.0, 0.0}, {src}, {0.0, 1.0}, 1, std::nullopt, inspect);
    CHECK(!rns.stationary);
    CHECK_CLOSE(rns.referenceResidual, 0.2, 1e-12);
    CHECK_CLOSE(rns.e0, 0.0, 1e-14);
    CHECK_CLOSE(rns.e2Iter, -0.5, 1e-12);
    const RetainedEigenSystem eig2 = retainedEigenSystem(h0ns, 2);
    const std::vector<double> refNew = eig2.vectors[0];
    const std::vector<double> respNew = eig2.vectors[1];
    const std::vector<double> srcNew =
        matVec(std::vector<double>{0.0, 1.0, 1.0, 0.0}, 2, refNew);
    const PerturbationResult rnew = perturbSecondOrder(
        h0ns, 2, refNew, {{"W1", srcNew}}, respNew, 1, std::nullopt);
    const double t = 0.2;
    const double e1Exact = -t / std::sqrt(1.0 + t * t);
    const double e2Exact = -1.0 / (2.0 * std::pow(1.0 + t * t, 1.5));
    CHECK(rnew.stationary && rnew.referenceResidual < 1e-14);
    CHECK_CLOSE(rnew.e1, e1Exact, 1e-12);
    CHECK_CLOSE(rnew.e2Iter, e2Exact, 1e-12);
    std::printf("  nonstationary reference: residual %.6f, re-solved E1 "
                "%.9f, E2 %.9f\n",
                rns.referenceResidual, rnew.e1, rnew.e2Iter);

    // Plan vector 1 finite differences: E(h) of the full retained
    // H0 + h W1 + h^2 W2 with central differences.
    const std::vector<double> h0 = diag3(0.0, 2.0, 4.0);
    const std::vector<double> w1 = {0.0, 1.0, 2.0, 1.0, 0.0,
                                    0.0, 2.0, 0.0, 0.0};
    const std::vector<double> w2 = {0.25, 0.0, 0.0, 0.0, 0.0,
                                    0.0,  0.0, 0.0, 0.0};
    const std::vector<double> ident = diag3(1.0, 1.0, 1.0);
    auto energy = [&](double lam) {
      std::vector<double> h = h0;
      for (size_t k = 0; k < h.size(); ++k)
        h[k] += lam * w1[k] + lam * lam * w2[k];
      return generalizedLowestEigenvalue(ident, h, 1e-10);
    };
    const double e0fd = energy(0.0);
    bool stable = false;
    double bestE1 = 1e9, bestE2 = 1e9;
    for (double h : {1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5}) {
      const double e1 = (energy(h) - energy(-h)) / (2.0 * h);
      const double e2 = (energy(h) + energy(-h) - 2.0 * e0fd) / (2.0 * h * h);
      bestE1 = std::min(bestE1, std::fabs(e1));
      bestE2 = std::min(bestE2, std::fabs(e2 - (-1.25)));
      if (std::fabs(e1) < 1e-6 && std::fabs(e2 + 1.25) < 1e-5)
        stable = true;
    }
    CHECK(stable);
    CHECK(bestE1 < 1e-6);
    CHECK(bestE2 < 1e-5);
    // Model Hamiltonian helper agrees with the full diagonalization when W1
    // couples only the reference and W2 is its direct expectation.
    const PerturbationSource src1{"W1", {0.0, 1.0, 2.0}};
    const double model =
        lowestPerturbedEnergy(h0, 3, {1.0, 0.0, 0.0}, {src1}, 0.25, 0.02);
    CHECK_CLOSE(model, energy(0.02), 1e-12);
    std::printf("  finite differences: best |E1| %.2e, best |E2 err| %.2e\n",
                bestE1, bestE2);

    // P6b: conjugate gradients on the toy vector, iteration cap, negative
    // curvature and symmetry-zero source.
    PerturbationOptions cgOpts;
    cgOpts.solver = PerturbationSolver::ConjugateGradient;
    const std::vector<double> respToy = {0.0, 0.0, 1.0, 0.0, 0.0, 1.0};
    const PerturbationResult rcg =
        perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0}, {src1},
                           respToy, 2, 0.25, cgOpts);
    CHECK(rcg.iterations == 2);
    CHECK_CLOSE(rcg.e2Iter, -1.5, 1e-10);
    CHECK_CLOSE(rcg.e2, -1.25, 1e-10);
    CHECK(rcg.solveResidual < 1e-10);
    CHECK_CLOSE(rcg.minGap, 2.0, 1e-8);
    CHECK(rcg.solutionErrorBound >= 0.0 && rcg.solutionErrorBound < 1e-10);
    PerturbationOptions cgOne = cgOpts;
    cgOne.cgMaxIterations = 1;
    cgOne.cgTolerance = 1e-14;
    threw = false;
    try {
      (void)perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0}, {src1},
                               respToy, 2, 0.25, cgOne);
    } catch (const std::runtime_error &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)perturbSecondOrder(
          diag3(0.0, 2.0, 4.0), 3, {0.0, 1.0, 0.0}, {{"W1", {1.0, 1.0, 0.2}}},
          {1.0, 0.0, 0.0, 0.0, 0.0, 1.0}, 2, std::nullopt, cgOpts);
    } catch (const std::runtime_error &) {
      threw = true;
    }
    CHECK(threw);
    {
      const PerturbationSource src0{"W0", {3.0, 0.0, 0.0}};
      const PerturbationResult rzc =
          perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0}, {src0},
                             respToy, 2, std::nullopt, cgOpts);
      CHECK(rzc.symmetryZero && rzc.iterations == 0);
      CHECK(rzc.solveResidual == 0.0 && rzc.e2Iter == 0.0);
    }
    // transposedPrimitiveApply: reverse-adjoint primitive action.
    {
      const PrimitiveApply m = [](const std::vector<double> &c) {
        return std::vector<double>{c[0] + 2.0 * c[1],
                                   3.0 * c[0] + 4.0 * c[1] + 5.0 * c[2]};
      };
      const PrimitiveApply mt = transposedPrimitiveApply(m, 2, 3);
      const std::vector<double> y = mt({1.0, 2.0});
      CHECK_CLOSE(y[0], 7.0, 1e-12);
      CHECK_CLOSE(y[1], 10.0, 1e-12);
      CHECK_CLOSE(y[2], 10.0, 1e-12);
    }
    // Block-wise ground-state certificate and the RetainedSpace overload:
    // CG positivity no longer depends on the Krylov subspace.
    {
      MetricMap toyMap;
      toyMap.inputShapes = 3;
      toyMap.selected = 3;
      toyMap.rank = 3;
      toyMap.ids = {0, 1, 2};
      toyMap.scale = {1.0, 1.0, 1.0};
      toyMap.spectrum = {1.0, 1.0, 1.0};
      toyMap.overlapTolerance = 1e-8;
      toyMap.C = {1, 0, 0, 0, 1, 0, 0, 0, 1};
      RetainedBlock blk;
      blk.label = "block";
      blk.map = toyMap;
      blk.h0 = h0;
      const RetainedSpace toySpace = directSumRetained({blk});
      const std::vector<double> e0v = {1.0, 0.0, 0.0};
      const std::vector<double> e1v = {0.0, 1.0, 0.0};
      CHECK_CLOSE(certifyGroundState(toySpace, e0v), 2.0, 1e-12);
      threw = false;
      try {
        (void)certifyGroundState(toySpace, e1v);
      } catch (const std::runtime_error &) {
        threw = true;
      }
      CHECK(threw);
      // Two blocks: response block below the reference is rejected; above
      // it sets the certified gap.
      MetricMap map2;
      map2.inputShapes = 2;
      map2.rank = 2;
      map2.C = {1, 0, 0, 1};
      MetricMap map1;
      map1.inputShapes = 1;
      map1.rank = 1;
      map1.C = {1.0};
      RetainedBlock rb0;
      rb0.label = "two-ref";
      rb0.map = map2;
      rb0.h0 = {0.0, 0.0, 0.0, 2.0};
      RetainedBlock rb1;
      rb1.label = "two-resp";
      rb1.map = map1;
      rb1.h0 = {1.0};
      const RetainedSpace two = directSumRetained({rb0, rb1});
      CHECK_CLOSE(certifyGroundState(two, {1.0, 0.0, 0.0}), 1.0, 1e-12);
      rb1.h0 = {-1.0};
      const RetainedSpace twoBad = directSumRetained({rb0, rb1});
      threw = false;
      try {
        (void)certifyGroundState(twoBad, {1.0, 0.0, 0.0});
      } catch (const std::runtime_error &) {
        threw = true;
      }
      CHECK(threw);
      // Certified CG overload: agrees with the dense answer and rejects the
      // excited reference (both solvers).
      PerturbationOptions cgCert = cgOpts;
      const PerturbationResult rcert =
          perturbSecondOrder(toySpace, e0v, {src1}, respToy, 2, 0.25, cgCert);
      CHECK_CLOSE(rcert.e2, -1.25, 1e-10);
      CHECK_CLOSE(rcert.certifiedGap, 2.0, 1e-12);
      CHECK(rcert.solutionErrorBound >= 0.0 &&
            rcert.solutionErrorBound < 1e-10);
      const PerturbationResult rcertDense = perturbSecondOrder(
          toySpace, e0v, {src1}, respToy, 2, 0.25, PerturbationOptions{});
      CHECK_CLOSE(rcertDense.e2, -1.25, 1e-12);
      threw = false;
      try {
        (void)perturbSecondOrder(toySpace, e1v, {{"W1", {0.0, 1.0, 1.0}}},
                                 {1.0, 0.0, 0.0, 0.0, 0.0, 1.0}, 2,
                                 std::nullopt, cgCert);
      } catch (const std::runtime_error &) {
        threw = true;
      }
      CHECK(threw);
      threw = false;
      try {
        (void)perturbSecondOrder(toySpace, e1v, {{"W1", {0.0, 1.0, 1.0}}},
                                 {1.0, 0.0, 0.0, 0.0, 0.0, 1.0}, 2,
                                 std::nullopt, PerturbationOptions{});
      } catch (const std::runtime_error &) {
        threw = true;
      }
      CHECK(threw);
    }

    // Congruence transformation: N = B^T M B, vectors B^-1 v; the generalized
    // entry must give identical energies.
    const Congruence cong(3, {1.0, 0.3, -0.2, 0.1, 1.4, 0.25, -0.15, 0.4, 0.9});
    const std::vector<double> refPrim = cong.vectorT({1.0, 0.0, 0.0});
    std::vector<std::vector<double>> respPrim;
    respPrim.push_back(cong.vectorT({0.0, 1.0, 0.0}));
    respPrim.push_back(cong.vectorT({0.0, 0.0, 1.0}));
    const std::vector<double> w2Prim = cong.operatorT(w2);
    const PerturbationResult rg = perturbSecondOrderGeneralized(
        cong.N, cong.operatorT(h0), cong.operatorT(w1), &w2Prim, refPrim,
        respPrim);
    CHECK_CLOSE(rg.e0, 0.0, 1e-12);
    CHECK_CLOSE(rg.e1, 0.0, 1e-12);
    CHECK_CLOSE(rg.e2Direct, 0.25, 1e-12);
    CHECK_CLOSE(rg.e2Iter, -1.5, 1e-12);
    CHECK_CLOSE(rg.e2, -1.25, 1e-12);
    CHECK(rg.responseDimension == 2 && rg.solveResidual < 1e-10);
    CHECK_CLOSE(rg.capturedNorm2, 5.0, 1e-10);
    // Generalized +/-h diagonalization agrees with the orthonormal one.
    auto energyCong = [&](double lam) {
      std::vector<double> wt = cong.operatorT(w1), w2t = cong.operatorT(w2);
      std::vector<double> h = cong.operatorT(h0);
      for (size_t k = 0; k < h.size(); ++k)
        h[k] += lam * wt[k] + lam * lam * w2t[k];
      return generalizedLowestEigenvalue(cong.N, h, 1e-10);
    };
    CHECK_CLOSE(energyCong(0.02), energy(0.02), 1e-11);
    // Toy 4 under a 2x2 congruence (combined source 0.5, gap 2).
    const Congruence cong2(2, {1.0, 0.3, -0.2, 1.1});
    const std::vector<double> h0i = {0.0, 0.0, 0.0, 2.0};
    const std::vector<double> w1i = {0.0, 0.5, 0.5, 0.0};
    const PerturbationResult rgi = perturbSecondOrderGeneralized(
        cong2.N, cong2.operatorT(h0i), cong2.operatorT(w1i), nullptr,
        cong2.vectorT({1.0, 0.0}), {cong2.vectorT({0.0, 1.0})});
    CHECK_CLOSE(rgi.e2Iter, -0.125, 1e-12);
    CHECK(!rgi.hasW2);
    std::printf("  congruence: E2 %.6f (full W2) / %.6f (interference)\n",
                rg.e2, rgi.e2Iter);

    // Invalid curvature: near-zero (degenerate) and negative (excited
    // reference) reduced response operators are rejected.
    threw = false;
    try {
      (void)perturbSecondOrder(diag3(0.0, 2.0, 0.0), 3, {1.0, 0.0, 0.0},
                               {{"W1", {0.0, 1.0, 0.0}}},
                               {0.0, 0.0, 1.0, 0.0, 0.0, 1.0}, 2, std::nullopt);
    } catch (const std::runtime_error &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, {0.0, 1.0, 0.0},
                               {{"W1", {1.0, 1.0, 1.0}}},
                               {1.0, 0.0, 0.0, 0.0, 0.0, 1.0}, 2, std::nullopt);
    } catch (const std::runtime_error &) {
      threw = true;
    }
    CHECK(threw);
    // Generalized entry rejects a reference that is not normalized in the
    // retained metric.
    threw = false;
    try {
      (void)perturbSecondOrderGeneralized(ident, h0, w1, &w2, {2.0, 0.0, 0.0},
                                          {{0.0, 1.0, 0.0}});
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    // Generalized entry rejects a response ket outside the retained overlap
    // range (a numerically null overlap direction).
    threw = false;
    try {
      const std::vector<double> nDeg = {1.0, 0.0, 0.0, 0.0,  1.0,
                                        0.0, 0.0, 0.0, 1e-20};
      (void)perturbSecondOrderGeneralized(nDeg, h0, w1, nullptr,
                                          {1.0, 0.0, 0.0}, {{0.0, 0.0, 1.0}});
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    // Malformed inputs.
    threw = false;
    try {
      (void)perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, {2.0, 0.0, 0.0},
                               {{"W1", {0.0, 1.0, 2.0}}}, {0.0, 1.0, 0.0}, 1,
                               std::nullopt);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)perturbSecondOrder(diag3(0.0, 2.0, 4.0), 3, {1.0, 0.0, 0.0},
                               {{"W1", {0.0, 1.0}}}, {0.0, 1.0, 0.0}, 1,
                               std::nullopt);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    // retainedEigenSystem: ascending values and orthonormal vectors.
    const std::vector<double> sym = {2.0, 0.5, 0.0, 0.5, 2.0,
                                     0.3, 0.0, 0.3, 3.0};
    const RetainedEigenSystem es = retainedEigenSystem(sym, 3);
    CHECK(es.values[0] < es.values[1] && es.values[1] < es.values[2]);
    for (int a = 0; a < 3; ++a) {
      CHECK_CLOSE(normv(es.vectors[(size_t)a]), 1.0, 1e-12);
      const std::vector<double> mv = matVec(sym, 3, es.vectors[(size_t)a]);
      for (int i = 0; i < 3; ++i)
        CHECK_CLOSE(mv[(size_t)i],
                    es.values[(size_t)a] * es.vectors[(size_t)a][(size_t)i],
                    1e-12);
    }
    std::printf("  curvature and input validation ok\n");
  }

#ifdef GAUSSCODE_BUILD_EXTENDED_PHYSICS
  // 4. Analytic A=2 3S1-3D1 perturbation in the radial orbital basis.
  {
    const double tol = 1e-10;
    const PhysConst pc;
    const EftRegulator reg{600.0, 2, 197.3269804};
    const RadialGrid grid = glTailGrid(24, 16, reg.lambdaFm());
    const NNTable opeTensor =
        eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Tensor, 12);
    EftContactCoefficients cc;
    cc.c2sdMevFm5 = 0.3;
    const NNTable contact = eftContactTable(grid, cc, reg);
    NNTable total = opeTensor;
    for (size_t k = 0; k < total.sd.size(); ++k) {
      total.sd[k] += contact.sd[k];
      total.ds[k] += contact.ds[k];
    }
    // H0 keeps the diagonal pair blocks (3S1 and 3D1); W1 is the S-D mixing.
    NNTable h0Table = total;
    std::fill(h0Table.sd.begin(), h0Table.sd.end(), 0.0);
    std::fill(h0Table.ds.begin(), h0Table.ds.end(), 0.0);
    NNTable w1Table = total;
    std::fill(w1Table.s3s1.begin(), w1Table.s3s1.end(), 0.0);
    std::fill(w1Table.d3d1.begin(), w1Table.d3d1.end(), 0.0);
    const std::vector<PairOrbitalState> states = {{0.8, 0}, {1.6, 2}};
    const PairOrbitalOperators opsH =
        pairOrbitalOperators(states, h0Table, 2, 2, 0, pc);
    const PairOrbitalOperators opsW =
        pairOrbitalOperators(states, w1Table, 2, 2, 0, pc);
    const double trap = 20.0;
    const double cTrap = trap * trap / (2.0 * pc.K());
    const int n = 2;
    std::vector<double> h0Prim((size_t)n * n), w1Prim((size_t)n * n);
    for (size_t k = 0; k < h0Prim.size(); ++k) {
      h0Prim[k] = opsH.kinetic[k] + opsH.potential[k] + cTrap * opsH.rho[k];
      w1Prim[k] = opsW.potential[k];
    }
    const CanonicalResult can =
        canonicalize(opsH.norm, {h0Prim, w1Prim}, tol, 0.0);
    CHECK(can.map.rank == 2);
    const RetainedEigenSystem eig =
        retainedEigenSystem(can.operators[0], can.map.rank);
    const std::vector<double> zS = eig.vectors[0];
    const std::vector<double> zD = eig.vectors[1];
    const double wSD = dotv(zD, matVec(can.operators[1], 2, zS));
    const double gap = eig.values[1] - eig.values[0];
    const double e2Analytic = -wSD * wSD / gap;
    auto primCoeff = [&](const std::vector<double> &z) {
      std::vector<double> c((size_t)n, 0.0);
      for (int i = 0; i < n; ++i)
        for (int a = 0; a < can.map.rank; ++a)
          c[(size_t)i] +=
              can.map.C[(size_t)i * can.map.rank + a] * z[(size_t)a];
      return c;
    };
    const PerturbationResult rA = perturbSecondOrderGeneralized(
        opsH.norm, h0Prim, w1Prim, nullptr, primCoeff(zS), {primCoeff(zD)});
    CHECK_CLOSE(rA.e0, eig.values[0],
                1e-10 * std::max(1.0, std::fabs(eig.values[0])));
    CHECK(std::fabs(rA.e1) < 1e-12);
    CHECK(!rA.hasW2 && rA.e2Direct == 0.0);
    CHECK_CLOSE(rA.e2Iter, e2Analytic,
                1e-10 * std::max(1.0, std::fabs(e2Analytic)));
    CHECK_CLOSE(rA.e2, rA.e2Iter, 1e-14);
    CHECK(rA.responseDimension == 1 && rA.stationary);
    CHECK_CLOSE(rA.sourceNorm2, wSD * wSD, 1e-10 * wSD * wSD);
    CHECK_CLOSE(rA.capturedNorm2, rA.sourceNorm2,
                1e-10 * std::max(1.0, rA.sourceNorm2));
    CHECK(rA.solveResidual < 1e-10);
    // Finite differences of the generalized H0 + h W1 (exact two-state).
    auto eOf = [&](double lam) {
      std::vector<double> h((size_t)n * n);
      for (size_t k = 0; k < h.size(); ++k)
        h[k] = h0Prim[k] + lam * w1Prim[k];
      return generalizedLowestEigenvalue(opsH.norm, h, 1e-10);
    };
    const double h = 0.01;
    const double e1fd = (eOf(h) - eOf(-h)) / (2.0 * h);
    const double e2fd = (eOf(h) + eOf(-h) - 2.0 * eOf(0.0)) / (2.0 * h * h);
    CHECK(std::fabs(e1fd) < 1e-8);
    CHECK_CLOSE(e2fd, e2Analytic, 1e-4 * std::max(1.0, std::fabs(e2Analytic)));
    // Model helper on the retained coordinates equals the full
    // diagonalization for this two-state problem.
    const PerturbationSource srcA{"SD", matVec(can.operators[1], 2, zS)};
    const double modelA = lowestPerturbedEnergy(can.operators[0], 2, zS, {srcA},
                                                std::nullopt, 0.02);
    CHECK_CLOSE(modelA, eOf(0.02), 1e-11);
    std::printf("  A=2 analytic 3S1-3D1: gap %.6f MeV, wSD %.6e, E2 %.9f "
                "(FD %.9f, E1 %.2e)\n",
                gap, wSD, rA.e2Iter, e2fd, e1fd);
  }

  // 4b. R61a A=2 test-only coupled reference: assemble the L=0 + L=2
  //     J=1 D3D1/W_T blocks from the explicit kernels and compare with the
  //     direct coupled-channel pairOrbitalOperators Hamiltonian.
  {
    NNTable qt;
    qt.p = {0.40, 0.80};
    qt.w = {0.30, 0.20};
    const int np = (int)qt.p.size();
    const size_t nn = (size_t)np * np;
    qt.s3s1.assign(nn, 0.0);
    qt.sd.assign(nn, 0.0);
    qt.ds.assign(nn, 0.0);
    qt.d3d1.assign(nn, 0.0);
    for (int a = 0; a < np; ++a)
      for (int b = 0; b < np; ++b) {
        const double pp = qt.p[a], p = qt.p[b];
        const double base = std::exp(-0.22 * (pp * pp + p * p));
        qt.s3s1[(size_t)a * np + b] = -2.1 * base * (1.0 + 0.15 * pp * p);
        qt.sd[(size_t)a * np + b] =
            -0.85 * base * (1.0 - 0.12 * pp * p + 0.05 * pp * pp);
        qt.d3d1[(size_t)a * np + b] =
            -1.35 * base * (1.0 + 0.18 * pp * p - 0.08 * pp * pp * p * p);
      }
    for (int a = 0; a < np; ++a)
      for (int b = 0; b < np; ++b)
        qt.ds[(size_t)a * np + b] = qt.sd[(size_t)b * np + a];
    const std::vector<double> w0 = {0.60, 1.25};
    const std::vector<double> w2 = {0.50, 1.10};
    const int n0 = (int)w0.size(), n2 = (int)w2.size();
    Basis b0;
    b0.particles = 2;
    b0.dim = 1;
    b0.shapes = n0;
    b0.widths = w0;
    b0.directions.assign(n0, 0.0);
    Basis b2;
    b2.particles = 2;
    b2.dim = 1;
    b2.shapes = n2;
    b2.widths = w2;
    b2.directions.assign(n2, 1.0);
    const SpinIsospinSpace sp0 = spinIsospinSpace(2, 2, 0, 2, 0);
    const std::vector<ExplicitPairTerm> s3terms = {
        {&qt.s3s1, 0, 1, 0, 1.0, &qt}};
    const std::vector<double> vs0 =
        momentumExplicitPairOperator(2, b0, sp0, qt, s3terms);
    // L=2 J=1 transform.
    const auto transforms = l2CoupledTransforms(2, 2, 2);
    const L2CoupledTransform *j1 = nullptr;
    for (const auto &t : transforms)
      if (t.twoJ == 2)
        j1 = &t;
    CHECK(j1 != nullptr);
    const int nCh = (int)j1->channels.size();
    std::vector<int> nz;
    for (int ch = 0; ch < nCh; ++ch)
      if (std::abs(j1->re[(size_t)ch]) + std::abs(j1->im[(size_t)ch]) > 1e-14)
        nz.push_back(ch);
    std::vector<double> h2((size_t)n2 * n2, 0.0);
    std::vector<std::complex<double>> h02((size_t)n0 * n2,
                                          std::complex<double>(0.0, 0.0));
    const std::vector<ExplicitTensorTerm> tterms = {
        {&qt.sd, 0, 2, 1, 1, 0, 1.0, &qt}, {&qt.ds, 2, 0, 1, 1, 0, 1.0, &qt}};
    const ExplicitTensorKernel tk =
        buildExplicitTensorKernel(2, b0, b2, qt, tterms);
    for (int ib = 0; ib < (int)nz.size(); ++ib)
      for (int ik = 0; ik < (int)nz.size(); ++ik) {
        const int chb = nz[(size_t)ib], chk = nz[(size_t)ik];
        const int cb = j1->channels[(size_t)chb].c;
        const int ck = j1->channels[(size_t)chk].c;
        const int mspb = j1->channels[(size_t)chb].twoMSp;
        const int mspk = j1->channels[(size_t)chk].twoMSp;
        const SpinIsospinSpace spB = spinIsospinSpace(2, 2, 0, mspb, 0);
        const SpinIsospinSpace spK = spinIsospinSpace(2, 2, 0, mspk, 0);
        const auto op = momentumExplicitQuadraticD3D1Primitive(
            2, b2, spB, cb, b2, spK, ck, qt, {{&qt.d3d1, 2, 1, 0, 1.0, &qt}});
        const std::complex<double> ub(j1->re[(size_t)chb], j1->im[(size_t)chb]);
        const std::complex<double> uk(j1->re[(size_t)chk], j1->im[(size_t)chk]);
        const std::complex<double> fac = std::conj(ub) * uk;
        for (int z = 0; z < n2 * n2; ++z)
          h2[(size_t)z] += (fac * op[(size_t)z]).real();
      }
    for (int ib = 0; ib < (int)nz.size(); ++ib) {
      const int ch = nz[(size_t)ib];
      const int c = j1->channels[(size_t)ch].c;
      const int msp = j1->channels[(size_t)ch].twoMSp;
      const SpinIsospinSpace spK = spinIsospinSpace(2, 2, 0, msp, 0);
      const std::vector<double> stored =
          explicitTensorPrimitive(tk, b0, sp0, b2, spK, c);
      // Convert the stored phased real L=2 component basis back to the
      // unphased real-harmonic basis (components 2 and 4 carry i).
      const std::complex<double> phase = l2ComponentPhase(c);
      const std::complex<double> ub(j1->re[(size_t)ch], j1->im[(size_t)ch]);
      const std::complex<double> fac = std::conj(phase) * ub;
      for (int i = 0; i < n0; ++i)
        for (int j = 0; j < n2; ++j)
          h02[(size_t)i * n2 + j] += fac * stored[(size_t)i * n2 + j];
    }
    // Direct coupled-channel radial operators in order [l=0 shapes, l=2].
    std::vector<PairOrbitalState> states;
    for (double w : w0)
      states.push_back({w, 0});
    for (double w : w2)
      states.push_back({w, 2});
    const PhysConst pc;
    const PairOrbitalOperators direct =
        pairOrbitalOperators(states, qt, 2, 2, 0, pc);
    const int n = n0 + n2;
    // The quadratic primitive carries a - sign relative to the radial
    // state on the L=2 block, so the cross L=0<->L=2 blocks have the
    // opposite sign to the radial basis while the L=2 diagonal is
    // unchanged (S H S with S=+1 on L=0 and S=-1 on L=2).
    std::vector<double> sign((size_t)n, 1.0);
    for (int i = n0; i < n; ++i)
      sign[(size_t)i] = -1.0;
    std::vector<double> potAss((size_t)n * n, 0.0);
    for (int i = 0; i < n0; ++i)
      for (int j = 0; j < n0; ++j)
        potAss[(size_t)i * n + j] = vs0[(size_t)i * n0 + j];
    for (int i = 0; i < n2; ++i)
      for (int j = 0; j < n2; ++j)
        potAss[(size_t)(n0 + i) * n + (n0 + j)] = h2[(size_t)i * n2 + j];
    for (int i = 0; i < n0; ++i)
      for (int j = 0; j < n2; ++j) {
        const double v = h02[(size_t)i * n2 + j].real();
        potAss[(size_t)i * n + (n0 + j)] = v;
        potAss[(size_t)(n0 + j) * n + i] = v;
      }
    double errPot = 0.0, scale = 0.0;
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j) {
        const double want = sign[(size_t)i] * sign[(size_t)j] *
                            direct.potential[(size_t)i * n + j];
        scale = std::max(scale, std::fabs(want));
        errPot = std::max(errPot, std::fabs(potAss[(size_t)i * n + j] - want));
      }
    // W1 test piece: 35% of the S-D tensor blocks only (no diagonal).
    NNTable w1 = qt;
    w1.s3s1.assign(nn, 0.0);
    w1.d3d1.assign(nn, 0.0);
    for (size_t z = 0; z < nn; ++z) {
      w1.sd[z] *= 0.35;
      w1.ds[z] *= 0.35;
    }
    const PairOrbitalOperators directW1 =
        pairOrbitalOperators(states, w1, 2, 2, 0, pc);
    const std::vector<ExplicitTensorTerm> w1terms = {
        {&w1.sd, 0, 2, 1, 1, 0, 1.0, &w1}, {&w1.ds, 2, 0, 1, 1, 0, 1.0, &w1}};
    const ExplicitTensorKernel tk1 =
        buildExplicitTensorKernel(2, b0, b2, w1, w1terms);
    std::vector<std::complex<double>> h02w((size_t)n0 * n2,
                                           std::complex<double>(0.0, 0.0));
    for (int ib = 0; ib < (int)nz.size(); ++ib) {
      const int ch = nz[(size_t)ib];
      const int c = j1->channels[(size_t)ch].c;
      const int msp = j1->channels[(size_t)ch].twoMSp;
      const SpinIsospinSpace spK = spinIsospinSpace(2, 2, 0, msp, 0);
      const std::vector<double> stored =
          explicitTensorPrimitive(tk1, b0, sp0, b2, spK, c);
      const std::complex<double> phase = l2ComponentPhase(c);
      const std::complex<double> ub(j1->re[(size_t)ch], j1->im[(size_t)ch]);
      const std::complex<double> fac = std::conj(phase) * ub;
      for (int i = 0; i < n0; ++i)
        for (int j = 0; j < n2; ++j)
          h02w[(size_t)i * n2 + j] += fac * stored[(size_t)i * n2 + j];
    }
    std::vector<double> w1Ass((size_t)n * n, 0.0);
    for (int i = 0; i < n0; ++i)
      for (int j = 0; j < n2; ++j) {
        const double v = h02w[(size_t)i * n2 + j].real();
        w1Ass[(size_t)i * n + (n0 + j)] = v;
        w1Ass[(size_t)(n0 + j) * n + i] = v;
      }
    double errW1 = 0.0;
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j) {
        const double want = sign[(size_t)i] * sign[(size_t)j] *
                            directW1.potential[(size_t)i * n + j];
        scale = std::max(scale, std::fabs(want));
        errW1 = std::max(errW1, std::fabs(w1Ass[(size_t)i * n + j] - want));
      }
    const double trap = 20.0;
    const double cTrap = trap * trap / (2.0 * pc.K());
    std::vector<double> h0Rad((size_t)n * n), h0Ass((size_t)n * n);
    for (size_t z = 0; z < h0Rad.size(); ++z) {
      const double base = direct.kinetic[z] + cTrap * direct.rho[z];
      h0Rad[z] = base + direct.potential[z];
      h0Ass[z] = base + potAss[z];
    }
    const double tol = 1e-10;
    const CanonicalResult canRad =
        canonicalize(direct.norm, {h0Rad, directW1.potential}, tol, 0.0);
    const CanonicalResult canAss =
        canonicalize(direct.norm, {h0Ass, w1Ass}, tol, 0.0);
    const int rank = canRad.map.rank;
    CHECK(rank == canAss.map.rank);
    const RetainedEigenSystem eigRad =
        retainedEigenSystem(canRad.operators[0], rank);
    const RetainedEigenSystem eigAss =
        retainedEigenSystem(canAss.operators[0], rank);
    double eigDiff = 0.0;
    for (int k = 0; k < rank; ++k)
      eigDiff = std::max(eigDiff, std::fabs(eigRad.values[(size_t)k] -
                                            eigAss.values[(size_t)k]));
    auto solvePT = [&](const CanonicalResult &can) {
      const RetainedEigenSystem eig =
          retainedEigenSystem(can.operators[0], rank);
      std::vector<double> src = matVec(can.operators[1], rank, eig.vectors[0]);
      std::vector<PerturbationSource> sources = {{"W1", src}};
      std::vector<double> resp((size_t)rank * (size_t)(rank - 1), 0.0);
      for (int k = 1; k < rank; ++k)
        for (int i = 0; i < rank; ++i)
          resp[(size_t)i * (rank - 1) + (size_t)(k - 1)] =
              eig.vectors[(size_t)k][(size_t)i];
      return perturbSecondOrder(can.operators[0], rank, eig.vectors[0], sources,
                                resp, rank - 1, std::nullopt);
    };
    const PerturbationResult ptRad = solvePT(canRad);
    const PerturbationResult ptAss = solvePT(canAss);
    const double ptDiff = std::max({std::fabs(ptRad.e0 - ptAss.e0),
                                    std::fabs(ptRad.e1 - ptAss.e1),
                                    std::fabs(ptRad.e2Iter - ptAss.e2Iter)});
    std::printf("  R61a A=2 coupled H0/PT: pot rel %.2e, W1 rel %.2e, "
                "eig %.2e, PT %.2e (E0 %.6g, E1 %.6g, E2 %.6g)\n",
                errPot / std::max(scale, 1e-30), errW1 / std::max(scale, 1e-30),
                eigDiff, ptDiff, ptAss.e0, ptAss.e1, ptAss.e2Iter);
    CHECK(errPot < 1e-10 * std::max(scale, 1e-30));
    CHECK(errW1 < 1e-10 * std::max(scale, 1e-30));
    CHECK(eigDiff < 1e-10 * std::max(1.0, std::fabs(eigRad.values[0])));
    CHECK(ptDiff < 1e-9 * std::max(1.0, std::fabs(ptAss.e0)));
  }

  // 5. First benchmark on the explicit A=3,4 sectors: trapped-kinetic H0
  //    (the R32 configuration) and the interacting spin-local H0.
  {
    const double trap = 20.0, tol = 1e-8;
    const EftRegulator reg{600.0, 2, 197.3269804};
    const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
    const NNTable ope =
        eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Tensor, 12);
    EftContactCoefficients cc;
    cc.c2sdMevFm5 = 0.5;
    const NNTable contact = eftContactTable(grid, cc, reg);
    const std::vector<ExplicitTensorTerm> terms = {
        {&ope.sd, 0, 2, 1, 1, 0, 1.0, &ope},
        {&ope.ds, 2, 0, 1, 1, 0, 1.0, &ope},
        {&ope.d3d1, 2, 2, 1, 1, 0, 1.0, &ope},
        {&contact.sd, 0, 2, 1, 1, 0, 1.0, &contact},
        {&contact.ds, 2, 0, 1, 1, 0, 1.0, &contact}};
    const std::vector<std::vector<double>> W3 = {{1.1, 0.4, 0.4, 0.9},
                                                 {0.7, -0.25, -0.25, 1.3}};
    const std::vector<std::vector<double>> W4 = {
        {0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8},
        {0.6, -0.15, 0.05, -0.15, 1.3, 0.1, 0.05, 0.1, 1.0}};
    const Basis tri0 = makeBasis(3, W3, {0, 0, 0, 0});
    const Basis tri2 = makeBasis(3, W3, {1.0, 0.0, 0.6, 0.8});
    const Basis alp0 = makeBasis(4, W4, {0, 0, 0, 0, 0, 0});
    const Basis alp2 = makeBasis(4, W4, {1, 0, 0, 0, 1, 0});
    // Trapped-kinetic H0: zero-strength spin-local force with range 1 fm
    // (the physics-exit configuration with widths as physical fm^-2).
    const Interaction freeForce{"spin-local", 1.0, 0.0, 0.0, {}, std::nullopt};

    const TensorBenchmark tri =
        buildTensorBenchmark(3, tri0, tri2, ope, terms, trap, tol, freeForce);
    const BenchmarkCheck triCheck =
        checkTensorBenchmark("triton/trap-only", tri, -17.611780);
    const TensorBenchmark alp =
        buildTensorBenchmark(4, alp0, alp2, ope, terms, trap, tol, freeForce);
    const BenchmarkCheck alpCheck =
        checkTensorBenchmark("alpha/trap-only", alp, -31.907528);
    CHECK(triCheck.spectral < 0.0 && alpCheck.spectral < 0.0);

    // Forbidden rank-2 channels (triton S'=1/2, alpha S'=0) have an exactly
    // vanishing source in the retained space.
    {
      const ExplicitTensorKernel kernel =
          buildExplicitTensorKernel(3, tri0, tri2, ope, terms);
      const SpinIsospinSpace braSpace = spinIsospinSpace(3, 1, 1);
      const SpinIsospinSpace ketSpace = spinIsospinSpace(3, 1, 1, 1, 1);
      const ExplicitSectorStates forb = explicitSectorStates(
          3, tri2, freeForce, 1, 1, trap, tol, PhysConst{}, 2);
      const PrimitiveApply apply =
          explicitTensorApply(kernel, tri0, braSpace, tri2, ketSpace, 0);
      const BlockMatrix block =
          blockMatrix(tri.sectors[0].map, forb.map, apply);
      const std::vector<double> &refZ = tri.sectors[0].vectors[0];
      std::vector<double> forbSrc((size_t)block.cols, 0.0);
      for (int n = 0; n < block.cols; ++n) {
        double acc = 0.0;
        for (int a = 0; a < block.rows; ++a)
          acc += block.at(a, n) * refZ[(size_t)a];
        forbSrc[(size_t)n] = acc;
      }
      CHECK(maxAbs(forbSrc) < 1e-12);
      // Feed the actual forbidden source into the engine in the two-block
      // space of the reference and the forbidden L=2 S'=1/2 sector.
      RetainedBlock refBlock;
      refBlock.label = "L=0";
      refBlock.map = tri.sectors[0].map;
      refBlock.h0 = tri.sectors[0].h0;
      RetainedBlock forbBlock;
      forbBlock.label = "L=2,S'=1/2 forbidden";
      forbBlock.map = forb.map;
      forbBlock.h0 = forb.h0;
      const RetainedSpace fspace = directSumRetained({refBlock, forbBlock});
      const PerturbationResult rz = perturbSecondOrder(
          fspace.h0, fspace.dim, fspace.embed(0, refZ),
          {{"W_T forbidden S'=1/2", fspace.embed(1, forbSrc)}}, {}, 0,
          std::nullopt);
      CHECK(rz.symmetryZero && !rz.insufficientBasis);
      CHECK(rz.sourceNorm2 < 1e-20);
      CHECK(rz.e2Iter == 0.0);
    }
    {
      const ExplicitTensorKernel kernel =
          buildExplicitTensorKernel(4, alp0, alp2, ope, terms);
      const SpinIsospinSpace braSpace = spinIsospinSpace(4, 0, 0);
      const SpinIsospinSpace ketSpace = spinIsospinSpace(4, 0, 0, 0, 0);
      const ExplicitSectorStates forb = explicitSectorStates(
          4, alp2, freeForce, 0, 0, trap, tol, PhysConst{}, 2);
      const PrimitiveApply apply =
          explicitTensorApply(kernel, alp0, braSpace, alp2, ketSpace, 0);
      const BlockMatrix block =
          blockMatrix(alp.sectors[0].map, forb.map, apply);
      const std::vector<double> &refZ = alp.sectors[0].vectors[0];
      double worst = 0.0;
      for (int n = 0; n < block.cols; ++n) {
        double acc = 0.0;
        for (int a = 0; a < block.rows; ++a)
          acc += block.at(a, n) * refZ[(size_t)a];
        worst = std::max(worst, std::fabs(acc));
      }
      CHECK(worst < 1e-12);
    }
    std::printf("  forbidden rank-2 channels: source norms < 1e-12\n");

    // Interacting H0 in every sector: the spin-local H0 force with the
    // trapped H0 of solveExplicitSpinSector (all active H0 interactions in
    // the L=0 reference and L=2 response channels).
    const Interaction spinLocal = defaultInteraction("spin-local");
    const TensorBenchmark triI =
        buildTensorBenchmark(3, tri0, tri2, ope, terms, trap, tol, spinLocal);
    const BenchmarkCheck triICheck =
        checkTensorBenchmark("triton/spin-local", triI, -18.056981);
    const TensorBenchmark alpI =
        buildTensorBenchmark(4, alp0, alp2, ope, terms, trap, tol, spinLocal);
    const BenchmarkCheck alpICheck =
        checkTensorBenchmark("alpha/spin-local", alpI, -42.352588);
    CHECK(triICheck.full.e2Iter < 0.0 && alpICheck.full.e2Iter < 0.0);
    CHECK(triICheck.full.e0 != triCheck.full.e0);
    CHECK(alpICheck.full.e0 != alpCheck.full.e0);
    std::printf("  interacting H0: triton E2 %.6f MeV, alpha E2 %.6f MeV\n",
                triICheck.full.e2Iter, alpICheck.full.e2Iter);
  }
  // 6. P6b: source providers, cache, instrumentation, pi/SD split, E1 path
  //    and conjugate-gradient diagnostics.
  {
    const double trap = 20.0, tol = 1e-8;
    const PhysConst pc;
    const EftRegulator reg{600.0, 2, 197.3269804};
    const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
    const NNTable ope =
        eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Tensor, 12);
    const NNTable opeCentral =
        eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Central, 12);
    EftContactCoefficients cc;
    cc.c2sdMevFm5 = 0.5;
    const NNTable contact = eftContactTable(grid, cc, reg);
    const Interaction spinLocal = defaultInteraction("spin-local");
    const std::vector<std::vector<double>> W3 = {{1.1, 0.4, 0.4, 0.9},
                                                 {0.7, -0.25, -0.25, 1.3}};
    const Basis tri0 = makeBasis(3, W3, {0, 0, 0, 0});
    const Basis tri2 = makeBasis(3, W3, {1.0, 0.0, 0.6, 0.8});
    const int twoS = 1, twoT = 1;
    // Explicit-sector matrices use X/R widths B; the momentum-space pair
    // operators take physical widths B/R^2. Normalized-primitive overlaps
    // are scale invariant, so both bases give the same retained map.
    const double R = spinLocal.rangeFm;
    std::vector<std::vector<double>> W3phys = W3;
    for (auto &w : W3phys)
      for (double &v : w)
        v /= (R * R);
    const Basis tri0Phys = makeBasis(3, W3phys, {0, 0, 0, 0});
    const Basis tri2Phys = makeBasis(3, W3phys, {1.0, 0.0, 0.6, 0.8});
    const ExplicitSectorMatrices mXR =
        buildExplicitSectorMatrices(3, tri0, twoS, twoT, 0);
    const ExplicitSectorMatrices mPhys =
        buildExplicitSectorMatrices(3, tri0Phys, twoS, twoT, 0);
    double ovDiff = 0.0;
    for (size_t k = 0; k < mXR.overlap.size(); ++k)
      ovDiff = std::max(ovDiff, std::fabs(mXR.overlap[k] - mPhys.overlap[k]));
    CHECK(ovDiff < 1e-12);

    const ExplicitSectorStates refStates =
        explicitSectorStates(3, tri0, spinLocal, twoS, twoT, trap, tol, pc, 0);
    const ExplicitSectorStates ketStates =
        explicitSectorStates(3, tri2, spinLocal, 3, twoT, trap, tol, pc, 2);
    const std::uint64_t hTri0 = basisFingerprint(tri0Phys);
    const std::uint64_t hTri2 = basisFingerprint(tri2Phys);
    std::vector<RetainedBlock> blocks;
    RetainedBlock refBlock;
    refBlock.label = "L=0";
    refBlock.map = refStates.map;
    refBlock.map.basisHash = hTri0;
    refBlock.h0 = refStates.h0;
    blocks.push_back(refBlock);
    const SpinIsospinSpace braSpace = spinIsospinSpace(3, twoS, twoT);
    const ExplicitTensorKernel kOpe =
        buildExplicitTensorKernel(3, tri0Phys, tri2Phys, ope,
                                  {{&ope.sd, 0, 2, 1, 1, 0, 1.0, &ope},
                                   {&ope.ds, 2, 0, 1, 1, 0, 1.0, &ope},
                                   {&ope.d3d1, 2, 2, 1, 1, 0, 1.0, &ope}});
    const ExplicitTensorKernel kSd = buildExplicitTensorKernel(
        3, tri0Phys, tri2Phys, contact,
        {{&contact.sd, 0, 2, 1, 1, 0, 1.0, &contact},
         {&contact.ds, 2, 0, 1, 1, 0, 1.0, &contact}});
    std::vector<SourceTerm> terms;
    const PrimitiveApply centralOp =
        explicitPairApply(3, tri0Phys, braSpace, opeCentral,
                          {{&opeCentral.s1s0, 0, 0, 1, 1.0, &opeCentral},
                           {&opeCentral.s3s1, 0, 1, 0, 1.0, &opeCentral}});
    terms.push_back(
        {"central", 0, 0, centralOp, "central|opeCentral|1", hTri0, hTri0});
    const int rowsL0 = braSpace.dim * tri0.shapes;
    int channelCount = 0;
    for (int twoMSp = -3; twoMSp <= 3; twoMSp += 2) {
      const SpinIsospinSpace ketSpace =
          spinIsospinSpace(3, 3, twoT, twoMSp, twoT);
      const int colsL2 = ketSpace.dim * tri2.shapes;
      for (int c = 0; c < 5; ++c) {
        RetainedBlock blk;
        blk.label = "L=2,S'=3/2,M'=" + std::to_string(twoMSp) +
                    "/2,c=" + std::to_string(c);
        blk.map = ketStates.map;
        blk.map.basisHash = hTri2;
        blk.h0 = ketStates.h0;
        blocks.push_back(blk);
        const int b = (int)blocks.size() - 1;
        const PrimitiveApply aOpe = explicitTensorApply(
            kOpe, tri0Phys, braSpace, tri2Phys, ketSpace, c);
        const PrimitiveApply aSd =
            explicitTensorApply(kSd, tri0Phys, braSpace, tri2Phys, ketSpace, c);
        terms.push_back({"tensor_ope", b, 0,
                         transposedPrimitiveApply(aOpe, rowsL0, colsL2),
                         "tensor_ope|ope|1", hTri2, hTri0});
        terms.push_back({"tensor_sd", b, 0,
                         transposedPrimitiveApply(aSd, rowsL0, colsL2),
                         "tensor_sd|contact|1", hTri2, hTri0});
        ++channelCount;
      }
    }
    const RetainedSpace space = directSumRetained(blocks);
    const int dim = space.dim;
    const std::vector<double> refVec = space.embed(0, refStates.vectors[0]);

    // Providers: one call per (term, nonzero ket slice); names aggregate.
    SourceCache cache;
    const std::string key = "triton|spinlocal|ope600|central+tensor";
    const SourceSet s1 = buildSources(space, refVec, terms, key, &cache);
    CHECK((int)s1.sources.size() == 3);
    CHECK(s1.sources[0].name == "central");
    CHECK(s1.sources[1].name == "tensor_ope");
    CHECK(s1.sources[2].name == "tensor_sd");
    CHECK(s1.evaluations == 1 + 2 * channelCount);
    CHECK(s1.cacheHits == 0 && cache.size() == 3);
    const SourceSet s1hit = buildSources(space, refVec, terms, key, &cache);
    CHECK(s1hit.evaluations == 0 && s1hit.cacheHits == 3);
    const SourceSet s1miss = buildSources(
        space, refVec, terms, "triton|spinlocal|ope600|q16", &cache);
    CHECK(s1miss.evaluations == 1 + 2 * channelCount && s1miss.cacheHits == 0);
    bool threw = false;
    try {
      (void)buildSources(space, space.embed(0, refStates.vectors[1]), terms,
                         key, &cache);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    // A changed operator gets a new cache entry (operatorId is part of the
    // key); a cache without operatorId is rejected.
    const PrimitiveApply centralOp2 =
        explicitPairApply(3, tri0Phys, braSpace, opeCentral,
                          {{&opeCentral.s1s0, 0, 0, 1, 2.0, &opeCentral},
                           {&opeCentral.s3s1, 0, 1, 0, 2.0, &opeCentral}});
    std::vector<SourceTerm> terms2 = terms;
    terms2[0] = {"central", 0,    0, centralOp2, "central|opeCentral|2",
                 hTri0,     hTri0};
    const SourceSet s1new = buildSources(space, refVec, terms2, key, &cache);
    CHECK(s1new.evaluations == 1 && s1new.cacheHits == 2);
    CHECK_CLOSE(dotv(refVec, s1new.sources[0].values),
                2.0 * dotv(refVec, s1.sources[0].values), 1e-10);
    threw = false;
    try {
      (void)buildSources(space, refVec,
                         {{"nocache", 0, 0, centralOp, "", hTri0, hTri0}}, key,
                         &cache);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    // Source term basis hashes must match the block maps.
    threw = false;
    try {
      (void)buildSources(
          space, refVec,
          {{"badbasis", 0, 0, centralOp, "x", hTri0 ^ 1ULL, hTri0}}, key,
          &cache);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      (void)buildSources(space, refVec,
                         {{"nohash", 0, 0, centralOp, "x", 0, 0}}, key, &cache);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    // The transposed tensor provider equals the P6a blockMatrix transpose
    // source on a nonzero channel (M'=-1/2, c=1, block 7 of the space).
    {
      const SpinIsospinSpace ketSpace = spinIsospinSpace(3, 3, twoT, -1, twoT);
      const PrimitiveApply aOpe =
          explicitTensorApply(kOpe, tri0Phys, braSpace, tri2Phys, ketSpace, 1);
      const BlockMatrix block = blockMatrix(refBlock.map, ketStates.map, aOpe);
      double diff = 0.0, maxSource = 0.0;
      for (int n = 0; n < block.cols; ++n) {
        double acc = 0.0;
        for (int a = 0; a < block.rows; ++a)
          acc += block.at(a, n) * refStates.vectors[0][(size_t)a];
        const double got = s1.sources[1].values[(size_t)(space.offsets[7] + n)];
        diff = std::max(diff, std::fabs(acc - got));
        maxSource = std::max(maxSource, std::fabs(acc));
      }
      CHECK(maxSource > 1e-6);
      CHECK(diff < 1e-12);
    }

    // Solve in the full retained orthogonal complement (L=0 excited states
    // and all L=2 channels).
    const RetainedEigenSystem eig = retainedEigenSystem(space.h0, dim);
    double refOv = 0.0;
    for (int i = 0; i < dim; ++i)
      refOv += eig.vectors[0][(size_t)i] * refVec[(size_t)i];
    CHECK(std::fabs(std::fabs(refOv) - 1.0) < 1e-10);
    std::vector<double> resp((size_t)dim * (dim - 1), 0.0);
    for (int k = 1; k < dim; ++k)
      for (int i = 0; i < dim; ++i)
        resp[(size_t)i * (dim - 1) + (size_t)(k - 1)] =
            eig.vectors[(size_t)k][(size_t)i];
    const PerturbationOptions opts;
    const PerturbationResult dense = perturbSecondOrder(
        space.h0, dim, refVec, s1.sources, resp, dim - 1, std::nullopt, opts);
    std::printf("  E1 path (triton, spin-local H0): E0 %.6f MeV, E1 %.6f MeV, "
                "E2 %.6f MeV\n",
                dense.e0, dense.e1, dense.e2Iter);
    CHECK(dense.stationary && dense.referenceResidual < 1e-8);
    CHECK(std::fabs(dense.e1) > 1e-3);
    CHECK_CLOSE(dense.e0, 60.677795, 1e-5);
    CHECK_CLOSE(dense.e1, 3.900978, 1e-5);
    CHECK_CLOSE(dense.e2Iter, -0.321656, 1e-5);
    CHECK_CLOSE(dense.e1Split[0], dense.e1, 1e-12);
    CHECK(std::fabs(dense.e1Split[1]) < 1e-12);
    CHECK(std::fabs(dense.e1Split[2]) < 1e-12);
    CHECK_CLOSE(dense.e1, dotv(refVec, s1.sources[0].values), 1e-12);
    CHECK(dense.solveResidual < 1e-10);
    // Spectral sum equals the projected solve; central-tensor cross terms
    // vanish by L selection.
    std::vector<double> combined((size_t)dim, 0.0);
    for (const PerturbationSource &src : s1.sources)
      for (int i = 0; i < dim; ++i)
        combined[(size_t)i] += src.values[(size_t)i];
    double spectral = 0.0;
    for (int k = 1; k < dim; ++k) {
      const double amp = dotv(eig.vectors[(size_t)k], combined);
      spectral += amp * amp / (dense.e0 - eig.values[(size_t)k]);
    }
    CHECK_CLOSE(dense.e2Iter, spectral,
                1e-8 * std::max(1.0, std::fabs(spectral)));
    const int nsrc = (int)s1.sources.size();
    double splitMax = 0.0;
    for (double v : dense.sourceSplit)
      splitMax = std::max(splitMax, std::fabs(v));
    CHECK(splitMax > 0.0);
    for (int k = 1; k < nsrc; ++k) {
      CHECK(std::fabs(dense.sourceSplit[(size_t)0 * nsrc + k]) <
            1e-10 * splitMax);
      CHECK(std::fabs(dense.sourceSplit[(size_t)k * nsrc + 0]) <
            1e-10 * splitMax);
    }
    for (int a = 0; a < nsrc; ++a)
      for (int b = 0; b < nsrc; ++b)
        CHECK_CLOSE(dense.sourceSplit[(size_t)a * nsrc + b],
                    dense.sourceSplit[(size_t)b * nsrc + a], 1e-9 * splitMax);
    // Grouped split: central (L=0) and tensor (L=2); off-diagonal zero.
    const GroupedSplit grouped =
        aggregateSourceSplit(dense, {"central", "tensor", "tensor"});
    CHECK(grouped.groups.size() == 2);
    CHECK_CLOSE(grouped.total, dense.e2Iter,
                1e-9 * std::max(1.0, std::fabs(dense.e2Iter)));
    CHECK(std::fabs(grouped.values[1]) < 1e-10 * splitMax);
    CHECK(std::fabs(grouped.values[2]) < 1e-10 * splitMax);
    const double tOpe = dense.sourceSplit[(size_t)1 * nsrc + 1];
    const double tSd = dense.sourceSplit[(size_t)2 * nsrc + 2];
    const double tCross = dense.sourceSplit[(size_t)1 * nsrc + 2];
    CHECK_CLOSE(grouped.values[3], tOpe + tSd + 2.0 * tCross, 1e-10);
    CHECK_CLOSE(grouped.values[0], -0.012454, 1e-5);
    CHECK_CLOSE(tOpe, -0.320989, 1e-5);
    CHECK_CLOSE(tSd, -0.000112, 1e-6);
    CHECK_CLOSE(2.0 * tCross, 0.011900, 1e-5);
    // Width convention discriminator: the same central OPE operator built
    // with the X/R widths instead of physical B/R^2 gives a different E1.
    {
      const PrimitiveApply centralWrong =
          explicitPairApply(3, tri0, braSpace, opeCentral,
                            {{&opeCentral.s1s0, 0, 0, 1, 1.0, &opeCentral},
                             {&opeCentral.s3s1, 0, 1, 0, 1.0, &opeCentral}});
      const SourceSet swrong = buildSources(
          space, refVec,
          {{"central", 0, 0, centralWrong, "central|wrong", hTri0, hTri0}});
      const double e1wrong = dotv(refVec, swrong.sources[0].values);
      CHECK(std::fabs(e1wrong - dense.e1) > 1.0);
    }
    // Width convention discriminator for the tensor operator: building the
    // tensor kernels with the dimensionless X/R widths instead of physical
    // B/R^2 changes the tensor E2 substantially.
    {
      const ExplicitTensorKernel kWrongOpe =
          buildExplicitTensorKernel(3, tri0, tri2, ope,
                                    {{&ope.sd, 0, 2, 1, 1, 0, 1.0, &ope},
                                     {&ope.ds, 2, 0, 1, 1, 0, 1.0, &ope},
                                     {&ope.d3d1, 2, 2, 1, 1, 0, 1.0, &ope}});
      const ExplicitTensorKernel kWrongSd = buildExplicitTensorKernel(
          3, tri0, tri2, contact,
          {{&contact.sd, 0, 2, 1, 1, 0, 1.0, &contact},
           {&contact.ds, 2, 0, 1, 1, 0, 1.0, &contact}});
      std::vector<SourceTerm> wrongTerms;
      const PrimitiveApply centralWrong =
          explicitPairApply(3, tri0, braSpace, opeCentral,
                            {{&opeCentral.s1s0, 0, 0, 1, 1.0, &opeCentral},
                             {&opeCentral.s3s1, 0, 1, 0, 1.0, &opeCentral}});
      wrongTerms.push_back(
          {"central", 0, 0, centralWrong, "central|wrong", hTri0, hTri0});
      for (int twoMSp = -3; twoMSp <= 3; twoMSp += 2) {
        const SpinIsospinSpace ketSpace =
            spinIsospinSpace(3, 3, twoT, twoMSp, twoT);
        const int colsL2 = ketSpace.dim * tri2.shapes;
        for (int c = 0; c < 5; ++c) {
          const int b = 1 + ((twoMSp + 3) / 2) * 5 + c;
          const PrimitiveApply aOpe =
              explicitTensorApply(kWrongOpe, tri0, braSpace, tri2, ketSpace, c);
          const PrimitiveApply aSd =
              explicitTensorApply(kWrongSd, tri0, braSpace, tri2, ketSpace, c);
          wrongTerms.push_back({"tensor_ope", b, 0,
                                transposedPrimitiveApply(aOpe, rowsL0, colsL2),
                                "tensor_ope|wrong", hTri2, hTri0});
          wrongTerms.push_back({"tensor_sd", b, 0,
                                transposedPrimitiveApply(aSd, rowsL0, colsL2),
                                "tensor_sd|wrong", hTri2, hTri0});
        }
      }
      const SourceSet swrongTensor =
          buildSources(space, refVec, wrongTerms, "triton|wrong-width");
      const PerturbationResult ptWrong =
          perturbSecondOrder(space.h0, dim, refVec, swrongTensor.sources, resp,
                             dim - 1, std::nullopt, opts);
      CHECK(std::fabs(ptWrong.e2Iter - dense.e2Iter) > 0.1);
      std::printf("    tensor width discriminator: wrong-width E2 %.6f vs "
                  "physical %.6f MeV\n",
                  ptWrong.e2Iter, dense.e2Iter);
    }
    // Separate solves equal the split: tensor-only and single combined
    // source.
    const PerturbationResult tensorOnly = perturbSecondOrder(
        space.h0, dim, refVec, {s1.sources[1], s1.sources[2]}, resp, dim - 1,
        std::nullopt, opts);
    CHECK_CLOSE(tensorOnly.e2Iter, grouped.values[3],
                1e-9 * std::max(1.0, std::fabs(grouped.values[3])));
    CHECK(std::fabs(tensorOnly.e1) < 1e-12);
    const PerturbationResult combinedRes =
        perturbSecondOrder(space.h0, dim, refVec, {{"combined", combined}},
                           resp, dim - 1, std::nullopt, opts);
    CHECK_CLOSE(combinedRes.e2Iter, dense.e2Iter,
                1e-9 * std::max(1.0, std::fabs(dense.e2Iter)));
    CHECK_CLOSE(combinedRes.e1, dense.e1, 1e-12);
    std::printf("    split: central %.6f, tensor_ope %.6f, tensor_sd %.6f, "
                "cross %.6f MeV\n",
                grouped.values[0], tOpe, tSd, 2.0 * tCross);

    // Conjugate gradients reproduce the dense solve; loose tolerance obeys
    // the eta/gap bound; provider counts stay fixed across CG settings.
    PerturbationOptions cgOpts;
    cgOpts.solver = PerturbationSolver::ConjugateGradient;
    const PerturbationResult cg = perturbSecondOrder(
        space, refVec, s1.sources, resp, dim - 1, std::nullopt, cgOpts);
    CHECK(cg.iterations > 0 && cg.iterations <= 4 * (dim - 1) + 32);
    CHECK(cg.solveResidual <= 1e-10);
    CHECK_CLOSE(cg.e2Iter, dense.e2Iter,
                1e-8 * std::max(1.0, std::fabs(dense.e2Iter)));
    CHECK(cg.minGap > 0.0);
    CHECK(cg.minGap >= dense.minGap * (1.0 - 1e-6) - 1e-9);
    CHECK(cg.certifiedGap > 0.0);
    CHECK(cg.certifiedGap <= dense.minGap * (1.0 + 1e-6) + 1e-9);
    PerturbationOptions loose = cgOpts;
    loose.cgTolerance = 1e-6;
    const PerturbationResult cgl = perturbSecondOrder(
        space, refVec, s1.sources, resp, dim - 1, std::nullopt, loose);
    CHECK(cgl.iterations <= cg.iterations);
    CHECK(cgl.certifiedGap > 0.0);
    const double etaBound =
        dense.capturedNorm2 * cgl.solveResidual / cgl.certifiedGap;
    CHECK(std::fabs(cgl.e2Iter - dense.e2Iter) <=
          etaBound * (1.0 + 1e-6) + 1e-12);
    std::printf("    CG: %d iterations (dense gap %.6f, Ritz %.6f, certified "
                "%.6f MeV), loose %d iterations, |dE2| %.2e <= bound %.2e\n",
                cg.iterations, dense.minGap, cg.minGap, cg.certifiedGap,
                cgl.iterations, std::fabs(cgl.e2Iter - dense.e2Iter), etaBound);
    // Provider count fixed as the linear iteration count changes: sources
    // are built once (and cached), the CG solves add no provider calls.
    const SourceSet again = buildSources(space, refVec, terms, key, &cache);
    CHECK(again.evaluations == 0 && again.cacheHits == 3);

    // Direct W2 expectation via the same provider and W1 on psi1.
    {
      const SourceSet w2set = buildSources(
          space, refVec,
          {{"W2", 0, 0, centralOp, "central|opeCentral|1", hTri0, hTri0}},
          "triton|w2-central");
      const double e2d = dotv(refVec, w2set.sources[0].values);
      CHECK(std::fabs(e2d - dense.e1) < 1e-12); // same central operator
      CHECK_CLOSE(0.5 * e2d, 1.950489, 1e-5);
      const PerturbationResult withW2 = perturbSecondOrder(
          space.h0, dim, refVec, s1.sources, resp, dim - 1, 0.5 * e2d, opts);
      CHECK(withW2.hasW2);
      CHECK_CLOSE(withW2.e2Direct, 0.5 * e2d, 1e-14);
      CHECK_CLOSE(withW2.e2, dense.e2Iter + 0.5 * e2d, 1e-12);
      CHECK_CLOSE(withW2.cumulative, withW2.e0 + withW2.e1 + withW2.e2, 1e-12);
      const SourceSet onPsi =
          buildSources(space, dense.psi1, terms, "triton|psi1");
      CHECK(onPsi.evaluations == 1 + 2 * channelCount);
      // <0|W1|psi1> = e2Iter from the combined source W1|0>.
      CHECK_CLOSE(dotv(combined, dense.psi1), dense.e2Iter,
                  1e-9 * std::max(1.0, std::fabs(dense.e2Iter)));
      // Central source on the corrected state equals a direct applyBlock.
      std::vector<double> psiSlice((size_t)refStates.rank, 0.0);
      for (int i = 0; i < refStates.rank; ++i)
        psiSlice[(size_t)i] = dense.psi1[(size_t)i];
      const std::vector<double> direct =
          applyBlock(refStates.map, refStates.map, centralOp, psiSlice);
      double diff = 0.0;
      for (int r = 0; r < refStates.rank; ++r)
        diff = std::max(diff, std::fabs(direct[(size_t)r] -
                                        onPsi.sources[0].values[(size_t)r]));
      CHECK(diff < 1e-12);
      double w0 = 0.0;
      CHECK(trackedBlock(space, refVec, &w0) == 0);
      CHECK_CLOSE(w0, 1.0, 1e-12);
      std::printf("    W2 direct %.6f MeV, W1 on psi1: %lld provider calls\n",
                  0.5 * e2d, (long long)onPsi.evaluations);
    }

    // Larger response space (4 shapes): dense vs CG timing print.
    {
      const std::vector<std::vector<double>> W4 = {
          {0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8},
          {0.6, -0.15, 0.05, -0.15, 1.3, 0.1, 0.05, 0.1, 1.0},
          {1.5, 0.1, 0.1, 0.1, 0.7, -0.05, 0.1, -0.05, 0.9},
          {0.5, 0.2, 0.2, 0.2, 1.6, 0.05, 0.2, 0.05, 0.7}};
      const Basis b4 = makeBasis(4, W4, std::vector<double>(12, 0.0));
      const Basis k4 =
          makeBasis(4, W4, {1, 0, 0, 0, 1, 0, 0.6, 0.8, 0, 0.3, 0, 0.95});
      const double R4 = spinLocal.rangeFm * spinLocal.rangeFm;
      Basis b4Phys = b4, k4Phys = k4;
      for (double &v : b4Phys.widths)
        v /= R4;
      for (double &v : k4Phys.widths)
        v /= R4;
      const ExplicitSectorStates rb4 =
          explicitSectorStates(4, b4, spinLocal, 0, 0, trap, tol, pc, 0);
      const ExplicitSectorStates kb4 =
          explicitSectorStates(4, k4, spinLocal, 4, 0, trap, tol, pc, 2);
      const SpinIsospinSpace bra4 = spinIsospinSpace(4, 0, 0);
      const ExplicitTensorKernel kern4 =
          buildExplicitTensorKernel(4, b4Phys, k4Phys, ope,
                                    {{&ope.sd, 0, 2, 1, 1, 0, 1.0, &ope},
                                     {&ope.ds, 2, 0, 1, 1, 0, 1.0, &ope},
                                     {&ope.d3d1, 2, 2, 1, 1, 0, 1.0, &ope}});
      std::vector<RetainedBlock> b4blocks;
      const std::uint64_t hB4 = basisFingerprint(b4Phys);
      const std::uint64_t hK4 = basisFingerprint(k4Phys);
      RetainedBlock r4;
      r4.label = "L=0";
      r4.map = rb4.map;
      r4.map.basisHash = hB4;
      r4.h0 = rb4.h0;
      b4blocks.push_back(r4);
      std::vector<SourceTerm> t4;
      const int rows4 = bra4.dim * b4.shapes;
      for (int twoMSp = -4; twoMSp <= 4; twoMSp += 2) {
        const SpinIsospinSpace ks = spinIsospinSpace(4, 4, 0, twoMSp, 0);
        const int cols4 = ks.dim * k4.shapes;
        for (int c = 0; c < 5; ++c) {
          RetainedBlock blk;
          blk.label = "L=2";
          blk.map = kb4.map;
          blk.map.basisHash = hK4;
          blk.h0 = kb4.h0;
          b4blocks.push_back(blk);
          const PrimitiveApply ap =
              explicitTensorApply(kern4, b4Phys, bra4, k4Phys, ks, c);
          t4.push_back({"tensor", (int)b4blocks.size() - 1, 0,
                        transposedPrimitiveApply(ap, rows4, cols4),
                        "tensor|ope|1", hK4, hB4});
        }
      }
      const RetainedSpace sp4 = directSumRetained(b4blocks);
      const std::vector<double> ref4 = sp4.embed(0, rb4.vectors[0]);
      const SourceSet s4 = buildSources(sp4, ref4, t4, "alpha4");
      const RetainedEigenSystem e4 = retainedEigenSystem(sp4.h0, sp4.dim);
      std::vector<double> resp4((size_t)sp4.dim * (sp4.dim - 1), 0.0);
      for (int k = 1; k < sp4.dim; ++k)
        for (int i = 0; i < sp4.dim; ++i)
          resp4[(size_t)i * (sp4.dim - 1) + (size_t)(k - 1)] =
              e4.vectors[(size_t)k][(size_t)i];
      const auto t0 = std::chrono::steady_clock::now();
      const PerturbationResult d4 =
          perturbSecondOrder(sp4.h0, sp4.dim, ref4, s4.sources, resp4,
                             sp4.dim - 1, std::nullopt, opts);
      const auto t1 = std::chrono::steady_clock::now();
      const PerturbationResult c4 =
          perturbSecondOrder(sp4.h0, sp4.dim, ref4, s4.sources, resp4,
                             sp4.dim - 1, std::nullopt, cgOpts);
      const auto t2 = std::chrono::steady_clock::now();
      const double denseMs =
          std::chrono::duration<double, std::milli>(t1 - t0).count();
      const double cgMs =
          std::chrono::duration<double, std::milli>(t2 - t1).count();
      CHECK(c4.solveResidual <= 1e-10);
      CHECK_CLOSE(c4.e2Iter, d4.e2Iter,
                  1e-8 * std::max(1.0, std::fabs(d4.e2Iter)));
      CHECK_CLOSE(d4.e2Iter, -0.840815, 2e-5);
      std::printf("    A=4 4-shape response (dim %d, response %d): dense "
                  "%.1f ms, CG %.1f ms (%d iterations), E2 %.6f MeV\n",
                  sp4.dim, sp4.dim - 1, denseMs, cgMs, c4.iterations,
                  d4.e2Iter);
    }
  }
#endif
  return gausscode_test::finish("TestPerturbation");
}
