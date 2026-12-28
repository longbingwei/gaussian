// Extended cluster table kernels: NNTable momentum-space pair-wave
// contractions in the A=5,6 explicit internal cluster basis (O30).
#include "gausscode/extended/TableKernels.h"

#include <algorithm>
#include <cmath>
#include <exception>
#include <mutex>
#include <stdexcept>
#include <vector>

#include "gausscode/Cluster.h"
#include "gausscode/ClusterSpin.h"
#include "gausscode/ExplicitTensor.h"
#include "gausscode/Geometry.h"
#include "gausscode/Momentum.h"
#include "gausscode/Solver.h"
#include "gausscode/Symmetry.h"

namespace gausscode {

namespace {

// Match the core cluster/table assembly serial/parallel shape threshold.
constexpr int kParallelMinShapes = 16;

} // namespace

std::vector<ExplicitTensorTerm> clusterNNTableTerms(const NNTable &table) {
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument("clusterNNTableTerms: inconsistent table grid");
  std::vector<ExplicitTensorTerm> terms;
  auto add = [&](const std::vector<double> *block, int lp, int l, int s, int j,
                 int t) {
    if (!block || block->empty())
      return;
    if ((int)block->size() != np * np)
      throw std::invalid_argument("clusterNNTableTerms: block grid mismatch");
    bool nz = false;
    for (double v : *block)
      if (v != 0.0) {
        nz = true;
        break;
      }
    if (nz)
      terms.push_back({block, lp, l, s, j, t, 1.0, &table});
  };
  add(&table.s1s0, 0, 0, 0, 0, 1);
  add(&table.s3s1, 0, 0, 1, 1, 0);
  add(&table.p30, 1, 1, 1, 0, 1);
  add(&table.sd, 0, 2, 1, 1, 0);
  add(&table.ds, 2, 0, 1, 1, 0);
  add(&table.d3d1, 2, 2, 1, 1, 0);
  for (const PWBlock &b : table.pw)
    add(&b.values, b.lp, b.l, b.s, b.j, b.t);
  for (size_t l = 0; l < table.scalar.size() && l <= 6; ++l) {
    const std::vector<double> &block = table.scalar[l];
    const int L = (int)l;
    add(&block, L, L, 0, L, (L + 1) % 2);
    for (int j = std::abs(L - 1); j <= L + 1; ++j)
      add(&block, L, L, 1, j, L % 2);
  }
  return terms;
}

std::vector<double> buildClusterPairWavePotential(int particles,
                                                  const Basis &basis,
                                                  const NNTable &table) {
  const int A = particles, d = A - 1, n = basis.shapes;
  if (A != 5 && A != 6)
    throw std::invalid_argument("buildClusterPairWavePotential supports A=5,6");
  if (basis.particles != A || basis.dim != d || n < 1 ||
      (int)basis.widths.size() != n * d * d)
    throw std::invalid_argument(
        "buildClusterPairWavePotential: basis dimensions do not match");
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument(
        "buildClusterPairWavePotential: inconsistent table grid");
  for (int a = 0; a < np; ++a)
    if (!std::isfinite(table.p[a]) || !std::isfinite(table.w[a]) ||
        !(table.p[a] > 0.0) || !(table.w[a] > 0.0))
      throw std::invalid_argument(
          "buildClusterPairWavePotential: invalid table grid");
  const std::vector<double> *b1 = table.findBlock(0, 0, 0, 0, 1);
  const std::vector<double> *b3 = table.findBlock(0, 0, 1, 1, 0);
  if (!b1 && !b3)
    throw std::invalid_argument(
        "buildClusterPairWavePotential: table needs a 1S0 or 3S1 L=0 "
        "block");
  if (b1 && (int)b1->size() != np * np)
    throw std::invalid_argument(
        "buildClusterPairWavePotential: 1S0 block grid mismatch");
  if (b3 && (int)b3->size() != np * np)
    throw std::invalid_argument(
        "buildClusterPairWavePotential: 3S1 block grid mismatch");
  const auto states = clusterInternalStates(A);
  const int nint = (int)states.size();
  const int N = n * nint;
  const std::vector<int> pairMap = clusterPairPermutationMap(A);
  const int pairCount = A * (A - 1) / 2;
  const auto op1Ptr =
      clusterPairBlocksCached(A, ClusterPairOperator::Project1S0);
  const auto op3Ptr =
      clusterPairBlocksCached(A, ClusterPairOperator::Project3S1);
  const ClusterPairBlocks &op1 = *op1Ptr;
  const ClusterPairBlocks &op3 = *op3Ptr;
  const int nperm = op1.permutations;
  const Geometry geo(A);
  const auto &frames = geo.frames();
  const int npair = geo.nPairs();
  const auto kbPtr = clusterKetBuffersCached(A, basis);
  const KetBuffers &kb = *kbPtr;
  std::vector<double> wd((size_t)np);
  for (int a = 0; a < np; ++a)
    wd[(size_t)a] = table.w[a] * table.p[a] * table.p[a];
  std::vector<double> out((size_t)N * N, 0.0);
  std::exception_ptr firstError;
  std::mutex errorMutex;
#pragma omp parallel for schedule(dynamic, 1) if (n >= kParallelMinShapes)     \
    shared(firstError, errorMutex)
  for (int i = 0; i < n; ++i) {
    try {
      const double *Bi = &basis.widths[(size_t)i * d * d];
      for (int j = 0; j <= i; ++j) {
        std::vector<double> block((size_t)nint * nint, 0.0);
        for (int q = 0; q < nperm; ++q) {
          const double *Brot =
              &kb.widths[(size_t)(kb.offsets[(size_t)j] + q) * d * d];
          for (int k = 0; k < npair; ++k) {
            const SpectralKernel sk = pairSpectralKernel(
                Bi, Brot, d, &frames[(size_t)k * d * d], false);
            double sum1 = 0.0, sum3 = 0.0;
            for (int a = 0; a < np; ++a) {
              const double pa = table.p[a];
              for (int b = 0; b < np; ++b) {
                const double kernel =
                    wd[(size_t)a] * wd[(size_t)b] *
                    spectralKernelValue(sk, 0, pa, table.p[b]);
                if (kernel == 0.0)
                  continue;
                if (b1)
                  sum1 += kernel * (*b1)[(size_t)a * np + b];
                if (b3)
                  sum3 += kernel * (*b3)[(size_t)a * np + b];
              }
            }
            for (int a = 0; a < nint; ++a)
              for (int b2 = 0; b2 < nint; ++b2) {
                double val = 0.0;
                if (b1)
                  val += sum1 *
                         op1.at(q, pairMap[(size_t)q * pairCount + k], a, b2);
                if (b3)
                  val += sum3 *
                         op3.at(q, pairMap[(size_t)q * pairCount + k], a, b2);
                block[(size_t)a * nint + b2] += val;
              }
          }
        }
        for (int a = 0; a < nint; ++a)
          for (int b2 = 0; b2 < nint; ++b2) {
            const double val = block[(size_t)a * nint + b2];
            out[(size_t)(a * n + i) * N + (b2 * n + j)] = val;
            out[(size_t)(b2 * n + j) * N + (a * n + i)] = val;
          }
      }
    } catch (...) {
      std::lock_guard<std::mutex> lock(errorMutex);
      if (!firstError)
        firstError = std::current_exception();
    }
  }
  if (firstError)
    std::rethrow_exception(firstError);
#pragma omp parallel for schedule(static) if (N >= kParallelMinShapes)
  for (int r = 0; r < N; ++r)
    for (int c = r + 1; c < N; ++c) {
      const double s = 0.5 * (out[(size_t)r * N + c] + out[(size_t)c * N + r]);
      out[(size_t)r * N + c] = s;
      out[(size_t)c * N + r] = s;
    }
  return out;
}

} // namespace gausscode
