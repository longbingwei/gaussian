// O30: A=5,6 spin-dependent central + spin-spin local Gaussian matrices in
// the explicit cluster internal basis. Spatial factors reuse the physical
// unnormalized Gaussian convention of GaussianKernel; the pair
// spin-isospin blocks come from Cluster.cpp::clusterPairBlocks.
#include "gausscode/ClusterSpin.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <exception>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>

#include "gausscode/Cluster.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Geometry.h"
#include "gausscode/Interaction.h"
#include "gausscode/Kernel.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Momentum.h"
#include "gausscode/MultiForce.h"
#include "gausscode/Orbital.h"
#include "gausscode/Projector.h"
#include "gausscode/Solver.h"
#include "gausscode/Symmetry.h"

namespace gausscode {

namespace {

// Tiny cluster bases are faster serially; use the same shape threshold as
// the explicit-sector assembly loops (R247/R248/R276).
constexpr int kParallelMinShapes = 16;

// Cache the full-permutation rotated ket buffers for cluster operators. The
// basis fingerprint includes widths and directions, so a changed basis cannot
// reuse stale entries. Keep a small byte-bounded cache: one A=6 basis can
// need ~100 MB of rotated buffers, so the old 8-entry bound could retain
// close to a gigabyte across test/CLI runs.
std::shared_ptr<const KetBuffers> clusterKetBuffersCached(int particles,
                                                          const Basis &basis) {
  if (basis.particles != particles || basis.dim != particles - 1)
    throw std::invalid_argument("basis dimensions do not match particles");
  constexpr std::size_t kMaxEntries = 2;
  constexpr std::size_t kMaxBytes = 256ULL * 1024ULL * 1024ULL;
  struct CacheEntry {
    Basis basis;
    std::shared_ptr<const KetBuffers> buffers;
    std::size_t bytes{0};
  };
  static std::mutex mutex;
  static std::map<std::uint64_t, CacheEntry> cache;
  static std::size_t cachedBytes = 0;
  const std::uint64_t key = basisFingerprint(basis);
  {
    std::lock_guard<std::mutex> lock(mutex);
    auto it = cache.find(key);
    if (it != cache.end() && sameBasis(it->second.basis, basis))
      return it->second.buffers;
  }
  auto buffers = std::make_shared<KetBuffers>(
      ketBuffers(particles, basis, false, nullptr));
  const std::size_t bytes = buffers->offsets.size() * sizeof(int) +
                            buffers->widths.size() * sizeof(double) +
                            buffers->directions.size() * sizeof(double) +
                            buffers->weights.size() * sizeof(double);
  std::lock_guard<std::mutex> lock(mutex);
  auto existing = cache.find(key);
  if (existing != cache.end()) {
    if (sameBasis(existing->second.basis, basis))
      return existing->second.buffers;
    cachedBytes -= existing->second.bytes;
    cache.erase(existing);
  }
  while (!cache.empty() &&
         (cache.size() >= kMaxEntries || cachedBytes + bytes > kMaxBytes)) {
    cachedBytes -= cache.begin()->second.bytes;
    cache.erase(cache.begin());
  }
  auto inserted = cache.emplace(key, CacheEntry{basis, buffers, bytes});
  cachedBytes += bytes;
  return inserted.first->second.buffers;
}

// Cholesky inverse and determinant of a small SPD matrix (d <= 5). The
// local-pair kernel calls this once per (shape, rotated shape, permutation),
// so an inline elimination avoids LAPACK overhead. Returns det(A) and fills
// the row-major inverse.
double spdInverseAndDet(const double *A, int d, double *inv) {
  double L[25] = {};
  for (int r = 0; r < d; ++r) {
    for (int c = 0; c <= r; ++c) {
      double s = A[r * d + c];
      for (int k = 0; k < c; ++k)
        s -= L[r * d + k] * L[c * d + k];
      if (r == c) {
        if (!(s > 0.0))
          throw std::runtime_error(
              "buildClusterSpinMatrices: non-positive Gaussian width");
        L[r * d + r] = std::sqrt(s);
      } else {
        L[r * d + c] = s / L[c * d + c];
      }
    }
  }
  double det = 1.0;
  for (int r = 0; r < d; ++r)
    det *= L[r * d + r] * L[r * d + r];
  // Invert the lower-triangular Cholesky factor, then A^-1 = L^-T L^-1.
  double Linv[25] = {};
  for (int c = 0; c < d; ++c) {
    Linv[c * d + c] = 1.0 / L[c * d + c];
    for (int r = c + 1; r < d; ++r) {
      double s = 0.0;
      for (int k = c; k < r; ++k)
        s -= L[r * d + k] * Linv[k * d + c];
      Linv[r * d + c] = s / L[r * d + r];
    }
  }
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b) {
      double s = 0.0;
      for (int k = 0; k < d; ++k)
        s += Linv[k * d + a] * Linv[k * d + b];
      inv[a * d + b] = s;
    }
  return det;
}

// Pair-frame blocks of B and pair-frame components of u (d <= 5), used by
// the separable pair projector (same algebra as ExplicitSpin.cpp).
void clusterPairFrameBlocks(const double *B, const double *F, int d, double &a,
                            double *b, double *C) {
  const int dm = d - 1;
  double Bf[25] = {};
  for (int r = 0; r < d; ++r)
    for (int c = 0; c < d; ++c) {
      double sum = 0.0;
      for (int p = 0; p < d; ++p)
        for (int q = 0; q < d; ++q)
          sum += F[r * d + p] * B[p * d + q] * F[c * d + q];
      Bf[r * d + c] = sum;
    }
  a = Bf[(d - 1) * d + (d - 1)];
  for (int r = 0; r < dm; ++r)
    b[r] = Bf[r * d + (d - 1)];
  for (int r = 0; r < dm; ++r)
    for (int c = 0; c < dm; ++c)
      C[r * dm + c] = Bf[r * d + c];
}

void clusterPairFrameDirection(const double *u, const double *F, int d,
                               double *uz, double &us) {
  double uf[5] = {};
  for (int r = 0; r < d; ++r) {
    double sum = 0.0;
    for (int p = 0; p < d; ++p)
      sum += F[r * d + p] * u[p];
    uf[r] = sum;
  }
  us = uf[d - 1];
  for (int r = 0; r < d - 1; ++r)
    uz[r] = uf[r];
}

// Spatial factor of the normalized separable pair projector
// (kappa/pi)^(3/4) exp(-kappa (n.X)^2/2) between primitives (Ba,ua) and
// (Bb,ub) in pair frame F, for orbitalL 0, 1 or 2, with physical fm^-2
// widths/kappa (d <= 5): CG_FewBody [eq:coord-ct-overlap],
// [eq:coord-ct-scalar-elements], [eq:coord-ct-a5p-projector]. The
// scalar/quadratic formulas match ExplicitSpin separablePairSpatial; for
// orbitalL=1 the cluster raw-polynomial primitive carries no extra harmonic
// factor (ExplicitSpin uses 3/(4 pi) for normalized linear primitives).
double clusterSeparablePairSpatial(const double *Ba, const double *ua,
                                   const double *Bb, const double *ub,
                                   const double *F, int d, double kappa,
                                   int orbitalL, double w2,
                                   double *s2Out = nullptr) {
  double a = 0.0, aa = 0.0;
  double b[5] = {}, bb[5] = {}, C[25] = {}, CC[25] = {};
  clusterPairFrameBlocks(Ba, F, d, a, b, C);
  clusterPairFrameBlocks(Bb, F, d, aa, bb, CC);
  double uza[5] = {}, uzb[5] = {};
  double usa = 0.0, usb = 0.0;
  clusterPairFrameDirection(ua, F, d, uza, usa);
  clusterPairFrameDirection(ub, F, d, uzb, usb);
  const int dm = d - 1;
  const double Qa = a + kappa;
  const double Qb = aa + kappa;
  double Cra[25] = {}, Crb[25] = {};
  double va[5] = {}, vb[5] = {};
  for (int r = 0; r < dm; ++r)
    for (int c = 0; c < dm; ++c) {
      Cra[r * dm + c] = C[r * dm + c] - b[r] * b[c] / Qa;
      Crb[r * dm + c] = CC[r * dm + c] - bb[r] * bb[c] / Qb;
    }
  for (int r = 0; r < dm; ++r) {
    va[r] = uza[r] - (usa / Qa) * b[r];
    vb[r] = uzb[r] - (usb / Qb) * bb[r];
  }
  double N[25] = {};
  for (int r = 0; r < dm; ++r)
    for (int c = 0; c < dm; ++c)
      N[r * dm + c] = Cra[r * dm + c] + Crb[r * dm + c];
  const double detN = dm > 0 ? symmetricDeterminant(N, dm) : 1.0;
  const double pref = std::pow(2.0 * kappa, 1.5) * std::pow(Qa, -1.5) *
                      std::pow(Qb, -1.5) * std::pow(detN, -1.5);
  if (orbitalL == 0) {
    if (s2Out != nullptr) {
      // CG_FewBody [eq:coord-ct-scalar-elements],
      // [eq:coord-ct-width-derivative], scalar branch.
      double traceTerm = 0.0;
      if (dm > 0) {
        double xb[5] = {}, xbb[5] = {};
        solveSymmetric(N, dm, b, xb);
        solveSymmetric(N, dm, bb, xbb);
        double qb = 0.0, qbb = 0.0;
        for (int r = 0; r < dm; ++r) {
          qb += b[r] * xb[r];
          qbb += bb[r] * xbb[r];
        }
        traceTerm = qb / (Qa * Qa) + qbb / (Qb * Qb);
      }
      const double dlogPref =
          1.5 / kappa - 1.5 / Qa - 1.5 / Qb - 1.5 * traceTerm;
      *s2Out = pref * (kappa * kappa * dlogPref + 1.5 * kappa);
    }
    return pref;
  }
  if (orbitalL != 1 && orbitalL != 2)
    throw std::invalid_argument(
        "clusterSeparablePairSpatial: orbitalL must be 0, 1 or 2");
  if (dm == 0) {
    if (s2Out != nullptr)
      *s2Out = 0.0;
    return 0.0;
  }
  double x[5] = {};
  solveSymmetric(N, dm, vb, x);
  double val = 0.0;
  for (int r = 0; r < dm; ++r)
    val += va[r] * x[r];
  if (orbitalL == 1) {
    // The cluster separable pair operator acts on the raw polynomial
    // primitive (u^T X) G_B of CG_FewBody [eq:primitive]; no extra
    // harmonic factor is inserted, matching the SU(4) kernel.
    if (s2Out != nullptr) {
      // CG_FewBody [eq:coord-ct-a5p-derivative],
      // [eq:coord-ct-width-derivative]: differentiate the full linear
      // expression, including N^-1, v_a and v_b.
      double dN[25] = {};
      for (int r = 0; r < dm; ++r)
        for (int c = 0; c < dm; ++c)
          dN[r * dm + c] = b[r] * b[c] / (Qa * Qa) + bb[r] * bb[c] / (Qb * Qb);
      double dva[5] = {}, dvb[5] = {};
      for (int r = 0; r < dm; ++r) {
        dva[r] = (usa / (Qa * Qa)) * b[r];
        dvb[r] = (usb / (Qb * Qb)) * bb[r];
      }
      double dNx[5] = {};
      for (int r = 0; r < dm; ++r)
        for (int c = 0; c < dm; ++c)
          dNx[r] += dN[r * dm + c] * x[c];
      double rhs[5] = {}, y[5] = {};
      for (int r = 0; r < dm; ++r)
        rhs[r] = dvb[r] - dNx[r];
      solveSymmetric(N, dm, rhs, y);
      double dval = 0.0;
      for (int r = 0; r < dm; ++r)
        dval += dva[r] * x[r] + va[r] * y[r];
      double xb[5] = {}, xbb[5] = {};
      solveSymmetric(N, dm, b, xb);
      solveSymmetric(N, dm, bb, xbb);
      double qb = 0.0, qbb = 0.0;
      for (int r = 0; r < dm; ++r) {
        qb += b[r] * xb[r];
        qbb += bb[r] * xbb[r];
      }
      const double traceTerm = qb / (Qa * Qa) + qbb / (Qb * Qb);
      const double dlogPref =
          1.5 / kappa - 1.5 / Qa - 1.5 / Qb - 1.5 * traceTerm;
      const double dSpatial = pref * (dlogPref * val + dval);
      const double s0 = pref * val;
      *s2Out = kappa * kappa * dSpatial + 1.5 * kappa * s0;
    }
    return pref * val;
  }
  if (s2Out != nullptr)
    throw std::invalid_argument(
        "clusterSeparablePairSpatial: S^(2) derivative is not implemented "
        "for orbitalL=2");
  return pref * 2.0 * w2 * val * val;
}

} // namespace

ClusterSpinMatrices buildClusterSpinMatrices(int particles, const Basis &basis,
                                             double rangeFm,
                                             const PhysConst &physConst,
                                             int ell, int component) {
  const int A = particles, d = A - 1, n = basis.shapes;
  if (A != 5 && A != 6)
    throw std::invalid_argument("buildClusterSpinMatrices supports A=5,6");
  if (ell != 0 && ell != 1 && ell != 2)
    throw std::invalid_argument(
        "buildClusterSpinMatrices supports ell = 0, 1 or 2");
  if (ell == 1 && A != 5)
    throw std::invalid_argument(
        "buildClusterSpinMatrices: L=1 exists for A=5 only");
  if (basis.particles != A || basis.dim != d || n < 1 ||
      (int)basis.widths.size() != n * d * d)
    throw std::invalid_argument(
        "buildClusterSpinMatrices: basis dimensions do not match");
  if ((ell == 1 || ell == 2) && (int)basis.directions.size() != n * d)
    throw std::invalid_argument(
        "buildClusterSpinMatrices: L=1/L=2 need directions");
  if (!(rangeFm > 0.0) || !std::isfinite(rangeFm))
    throw std::invalid_argument(
        "buildClusterSpinMatrices: range must be positive");
  const auto states = clusterInternalStates(A);
  const int nint = (int)states.size();
  if (component < -1 || component >= nint)
    throw std::invalid_argument(
        "buildClusterSpinMatrices: invalid cluster component");
  const std::vector<int> pairMap = clusterPairPermutationMap(A);
  const int pairCount = A * (A - 1) / 2;
  if (component >= 0 && ell == 2)
    throw std::invalid_argument(
        "buildClusterSpinMatrices: selected component supports ell=0,1");
  if (component >= 0) {
    // The scalar overlap/kinetic/rho blocks are identical for every internal
    // component; build only the selected component and skip unused
    // central/spin matrices (the two-runner cluster engine needs only these
    // three blocks).
    const std::vector<double> wCluster = explicitClusterWeights(A, 0);
    Interaction spatialForce;
    spatialForce.kind = "local";
    spatialForce.rangeFm = rangeFm;
    spatialForce.strengthMev = 1.0;
    spatialForce.spinMev = 0.0;
    const Slots slots =
        spatialMatrices(A, basis, spatialForce, true, &wCluster);
    PrimitiveOperators base =
        spatialOperators(slots, spatialForce, ell, physConst);
    ClusterSpinMatrices selected;
    selected.particles = A;
    selected.components = 1;
    selected.shapes = n;
    selected.overlap = std::move(base.norm);
    selected.kinetic = std::move(base.kinetic);
    selected.rho = std::move(base.rho);
    return selected;
  }
  const int N = n * nint;

  if (ell == 2) {
    // Unnormalized quadratic-global-vector primitives Q_{u,w}(X) G_B(X)
    // with the Y_20 solid harmonic w, physical fm^-2 widths and the
    // explicit cluster permutation weights / pair spin-isospin blocks.
    ClusterSpinMatrices out;
    out.particles = A;
    out.components = nint;
    out.shapes = n;
    out.overlap.assign((size_t)N * N, 0.0);
    out.kinetic.assign((size_t)N * N, 0.0);
    out.rho.assign((size_t)N * N, 0.0);
    out.central.assign((size_t)N * N, 0.0);
    out.spin.assign((size_t)N * N, 0.0);
    const std::vector<double> wCluster = explicitClusterWeights(A, 0);
    const Geometry geo(A);
    const auto &frames = geo.frames();
    const int npair = geo.nPairs();
    const auto kbPtr = clusterKetBuffersCached(A, basis);
    const KetBuffers &kb = *kbPtr;
    const CartesianWeight w20 = solidHarmonicWeight(0);
    const double formWidth = 4.0 / (rangeFm * rangeFm);
    const auto spinBlocksPtr =
        clusterPairBlocksCached(A, ClusterPairOperator::SpinSpin);
    const ClusterPairBlocks &spinBlocks = *spinBlocksPtr;
    const int nperm = spinBlocks.permutations;
    std::vector<double> smallO((size_t)n * n, 0.0);
    std::vector<double> smallT((size_t)n * n, 0.0);
    std::vector<double> smallR((size_t)n * n, 0.0);
    std::vector<double> smallC((size_t)n * n, 0.0);
    std::vector<double> spin((size_t)N * N, 0.0);
    std::exception_ptr firstError;
    std::mutex errorMutex;
#pragma omp parallel for schedule(dynamic, 1) if (n >= kParallelMinShapes)     \
    shared(firstError, errorMutex)
    for (int i = 0; i < n; ++i) {
      try {
        const double *Bi = &basis.widths[(size_t)i * d * d];
        const double *ui = &basis.directions[(size_t)i * d];
        for (int j = 0; j <= i; ++j) {
          double sO = 0.0, sT = 0.0, sR = 0.0, sC = 0.0;
          std::vector<double> block((size_t)nint * nint, 0.0);
          for (int q = 0; q < nperm; ++q) {
            const int entry = kb.offsets[(size_t)j] + q;
            const double *Brot = &kb.widths[(size_t)entry * d * d];
            const double *uq = &kb.directions[(size_t)entry * d];
            double sum[25] = {}, inv[25] = {};
            for (int z = 0; z < d * d; ++z)
              sum[z] = Bi[z] + Brot[z];
            const double det = spdInverseAndDet(sum, d, inv);
            const double ov = std::pow(det, -1.5);
            const double wq = wCluster[(size_t)q];
            sO += wq * ov *
                  quadraticOverlap(ui, w20.data(), uq, w20.data(), inv, d);
            sT += wq * ov *
                  quadraticKinetic(Bi, ui, w20.data(), Brot, uq, w20.data(),
                                   inv, d);
            sR +=
                wq * ov * quadraticRho(ui, w20.data(), uq, w20.data(), inv, d);
            for (int k = 0; k < npair; ++k) {
              const double *nk = &frames[((size_t)k * d + (d - 1)) * d];
              double cPrime[25] = {};
              const double ratio =
                  shiftPairInverse(inv, nk, formWidth, d, cPrime);
              const double f =
                  ov * ratio *
                  quadraticOverlap(ui, w20.data(), uq, w20.data(), cPrime, d);
              sC += wq * f;
              for (int a = 0; a < nint; ++a)
                for (int b2 = 0; b2 < nint; ++b2)
                  block[(size_t)a * nint + b2] +=
                      f * spinBlocks.at(q, pairMap[(size_t)q * pairCount + k],
                                        a, b2);
            }
          }
          smallO[(size_t)i * n + j] = smallO[(size_t)j * n + i] = sO;
          smallT[(size_t)i * n + j] = smallT[(size_t)j * n + i] =
              physConst.K() * sT;
          smallR[(size_t)i * n + j] = smallR[(size_t)j * n + i] = sR;
          smallC[(size_t)i * n + j] = smallC[(size_t)j * n + i] = sC;
          for (int a = 0; a < nint; ++a)
            for (int b2 = 0; b2 < nint; ++b2) {
              const double val = block[(size_t)a * nint + b2];
              spin[(size_t)(a * n + i) * N + (b2 * n + j)] = val;
              spin[(size_t)(b2 * n + j) * N + (a * n + i)] = val;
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
    auto copyBlockDiag = [&](const std::vector<double> &small) {
      std::vector<double> full((size_t)N * N, 0.0);
      for (int a = 0; a < nint; ++a)
        for (int i = 0; i < n; ++i)
          for (int j = 0; j < n; ++j)
            full[(size_t)(a * n + i) * N + (a * n + j)] =
                small[(size_t)i * n + j];
      return full;
    };
    out.overlap = copyBlockDiag(smallO);
    out.kinetic = copyBlockDiag(smallT);
    out.rho = copyBlockDiag(smallR);
    out.central = copyBlockDiag(smallC);
#pragma omp parallel for schedule(static) if (N >= kParallelMinShapes)
    for (int r = 0; r < N; ++r)
      for (int c = r + 1; c < N; ++c) {
        const double s =
            0.5 * (spin[(size_t)r * N + c] + spin[(size_t)c * N + r]);
        spin[(size_t)r * N + c] = s;
        spin[(size_t)c * N + r] = s;
      }
    out.spin = std::move(spin);
    return out;
  }

  // Norm, kinetic, rho and the central local-pair spatial factor use the
  // explicit cluster weights (the [41]/[42] weights divided by the irrep
  // dimension) so every component has the same scalar blocks.
  const std::vector<double> wCluster = explicitClusterWeights(A, 0);
  Interaction spatialForce;
  spatialForce.kind = "local";
  spatialForce.rangeFm = rangeFm;
  spatialForce.strengthMev = 1.0;
  spatialForce.spinMev = 0.0;
  const Slots slots = spatialMatrices(A, basis, spatialForce, true, &wCluster);
  const PrimitiveOperators base =
      spatialOperators(slots, spatialForce, ell, physConst);

  ClusterSpinMatrices out;
  out.particles = A;
  out.components = nint;
  out.shapes = n;
  auto copyBlockDiag = [&](const std::vector<double> &small) {
    std::vector<double> full((size_t)N * N, 0.0);
    for (int a = 0; a < nint; ++a)
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          full[(size_t)(a * n + i) * N + (a * n + j)] =
              small[(size_t)i * n + j];
    return full;
  };
  out.overlap = copyBlockDiag(base.norm);
  out.kinetic = copyBlockDiag(base.kinetic);
  out.rho = copyBlockDiag(base.rho);
  out.central = copyBlockDiag(base.potential);

  // Direct sum over the full permutation list and pairs for sigma_i.sigma_j.
  // Spatial factor per (i, j, q, pair):
  //   det(B_i + B_{j,q})^(-3/2) * (1 + (4/R^2) n^T S^-1 n)^(-3/2).
  const double formWidth = 4.0 / (rangeFm * rangeFm);
  const Geometry geo(A);
  const auto &frames = geo.frames();
  const int npair = geo.nPairs();
  const auto spinBlocksPtr =
      clusterPairBlocksCached(A, ClusterPairOperator::SpinSpin);
  const ClusterPairBlocks &spinBlocks = *spinBlocksPtr;
  const int nperm = spinBlocks.permutations;
  if (nperm != (A == 5 ? 120 : 720))
    throw std::runtime_error(
        "buildClusterSpinMatrices: unexpected permutation count");
  const auto kbPtr = clusterKetBuffersCached(A, basis);
  const KetBuffers &kb = *kbPtr;
  std::vector<double> spin((size_t)N * N, 0.0);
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
          double sum[25] = {}, inv[25] = {};
          for (int z = 0; z < d * d; ++z)
            sum[z] = Bi[z] + Brot[z];
          const double det = spdInverseAndDet(sum, d, inv);
          const double ov = std::pow(det, -1.5);
          const double *u =
              ell == 1 ? &basis.directions[(size_t)i * d] : nullptr;
          const double *v =
              ell == 1 ? &kb.directions[(size_t)(kb.offsets[(size_t)j] + q) * d]
                       : nullptr;
          double inner = 0.0;
          double cu[5] = {}, cv[5] = {};
          if (ell == 1) {
            for (int a = 0; a < d; ++a)
              for (int b2 = 0; b2 < d; ++b2) {
                inner += u[a] * inv[a * d + b2] * v[b2];
                cu[a] += inv[a * d + b2] * u[b2];
                cv[a] += inv[a * d + b2] * v[b2];
              }
          }
          for (int k = 0; k < npair; ++k) {
            const double *nk = &frames[((size_t)k * d + (d - 1)) * d];
            double dotn = 0.0;
            for (int a = 0; a < d; ++a)
              for (int b2 = 0; b2 < d; ++b2)
                dotn += nk[a] * inv[a * d + b2] * nk[b2];
            double local = ov * std::pow(1.0 + formWidth * dotn, -1.5);
            if (ell == 1) {
              double cun = 0.0, cvn = 0.0;
              for (int a = 0; a < d; ++a) {
                cun += cu[a] * nk[a];
                cvn += cv[a] * nk[a];
              }
              const double update = formWidth / (1.0 + formWidth * dotn);
              local *= inner - update * cun * cvn;
            }
            for (int a = 0; a < nint; ++a)
              for (int b2 = 0; b2 < nint; ++b2)
                block[(size_t)a * nint + b2] +=
                    local *
                    spinBlocks.at(q, pairMap[(size_t)q * pairCount + k], a, b2);
          }
        }
        for (int a = 0; a < nint; ++a)
          for (int b2 = 0; b2 < nint; ++b2) {
            const double val = block[(size_t)a * nint + b2];
            spin[(size_t)(a * n + i) * N + (b2 * n + j)] = val;
            spin[(size_t)(b2 * n + j) * N + (a * n + i)] = val;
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
      const double s =
          0.5 * (spin[(size_t)r * N + c] + spin[(size_t)c * N + r]);
      spin[(size_t)r * N + c] = s;
      spin[(size_t)c * N + r] = s;
    }
  out.spin = std::move(spin);
  return out;
}

std::vector<double>
buildClusterSeparablePairPotential(int particles, const Basis &basis,
                                   const SeparablePairForce &separable, int ell,
                                   int component) {
  const int A = particles, d = A - 1, n = basis.shapes;
  if (A != 5 && A != 6)
    throw std::invalid_argument(
        "buildClusterSeparablePairPotential supports A=5,6");
  if (ell != 0 && ell != 2 && !(ell == 1 && A == 5))
    throw std::invalid_argument(
        "buildClusterSeparablePairPotential supports ell=0, ell=2 (and "
        "ell=1 at A=5)");
  if (basis.particles != A || basis.dim != d || n < 1 ||
      (int)basis.widths.size() != n * d * d)
    throw std::invalid_argument(
        "buildClusterSeparablePairPotential: basis dimensions do not match");
  if (ell > 0 && (int)basis.directions.size() != n * d)
    throw std::invalid_argument(
        "buildClusterSeparablePairPotential: L>0 needs directions");
  if (!std::isfinite(separable.singletMev) ||
      !std::isfinite(separable.tripletMev) ||
      !std::isfinite(separable.singletRangeFm) ||
      !std::isfinite(separable.tripletRangeFm))
    throw std::invalid_argument(
        "buildClusterSeparablePairPotential: non-finite parameter");
  if (separable.singletMev != 0.0 && !(separable.singletRangeFm > 0.0))
    throw std::invalid_argument(
        "buildClusterSeparablePairPotential: invalid singlet range");
  if (separable.tripletMev != 0.0 && !(separable.tripletRangeFm > 0.0))
    throw std::invalid_argument(
        "buildClusterSeparablePairPotential: invalid triplet range");
  const auto states = clusterInternalStates(A);
  const int nint = (int)states.size();
  if (component < -1 || component >= nint)
    throw std::invalid_argument(
        "buildClusterSeparablePairPotential: invalid cluster component");
  const std::vector<int> pairMap = clusterPairPermutationMap(A);
  const int pairCount = A * (A - 1) / 2;
  const bool selected = component >= 0;
  const int N = selected ? n : nint * n;
  std::vector<double> out((size_t)N * N, 0.0);
  if (separable.singletMev == 0.0 && separable.tripletMev == 0.0)
    return out;
  double selectedScale = 0.0, selectedOff = 0.0;
  const double kappaS =
      separable.singletMev != 0.0
          ? 4.0 / (separable.singletRangeFm * separable.singletRangeFm)
          : 0.0;
  const double kappaT =
      separable.tripletMev != 0.0
          ? 4.0 / (separable.tripletRangeFm * separable.tripletRangeFm)
          : 0.0;
  const CartesianWeight w20 = solidHarmonicWeight(0);
  double w2 = 0.0;
  for (int z = 0; z < 9; ++z)
    w2 += w20[(size_t)z] * w20[(size_t)z];
  const auto p1Ptr =
      clusterPairBlocksCached(A, ClusterPairOperator::Project1S0);
  const auto p3Ptr =
      clusterPairBlocksCached(A, ClusterPairOperator::Project3S1);
  const ClusterPairBlocks &p1 = *p1Ptr;
  const ClusterPairBlocks &p3 = *p3Ptr;
  auto pairBlocksDiagonal = [&](const ClusterPairBlocks &pb) {
    for (int q = 0; q < pb.permutations; ++q)
      for (int k = 0; k < pb.pairs; ++k)
        for (int a = 0; a < nint; ++a)
          for (int b2 = 0; b2 < nint; ++b2)
            if (a != b2 && pb.at(q, k, a, b2) != 0.0)
              return false;
    return true;
  };
  const bool selectedFast =
      selected && (separable.singletMev == 0.0 || pairBlocksDiagonal(p1)) &&
      (separable.tripletMev == 0.0 || pairBlocksDiagonal(p3));
  const int nperm = p1.permutations;
  const Geometry geo(A);
  const auto &frames = geo.frames();
  const int npair = geo.nPairs();
  const auto kbPtr = clusterKetBuffersCached(A, basis);
  const KetBuffers &kb = *kbPtr;
  std::vector<double> zero5((size_t)d, 0.0);
  std::exception_ptr firstError;
  std::mutex errorMutex;
#pragma omp parallel for schedule(dynamic, 1) if (n >= kParallelMinShapes)     \
    reduction(max : selectedScale, selectedOff) shared(firstError, errorMutex)
  for (int i = 0; i < n; ++i) {
    try {
      const double *Bi = &basis.widths[(size_t)i * d * d];
      const double *ui =
          ell > 0 ? &basis.directions[(size_t)i * d] : zero5.data();
      for (int j = 0; j <= i; ++j) {
        std::vector<double> block;
        if (!selectedFast)
          block.assign((size_t)nint * nint, 0.0);
        double selectedVal = 0.0;
        for (int q = 0; q < nperm; ++q) {
          const int entry = kb.offsets[(size_t)j] + q;
          const double *Brot = &kb.widths[(size_t)entry * d * d];
          const double *urot =
              ell > 0 ? &kb.directions[(size_t)entry * d] : zero5.data();
          for (int k = 0; k < npair; ++k) {
            const double *F = &frames[(size_t)k * d * d];
            double spS = 0.0;
            if (separable.singletMev != 0.0)
              spS = clusterSeparablePairSpatial(Bi, ui, Brot, urot, F, d,
                                                kappaS, ell, w2);
            double spT = 0.0;
            if (separable.tripletMev != 0.0)
              spT = (separable.singletMev != 0.0 && kappaT == kappaS)
                        ? spS
                        : clusterSeparablePairSpatial(Bi, ui, Brot, urot, F, d,
                                                      kappaT, ell, w2);
            if (spS != 0.0) {
              const double coeff = separable.singletMev * spS;
              if (selectedFast) {
                selectedVal +=
                    coeff * p1.at(q, pairMap[(size_t)q * pairCount + k],
                                  component, component);
              } else {
                for (int a = 0; a < nint; ++a)
                  for (int b2 = 0; b2 < nint; ++b2)
                    block[(size_t)a * nint + b2] +=
                        coeff *
                        p1.at(q, pairMap[(size_t)q * pairCount + k], a, b2);
              }
            }
            if (spT != 0.0) {
              const double coeff = separable.tripletMev * spT;
              if (selectedFast) {
                selectedVal +=
                    coeff * p3.at(q, pairMap[(size_t)q * pairCount + k],
                                  component, component);
              } else {
                for (int a = 0; a < nint; ++a)
                  for (int b2 = 0; b2 < nint; ++b2)
                    block[(size_t)a * nint + b2] +=
                        coeff *
                        p3.at(q, pairMap[(size_t)q * pairCount + k], a, b2);
              }
            }
          }
        }
        if (selectedFast) {
          out[(size_t)i * n + j] = selectedVal;
          out[(size_t)j * n + i] = selectedVal;
        } else if (selected) {
          for (int a = 0; a < nint; ++a)
            for (int b2 = 0; b2 < nint; ++b2) {
              const double v = std::fabs(block[(size_t)a * nint + b2]);
              selectedScale = std::max(selectedScale, v);
              if (a != b2)
                selectedOff = std::max(selectedOff, v);
            }
          const double val = block[(size_t)component * nint + component];
          out[(size_t)i * n + j] = val;
          out[(size_t)j * n + i] = val;
        } else {
          for (int a = 0; a < nint; ++a)
            for (int b2 = 0; b2 < nint; ++b2) {
              const double val = block[(size_t)a * nint + b2];
              out[(size_t)(a * n + i) * N + (size_t)(b2 * n + j)] = val;
              out[(size_t)(b2 * n + j) * N + (size_t)(a * n + i)] = val;
            }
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
  if (selected && selectedOff > 1e-9 * std::max(1.0, selectedScale))
    throw std::invalid_argument(
        "cluster separable pair potential mixes internal cluster components; "
        "select a diagonal component channel");
#pragma omp parallel for schedule(static) if (N >= kParallelMinShapes)
  for (int r = 0; r < N; ++r)
    for (int c = r + 1; c < N; ++c) {
      const double val =
          0.5 * (out[(size_t)r * N + c] + out[(size_t)c * N + r]);
      out[(size_t)r * N + c] = val;
      out[(size_t)c * N + r] = val;
    }
  return out;
}

std::vector<double>
buildClusterDerivativePairPotential(int particles, const Basis &basis,
                                    const DerivativePairForce &derivative,
                                    int ell, int component) {
  validateDerivativePairForce(derivative);
  const int A = particles, d = A - 1, n = basis.shapes;
  if (A != 5 && A != 6)
    throw std::invalid_argument(
        "buildClusterDerivativePairPotential supports A=5,6");
  if (ell != 0 && !(ell == 1 && A == 5))
    throw std::invalid_argument(
        "buildClusterDerivativePairPotential supports ell=0 and ell=1 at "
        "A=5 only");
  if (basis.particles != A || basis.dim != d || n < 1 ||
      (int)basis.widths.size() != n * d * d)
    throw std::invalid_argument(
        "buildClusterDerivativePairPotential: basis dimensions do not match");
  if (ell > 0 && (int)basis.directions.size() != n * d)
    throw std::invalid_argument(
        "buildClusterDerivativePairPotential: L>0 needs directions");
  const auto states = clusterInternalStates(A);
  const int nint = (int)states.size();
  if (component < -1 || component >= nint)
    throw std::invalid_argument(
        "buildClusterDerivativePairPotential: invalid cluster component");
  const std::vector<int> pairMap = clusterPairPermutationMap(A);
  const int pairCount = A * (A - 1) / 2;
  const bool selected = component >= 0;
  const int N = selected ? n : nint * n;
  std::vector<double> out((size_t)N * N, 0.0);
  if (derivative.singletC2MevFm2 == 0.0 && derivative.tripletC2MevFm2 == 0.0)
    return out;
  double selectedScale = 0.0, selectedOff = 0.0;
  const double kappa = 4.0 / (derivative.rangeFm * derivative.rangeFm);
  const CartesianWeight w20 = solidHarmonicWeight(0);
  double w2 = 0.0;
  for (int z = 0; z < 9; ++z)
    w2 += w20[(size_t)z] * w20[(size_t)z];
  const auto p1Ptr =
      clusterPairBlocksCached(A, ClusterPairOperator::Project1S0);
  const auto p3Ptr =
      clusterPairBlocksCached(A, ClusterPairOperator::Project3S1);
  const ClusterPairBlocks &p1 = *p1Ptr;
  const ClusterPairBlocks &p3 = *p3Ptr;
  auto pairBlocksDiagonal = [&](const ClusterPairBlocks &pb) {
    for (int q = 0; q < pb.permutations; ++q)
      for (int k = 0; k < pb.pairs; ++k)
        for (int a = 0; a < nint; ++a)
          for (int b2 = 0; b2 < nint; ++b2)
            if (a != b2 && pb.at(q, k, a, b2) != 0.0)
              return false;
    return true;
  };
  const bool selectedFast =
      selected &&
      (derivative.singletC2MevFm2 == 0.0 || pairBlocksDiagonal(p1)) &&
      (derivative.tripletC2MevFm2 == 0.0 || pairBlocksDiagonal(p3));
  const int nperm = p1.permutations;
  const Geometry geo(A);
  const auto &frames = geo.frames();
  const int npair = geo.nPairs();
  const auto kbPtr = clusterKetBuffersCached(A, basis);
  const KetBuffers &kb = *kbPtr;
  std::vector<double> zero5((size_t)d, 0.0);
  std::exception_ptr firstError;
  std::mutex errorMutex;
#pragma omp parallel for schedule(dynamic, 1) if (n >= kParallelMinShapes)     \
    reduction(max : selectedScale, selectedOff) shared(firstError, errorMutex)
  for (int i = 0; i < n; ++i) {
    try {
      const double *Bi = &basis.widths[(size_t)i * d * d];
      const double *ui =
          ell > 0 ? &basis.directions[(size_t)i * d] : zero5.data();
      for (int j = 0; j <= i; ++j) {
        std::vector<double> block;
        if (!selectedFast)
          block.assign((size_t)nint * nint, 0.0);
        double selectedVal = 0.0;
        for (int q = 0; q < nperm; ++q) {
          const int entry = kb.offsets[(size_t)j] + q;
          const double *Brot = &kb.widths[(size_t)entry * d * d];
          const double *urot =
              ell > 0 ? &kb.directions[(size_t)entry * d] : zero5.data();
          for (int k = 0; k < npair; ++k) {
            const double *F = &frames[(size_t)k * d * d];
            double sp2 = 0.0;
            (void)clusterSeparablePairSpatial(Bi, ui, Brot, urot, F, d, kappa,
                                              ell, w2, &sp2);
            if (sp2 == 0.0)
              continue;
            if (derivative.singletC2MevFm2 != 0.0) {
              const double coeff = derivative.singletC2MevFm2 * sp2;
              if (selectedFast) {
                selectedVal +=
                    coeff * p1.at(q, pairMap[(size_t)q * pairCount + k],
                                  component, component);
              } else {
                for (int a = 0; a < nint; ++a)
                  for (int b2 = 0; b2 < nint; ++b2)
                    block[(size_t)a * nint + b2] +=
                        coeff *
                        p1.at(q, pairMap[(size_t)q * pairCount + k], a, b2);
              }
            }
            if (derivative.tripletC2MevFm2 != 0.0) {
              const double coeff = derivative.tripletC2MevFm2 * sp2;
              if (selectedFast) {
                selectedVal +=
                    coeff * p3.at(q, pairMap[(size_t)q * pairCount + k],
                                  component, component);
              } else {
                for (int a = 0; a < nint; ++a)
                  for (int b2 = 0; b2 < nint; ++b2)
                    block[(size_t)a * nint + b2] +=
                        coeff *
                        p3.at(q, pairMap[(size_t)q * pairCount + k], a, b2);
              }
            }
          }
        }
        if (selectedFast) {
          out[(size_t)i * n + j] = selectedVal;
          out[(size_t)j * n + i] = selectedVal;
        } else if (selected) {
          for (int a = 0; a < nint; ++a)
            for (int b2 = 0; b2 < nint; ++b2) {
              const double v = std::fabs(block[(size_t)a * nint + b2]);
              selectedScale = std::max(selectedScale, v);
              if (a != b2)
                selectedOff = std::max(selectedOff, v);
            }
          const double val = block[(size_t)component * nint + component];
          out[(size_t)i * n + j] = val;
          out[(size_t)j * n + i] = val;
        } else {
          for (int a = 0; a < nint; ++a)
            for (int b2 = 0; b2 < nint; ++b2) {
              const double val = block[(size_t)a * nint + b2];
              out[(size_t)(a * n + i) * N + (size_t)(b2 * n + j)] = val;
              out[(size_t)(b2 * n + j) * N + (size_t)(a * n + i)] = val;
            }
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
  if (selected && selectedOff > 1e-9 * std::max(1.0, selectedScale))
    throw std::invalid_argument(
        "cluster derivative pair potential mixes internal cluster components; "
        "select a diagonal component channel");
#pragma omp parallel for schedule(static) if (N >= kParallelMinShapes)
  for (int r = 0; r < N; ++r)
    for (int c = r + 1; c < N; ++c) {
      const double val =
          0.5 * (out[(size_t)r * N + c] + out[(size_t)c * N + r]);
      out[(size_t)r * N + c] = val;
      out[(size_t)c * N + r] = val;
    }
  return out;
}

std::vector<double> buildClusterManyBodyPotential(int particles,
                                                  const Basis &basis,
                                                  const Interaction &force,
                                                  int ell, int component) {
  const int A = particles, d = A - 1, n = basis.shapes;
  if (A != 5 && A != 6)
    throw std::invalid_argument("buildClusterManyBodyPotential supports A=5,6");
  if (ell != 0 && !(ell == 1 && A == 5))
    throw std::invalid_argument(
        "buildClusterManyBodyPotential supports ell=0 (and ell=1 at A=5)");
  if (basis.particles != A || basis.dim != d || n < 1 ||
      (int)basis.widths.size() != n * d * d)
    throw std::invalid_argument(
        "buildClusterManyBodyPotential: basis dimensions do not match");
  if (ell == 1 && (int)basis.directions.size() != n * d)
    throw std::invalid_argument(
        "buildClusterManyBodyPotential: L=1 needs directions");
  const int nint = (int)clusterInternalStates(A).size();
  if (component < -1 || component >= nint)
    throw std::invalid_argument(
        "buildClusterManyBodyPotential: invalid cluster component");
  const bool selected = component >= 0;
  const int N = selected ? n : nint * n;
  std::vector<double> out((size_t)N * N, 0.0);
  if (force.terms.empty())
    return out;
  const MultiForceSlots multi = multiForceMatrices(A, basis, force);
  const double dimFactor = A == 5 ? 4.0 : 9.0;
  for (size_t ti = 0; ti < force.terms.size(); ++ti) {
    const std::vector<double> &M = multi.matrices[ti][ell == 0 ? 0 : 1];
    const double g = force.terms[ti].strengthMev / dimFactor;
    if (selected) {
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          out[(size_t)i * n + j] += g * M[(size_t)i * n + j];
    } else {
      for (int a = 0; a < nint; ++a)
        for (int i = 0; i < n; ++i)
          for (int j = 0; j < n; ++j)
            out[(size_t)(a * n + i) * N + (a * n + j)] +=
                g * M[(size_t)i * n + j];
    }
  }
  return out;
}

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
