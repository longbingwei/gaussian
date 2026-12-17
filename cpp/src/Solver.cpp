#include "gausscode/Solver.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

#include <lapacke.h>

#include "gausscode/Geometry.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Observables.h"
#include "gausscode/Symmetry.h"

namespace gausscode {

namespace {

constexpr int kMaxDim = 5;

} // namespace

Slots spatialMatrices(int particles, const Basis &basis,
                      const Interaction &force) {
  if (basis.particles != particles || basis.dim != particles - 1)
    throw std::invalid_argument("basis dimensions do not match particles");
  const int A = particles, d = basis.dim, n = basis.shapes;
  if (d < 1 || d > kMaxDim)
    throw std::invalid_argument("unsupported intrinsic dimension");
  if ((int)basis.widths.size() != n * d * d ||
      (int)basis.directions.size() != n * d)
    throw std::invalid_argument("basis arrays do not match shapes");
  const Geometry geo(A);
  const SpatialWeights sw = spatialWeights(A);
  const int np = (int)sw.labels.size();
  const auto &jac = geo.jacobiT();
  // transforms[p][a][b] = sum_i jacobi[i][a] * jacobi[labels[p][i]][b]
  // (the Python solver.spatial_matrices convention).
  std::vector<double> transforms((size_t)np * d * d, 0.0);
  for (int p = 0; p < np; ++p)
    for (int a = 0; a < d; ++a)
      for (int b = 0; b < d; ++b) {
        double s = 0.0;
        for (int i = 0; i < A; ++i)
          s += jac[(size_t)i * d + a] * jac[(size_t)sw.labels[p][i] * d + b];
        transforms[((size_t)p * d + a) * d + b] = s;
      }
  std::vector<double> rotated((size_t)n * np * d * d);
  std::vector<double> vectors((size_t)n * np * d);
  for (int i = 0; i < n; ++i) {
    const double *Bi = &basis.widths[(size_t)i * d * d];
    const double *vi = &basis.directions[(size_t)i * d];
    for (int p = 0; p < np; ++p) {
      const double *T = &transforms[(size_t)p * d * d];
      double TB[25] = {0}, R[25] = {0};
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
      double *dst = &rotated[(((size_t)i * np + p) * d) * d];
      std::copy_n(R, d * d, dst);
      double *vd = &vectors[((size_t)i * np + p) * d];
      for (int a = 0; a < d; ++a) {
        double s = 0.0;
        for (int b = 0; b < d; ++b)
          s += T[a * d + b] * vi[b];
        vd[a] = s;
      }
    }
  }
  const KetLists kl = ketLists(A, n);
  const int entries = (int)kl.entries.size();
  std::vector<double> compactRot((size_t)entries * d * d);
  std::vector<double> compactVec((size_t)entries * d);
  for (int t = 0; t < entries; ++t) {
    const int idx = kl.entries[t];
    std::copy_n(&rotated[(size_t)idx * d * d], d * d,
                &compactRot[(size_t)t * d * d]);
    std::copy_n(&vectors[(size_t)idx * d], d, &compactVec[(size_t)t * d]);
  }
  return runKernel(d, n, kl.offsets, compactRot, compactVec, kl.weights,
                   geo.frames(), force.rangeFm, isSeparable(force));
}

PrimitiveOperators spatialOperators(const Slots &slots,
                                    const Interaction &force) {
  const size_t size = (size_t)slots.shapes * slots.shapes;
  PrimitiveOperators out;
  const double *norm = slots.slot(0);
  const double *kinetic = slots.slot(1);
  const double *interaction = slots.slot(2);
  const double *rho = slots.slot(3);
  out.norm.assign(norm, norm + size);
  out.kinetic.resize(size);
  out.potential.resize(size);
  out.rho.assign(rho, rho + size);
  for (size_t i = 0; i < size; ++i) {
    out.kinetic[i] = kK * kinetic[i];
    out.potential[i] = force.strengthMev * interaction[i];
  }
  return out;
}

SolveResult solveNucleus(int particles, const std::vector<double> &traps,
                         const Interaction &force, const Basis &basis,
                         int levels, double cutoff, const std::string &channel,
                         double diagonalFloor,
                         const std::vector<double> *primitiveScale,
                         SolveTimings *timings) {
  if (particles != 2)
    throw std::invalid_argument("P1a solveNucleus supports A=2 only");
  if (traps.empty())
    throw std::invalid_argument("Trap energies must be finite and nonnegative");
  for (double h : traps)
    if (!std::isfinite(h) || h < 0)
      throw std::invalid_argument(
          "Trap energies must be finite and nonnegative");
  if (levels < 1 || !(cutoff > 0 && cutoff < 1))
    throw std::invalid_argument(
        "Use a positive level count and a cutoff between zero and one");
  using clock = std::chrono::steady_clock;
  auto ms = [](auto a, auto b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
  };
  SolveTimings local;
  SolveTimings &tm = timings ? *timings : local;
  const auto t0 = clock::now();
  const Slots slots = spatialMatrices(particles, basis, force);
  const auto t1 = clock::now();
  const PrimitiveOperators ops = spatialOperators(slots, force);
  const auto t2 = clock::now();
  CanonicalResult can =
      canonicalize(ops.norm, {ops.kinetic, ops.potential, ops.rho}, cutoff,
                   diagonalFloor, primitiveScale);
  const auto t3 = clock::now();
  tm.assemblyMs = ms(t0, t1);
  tm.operatorsMs = ms(t1, t2);
  tm.metricMs = ms(t2, t3);
  const int rank = can.map.rank;
  if (levels > rank)
    throw std::invalid_argument(std::to_string(levels) +
                                " levels requested but the retained rank is " +
                                std::to_string(rank));
  const auto &T = can.operators[0];
  const auto &V = can.operators[1];
  const auto &rho = can.operators[2];

  SolveResult result;
  result.rank = rank;
  constexpr int protons = 1; // deuteron: Z = 1
  for (double h0 : traps) {
    const double cTrap = h0 * h0 / (2.0 * kK);
    std::vector<double> A((size_t)rank * rank);
    for (int r = 0; r < rank; ++r)
      for (int c = 0; c < rank; ++c)
        A[(size_t)c * rank + r] = T[(size_t)r * rank + c] +
                                  V[(size_t)r * rank + c] +
                                  cTrap * rho[(size_t)r * rank + c];
    std::vector<double> w(rank);
    const lapack_int info = LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'V', 'L', rank,
                                           A.data(), rank, w.data());
    if (info != 0)
      throw std::runtime_error("LAPACKE_dsyevd failed in solveNucleus");
    for (int i = 0; i < levels; ++i) {
      const double *z = &A[(size_t)i * rank]; // eigenvector i (column i)
      double r2 = 0.0;
      for (int a = 0; a < rank; ++a) {
        double s = 0.0;
        for (int b = 0; b < rank; ++b)
          s += rho[(size_t)a * rank + b] * z[b];
        r2 += z[a] * s;
      }
      r2 /= particles;
      const double p2 = r2;
      LevelRow row;
      row.system = "deuteron";
      row.channel = channel;
      row.h0Mev = h0;
      row.index = i;
      row.shapes = basis.shapes;
      row.rank = rank;
      row.energyMev = w[i];
      row.matterRadiusFm = std::sqrt(std::max(0.0, r2));
      const double pp = std::sqrt(std::max(0.0, p2));
      row.pointProtonRadiusFm = pp;
      row.chargeRadiusFm =
          oneBodyChargeRadius(pp, protons, particles - protons);
      result.levels.push_back(row);
    }
  }
  tm.solveMs = ms(t3, clock::now());
  return result;
}

} // namespace gausscode
