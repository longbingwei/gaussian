#include "gausscode/Solver.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <numeric>
#include <stdexcept>

#include <lapacke.h>

#include "gausscode/Geometry.h"
#include "gausscode/Observables.h"
#include "gausscode/SpinLocal.h"
#include "gausscode/Symmetry.h"

namespace gausscode {

namespace {

constexpr int kMaxDim = 5;

using Clock = std::chrono::steady_clock;

double elapsedMs(Clock::time_point a, Clock::time_point b) {
  return std::chrono::duration<double, std::milli>(b - a).count();
}

std::string systemName(int particles) {
  if (particles == 2)
    return "deuteron";
  if (particles == 3)
    return "triton";
  if (particles == 4)
    return "alpha";
  if (particles == 5)
    return "n-alpha";
  if (particles == 6)
    return "a6";
  throw std::invalid_argument("The nucleus solver supports A=2..6");
}

void validateTraps(const std::vector<double> &traps, int levels,
                   double cutoff) {
  if (traps.empty())
    throw std::invalid_argument("Trap energies must be finite and nonnegative");
  for (double h : traps)
    if (!std::isfinite(h) || h < 0)
      throw std::invalid_argument(
          "Trap energies must be finite and nonnegative");
  if (levels < 1 || !(cutoff > 0 && cutoff < 1))
    throw std::invalid_argument(
        "Use a positive level count and a cutoff between zero and one");
}

void requirePositiveTraps(const std::vector<double> &traps,
                          const char *message) {
  for (double h : traps)
    if (h == 0.0)
      throw std::invalid_argument(message);
}

void requireSu4(const Interaction &force, const char *message) {
  if (force.kind == "spin-local")
    throw std::invalid_argument(message);
}

void requireAlphaBasis(const Basis &alphaBasis) {
  if (alphaBasis.particles != 4 || alphaBasis.dim != 3 ||
      (int)alphaBasis.widths.size() != alphaBasis.shapes * 9 ||
      (int)alphaBasis.directions.size() != alphaBasis.shapes * 3)
    throw std::invalid_argument(
        "the alpha reference basis must hold A=4 shapes");
}

struct Problem {
  int particles{0};
  int ell{0};
  MetricMap map;
  std::vector<double> kinetic, potential, rho; // canonical rank x rank
  std::vector<double> proton; // canonical proton insertion (A=3 spin-local)
  bool hasProton{false};
  PrimitiveOperators primitive; // kept when states requested
};

Problem canonicalProblem(int particles, const PrimitiveOperators &ops,
                         const std::vector<double> *proton, int ell,
                         double cutoff, double diagonalFloor,
                         const std::vector<double> *primitiveScale,
                         bool keepPrimitive, SolveTimings &tm) {
  const auto t2 = Clock::now();
  std::vector<std::vector<double>> operands = {ops.kinetic, ops.potential,
                                               ops.rho};
  if (proton)
    operands.push_back(*proton);
  CanonicalResult can =
      canonicalize(ops.norm, operands, cutoff, diagonalFloor, primitiveScale);
  const auto t3 = Clock::now();
  tm.metricMs += elapsedMs(t2, t3);
  Problem p;
  p.particles = particles;
  p.ell = ell;
  p.map = std::move(can.map);
  p.kinetic = std::move(can.operators[0]);
  p.potential = std::move(can.operators[1]);
  p.rho = std::move(can.operators[2]);
  if (proton) {
    p.proton = std::move(can.operators[3]);
    p.hasProton = true;
  }
  if (keepPrimitive)
    p.primitive = ops;
  return p;
}

Problem buildProblem(int particles, const Basis &basis,
                     const Interaction &force, int ell, double cutoff,
                     double diagonalFloor,
                     const std::vector<double> *primitiveScale,
                     bool keepPrimitive, SolveTimings &tm) {
  const auto t0 = Clock::now();
  const Slots slots = spatialMatrices(particles, basis, force);
  const auto t1 = Clock::now();
  const PrimitiveOperators ops = spatialOperators(slots, force, ell);
  const auto t2 = Clock::now();
  tm.assemblyMs += elapsedMs(t0, t1);
  tm.operatorsMs += elapsedMs(t1, t2);
  return canonicalProblem(particles, ops, nullptr, ell, cutoff, diagonalFloor,
                          primitiveScale, keepPrimitive, tm);
}

// Spin-local A=3,4 path (spin_local.build_matrices and
// solver.spin_operators): X/R units are restored with K/R^2 for T and R^2
// for rho^2 and the triton proton insertion ([eq:spin-units]).
Problem spinProblem(int particles, const Basis &basis, const Interaction &force,
                    double cutoff, double diagonalFloor, bool keepPrimitive,
                    SolveTimings &tm) {
  const auto t0 = Clock::now();
  const SpinMatrices m = buildSpinMatrices(particles, basis);
  const auto t1 = Clock::now();
  const double r2 = force.rangeFm * force.rangeFm;
  const size_t size = m.overlap.size();
  PrimitiveOperators ops;
  ops.norm = m.overlap;
  ops.kinetic.resize(size);
  ops.potential.resize(size);
  ops.rho.resize(size);
  for (size_t k = 0; k < size; ++k) {
    ops.kinetic[k] = kK / r2 * m.kinetic[k];
    ops.rho[k] = r2 * m.rho[k];
    ops.potential[k] =
        force.strengthMev * m.central[k] + force.spinMev * m.spin[k];
  }
  std::vector<double> proton;
  if (particles == 3) {
    proton.resize(size);
    for (size_t k = 0; k < size; ++k)
      proton[k] = r2 * m.proton[k];
  }
  const auto t2 = Clock::now();
  tm.assemblyMs += elapsedMs(t0, t1);
  tm.operatorsMs += elapsedMs(t1, t2);
  return canonicalProblem(particles, ops, particles == 3 ? &proton : nullptr, 0,
                          cutoff, diagonalFloor, nullptr, keepPrimitive, tm);
}

// Solve the retained Hamiltonian T + V + h0^2 rho^2/(2K) for each trap
// ([eq:H], [eq:ritz]) and append its levels (and retained states).
void projectProblem(const Problem &p, const std::string &system,
                    const std::string &channel, const Basis &basis,
                    const std::vector<double> &traps, int levels,
                    const std::vector<double> *grounds, SolveResult &result,
                    std::vector<RetainedState> *states, SolveTimings &tm) {
  const auto t0 = Clock::now();
  const int A = p.particles, rank = p.map.rank;
  const double *T = p.kinetic.data(), *V = p.potential.data();
  const double *R = p.rho.data();
  for (size_t t = 0; t < traps.size(); ++t) {
    const double h0 = traps[t];
    const double cTrap = h0 * h0 / (2.0 * kK);
    std::vector<double> H((size_t)rank * rank);
    for (int r = 0; r < rank; ++r)
      for (int c = 0; c < rank; ++c)
        H[(size_t)c * rank + r] = T[(size_t)r * rank + c] +
                                  V[(size_t)r * rank + c] +
                                  cTrap * R[(size_t)r * rank + c];
    std::vector<double> w(rank);
    const lapack_int info = LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'V', 'L', rank,
                                           H.data(), rank, w.data());
    if (info != 0)
      throw std::runtime_error("LAPACKE_dsyevd failed in solve");
    for (int i = 0; i < levels; ++i) {
      const double *z = &H[(size_t)i * rank]; // eigenvector i (column i)
      double r2 = 0.0;
      for (int a = 0; a < rank; ++a) {
        double s = 0.0;
        for (int b = 0; b < rank; ++b)
          s += R[(size_t)a * rank + b] * z[b];
        r2 += z[a] * s;
      }
      r2 /= A;
      double p2 = r2;
      if (p.hasProton) {
        double val = 0.0;
        for (int a = 0; a < rank; ++a) {
          double s = 0.0;
          for (int b = 0; b < rank; ++b)
            s += p.proton[(size_t)a * rank + b] * z[b];
          val += z[a] * s;
        }
        p2 = val;
      }
      LevelRow row;
      row.system = system;
      row.channel = channel;
      row.h0Mev = h0;
      row.index = i;
      row.shapes = basis.shapes;
      row.rank = rank;
      row.energyMev = w[i];
      row.matterRadiusFm = std::sqrt(std::max(0.0, r2));
      if (A <= 4) {
        const int protons = A == 4 ? 2 : 1;
        const double pp = std::sqrt(std::max(0.0, p2));
        row.pointProtonRadiusFm = pp;
        row.chargeRadiusFm = oneBodyChargeRadius(pp, protons, A - protons);
      }
      if (grounds) {
        row.alphaEnergyMev = (*grounds)[t];
        row.relativeEnergyMev = w[i] - (*grounds)[t];
      }
      result.levels.push_back(row);
      if (states) {
        RetainedState st;
        st.system = system;
        st.channel = channel;
        st.h0Mev = h0;
        st.index = i;
        st.energyMev = w[i];
        st.map = p.map;
        st.z.assign(z, z + rank);
        const int n = p.map.inputShapes;
        st.c.assign(n, 0.0);
        for (int a = 0; a < n; ++a)
          for (int k = 0; k < rank; ++k)
            st.c[a] += p.map.C[(size_t)a * rank + k] * z[k];
        // Generalized residual with the primitive metric and Hamiltonian.
        const PrimitiveOperators &ops = p.primitive;
        double hc2 = 0.0, nc2 = 0.0, res2 = 0.0;
        for (int a = 0; a < n; ++a) {
          double hc = 0.0, nc = 0.0;
          for (int b = 0; b < n; ++b) {
            hc += (ops.kinetic[(size_t)a * n + b] +
                   ops.potential[(size_t)a * n + b] +
                   cTrap * ops.rho[(size_t)a * n + b]) *
                  st.c[b];
            nc += ops.norm[(size_t)a * n + b] * st.c[b];
          }
          hc2 += hc * hc;
          nc2 += nc * nc;
          const double r = hc - w[i] * nc;
          res2 += r * r;
        }
        const double scale = std::sqrt(hc2) + std::fabs(w[i]) * std::sqrt(nc2);
        st.residual = scale > 0.0 ? std::sqrt(res2) / scale : 0.0;
        states->push_back(std::move(st));
      }
    }
  }
  tm.solveMs += elapsedMs(t0, Clock::now());
}

// Alpha ground energy per trap (solver.cluster_core). With trapWidths
// (A=6) oscillator-matched widths h0/K I are appended for each distinct
// trap ([eq:six-trap]); the direction repeats the first alpha shape.
std::vector<double> alphaGrounds(const std::vector<double> &traps,
                                 const Interaction &force,
                                 const Basis &alphaBasis, double cutoff,
                                 bool trapWidths, SolveTimings &tm) {
  requireAlphaBasis(alphaBasis);
  const auto t0 = Clock::now();
  Basis basis = alphaBasis;
  if (trapWidths) {
    std::vector<double> unique = traps;
    std::sort(unique.begin(), unique.end());
    unique.erase(std::unique(unique.begin(), unique.end()), unique.end());
    for (double h0 : unique) {
      for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
          basis.widths.push_back(a == b ? h0 / kK : 0.0);
      for (int k = 0; k < 3; ++k)
        basis.directions.push_back(alphaBasis.directions[k]);
    }
    basis.shapes += (int)unique.size();
  }
  SolveTimings ignored;
  const Problem p =
      buildProblem(4, basis, force, 0, cutoff, 0.0, nullptr, false, ignored);
  const int rank = p.map.rank;
  std::vector<double> grounds;
  grounds.reserve(traps.size());
  for (double h0 : traps) {
    const double cTrap = h0 * h0 / (2.0 * kK);
    std::vector<double> A((size_t)rank * rank);
    for (int r = 0; r < rank; ++r)
      for (int c = 0; c < rank; ++c)
        A[(size_t)c * rank + r] = p.kinetic[(size_t)r * rank + c] +
                                  p.potential[(size_t)r * rank + c] +
                                  cTrap * p.rho[(size_t)r * rank + c];
    std::vector<double> w(rank);
    if (LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'N', 'L', rank, A.data(), rank,
                       w.data()) != 0)
      throw std::runtime_error("LAPACKE_dsyevd failed in alphaGrounds");
    grounds.push_back(w[0]);
  }
  tm.alphaMs += elapsedMs(t0, Clock::now());
  return grounds;
}

// det(2B)^(3/4) of a d x d SPD width ([eq:primitive-norm]).
double primitiveNormalization(const double *B, int d) {
  std::vector<double> L((size_t)d * d, 0.0);
  for (int r = 0; r < d; ++r)
    for (int c = 0; c < d; ++c)
      L[(size_t)c * d + r] = 2.0 * B[(size_t)r * d + c];
  if (LAPACKE_dpotrf(LAPACK_COL_MAJOR, 'L', d, L.data(), d) != 0)
    throw std::runtime_error("LAPACKE_dpotrf failed on a primitive width");
  double det = 1.0;
  for (int k = 0; k < d; ++k) {
    const double piv = L[(size_t)k * d + k];
    det *= piv * piv;
  }
  return std::pow(det, 0.75);
}

} // namespace

Slots spatialMatrices(int particles, const Basis &basis,
                      const Interaction &force, bool reducePermutations) {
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
  const auto transforms = permutationTransforms(geo, sw.labels);
  std::vector<double> rotated((size_t)n * np * d * d);
  std::vector<double> vectors((size_t)n * np * d);
  for (int i = 0; i < n; ++i) {
    const double *Bi = &basis.widths[(size_t)i * d * d];
    const double *vi = &basis.directions[(size_t)i * d];
    for (int p = 0; p < np; ++p) {
      const double *T = &transforms[((size_t)p * d) * d];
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
  KetLists kl;
  if (reducePermutations) {
    kl = ketLists(A, n, basis.widths);
  } else {
    kl.offsets.resize((size_t)n + 1);
    for (int j = 0; j <= n; ++j)
      kl.offsets[j] = j * np;
    kl.entries.resize((size_t)n * np);
    std::iota(kl.entries.begin(), kl.entries.end(), 0);
    kl.weights.resize((size_t)n * np);
    for (int j = 0; j < n; ++j)
      for (int p = 0; p < np; ++p)
        kl.weights[(size_t)j * np + p] = sw.weights[p];
  }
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
                                    const Interaction &force, int ell) {
  if (ell != 0 && ell != 1)
    throw std::invalid_argument("ell must be 0 or 1");
  const int base = 4 * ell;
  const size_t size = (size_t)slots.shapes * slots.shapes;
  PrimitiveOperators out;
  const double *norm = slots.slot(base);
  const double *kinetic = slots.slot(base + 1);
  const double *interaction = slots.slot(base + 2);
  const double *rho = slots.slot(base + 3);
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
                         SolveTimings *timings,
                         std::vector<RetainedState> *states) {
  if (particles < 2 || particles > 4)
    throw std::invalid_argument(
        "solveNucleus supports A=2..4 (use solveNalpha or solveA6)");
  validateTraps(traps, levels, cutoff);
  SolveTimings local;
  SolveTimings &tm = timings ? *timings : local;
  Problem p;
  if (force.kind == "spin-local") {
    if (particles < 3)
      throw std::invalid_argument(
          "The spin-local solver supports A=3,4; the deuteron uses the "
          "central combinations");
    p = spinProblem(particles, basis, force, cutoff, diagonalFloor,
                    states != nullptr, tm);
  } else {
    p = buildProblem(particles, basis, force, 0, cutoff, diagonalFloor,
                     primitiveScale, states != nullptr, tm);
  }
  if (levels > p.map.rank)
    throw std::invalid_argument(std::to_string(levels) +
                                " levels requested but the retained rank is " +
                                std::to_string(p.map.rank));
  SolveResult result;
  result.rank = p.map.rank;
  projectProblem(p, systemName(particles), channel, basis, traps, levels,
                 nullptr, result, states, tm);
  return result;
}

SolveResult solveNalpha(const std::vector<double> &traps,
                        const Interaction &force, const Basis &basis,
                        const Basis &alphaBasis, int levels, double cutoff,
                        const std::string &channel, SolveTimings *timings,
                        std::vector<RetainedState> *states) {
  validateTraps(traps, levels, cutoff);
  requirePositiveTraps(traps,
                       "The n-alpha spectrum requires a positive trap energy");
  requireSu4(force, "The n-alpha symmetry projection requires the SU(4) force");
  if (channel != "S" && channel != "P" && channel != "both")
    throw std::invalid_argument("Use channel S, P, or both");
  if (basis.particles != 5 || basis.dim != 4)
    throw std::invalid_argument("the n-alpha basis must hold A=5 shapes");
  SolveTimings local;
  SolveTimings &tm = timings ? *timings : local;
  const std::vector<double> grounds =
      alphaGrounds(traps, force, alphaBasis, cutoff, false, tm);
  SolveResult result;
  std::vector<LevelRow> rows;
  std::vector<RetainedState> stateRows;
  for (const std::string &name : {"S", "P"}) {
    if (channel != "both" && channel != name)
      continue;
    const int ell = name == "S" ? 0 : 1;
    const Problem p = buildProblem(5, basis, force, ell, cutoff, 0.0, nullptr,
                                   states != nullptr, tm);
    if (levels > p.map.rank)
      throw std::invalid_argument(
          std::to_string(levels) +
          " levels requested but the retained rank is " +
          std::to_string(p.map.rank));
    result.rank = p.map.rank;
    SolveResult part;
    std::vector<RetainedState> partStates;
    projectProblem(p, "n-alpha", name, basis, traps, levels, &grounds, part,
                   states ? &partStates : nullptr, tm);
    rows.insert(rows.end(), part.levels.begin(), part.levels.end());
    if (states)
      stateRows.insert(stateRows.end(), partStates.begin(), partStates.end());
  }
  // solver.solve_nalpha returns rows sorted by (h0, channel == "P", index).
  std::vector<size_t> order(rows.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
    if (rows[a].h0Mev != rows[b].h0Mev)
      return rows[a].h0Mev < rows[b].h0Mev;
    const bool pa = rows[a].channel == "P", pb = rows[b].channel == "P";
    if (pa != pb)
      return !pa;
    return rows[a].index < rows[b].index;
  });
  for (size_t k : order) {
    result.levels.push_back(rows[k]);
    if (states)
      states->push_back(stateRows[k]);
  }
  return result;
}

SolveResult solveA6(const std::vector<double> &traps, const Interaction &force,
                    const Basis &basis, const Basis &alphaBasis, int levels,
                    double cutoff, SolveTimings *timings,
                    std::vector<RetainedState> *states) {
  validateTraps(traps, levels, cutoff);
  requirePositiveTraps(
      traps, "The A=6 trapped solver requires positive trap energies");
  requireSu4(force, "The A=6 [42] spatial projection requires an SU(4) force");
  if (basis.particles != 6 || basis.dim != 5)
    throw std::invalid_argument("the A=6 basis must hold A=6 shapes");
  SolveTimings local;
  SolveTimings &tm = timings ? *timings : local;
  const std::vector<double> grounds =
      alphaGrounds(traps, force, alphaBasis, cutoff, true, tm);
  std::vector<double> scale(basis.shapes);
  for (int j = 0; j < basis.shapes; ++j)
    scale[j] = primitiveNormalization(
        &basis.widths[(size_t)j * basis.dim * basis.dim], basis.dim);
  const Problem p = buildProblem(6, basis, force, 0, cutoff, 1e-8, &scale,
                                 states != nullptr, tm);
  if (levels > p.map.rank)
    throw std::invalid_argument(std::to_string(levels) +
                                " levels requested but the retained rank is " +
                                std::to_string(p.map.rank));
  SolveResult result;
  result.rank = p.map.rank;
  projectProblem(p, "a6", "0+ [42]", basis, traps, levels, &grounds, result,
                 states, tm);
  return result;
}

} // namespace gausscode
