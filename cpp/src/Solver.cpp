#include "gausscode/Solver.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <stdexcept>

#include <lapacke.h>

#include "gausscode/Geometry.h"
#include "gausscode/Momentum.h"
#include "gausscode/MultiForce.h"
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
                   double overlapTolerance) {
  if (traps.empty())
    throw std::invalid_argument("Trap energies must be finite and nonnegative");
  for (double h : traps)
    if (!std::isfinite(h) || h < 0)
      throw std::invalid_argument(
          "Trap energies must be finite and nonnegative");
  if (levels < 1 || !(overlapTolerance > 0 && overlapTolerance < 1))
    throw std::invalid_argument("Use a positive level count and an overlap "
                                "tolerance between zero and one");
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
                         double overlapTolerance, double diagonalFloor,
                         const std::vector<double> *primitiveScale,
                         bool keepPrimitive, SolveTimings &tm) {
  const auto t2 = Clock::now();
  std::vector<std::vector<double>> operands = {ops.kinetic, ops.potential,
                                               ops.rho};
  if (proton)
    operands.push_back(*proton);
  CanonicalResult can = canonicalize(ops.norm, operands, overlapTolerance,
                                     diagonalFloor, primitiveScale);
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
                     const Interaction &force, int ell, double overlapTolerance,
                     double diagonalFloor,
                     const std::vector<double> *primitiveScale,
                     bool keepPrimitive, SolveTimings &tm,
                     const PhysConst &physConst) {
  const auto t0 = Clock::now();
  const Slots slots = spatialMatrices(particles, basis, force);
  const auto t1 = Clock::now();
  PrimitiveOperators ops = spatialOperators(slots, force, ell, physConst);
  if (!force.terms.empty()) {
    // Many-body Gaussian separable projectors (plan sec. 5 P3):
    // V = g_pair V_2/g + sum_t g_t V_b(t)/g_t ([eq:multi-sep-force]).
    const MultiForceSlots multi = multiForceMatrices(particles, basis, force);
    for (size_t ti = 0; ti < force.terms.size(); ++ti) {
      const auto &M = multi.matrices[ti][ell == 0 ? 0 : 1];
      const double g = force.terms[ti].strengthMev;
      for (size_t k = 0; k < ops.potential.size(); ++k)
        ops.potential[k] += g * M[k];
    }
  }
  if (force.nn || !force.nnTable.empty()) {
    if (ell != 0)
      throw std::invalid_argument(
          "the NN table potential enters the L=0 pair channel only (P4a)");
    std::shared_ptr<const NNTable> nn = force.nn;
    if (!nn)
      nn = std::make_shared<NNTable>(readNNTable(force.nnTable));
    // SU(4) L=0 basis: the symmetric spin-isospin pair is (s,t)=(1,0),
    // so the pair S-wave block is the 3S1 S-S component.
    const std::vector<double> vNN =
        momentumPairOperator(particles, basis, *nn, NNBlock::S3S1);
    for (size_t k = 0; k < ops.potential.size(); ++k)
      ops.potential[k] += vNN[k];
  }
  const auto t2 = Clock::now();
  tm.assemblyMs += elapsedMs(t0, t1);
  tm.operatorsMs += elapsedMs(t1, t2);
  return canonicalProblem(particles, ops, nullptr, ell, overlapTolerance,
                          diagonalFloor, primitiveScale, keepPrimitive, tm);
}

// Spin-local A=3,4 path (spin_local.build_matrices and
// solver.spin_operators): X/R units are restored with K/R^2 for T and R^2
// for rho^2 and the triton proton insertion ([eq:spin-units]).
Problem spinProblem(int particles, const Basis &basis, const Interaction &force,
                    double overlapTolerance, double diagonalFloor,
                    bool keepPrimitive, SolveTimings &tm,
                    const PhysConst &physConst) {
  const auto t0 = Clock::now();
  SpinMatrices m = buildSpinMatrices(particles, basis);
  const auto t1 = Clock::now();
  const double r2 = force.rangeFm * force.rangeFm;
  const size_t size = m.overlap.size();
  PrimitiveOperators ops;
  ops.norm = std::move(m.overlap);
  ops.kinetic.resize(size);
  ops.potential.resize(size);
  ops.rho.resize(size);
  for (size_t k = 0; k < size; ++k) {
    ops.kinetic[k] = physConst.K() / r2 * m.kinetic[k];
    ops.rho[k] = r2 * m.rho[k];
    ops.potential[k] =
        force.strengthMev * m.central[k] + force.spinMev * m.spin[k];
  }
  if (force.nn || !force.nnTable.empty()) {
    std::shared_ptr<const NNTable> nn = force.nn;
    if (!nn)
      nn = std::make_shared<NNTable>(readNNTable(force.nnTable));
    const std::vector<double> vNN =
        momentumSpinLocalPotential(particles, basis, *nn, force.rangeFm);
    for (size_t k = 0; k < size; ++k)
      ops.potential[k] += vNN[k];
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
                          overlapTolerance, diagonalFloor, nullptr,
                          keepPrimitive, tm);
}

// Column-major retained Hamiltonian T + V + cTrap*rho (rank x rank).
std::vector<double> assembleHamiltonian(const Problem &p, double cTrap) {
  const int r = p.map.rank;
  const double *T = p.kinetic.data(), *V = p.potential.data();
  const double *R = p.rho.data();
  std::vector<double> H((size_t)r * r);
  for (int c = 0; c < r; ++c)
    for (int row = 0; row < r; ++row)
      H[(size_t)c * r + row] = T[(size_t)row * r + c] + V[(size_t)row * r + c] +
                               cTrap * R[(size_t)row * r + c];
  return H;
}

// Lowest `count` eigenpairs of the symmetric column-major Hamiltonian H
// with LAPACKE_dsyevr range 'I' (as Python's eigh(subset_by_index)).
// values[k] and vectors[k*rank + i] (component i of eigenvector k).
void denseLowest(const std::vector<double> &Hcol, int rank, int count,
                 std::vector<double> &values, std::vector<double> &vectors) {
  if (count < 1 || count > rank)
    throw std::invalid_argument("invalid eigenvalue count");
  std::vector<double> A = Hcol;
  values.assign(count, 0.0);
  vectors.assign((size_t)rank * count, 0.0);
  std::vector<lapack_int> isuppz((size_t)2 * rank);
  lapack_int m = 0;
  const lapack_int info = LAPACKE_dsyevr(
      LAPACK_COL_MAJOR, 'V', 'I', 'L', rank, A.data(), rank, 0.0, 0.0, 1, count,
      0.0, &m, values.data(), vectors.data(), rank, isuppz.data());
  if (info != 0 || m != count)
    throw std::runtime_error("LAPACKE_dsyevr failed in the retained solve");
}

double lowestEigenvalue(const std::vector<double> &Hcol, int rank) {
  std::vector<double> A = Hcol;
  double w[1] = {0.0}, z[1] = {0.0};
  lapack_int m = 0;
  std::vector<lapack_int> isuppz((size_t)2 * rank);
  const lapack_int info =
      LAPACKE_dsyevr(LAPACK_COL_MAJOR, 'N', 'I', 'L', rank, A.data(), rank, 0.0,
                     0.0, 1, 1, 0.0, &m, w, z, 1, isuppz.data());
  if (info != 0 || m != 1)
    throw std::runtime_error("LAPACKE_dsyevr failed in alphaGrounds");
  return w[0];
}

void applyCanonical(const double *T, const double *V, const double *R, int rank,
                    double cTrap, const std::vector<double> &z,
                    std::vector<double> &out) {
  out.assign(rank, 0.0);
  for (int i = 0; i < rank; ++i) {
    double s = 0.0;
    const size_t row = (size_t)i * rank;
    for (int j = 0; j < rank; ++j)
      s += (T[row + j] + V[row + j] + cTrap * R[row + j]) * z[j];
    out[i] = s;
  }
}

struct LanczosResult {
  std::vector<double> values;
  std::vector<double> vectors; // count x rank row-major
  std::vector<double> residuals;
  bool converged{false};
  int products{0};
  int restarts{0};
};

// Thick-restart Lanczos with explicit double Gram-Schmidt
// reorthogonalization on the streamed product T + V + cTrap*rho (plan
// sec. 4 P2): lowest `count` roots, relative residual tolerance.
LanczosResult lanczosLowest(const double *T, const double *V, const double *R,
                            int rank, double cTrap, int count,
                            const EigenOptions &opt) {
  if (count < 1 || count > rank)
    throw std::invalid_argument("invalid eigenvalue count");
  if (!(opt.tolerance > 0.0))
    throw std::invalid_argument("lanczos tolerance must be positive");
  LanczosResult out;
  int maxDim = opt.restartDimension > 0 ? opt.restartDimension
                                        : std::max(count + 16, 4 * count + 48);
  maxDim = std::min(rank, std::max(count + 1, maxDim));
  const long long maxProducts = opt.maxProducts > 0
                                    ? opt.maxProducts
                                    : std::max<long long>(500, 40LL * rank);

  auto normalize = [](std::vector<double> &z) {
    double s = 0.0;
    for (double v : z)
      s += v * v;
    s = std::sqrt(s);
    if (s > 0.0)
      for (double &v : z)
        v /= s;
    return s;
  };
  auto orthogonalize = [&](std::vector<double> &w,
                           const std::vector<std::vector<double>> &basis) {
    for (int pass = 0; pass < 2; ++pass)
      for (const auto &vi : basis) {
        double d = 0.0;
        for (size_t a = 0; a < w.size(); ++a)
          d += vi[a] * w[a];
        for (size_t a = 0; a < w.size(); ++a)
          w[a] -= d * vi[a];
      }
  };
  std::uint64_t state = 0x9E3779B97F4A7C15ULL;
  auto fillRandom = [&](std::vector<double> &z) {
    for (double &v : z) {
      state = state * 6364136223846793005ULL + 1442695040888963407ULL;
      v = (double)((state >> 11) & 0xfffff) / 1048576.0 - 0.5;
    }
  };

  const int hdim = maxDim + 1;
  std::vector<std::vector<double>> bases;
  bases.reserve(maxDim + 1);
  std::vector<double> H((size_t)hdim * hdim, 0.0);
  std::vector<double> v0(rank);
  fillRandom(v0);
  normalize(v0);
  bases.push_back(v0);
  int dim = 1;
  int restarts = 0;
  int products = 0;
  std::vector<double> theta, eigvec;
  double lastBeta = 0.0;
  bool deflated = false;
  bool converged = false;
  std::vector<double> nextVector;

  while (true) {
    // Expand the basis to maxDim (or until an invariant subspace).
    deflated = false;
    while (true) {
      std::vector<double> w(rank);
      applyCanonical(T, V, R, rank, cTrap, bases[dim - 1], w);
      ++products;
      std::vector<double> c(dim, 0.0);
      for (int pass = 0; pass < 2; ++pass)
        for (int i = 0; i < dim; ++i) {
          double d = 0.0;
          const auto &vi = bases[i];
          for (int a = 0; a < rank; ++a)
            d += vi[a] * w[a];
          c[i] += d;
          for (int a = 0; a < rank; ++a)
            w[a] -= d * vi[a];
        }
      for (int i = 0; i < dim; ++i)
        H[(size_t)i * hdim + (dim - 1)] = H[(size_t)(dim - 1) * hdim + i] =
            c[i];
      double beta2 = 0.0;
      for (double x : w)
        beta2 += x * x;
      const double beta = std::sqrt(beta2);
      lastBeta = beta;
      const double tiny = 1e-12 * (1.0 + std::fabs(c[dim - 1]));
      if (beta > tiny) {
        for (double &x : w)
          x /= beta;
        nextVector = w;
        if (dim < maxDim) {
          bases.push_back(w);
          ++dim;
          continue;
        }
        break; // basis full; w is the next residual direction
      }
      deflated = true;
      break;
    }
    // Diagonalize the projected matrix (size dim, symmetric).
    {
      std::vector<double> Acol((size_t)dim * dim);
      for (int c = 0; c < dim; ++c)
        for (int r = 0; r < dim; ++r)
          Acol[(size_t)c * dim + r] = H[(size_t)r * hdim + c];
      theta.assign(dim, 0.0);
      if (LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'V', 'L', dim, Acol.data(), dim,
                         theta.data()) != 0)
        throw std::runtime_error("LAPACKE_dsyevd failed in lanczosLowest");
      eigvec = std::move(Acol); // Y(i,k) = eigvec[k*dim + i]
    }
    auto Y = [&](int i, int k) { return eigvec[(size_t)k * dim + i]; };
    converged = true;
    for (int k = 0; k < count; ++k) {
      const double est = std::fabs(lastBeta * Y(dim - 1, k));
      if (est > opt.tolerance * std::max(1.0, std::fabs(theta[k])))
        converged = false;
    }
    if (converged || restarts >= opt.maxRestarts || products >= maxProducts)
      break;
    // Thick restart: keep Ritz vectors 0..keep-1 and the residual direction.
    int keep = std::min(dim - 1, std::max(count + 8, (3 * dim) / 4));
    keep = std::max(keep, std::min(count, dim - 1));
    std::vector<std::vector<double>> kept;
    kept.reserve(keep);
    for (int k = 0; k < keep; ++k) {
      std::vector<double> u(rank, 0.0);
      for (int i = 0; i < dim; ++i) {
        const double y = Y(i, k);
        for (int a = 0; a < rank; ++a)
          u[a] += bases[i][a] * y;
      }
      normalize(u);
      kept.push_back(std::move(u));
    }
    std::fill(H.begin(), H.end(), 0.0);
    for (int k = 0; k < keep; ++k)
      H[(size_t)k * hdim + k] = theta[k];
    std::vector<double> start;
    if (!deflated && !nextVector.empty()) {
      start = nextVector;
      orthogonalize(start, kept);
      if (normalize(start) <= 1e-12) {
        start.assign(rank, 0.0);
        fillRandom(start);
        orthogonalize(start, kept);
        normalize(start);
      }
    } else {
      start.assign(rank, 0.0);
      fillRandom(start);
      orthogonalize(start, kept);
      normalize(start);
    }
    bases = std::move(kept);
    bases.push_back(std::move(start));
    dim = keep + 1;
    ++restarts;
  }

  // Ritz vectors of the requested roots and their actual residuals.
  out.values.assign(theta.begin(), theta.begin() + count);
  out.vectors.assign((size_t)rank * count, 0.0);
  out.residuals.assign(count, 0.0);
  for (int k = 0; k < count; ++k) {
    std::vector<double> u(rank, 0.0);
    for (int i = 0; i < dim; ++i) {
      const double y = eigvec[(size_t)k * dim + i];
      for (int a = 0; a < rank; ++a)
        u[a] += bases[i][a] * y;
    }
    normalize(u);
    for (int a = 0; a < rank; ++a)
      out.vectors[(size_t)k * rank + a] = u[a];
    std::vector<double> w(rank);
    applyCanonical(T, V, R, rank, cTrap, u, w);
    ++products;
    double r2 = 0.0, w2 = 0.0, u2 = 0.0;
    for (int a = 0; a < rank; ++a) {
      const double d = w[a] - theta[k] * u[a];
      r2 += d * d;
      w2 += w[a] * w[a];
      u2 += u[a] * u[a];
    }
    const double scale = std::sqrt(w2) + std::fabs(theta[k]) * std::sqrt(u2);
    out.residuals[k] = scale > 0.0 ? std::sqrt(r2) / scale : 0.0;
  }
  out.converged = converged;
  out.products = products;
  out.restarts = restarts;
  return out;
}

// Solve the retained Hamiltonian at each trap and append its levels (and
// retained states). The dense path uses dsyevr on the lowest `levels`
// roots; the Lanczos path streams T z + V z + cTrap*rho z without forming
// the Hamiltonian and falls back to dense after reporting nonconvergence.
void projectProblem(const Problem &p, const std::string &system,
                    const std::string &channel, const Basis &basis,
                    const std::vector<double> &traps, int levels,
                    const std::vector<double> *grounds, SolveResult &result,
                    std::vector<RetainedState> *states,
                    const EigenOptions &eigen, EigensolveInfo *info,
                    SolveTimings &tm, const PhysConst &physConst) {
  const auto t0 = Clock::now();
  const int A = p.particles, rank = p.map.rank;
  const double *T = p.kinetic.data(), *V = p.potential.data();
  const double *R = p.rho.data();
  for (size_t t = 0; t < traps.size(); ++t) {
    const double h0 = traps[t];
    const double cTrap = h0 * h0 / (2.0 * physConst.K());
    std::vector<double> values, vectors;
    if (eigen.solver == EigenSolver::Lanczos) {
      const auto l0 = Clock::now();
      const LanczosResult lr =
          lanczosLowest(T, V, R, rank, cTrap, levels, eigen);
      const auto l1 = Clock::now();
      if (info) {
        info->products += lr.products;
        info->restarts += lr.restarts;
        info->totalMs += elapsedMs(l0, l1);
        if ((int)info->residuals.size() < levels)
          info->residuals.resize(levels, 0.0);
        for (int k = 0; k < levels; ++k)
          info->residuals[k] = std::max(info->residuals[k], lr.residuals[k]);
        info->converged = info->converged && lr.converged;
      }
      values = lr.values;
      vectors = lr.vectors;
      if (!lr.converged) {
        const std::vector<double> Hcol = assembleHamiltonian(p, cTrap);
        denseLowest(Hcol, rank, levels, values, vectors);
        if (info)
          info->fellBackToDense = true;
      }
    } else {
      const std::vector<double> Hcol = assembleHamiltonian(p, cTrap);
      denseLowest(Hcol, rank, levels, values, vectors);
    }
    for (int i = 0; i < levels; ++i) {
      const double *z = &vectors[(size_t)i * rank];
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
      row.energyMev = values[i];
      row.matterRadiusFm = std::sqrt(std::max(0.0, r2));
      if (A <= 4) {
        const int protons = A == 4 ? 2 : 1;
        const double pp = std::sqrt(std::max(0.0, p2));
        row.pointProtonRadiusFm = pp;
        row.chargeRadiusFm =
            oneBodyChargeRadius(pp, protons, A - protons, physConst);
      }
      if (grounds) {
        row.alphaEnergyMev = (*grounds)[t];
        row.relativeEnergyMev = values[i] - (*grounds)[t];
      }
      result.levels.push_back(row);
      if (states) {
        RetainedState st;
        st.system = system;
        st.channel = channel;
        st.h0Mev = h0;
        st.index = i;
        st.energyMev = values[i];
        st.map = p.map;
        st.z.assign(z, z + rank);
        const int n = p.map.inputShapes;
        st.c.assign(n, 0.0);
        for (int a = 0; a < n; ++a)
          for (int k = 0; k < rank; ++k)
            st.c[a] += p.map.C[(size_t)a * rank + k] * z[k];
        // Generalized residual with the primitive metric and Hamiltonian,
        // split into the retained projection C^T (H c - E N c) and its
        // discarded-space remainder r - N C (C^T r).
        const PrimitiveOperators &ops = p.primitive;
        std::vector<double> hc(n), nc(n);
        double hc2 = 0.0, nc2 = 0.0;
        for (int a = 0; a < n; ++a) {
          double hval = 0.0, nval = 0.0;
          for (int b = 0; b < n; ++b) {
            hval += (ops.kinetic[(size_t)a * n + b] +
                     ops.potential[(size_t)a * n + b] +
                     cTrap * ops.rho[(size_t)a * n + b]) *
                    st.c[b];
            nval += ops.norm[(size_t)a * n + b] * st.c[b];
          }
          hc[a] = hval;
          nc[a] = nval;
          hc2 += hval * hval;
          nc2 += nval * nval;
        }
        const double scale =
            std::sqrt(hc2) + std::fabs(values[i]) * std::sqrt(nc2);
        double res2 = 0.0;
        std::vector<double> svec(rank, 0.0);
        std::vector<double> chc(rank, 0.0);
        for (int a = 0; a < n; ++a) {
          const double r = hc[a] - values[i] * nc[a];
          res2 += r * r;
          for (int k = 0; k < rank; ++k) {
            svec[k] += p.map.C[(size_t)a * rank + k] * r;
            chc[k] += p.map.C[(size_t)a * rank + k] * hc[a];
          }
        }
        st.residual = scale > 0.0 ? std::sqrt(res2) / scale : 0.0;
        double s2 = 0.0, chc2 = 0.0, z2 = 0.0;
        for (int k = 0; k < rank; ++k) {
          s2 += svec[k] * svec[k];
          chc2 += chc[k] * chc[k];
          z2 += z[k] * z[k];
        }
        const double rscale =
            std::sqrt(chc2) + std::fabs(values[i]) * std::sqrt(z2);
        st.retainedResidual = rscale > 0.0 ? std::sqrt(s2) / rscale : 0.0;
        std::vector<double> Cs(n, 0.0);
        for (int a = 0; a < n; ++a)
          for (int k = 0; k < rank; ++k)
            Cs[a] += p.map.C[(size_t)a * rank + k] * svec[k];
        double disc2 = 0.0;
        for (int a = 0; a < n; ++a) {
          double ncs = 0.0;
          for (int b = 0; b < n; ++b)
            ncs += ops.norm[(size_t)a * n + b] * Cs[b];
          const double d = (hc[a] - values[i] * nc[a]) - ncs;
          disc2 += d * d;
        }
        st.discardedResidual = scale > 0.0 ? std::sqrt(disc2) / scale : 0.0;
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
                                 const Basis &alphaBasis,
                                 double overlapTolerance, bool trapWidths,
                                 SolveTimings &tm, const PhysConst &physConst) {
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
          basis.widths.push_back(a == b ? h0 / physConst.K() : 0.0);
      for (int k = 0; k < 3; ++k)
        basis.directions.push_back(alphaBasis.directions[k]);
    }
    basis.shapes += (int)unique.size();
  }
  SolveTimings ignored;
  const Problem p = buildProblem(4, basis, force, 0, overlapTolerance, 0.0,
                                 nullptr, false, ignored, physConst);
  const int rank = p.map.rank;
  std::vector<double> grounds;
  grounds.reserve(traps.size());
  for (double h0 : traps) {
    const double cTrap = h0 * h0 / (2.0 * physConst.K());
    const std::vector<double> Hcol = assembleHamiltonian(p, cTrap);
    grounds.push_back(lowestEigenvalue(Hcol, rank));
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

void applyRetained(const std::vector<double> &kinetic,
                   const std::vector<double> &potential,
                   const std::vector<double> &rho, double cTrap,
                   const std::vector<double> &z, std::vector<double> &out) {
  const int rank = (int)z.size();
  const size_t sq = (size_t)rank * rank;
  if (kinetic.size() != sq || potential.size() != sq || rho.size() != sq)
    throw std::invalid_argument(
        "applyRetained: operator size does not match z");
  applyCanonical(kinetic.data(), potential.data(), rho.data(), rank, cTrap, z,
                 out);
}

KetBuffers ketBuffers(int particles, const Basis &basis,
                      bool reducePermutations) {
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
  KetBuffers out;
  out.particles = A;
  out.shapes = n;
  out.dim = d;
  out.offsets = kl.offsets;
  out.widths.resize((size_t)entries * d * d);
  out.directions.resize((size_t)entries * d);
  out.weights = kl.weights;
  for (int t = 0; t < entries; ++t) {
    const int idx = kl.entries[t];
    std::copy_n(&rotated[(size_t)idx * d * d], d * d,
                &out.widths[(size_t)t * d * d]);
    std::copy_n(&vectors[(size_t)idx * d], d, &out.directions[(size_t)t * d]);
  }
  return out;
}

Slots spatialMatrices(int particles, const Basis &basis,
                      const Interaction &force, bool reducePermutations) {
  const KetBuffers kb = ketBuffers(particles, basis, reducePermutations);
  const Geometry geo(particles);
  return runKernel(kb.dim, kb.shapes, kb.offsets, kb.widths, kb.directions,
                   kb.weights, geo.frames(), force.rangeFm, isSeparable(force));
}

PrimitiveOperators spatialOperators(const Slots &slots,
                                    const Interaction &force, int ell,
                                    const PhysConst &physConst) {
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
    out.kinetic[i] = physConst.K() * kinetic[i];
    out.potential[i] = force.strengthMev * interaction[i];
  }
  return out;
}

SolveResult solveNucleus(int particles, const std::vector<double> &traps,
                         const Interaction &force, const Basis &basis,
                         int levels, double overlapTolerance,
                         const std::string &channel, double diagonalFloor,
                         const std::vector<double> *primitiveScale,
                         SolveTimings *timings,
                         std::vector<RetainedState> *states,
                         const EigenOptions &eigen, EigensolveInfo *info,
                         const PhysConst &physConst) {
  if (particles < 2 || particles > 4)
    throw std::invalid_argument(
        "solveNucleus supports A=2..4 (use solveNalpha or solveA6)");
  validateTraps(traps, levels, overlapTolerance);
  SolveTimings local;
  SolveTimings &tm = timings ? *timings : local;
  Problem p;
  if (force.kind == "spin-local") {
    if (particles < 3)
      throw std::invalid_argument(
          "The spin-local solver supports A=3,4; the deuteron uses the "
          "central combinations");
    if (!force.terms.empty())
      throw std::invalid_argument("many-body terms require the SU(4) force");
    p = spinProblem(particles, basis, force, overlapTolerance, diagonalFloor,
                    states != nullptr, tm, physConst);
  } else {
    p = buildProblem(particles, basis, force, 0, overlapTolerance,
                     diagonalFloor, primitiveScale, states != nullptr, tm,
                     physConst);
  }
  if (levels > p.map.rank)
    throw std::invalid_argument(std::to_string(levels) +
                                " levels requested but the retained rank is " +
                                std::to_string(p.map.rank));
  SolveResult result;
  result.rank = p.map.rank;
  projectProblem(p, systemName(particles), channel, basis, traps, levels,
                 nullptr, result, states, eigen, info, tm, physConst);
  return result;
}

SolveResult solveNalpha(const std::vector<double> &traps,
                        const Interaction &force, const Basis &basis,
                        const Basis &alphaBasis, int levels,
                        double overlapTolerance, const std::string &channel,
                        SolveTimings *timings,
                        std::vector<RetainedState> *states,
                        const EigenOptions &eigen, EigensolveInfo *info,
                        const PhysConst &physConst) {
  validateTraps(traps, levels, overlapTolerance);
  requirePositiveTraps(traps,
                       "The n-alpha spectrum requires a positive trap energy");
  requireSu4(force, "The n-alpha symmetry projection requires the SU(4) force");
  if (channel != "S" && channel != "P" && channel != "both")
    throw std::invalid_argument("Use channel S, P, or both");
  if (basis.particles != 5 || basis.dim != 4)
    throw std::invalid_argument("the n-alpha basis must hold A=5 shapes");
  SolveTimings local;
  SolveTimings &tm = timings ? *timings : local;
  const std::vector<double> grounds = alphaGrounds(
      traps, force, alphaBasis, overlapTolerance, false, tm, physConst);
  SolveResult result;
  std::vector<LevelRow> rows;
  std::vector<RetainedState> stateRows;
  for (const std::string name : {"S", "P"}) {
    if (channel != "both" && channel != name)
      continue;
    const int ell = name == "S" ? 0 : 1;
    const Problem p = buildProblem(5, basis, force, ell, overlapTolerance, 0.0,
                                   nullptr, states != nullptr, tm, physConst);
    if (levels > p.map.rank)
      throw std::invalid_argument(
          std::to_string(levels) +
          " levels requested but the retained rank is " +
          std::to_string(p.map.rank));
    result.rank = p.map.rank;
    SolveResult part;
    std::vector<RetainedState> partStates;
    projectProblem(p, "n-alpha", name, basis, traps, levels, &grounds, part,
                   states ? &partStates : nullptr, eigen, info, tm, physConst);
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
                    double overlapTolerance, SolveTimings *timings,
                    std::vector<RetainedState> *states,
                    const EigenOptions &eigen, EigensolveInfo *info,
                    const PhysConst &physConst) {
  validateTraps(traps, levels, overlapTolerance);
  requirePositiveTraps(
      traps, "The A=6 trapped solver requires positive trap energies");
  requireSu4(force, "The A=6 [42] spatial projection requires an SU(4) force");
  if (basis.particles != 6 || basis.dim != 5)
    throw std::invalid_argument("the A=6 basis must hold A=6 shapes");
  SolveTimings local;
  SolveTimings &tm = timings ? *timings : local;
  const std::vector<double> grounds = alphaGrounds(
      traps, force, alphaBasis, overlapTolerance, true, tm, physConst);
  std::vector<double> scale(basis.shapes);
  for (int j = 0; j < basis.shapes; ++j)
    scale[j] = primitiveNormalization(
        &basis.widths[(size_t)j * basis.dim * basis.dim], basis.dim);
  const Problem p = buildProblem(6, basis, force, 0, overlapTolerance, 1e-8,
                                 &scale, states != nullptr, tm, physConst);
  if (levels > p.map.rank)
    throw std::invalid_argument(std::to_string(levels) +
                                " levels requested but the retained rank is " +
                                std::to_string(p.map.rank));
  SolveResult result;
  result.rank = p.map.rank;
  projectProblem(p, "a6", "0+ [42]", basis, traps, levels, &grounds, result,
                 states, eigen, info, tm, physConst);
  return result;
}

} // namespace gausscode
