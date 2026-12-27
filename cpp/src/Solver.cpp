// Native solver core: primitive operator assembly, canonical metric mapping,
// dense/Lanczos Ritz solves, radii/retained-state output and the A=2..6 system
// wrappers. Formulas are cited by CG_FewBody [eq:H],
// [eq:canonical-transform], [eq:ritz], [eq:point-proton], [eq:charge].
#include "gausscode/Solver.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <stdexcept>

#include <lapacke.h>

#include "gausscode/ClusterSpin.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Geometry.h"
#include "gausscode/Momentum.h"
#include "gausscode/MultiForce.h"
#include "gausscode/Observables.h"
#include "gausscode/Perturbation.h"
#include "gausscode/SpinLocal.h"
#include "gausscode/Symmetry.h"
#include "gausscode/TablePotential.h"

namespace gausscode {

namespace {

// Maximum intrinsic dimension d=A-1 supported by the native kernel.
constexpr int kMaxDim = 5;

using Clock = std::chrono::steady_clock;

// Wall-clock milliseconds between two steady-clock timestamps.
double elapsedMs(Clock::time_point a, Clock::time_point b) {
  return std::chrono::duration<double, std::milli>(b - a).count();
}

// CLI/CSV system label for A=2..6 (n-alpha uses the explicit label wrapper).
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

// Shared input validation: nonempty finite nonnegative trap energies,
// positive level count and a relative overlap tolerance in (0,1).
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

// Trapped cluster solvers (n-alpha, a6) need h0 > 0; a zero trap would turn
// the relative-energy subtraction into a free-space problem.
void requirePositiveTraps(const std::vector<double> &traps,
                          const char *message) {
  for (double h : traps)
    if (h == 0.0)
      throw std::invalid_argument(message);
}

// The spatial SU(4) projection of n-alpha and a6 does not support the
// spin-local force (no explicit internal spin/isospin space there).
void requireSu4(const Interaction &force, const char *message) {
  if (force.kind == "spin-local")
    throw std::invalid_argument(message);
}

// The reference alpha basis must hold A=4, d=3 shapes and matching arrays.
void requireAlphaBasis(const Basis &alphaBasis) {
  if (alphaBasis.particles != 4 || alphaBasis.dim != 3 ||
      (int)alphaBasis.widths.size() != alphaBasis.shapes * 9 ||
      (int)alphaBasis.directions.size() != alphaBasis.shapes * 3)
    throw std::invalid_argument(
        "the alpha reference basis must hold A=4 shapes");
}

// Validate an absolute projected-norm diagonal floor shared by all solvers.
void validateDiagonalFloor(double diagonalFloor, const char *what) {
  if (!(std::isfinite(diagonalFloor) && diagonalFloor >= 0.0))
    throw std::invalid_argument(std::string(what) + ": invalid diagonal floor");
}

// Canonical retained problem after operator assembly and metric mapping.
// kinetic/potential/rho (and proton for A=3 spin-local) are rank x rank
// row-major operators on orthonormal coefficients z; primitive operators are
// retained only when retained states are requested.
struct Problem {
  int particles{0};
  int ell{0};
  MetricMap map;
  std::vector<double> kinetic, potential, rho; // canonical rank x rank
  std::vector<double> proton; // canonical proton insertion (A=3 spin-local)
  bool hasProton{false};
  PrimitiveOperators primitive; // kept when states requested
};

// Transform primitive-space operators to the retained canonical space via
// canonicalize (CG_FewBody [eq:canonical-transform], [eq:ritz]). The
// operand order is kinetic, potential, rho, optional proton insertion, and
// matches the CanonicalResult vector order. keptPrimitive copies the primitive
// operators for generalized-residual diagnostics.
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

// SU(4) pair-force problem assembly for A=2..6: build rotated ket buffers
// and kernel slots (spatialMatrices), restore physical units
// (spatialOperators), add many-body projector terms and the optional P4a NN
// table, then canonicalize. The kernel is computed only once per ell.
Problem buildProblem(int particles, const Basis &basis,
                     const Interaction &force, int ell, double overlapTolerance,
                     double diagonalFloor,
                     const std::vector<double> *primitiveScale,
                     bool keepPrimitive, SolveTimings &tm,
                     const PhysConst &physConst,
                     const std::vector<double> *ketWeights = nullptr) {
  const auto t0 = Clock::now();
  if (ketWeights &&
      (!force.terms.empty() || force.nn || !force.nnTable.empty()))
    throw std::invalid_argument(
        "explicit cluster weights support the SU(4) pair force only");
  // Primitive slot matrices: kernels are computed in the raw (dropped
  // (2 pi)^(3d/2)) convention and restored in spatialOperators.
  const Slots slots =
      spatialMatrices(particles, basis, force, true, ketWeights);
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
  // P4a momentum-space NN potential: an in-memory table takes precedence over
  // the path string; only the L=0 pair channel is wired so far (P4b adds the
  // orbital/D-wave space). SU(4) [eq:nn2b-adapter] uses the 3S1 S-S block.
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
  Problem p =
      canonicalProblem(particles, ops, nullptr, ell, overlapTolerance,
                       diagonalFloor, primitiveScale, keepPrimitive, tm);
  p.map.basisHash = basisFingerprint(basis);
  return p;
}

// Spin-local A=3,4 path (spin_local.build_matrices and
// solver.spin_operators): X/R units are restored with K/R^2 for T and R^2
// for rho^2 and the triton proton insertion ([eq:spin-units]).
Problem spinProblem(int particles, const Basis &basis, const Interaction &force,
                    double overlapTolerance, double diagonalFloor,
                    bool keepPrimitive, SolveTimings &tm,
                    const PhysConst &physConst) {
  if (force.separablePair)
    throw std::invalid_argument(
        "spinProblem: separable pair H0 requires the explicit spin-isospin "
        "sector path (A=3,4 explicit sectors or alpha reference)");
  // Spin-local primitive matrices (in X/R units) and physical restoration:
  // kinetic K/R^2, rho^2 and proton insertion R^2, potential central/spin
  // strengths times the dimensionless matrices ([eq:spin-units]).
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
  // P4a spin-local NN contribution: 1S0 and 3S1 S-S blocks contracted with
  // the pair spin-isospin projectors (momentumSpinLocalPotential). The
  // physical range converts the dimensionless spin-local widths.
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
  Problem p = canonicalProblem(
      particles, ops, particles == 3 ? &proton : nullptr, 0, overlapTolerance,
      diagonalFloor, nullptr, keepPrimitive, tm);
  p.map.basisHash = basisFingerprint(basis);
  return p;
}

// Spin-dependent A=5,6 cluster path (O30): physical Gaussian bases with
// the explicit cluster internal components. Kinetic/radius/overlap and the
// central local-pair factors use the same unnormalized spatial convention
// as buildProblem; the spin-spin block comes from clusterPairBlocks.
Problem clusterSpinProblem(int particles, const Basis &basis,
                           const Interaction &force, int ell,
                           double overlapTolerance, double diagonalFloor,
                           bool keepPrimitive, SolveTimings &tm,
                           const PhysConst &physConst) {
  const auto t0 = Clock::now();
  if (particles != 5 && particles != 6)
    throw std::invalid_argument("clusterSpinProblem supports A=5,6");
  if (force.kind != "spin-local")
    throw std::invalid_argument("clusterSpinProblem requires spin-local");
  if (ell != 0 && ell != 1)
    throw std::invalid_argument("clusterSpinProblem supports ell=0,1");
  if (ell == 1 && particles != 5)
    throw std::invalid_argument("clusterSpinProblem L=1 is A=5 only");
  ClusterSpinMatrices m =
      buildClusterSpinMatrices(particles, basis, force.rangeFm, physConst, ell);
  const auto t1 = Clock::now();
  PrimitiveOperators ops;
  ops.norm = std::move(m.overlap);
  ops.kinetic = std::move(m.kinetic);
  ops.rho = std::move(m.rho);
  const size_t size = ops.norm.size();
  ops.potential.resize(size);
  for (size_t k = 0; k < size; ++k)
    ops.potential[k] =
        force.strengthMev * m.central[k] + force.spinMev * m.spin[k];
  if (!force.terms.empty()) {
    const MultiForceSlots multi = multiForceMatrices(particles, basis, force);
    const int n = basis.shapes, nint = m.components;
    const double dimFactor = particles == 5 ? 4.0 : 9.0;
    for (size_t ti = 0; ti < force.terms.size(); ++ti) {
      const std::vector<double> &M = multi.matrices[ti][ell == 0 ? 0 : 1];
      const double g = force.terms[ti].strengthMev / dimFactor;
      for (int a = 0; a < nint; ++a)
        for (int i = 0; i < n; ++i)
          for (int j = 0; j < n; ++j)
            ops.potential[(size_t)(a * n + i) * (nint * n) + (a * n + j)] +=
                g * M[(size_t)i * n + j];
    }
  }
  if (force.nn || !force.nnTable.empty()) {
    std::shared_ptr<const NNTable> nn = force.nn;
    if (!nn)
      nn = std::make_shared<NNTable>(readNNTable(force.nnTable));
    const std::vector<double> vNN =
        ell == 0 ? buildClusterPairWavePotential(particles, basis, *nn)
                 : buildClusterLinearPairWavePotential(particles, basis, *nn);
    for (size_t k = 0; k < size; ++k)
      ops.potential[k] += vNN[k];
  }
  if (force.separablePair) {
    validateSeparablePairForce(*force.separablePair);
    const std::vector<double> vSep = buildClusterSeparablePairPotential(
        particles, basis, *force.separablePair, ell);
    for (size_t k = 0; k < size; ++k)
      ops.potential[k] += vSep[k];
  }
  std::vector<double> scale;
  if (particles == 6) {
    const int n = basis.shapes;
    const int nint = m.components;
    scale.resize((size_t)nint * n);
    for (int j = 0; j < n; ++j) {
      const double f = primitiveNormalization(
          &basis.widths[(size_t)j * basis.dim * basis.dim], basis.dim);
      for (int a = 0; a < nint; ++a)
        scale[(size_t)a * n + j] = f;
    }
  }
  const auto t2 = Clock::now();
  tm.assemblyMs += elapsedMs(t0, t1);
  tm.operatorsMs += elapsedMs(t1, t2);
  Problem p = canonicalProblem(particles, ops, nullptr, ell, overlapTolerance,
                               diagonalFloor, particles == 6 ? &scale : nullptr,
                               keepPrimitive, tm);
  p.map.basisHash = basisFingerprint(basis);
  return p;
}

// O30: coupled A=5,6 cluster L=0/L=2 or L=2-only primitive problem.
// The H0 primitive matrix contains scalar/spin-local block-diagonal
// matrices, scalar many-body terms (L=0 block), S-wave L=0 tables and
// generic scalar<->quadratic / quadratic<->quadratic table pair-wave
// blocks in the phased real L=2 basis. It is returned with the H0_no_trap
// in the kinetic slot and zero potential so projectProblem adds the trap
// through the retained rho matrix.
Problem clusterOrbitalProblem(int particles, const Basis &basis0,
                              const Basis &basis2, const Interaction &force,
                              bool includeL0, double overlapTolerance,
                              bool keepPrimitive, SolveTimings &tm,
                              const PhysConst &physConst,
                              const SeparablePairForce *separable = nullptr,
                              double diagonalFloor = 0.0) {
  const auto t0 = Clock::now();
  const int A = particles, d = A - 1;
  if (A != 5 && A != 6)
    throw std::invalid_argument("clusterOrbitalProblem supports A=5,6");
  validateDiagonalFloor(diagonalFloor, "clusterOrbitalProblem");
  if (force.kind != "spin-local")
    throw std::invalid_argument("clusterOrbitalProblem requires spin-local");
  const SeparablePairForce *sepForce =
      separable ? separable
                : (force.separablePair ? &*force.separablePair : nullptr);
  if (sepForce)
    validateSeparablePairForce(*sepForce);
  const auto checkBasis = [&](const Basis &b, bool needDir) {
    if (b.particles != A || b.dim != d || b.shapes < 1 ||
        (int)b.widths.size() != b.shapes * d * d)
      throw std::invalid_argument(
          "clusterOrbitalProblem: basis dimensions do not match");
    if (needDir) {
      if ((int)b.directions.size() != b.shapes * d)
        throw std::invalid_argument(
            "clusterOrbitalProblem: quadratic L=2 basis needs directions");
      for (int s = 0; s < b.shapes; ++s) {
        double n2 = 0.0;
        for (int k = 0; k < d; ++k) {
          const double v = b.directions[(size_t)s * d + k];
          if (!std::isfinite(v))
            throw std::invalid_argument(
                "clusterOrbitalProblem: non-finite L=2 direction");
          n2 += v * v;
        }
        if (!(n2 > 0.0))
          throw std::invalid_argument(
              "clusterOrbitalProblem: L=2 directions must be nonzero");
      }
    }
  };
  checkBasis(basis2, true);
  if (includeL0)
    checkBasis(basis0, false);
  const ClusterSpinMatrices m0 =
      includeL0
          ? buildClusterSpinMatrices(A, basis0, force.rangeFm, physConst, 0)
          : ClusterSpinMatrices{};
  const ClusterSpinMatrices m2 =
      buildClusterSpinMatrices(A, basis2, force.rangeFm, physConst, 2);
  const int nint = m2.components;
  const int n0 = includeL0 ? basis0.shapes : 0;
  const int n2 = basis2.shapes;
  const int N0 = nint * n0, N2 = nint * n2;
  const int offL2 = includeL0 ? N0 : 0;
  const int Ntot = offL2 + 5 * N2;
  std::vector<double> overlap((size_t)Ntot * Ntot, 0.0);
  std::vector<double> h0((size_t)Ntot * Ntot, 0.0);
  std::vector<double> rho((size_t)Ntot * Ntot, 0.0);
  auto addBlock = [&](std::vector<double> &dst, int rowOff, int colOff,
                      int blockN, const std::vector<double> &local) {
    if ((int)local.size() != blockN * blockN)
      throw std::logic_error("clusterOrbitalProblem: block size mismatch");
    for (int r = 0; r < blockN; ++r)
      for (int c = 0; c < blockN; ++c)
        dst[(size_t)(rowOff + r) * Ntot + (size_t)(colOff + c)] +=
            local[(size_t)r * blockN + c];
  };
  std::shared_ptr<const NNTable> nn = force.nn;
  if (!nn && !force.nnTable.empty())
    nn = std::make_shared<NNTable>(readNNTable(force.nnTable));
  std::vector<ExplicitTensorTerm> tableTerms;
  if (nn)
    tableTerms = clusterNNTableTerms(*nn);

  if (includeL0) {
    addBlock(overlap, 0, 0, N0, m0.overlap);
    addBlock(rho, 0, 0, N0, m0.rho);
    std::vector<double> h0loc((size_t)N0 * N0, 0.0);
    for (size_t z = 0; z < h0loc.size(); ++z)
      h0loc[z] = m0.kinetic[z] + force.strengthMev * m0.central[z] +
                 force.spinMev * m0.spin[z];
    if (!force.terms.empty()) {
      const std::vector<double> mb =
          buildClusterManyBodyPotential(A, basis0, force, 0);
      for (size_t z = 0; z < h0loc.size(); ++z)
        h0loc[z] += mb[z];
    }
    if (nn && (nn->findBlock(0, 0, 0, 0, 1) || nn->findBlock(0, 0, 1, 1, 0))) {
      const std::vector<double> pv =
          buildClusterPairWavePotential(A, basis0, *nn);
      for (size_t z = 0; z < h0loc.size(); ++z)
        h0loc[z] += pv[z];
    }
    if (sepForce) {
      const std::vector<double> pv =
          buildClusterSeparablePairPotential(A, basis0, *sepForce, 0);
      for (size_t z = 0; z < h0loc.size(); ++z)
        h0loc[z] += pv[z];
    }
    addBlock(h0, 0, 0, N0, h0loc);
  }
  // Diagonal L=2 spatial part repeated for the five solid-harmonic
  // components (same overlap/kinetic/rho/central/spin blocks).
  std::vector<double> h2loc((size_t)N2 * N2, 0.0);
  for (size_t z = 0; z < h2loc.size(); ++z)
    h2loc[z] = m2.kinetic[z] + force.strengthMev * m2.central[z] +
               force.spinMev * m2.spin[z];
  if (sepForce) {
    const std::vector<double> pv =
        buildClusterSeparablePairPotential(A, basis2, *sepForce, 2);
    for (size_t z = 0; z < h2loc.size(); ++z)
      h2loc[z] += pv[z];
  }
  for (int c = 0; c < 5; ++c) {
    const int off = offL2 + c * N2;
    addBlock(overlap, off, off, N2, m2.overlap);
    addBlock(rho, off, off, N2, m2.rho);
    addBlock(h0, off, off, N2, h2loc);
  }
  if (nn && !tableTerms.empty()) {
    // L=0 <-> L=2 scalar-quadratic pair-wave blocks (SD/DS/generic).
    if (includeL0) {
      for (int c = 0; c < 5; ++c) {
        const std::vector<double> M =
            buildClusterScalarQuadraticPairWavePotential(A, basis0, basis2, *nn,
                                                         tableTerms, c);
        const int off = offL2 + c * N2;
        for (int r = 0; r < N0; ++r)
          for (int col = 0; col < N2; ++col) {
            const double v = M[(size_t)r * N2 + col];
            if (v == 0.0)
              continue;
            h0[(size_t)r * Ntot + (size_t)(off + col)] += v;
            h0[(size_t)(off + col) * Ntot + (size_t)r] += v;
          }
      }
    }
    // L=2 <-> L=2 quadratic-quadratic blocks in the phased real basis.
    for (int cb = 0; cb < 5; ++cb)
      for (int ck = 0; ck < 5; ++ck) {
        const CartesianWeight wb = solidHarmonicWeight(cb);
        const CartesianWeight wk = solidHarmonicWeight(ck);
        std::array<std::complex<double>, 9> awb{}, awk{};
        for (int z = 0; z < 9; ++z) {
          awb[(size_t)z] = std::complex<double>(wb[(size_t)z], 0.0);
          awk[(size_t)z] = std::complex<double>(wk[(size_t)z], 0.0);
        }
        const std::vector<std::complex<double>> Mraw =
            buildClusterQuadraticQuadraticPairWavePotential(
                A, basis2, awb, basis2, awk, *nn, tableTerms);
        const std::complex<double> pb = (cb == 2 || cb == 4)
                                            ? std::complex<double>(0.0, 1.0)
                                            : std::complex<double>(1.0, 0.0);
        const std::complex<double> pk = (ck == 2 || ck == 4)
                                            ? std::complex<double>(0.0, 1.0)
                                            : std::complex<double>(1.0, 0.0);
        const std::complex<double> fac = std::conj(pb) * pk;
        const int offB = offL2 + cb * N2;
        const int offK = offL2 + ck * N2;
        for (int r = 0; r < N2; ++r)
          for (int col = 0; col < N2; ++col) {
            const double v = std::real(fac * Mraw[(size_t)r * N2 + col]);
            if (v != 0.0)
              h0[(size_t)(offB + r) * Ntot + (size_t)(offK + col)] += v;
          }
      }
  }
  // Symmetrize the assembled H0 (the table kernels are Hermitian; this
  // removes only roundoff asymmetry between mirrored blocks).
  for (int r = 0; r < Ntot; ++r)
    for (int c = r + 1; c < Ntot; ++c) {
      const double v =
          0.5 * (h0[(size_t)r * Ntot + c] + h0[(size_t)c * Ntot + r]);
      h0[(size_t)r * Ntot + c] = v;
      h0[(size_t)c * Ntot + r] = v;
    }
  std::vector<double> scale;
  if (A == 6) {
    scale.assign((size_t)Ntot, 1.0);
    std::vector<double> F0((size_t)n0), F2((size_t)n2);
    for (int j = 0; j < n0; ++j)
      F0[(size_t)j] =
          primitiveNormalization(&basis0.widths[(size_t)j * d * d], d);
    for (int j = 0; j < n2; ++j)
      F2[(size_t)j] =
          primitiveNormalization(&basis2.widths[(size_t)j * d * d], d);
    if (includeL0)
      for (int a = 0; a < nint; ++a)
        for (int j = 0; j < n0; ++j)
          scale[(size_t)(a * n0 + j)] = F0[(size_t)j];
    for (int c = 0; c < 5; ++c)
      for (int a = 0; a < nint; ++a)
        for (int j = 0; j < n2; ++j)
          scale[(size_t)(offL2 + c * N2 + a * n2 + j)] = F2[(size_t)j];
  }
  const double floor = A == 6 ? std::max(1e-8, diagonalFloor) : diagonalFloor;
  const CanonicalResult can = canonicalize(overlap, {h0, rho}, overlapTolerance,
                                           floor, A == 6 ? &scale : nullptr);
  Problem p;
  p.particles = A;
  p.ell = 2;
  p.map = can.map;
  p.kinetic = can.operators[0];
  p.potential.assign((size_t)p.map.rank * p.map.rank, 0.0);
  p.rho = can.operators[1];
  if (keepPrimitive) {
    p.primitive.norm = overlap;
    p.primitive.kinetic = h0;
    p.primitive.potential.assign((size_t)Ntot * Ntot, 0.0);
    p.primitive.rho = rho;
  }
  tm.assemblyMs += elapsedMs(t0, Clock::now());
  return p;
}

// Column-major retained Hamiltonian T + V + cTrap*rho (rank x rank).
// cTrap = h0^2/(2K) multiplies rho^2 (CG_FewBody [eq:H]); the dense and
// Lanczos paths share the same operator entries.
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
// (equivalently the symmetric positive definite generalized problem after
// canonicalization; see MetricMap). LAPACKE_dsyevr range 'I' selects indices
// 1..count exactly as the Python dense subset solve. values[k] and
// vectors[k*rank + i] (component i of eigenvector k).
void denseLowest(const std::vector<double> &Hcol, int rank, int count,
                 std::vector<double> &values, std::vector<double> &vectors) {
  if (count < 1 || count > rank)
    throw std::invalid_argument("invalid eigenvalue count");
  std::vector<double> A = Hcol;
  // LAPACK dsyevr declares W with dimension N even for range='I' (only the
  // first m entries are required by the API, but the reference wrapper may
  // touch the full array); allocate rank entries and copy the requested
  // prefix to avoid corrupting adjacent heap blocks.
  std::vector<double> wAll((size_t)rank, 0.0);
  values.assign(count, 0.0);
  vectors.assign((size_t)rank * count, 0.0);
  std::vector<lapack_int> isuppz((size_t)2 * rank);
  lapack_int m = 0;
  const lapack_int info = LAPACKE_dsyevr(
      LAPACK_COL_MAJOR, 'V', 'I', 'L', rank, A.data(), rank, 0.0, 0.0, 1, count,
      0.0, &m, wAll.data(), vectors.data(), rank, isuppz.data());
  if (info != 0 || m != count)
    throw std::runtime_error("LAPACKE_dsyevr failed in the retained solve");
  for (int k = 0; k < count; ++k)
    values[(size_t)k] = wAll[(size_t)k];
}

// Lowest eigenvalue only (no eigenvectors) for alpha reference grounds;
// uses dsyevr range 'I' with jobz='N' to avoid storing vectors.
double lowestEigenvalue(const std::vector<double> &Hcol, int rank) {
  std::vector<double> A = Hcol;
  std::vector<double> w((size_t)rank, 0.0);
  double z[1] = {0.0};
  lapack_int m = 0;
  std::vector<lapack_int> isuppz((size_t)2 * rank);
  const lapack_int info =
      LAPACKE_dsyevr(LAPACK_COL_MAJOR, 'N', 'I', 'L', rank, A.data(), rank, 0.0,
                     0.0, 1, 1, 0.0, &m, w.data(), z, 1, isuppz.data());
  if (info != 0 || m != 1)
    throw std::runtime_error("LAPACKE_dsyevr failed in alphaGrounds");
  return w[0];
}

// Streamed product (T + V + cTrap*rho) z in canonical space; row-major
// storage, rank x rank. Does not allocate the full Hamiltonian separately.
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

// Outcome of one thick-restart Lanczos solve: Ritz values/vectors, relative
// residuals, convergence flag, matvec count and restart count.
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

  // Normalization returns the pre-normalization norm so callers can detect
  // numerically invariant subspaces.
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
  // Double Gram-Schmidt reorthogonalization for numerical stability of the
  // thick-restart basis (classical Gram-Schmidt applied twice).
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
  // Deterministic 64-bit LCG for the initial/restart vector; using a fixed
  // seed keeps tests and CTest runs reproducible.
  std::uint64_t state = 0x9E3779B97F4A7C15ULL;
  auto fillRandom = [&](std::vector<double> &z) {
    for (double &v : z) {
      state = state * 6364136223846793005ULL + 1442695040888963407ULL;
      v = (double)((state >> 11) & 0xfffff) / 1048576.0 - 0.5;
    }
  };

  // Projected matrix H is stored row-major with leading dimension hdim=maxDim+1
  // so the invariant-subspace dimension can stop before maxDim.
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
    // Expand the basis to maxDim (or until an invariant subspace). Each
    // matvec is followed by two reorthogonalization passes against all current
    // basis vectors; the projected entries are accumulated in c.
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
      // Continue when the residual component exceeds a relative threshold;
      // otherwise the subspace is invariant and the expansion deflates.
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
    // Diagonalize the projected symmetric matrix (size dim) with dsyevd;
    // theta are ascending Ritz values and eigvec holds column eigenvectors.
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
    // Ritz vector k has coefficient Y(i,k) = eigvec[k*dim+i] in basis i.
    // Estimate the residual from the last row of the projected solve before
    // deciding whether to restart.
    auto Y = [&](int i, int k) { return eigvec[(size_t)k * dim + i]; };
    converged = true;
    for (int k = 0; k < count; ++k) {
      const double est = std::fabs(lastBeta * Y(dim - 1, k));
      if (est > opt.tolerance * std::max(1.0, std::fabs(theta[k])))
        converged = false;
    }
    if (converged || restarts >= opt.maxRestarts || products >= maxProducts)
      break;
    // Thick restart: keep the lowest count+8 (or up to 3/4 of the basis)
    // Ritz vectors, project the operator into their span (diagonal theta) and
    // seed the new cycle with the residual direction (or a fresh random
    // vector after deflation/invariant subspace), reorthogonalized against the
    // kept Ritz vectors.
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

  // Ritz vectors of the requested roots and their actual residuals: apply H
  // once more, compute ||H u - theta u|| / (||H u|| + |theta| ||u||), and
  // store values in ascending order (dsyevd). This final matvec count is
  // included in out.products.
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
// Trap term: cTrap = h0^2/(2K) multiplies rho^2 ([eq:H]). Radii use
// <rho^2>/A for the matter radius, the proton insertion for r_point_proton
// ([eq:point-proton]) and oneBodyChargeRadius for the charge radius
// ([eq:charge]). Grounds (if given) supply the alpha reference energy for
// relative levels ([eq:relative-level]).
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
    // h0 is hbar*omega0 in MeV; h0^2/(2K) is the dimensionless trap strength
    // multiplying rho^2 in the intrinsic Hamiltonian ([eq:H]).
    const double cTrap = h0 * h0 / (2.0 * physConst.K());
    std::vector<double> values, vectors;
    if (eigen.solver == EigenSolver::Lanczos) {
      const auto l0 = Clock::now();
      const LanczosResult lr =
          lanczosLowest(T, V, R, rank, cTrap, levels, eigen);
      const auto l1 = Clock::now();
      // Aggregate Lanczos diagnostics across traps; residuals are the
      // worst-case relative residual over the requested roots. If Lanczos
      // did not meet the tolerance/budget, run the dense subset solve and
      // mark the fallback in info.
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
    // Build Level rows and optional retained states for the lowest levels.
    // The matter radius is <z|rho^2|z>/A; the proton radius is
    // <z|proton|z> when the A=3 proton insertion is present; A=4 uses Z=2.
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
      // Retained-state diagnostics: primitive coefficients c = C z, full
      // generalized residual (H - E N) c / scale split into the retained
      // projection C^T r and the discarded-space remainder r - N C (C^T r).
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
                                 SolveTimings &tm, const PhysConst &physConst,
                                 double diagonalFloor = 0.0) {
  validateDiagonalFloor(diagonalFloor, "alphaGrounds");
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
  if (force.kind == "spin-local" &&
      (!force.terms.empty() || force.nn || !force.nnTable.empty() ||
       force.separablePair.has_value())) {
    // The A=4 explicit spin-isospin sector path supports spin-local forces
    // together with scalar many-body terms and an S-wave NN table; use the
    // same physical->X/R width conversion as the plain spinProblem branch.
    Basis xb = basis;
    const double r2 = force.rangeFm * force.rangeFm;
    for (double &w : xb.widths)
      w *= r2;
    std::shared_ptr<const NNTable> nn = force.nn;
    if (!nn && !force.nnTable.empty())
      nn = std::make_shared<NNTable>(readNNTable(force.nnTable));
    std::vector<double> grounds;
    grounds.reserve(traps.size());
    for (double h0 : traps) {
      ExplicitSectorStates st;
      const bool hasL0Block =
          nn && (nn->findBlock(0, 0, 0, 0, 1) || nn->findBlock(0, 0, 1, 1, 0));
      if (hasL0Block) {
        TablePotentialSet tables;
        tables.pieces = TablePieces::Incremental;
        tables.table[0] = nn;
        tables.label[0] = "h0";
        st = explicitSectorStates(4, xb, force, tables, 0, 0, h0,
                                  overlapTolerance, physConst, 0, false,
                                  diagonalFloor);
      } else if (force.separablePair) {
        st = explicitSectorStates(4, xb, force, *force.separablePair, 0, 0, h0,
                                  overlapTolerance, physConst, 0, false,
                                  diagonalFloor);
      } else {
        st = explicitSectorStates(4, xb, force, 0, 0, h0, overlapTolerance,
                                  physConst, 0, false, diagonalFloor);
      }
      if (st.rank < 1 || st.values.empty())
        throw std::runtime_error("alphaGrounds: empty alpha reference");
      grounds.push_back(st.values[0]);
    }
    tm.alphaMs += elapsedMs(t0, Clock::now());
    return grounds;
  }
  Problem p;
  if (force.kind == "spin-local") {
    // The A=4 spin-local path takes dimensionless X/R widths; convert the
    // physical alpha reference basis (fm^-2) by multiplying by R^2.
    Basis xb = basis;
    const double r2 = force.rangeFm * force.rangeFm;
    for (double &w : xb.widths)
      w *= r2;
    p = spinProblem(4, xb, force, overlapTolerance, diagonalFloor, false,
                    ignored, physConst);
  } else {
    p = buildProblem(4, basis, force, 0, overlapTolerance, diagonalFloor,
                     nullptr, false, ignored, physConst);
  }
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

} // namespace

// det(2B)^(3/4) of a d x d SPD width ([eq:primitive-norm]): Cholesky of 2B
// gives det via the squared diagonal; used as the A=6 primitive scale F.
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

// Public streamed product on retained canonical operators; validates square
// sizes and forwards to applyCanonical.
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

// Build the rotated ket buffers for the SU(4) kernel and P4a momentum
// contraction: for each shape and stored ket entry, widths T B T^T and
// directions T v, compacted to the stored ket lists (offsets/weights).
KetBuffers ketBuffers(int particles, const Basis &basis,
                      bool reducePermutations,
                      const std::vector<double> *weights) {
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
  // Precompute all shape x permutation rotations (T = J^T P_p J); the compact
  // buffers below gather only the stored entries selected by ketLists.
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
  if (weights && (int)weights->size() != np)
    throw std::invalid_argument(
        "ketBuffers: weight override must match the permutation count");
  KetLists kl;
  if (reducePermutations) {
    kl = ketLists(A, n, basis.widths, weights);
  } else {
    kl.offsets.resize((size_t)n + 1);
    for (int j = 0; j <= n; ++j)
      kl.offsets[j] = j * np;
    kl.entries.resize((size_t)n * np);
    std::iota(kl.entries.begin(), kl.entries.end(), 0);
    kl.weights.resize((size_t)n * np);
    for (int j = 0; j < n; ++j)
      for (int p = 0; p < np; ++p)
        kl.weights[(size_t)j * np + p] =
            weights ? (*weights)[p] : sw.weights[p];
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

// Kernel call wrapper: rotated ket buffers -> shared Gaussian kernel -> typed
// 8-slot output (slot-major) with pair frames and force range/separable flag.
Slots spatialMatrices(int particles, const Basis &basis,
                      const Interaction &force, bool reducePermutations,
                      const std::vector<double> *weights) {
  const KetBuffers kb =
      ketBuffers(particles, basis, reducePermutations, weights);
  const Geometry geo(particles);
  return runKernel(kb.dim, kb.shapes, kb.offsets, kb.widths, kb.directions,
                   kb.weights, geo.frames(), force.rangeFm, isSeparable(force));
}

// Restore physical units of the L=ell kernel slots: slot 0 norm N,
// slot 1 kinetic K*(T/K), slot 2 potential g*(V/g), slot 3 rho^2
// ([eq:scalar], [eq:primitive-norm]). Only ell=0,1 exist (L=1 at A=5).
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

// A=2..4 nucleus solve (deuteron, triton, alpha). Spin-local uses the
// explicit A=3,4 internal spin/isospin path; SU(4) uses the L=0 spatial
// problem. The optional primitiveScale F and diagonalFloor are forwarded to
// canonicalize (used by A=6 and replay parity).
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
  validateDiagonalFloor(diagonalFloor, "solveNucleus");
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

ExplicitSectorStates
clusterSpinReferenceStates(int particles, const Basis &basis,
                           const Interaction &force, int ell, double h0Mev,
                           double overlapTolerance, double diagonalFloor,
                           const PhysConst &physConst) {
  if (particles != 5 && particles != 6)
    throw std::invalid_argument("clusterSpinReferenceStates supports A=5,6");
  if (!(std::isfinite(h0Mev) && h0Mev >= 0.0))
    throw std::invalid_argument("clusterSpinReferenceStates: invalid trap");
  if (!(overlapTolerance > 0.0 && overlapTolerance < 1.0))
    throw std::invalid_argument(
        "clusterSpinReferenceStates: invalid overlap tolerance");
  if (!(std::isfinite(diagonalFloor) && diagonalFloor >= 0.0))
    throw std::invalid_argument(
        "clusterSpinReferenceStates: invalid diagonal floor");
  if (!(physConst.K() > 0.0 && std::isfinite(physConst.K())))
    throw std::invalid_argument(
        "clusterSpinReferenceStates: invalid physical constants");
  SolveTimings tm;
  const Problem p =
      clusterSpinProblem(particles, basis, force, ell, overlapTolerance,
                         diagonalFloor, false, tm, physConst);
  const int rank = p.map.rank;
  if (rank < 1)
    throw std::runtime_error(
        "clusterSpinReferenceStates: empty retained space");
  const double cTrap = h0Mev * h0Mev / (2.0 * physConst.K());
  std::vector<double> h((size_t)rank * rank, 0.0);
  for (size_t k = 0; k < h.size(); ++k)
    h[k] = p.kinetic[k] + p.potential[k] + cTrap * p.rho[k];
  ExplicitSectorStates out;
  out.map = p.map;
  out.map.basisHash = basisFingerprint(basis);
  out.rank = rank;
  out.h0 = h;
  out.rho = p.rho;
  const RetainedEigenSystem eig = retainedEigenSystem(h, rank);
  out.values = eig.values;
  out.vectors = eig.vectors;
  return out;
}

// Trapped neutron-alpha solve (A=5): compute the trapped alpha reference
// ground per trap, build the S (ell=0) and/or P (ell=1) relative problems,
// subtract the reference and sort rows by (h0, S before P, index) as in
// legacy solver.solve_nalpha.
SolveResult
solveNalpha(const std::vector<double> &traps, const Interaction &force,
            const Basis &basis, const Basis &alphaBasis, int levels,
            double overlapTolerance, const std::string &channel,
            SolveTimings *timings, std::vector<RetainedState> *states,
            const EigenOptions &eigen, EigensolveInfo *info,
            const PhysConst &physConst, const std::vector<double> *ketWeights,
            double diagonalFloor) {
  validateTraps(traps, levels, overlapTolerance);
  validateDiagonalFloor(diagonalFloor, "solveNalpha");
  requirePositiveTraps(traps,
                       "The n-alpha spectrum requires a positive trap energy");
  if (force.kind != "spin-local")
    requireSu4(force,
               "The n-alpha symmetry projection requires the SU(4) force");
  if (channel != "S" && channel != "P" && channel != "both")
    throw std::invalid_argument("Use channel S, P, or both");
  if (basis.particles != 5 || basis.dim != 4)
    throw std::invalid_argument("the n-alpha basis must hold A=5 shapes");
  const bool spinLocal = force.kind == "spin-local";
  SolveTimings local;
  SolveTimings &tm = timings ? *timings : local;
  const std::vector<double> grounds =
      alphaGrounds(traps, force, alphaBasis, overlapTolerance, false, tm,
                   physConst, diagonalFloor);
  SolveResult result;
  if (spinLocal) {
    std::vector<LevelRow> rows;
    for (const std::string name : {"S", "P"}) {
      if (channel != "both" && channel != name)
        continue;
      const int ell = name == "S" ? 0 : 1;
      const Problem p =
          clusterSpinProblem(5, basis, force, ell, overlapTolerance,
                             diagonalFloor, states != nullptr, tm, physConst);
      if (levels > p.map.rank)
        throw std::invalid_argument(
            std::to_string(levels) +
            " levels requested but the retained rank is " +
            std::to_string(p.map.rank));
      result.rank = p.map.rank;
      SolveResult part;
      projectProblem(p, "n-alpha", name, basis, traps, levels, &grounds, part,
                     states, eigen, info, tm, physConst);
      rows.insert(rows.end(), part.levels.begin(), part.levels.end());
    }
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
    for (size_t k : order)
      result.levels.push_back(rows[k]);
    return result;
  }
  std::vector<LevelRow> rows;
  std::vector<RetainedState> stateRows;
  for (const std::string name : {"S", "P"}) {
    if (channel != "both" && channel != name)
      continue;
    // L=0 S and L=1 P use the same kernel buffer pattern but different slot
    // groups; the P problem keeps the linear direction v in the basis and has
    // rank determined by the L=1 overlap.
    const int ell = name == "S" ? 0 : 1;
    const Problem p =
        buildProblem(5, basis, force, ell, overlapTolerance, diagonalFloor,
                     nullptr, states != nullptr, tm, physConst, ketWeights);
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

std::uint64_t clusterOrbitalBasisHash(const Basis &basis0, const Basis &basis2,
                                      bool includeL0) {
  std::uint64_t h = 1469598103934665603ULL;
  auto mix = [&](std::uint64_t v) {
    for (int k = 0; k < 8; ++k) {
      h ^= (v >> (8 * k)) & 0xffULL;
      h *= 1099511628211ULL;
    }
  };
  mix(basisFingerprint(basis0));
  mix(basisFingerprint(basis2));
  mix(includeL0 ? 1u : 0u);
  return h;
}

ExplicitSectorStates clusterOrbitalReferenceStates(
    int particles, const Basis &basis0, const Basis &basis2,
    const Interaction &force, bool includeL0, double h0Mev,
    double overlapTolerance, const PhysConst &physConst,
    const SeparablePairForce *separable, double diagonalFloor) {
  if (particles != 5 && particles != 6)
    throw std::invalid_argument("clusterOrbitalReferenceStates supports A=5,6");
  validateDiagonalFloor(diagonalFloor, "clusterOrbitalReferenceStates");
  if (!(std::isfinite(h0Mev) && h0Mev >= 0.0))
    throw std::invalid_argument("clusterOrbitalReferenceStates: invalid trap");
  if (!(overlapTolerance > 0.0 && overlapTolerance < 1.0))
    throw std::invalid_argument(
        "clusterOrbitalReferenceStates: invalid overlap tolerance");
  if (!(physConst.K() > 0.0 && std::isfinite(physConst.K())))
    throw std::invalid_argument(
        "clusterOrbitalReferenceStates: invalid physical constants");
  SolveTimings tm;
  const Problem p = clusterOrbitalProblem(
      particles, basis0, basis2, force, includeL0, overlapTolerance, false, tm,
      physConst, separable, diagonalFloor);
  const int rank = p.map.rank;
  if (rank < 1)
    throw std::runtime_error(
        "clusterOrbitalReferenceStates: empty retained space");
  const double cTrap = h0Mev * h0Mev / (2.0 * physConst.K());
  std::vector<double> h((size_t)rank * rank, 0.0);
  for (size_t k = 0; k < h.size(); ++k)
    h[k] = p.kinetic[k] + cTrap * p.rho[k];
  ExplicitSectorStates out;
  out.map = p.map;
  out.map.basisHash = clusterOrbitalBasisHash(basis0, basis2, includeL0);
  out.rank = rank;
  out.h0 = h;
  out.rho = p.rho;
  const RetainedEigenSystem eig = retainedEigenSystem(h, rank);
  out.values = eig.values;
  out.vectors = eig.vectors;
  return out;
}

SolveResult
solveClusterOrbital(int particles, const std::vector<double> &traps,
                    const Interaction &force, const Basis &basis0,
                    const Basis &basis2, const Basis &alphaBasis, int levels,
                    double overlapTolerance, const std::string &channel,
                    SolveTimings *timings, std::vector<RetainedState> *states,
                    const EigenOptions &eigen, EigensolveInfo *info,
                    const PhysConst &physConst, double diagonalFloor) {
  if (particles != 5 && particles != 6)
    throw std::invalid_argument("solveClusterOrbital supports A=5,6");
  validateTraps(traps, levels, overlapTolerance);
  validateDiagonalFloor(diagonalFloor, "solveClusterOrbital");
  requirePositiveTraps(traps,
                       "the cluster orbital spectrum requires positive traps");
  if (force.kind != "spin-local")
    throw std::invalid_argument(
        "solveClusterOrbital requires the spin-local force");
  if (channel != "D" && channel != "SD")
    throw std::invalid_argument("solveClusterOrbital channel must be D or SD");
  SolveTimings local;
  SolveTimings &tm = timings ? *timings : local;
  const std::vector<double> grounds =
      alphaGrounds(traps, force, alphaBasis, overlapTolerance, particles == 6,
                   tm, physConst, diagonalFloor);
  const bool includeL0 = channel == "SD";
  const Problem p = clusterOrbitalProblem(
      particles, basis0, basis2, force, includeL0, overlapTolerance,
      states != nullptr, tm, physConst, nullptr, diagonalFloor);
  if (levels > p.map.rank)
    throw std::invalid_argument(std::to_string(levels) +
                                " levels requested but the retained rank is " +
                                std::to_string(p.map.rank));
  SolveResult result;
  result.rank = p.map.rank;
  projectProblem(p, systemName(particles), channel, basis2, traps, levels,
                 &grounds, result, states, eigen, info, tm, physConst);
  return result;
}

// Trapped A=6 [42] solve: alpha reference grounds include trap-matched
// oscillator widths ([eq:six-trap]); the six-body problem uses the primitive
// normalization scale F = det(2B)^(3/4) ([eq:primitive-norm]) and the fixed
// 1e-8 diagonal floor carried over from the legacy reference.
SolveResult solveA6(const std::vector<double> &traps, const Interaction &force,
                    const Basis &basis, const Basis &alphaBasis, int levels,
                    double overlapTolerance, SolveTimings *timings,
                    std::vector<RetainedState> *states,
                    const EigenOptions &eigen, EigensolveInfo *info,
                    const PhysConst &physConst,
                    const std::vector<double> *ketWeights,
                    double diagonalFloor) {
  validateTraps(traps, levels, overlapTolerance);
  validateDiagonalFloor(diagonalFloor, "solveA6");
  requirePositiveTraps(
      traps, "The A=6 trapped solver requires positive trap energies");
  if (force.kind != "spin-local")
    requireSu4(force,
               "The A=6 [42] spatial projection requires an SU(4) force");
  if (basis.particles != 6 || basis.dim != 5)
    throw std::invalid_argument("the A=6 basis must hold A=6 shapes");
  SolveTimings local;
  SolveTimings &tm = timings ? *timings : local;
  const std::vector<double> grounds =
      alphaGrounds(traps, force, alphaBasis, overlapTolerance, true, tm,
                   physConst, diagonalFloor);
  const double floor = std::max(1e-8, diagonalFloor);
  Problem p;
  if (force.kind == "spin-local") {
    p = clusterSpinProblem(6, basis, force, 0, overlapTolerance, floor,
                           states != nullptr, tm, physConst);
  } else {
    // Scale F_j = det(2B_j)^(3/4) for every six-body primitive; canonicalize
    // applies F on both sides before dropping diagonals/eigenvalues.
    std::vector<double> scale(basis.shapes);
    for (int j = 0; j < basis.shapes; ++j)
      scale[j] = primitiveNormalization(
          &basis.widths[(size_t)j * basis.dim * basis.dim], basis.dim);
    p = buildProblem(6, basis, force, 0, overlapTolerance, floor, &scale,
                     states != nullptr, tm, physConst, ketWeights);
  }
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
