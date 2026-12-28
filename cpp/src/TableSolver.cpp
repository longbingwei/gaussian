// Extended table-potential assembly for the direct, SVM and alpha-reference
// paths. The table kernels themselves still live in core during R296; this
// module owns their composition into SolveExtras primitive matrices.
#include "gausscode/extended/TableSolver.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

#include "gausscode/Cluster.h"
#include "gausscode/ClusterSpin.h"
#include "gausscode/ExplicitMomentum.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Momentum.h"
#include "gausscode/Orbital.h"
#include "gausscode/Sector.h"
#include "gausscode/Solver.h"
#include "gausscode/SpinLocal.h"

namespace gausscode {

std::vector<double> su4TablePotential(int particles, const Basis &basis,
                                      const NNTable &table) {
  return momentumPairOperator(particles, basis, table, NNBlock::S3S1);
}

std::vector<double> spinLocalTablePotential(int particles, const Basis &basis,
                                            const NNTable &table,
                                            double rangeFm) {
  return momentumSpinLocalPotential(particles, basis, table, rangeFm);
}

std::vector<double> clusterTablePotential(int particles, const Basis &basis,
                                          const NNTable &table, int ell) {
  if (ell == 0)
    return buildClusterPairWavePotential(particles, basis, table);
  if (ell == 1)
    return buildClusterLinearPairWavePotential(particles, basis, table);
  throw std::invalid_argument(
      "clusterTablePotential supports ell=0 or ell=1 only");
}

std::vector<double> clusterOrbitalTablePotential(int particles,
                                                 const Basis &basis0,
                                                 const Basis &basis2,
                                                 const NNTable &table,
                                                 bool includeL0) {
  const int A = particles, d = A - 1;
  if (A != 5 && A != 6)
    throw std::invalid_argument("clusterOrbitalTablePotential supports A=5,6");
  if (basis2.particles != A || basis2.dim != d || basis2.shapes < 1 ||
      (int)basis2.widths.size() != basis2.shapes * d * d ||
      (int)basis2.directions.size() != basis2.shapes * d)
    throw std::invalid_argument(
        "clusterOrbitalTablePotential: L=2 basis dimensions do not match");
  if (includeL0 &&
      (basis0.particles != A || basis0.dim != d || basis0.shapes < 1 ||
       (int)basis0.widths.size() != basis0.shapes * d * d))
    throw std::invalid_argument(
        "clusterOrbitalTablePotential: L=0 basis dimensions do not match");
  const int nint = (int)clusterInternalStates(A).size();
  const int n0 = includeL0 ? basis0.shapes : 0;
  const int n2 = basis2.shapes;
  const int N0 = nint * n0, N2 = nint * n2;
  const int offL2 = includeL0 ? N0 : 0;
  const int Ntot = offL2 + 5 * N2;
  std::vector<double> h0((size_t)Ntot * Ntot, 0.0);
  const std::vector<ExplicitTensorTerm> terms = clusterNNTableTerms(table);

  if (includeL0 &&
      (table.findBlock(0, 0, 0, 0, 1) || table.findBlock(0, 0, 1, 1, 0))) {
    const std::vector<double> pv =
        buildClusterPairWavePotential(A, basis0, table);
    if ((int)pv.size() != N0 * N0)
      throw std::logic_error("clusterOrbitalTablePotential: L0 block size");
    for (int r = 0; r < N0; ++r)
      for (int c = 0; c < N0; ++c)
        h0[(size_t)r * Ntot + (size_t)c] = pv[(size_t)r * N0 + c];
  }
  if (!terms.empty()) {
    if (includeL0) {
      for (int c = 0; c < 5; ++c) {
        const std::vector<double> M =
            buildClusterScalarQuadraticPairWavePotential(A, basis0, basis2,
                                                         table, terms, c);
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
                A, basis2, awb, basis2, awk, table, terms);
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
  return h0;
}

std::vector<double> explicitSectorTablePotential(int particles,
                                                 const Basis &basis,
                                                 const Interaction &force,
                                                 const NNTable &table, int twoS,
                                                 int twoT, int orbitalL,
                                                 const PhysConst &physConst) {
  (void)physConst;
  if (force.kind != "spin-local")
    throw std::invalid_argument(
        "explicitSectorTablePotential: table H0 needs spin-local force");
  const double r2 = force.rangeFm * force.rangeFm;
  if (!(r2 > 0.0) || !std::isfinite(r2))
    throw std::invalid_argument(
        "explicitSectorTablePotential: positive range scale required");
  Basis phys = basis;
  for (double &w : phys.widths)
    w /= r2;
  const SpinIsospinSpace space = spinIsospinSpace(particles, twoS, twoT);
  std::vector<ExplicitPairTerm> terms;
  if (!table.s1s0.empty())
    terms.push_back({&table.s1s0, 0, 0, 1, 1.0, &table});
  if (!table.s3s1.empty())
    terms.push_back({&table.s3s1, 0, 1, 0, 1.0, &table});
  if (terms.empty())
    throw std::invalid_argument(
        "explicitSectorTablePotential: table has no 1S0 or 3S1 block");
  if (orbitalL == 0)
    return momentumExplicitPairOperator(particles, phys, space, table, terms);
  if (orbitalL == 1)
    return momentumExplicitLinearPairOperator(particles, phys, space, table,
                                              terms);
  if (orbitalL == 2)
    return momentumExplicitQuadraticPairOperator(particles, phys, space, table,
                                                 terms);
  throw std::invalid_argument(
      "explicitSectorTablePotential supports orbitalL 0..2");
}

std::vector<double>
tableAlphaGrounds(const std::vector<double> &traps, const Interaction &force,
                  const Basis &alphaBasis, const NNTable &table,
                  double overlapTolerance, const PhysConst &physConst,
                  double diagonalFloor, bool trapWidths) {
  if (!(overlapTolerance > 0.0 && overlapTolerance < 1.0))
    throw std::invalid_argument("tableAlphaGrounds: invalid tolerance");
  if (!(std::isfinite(diagonalFloor) && diagonalFloor >= 0.0))
    throw std::invalid_argument("tableAlphaGrounds: invalid diagonal floor");
  if (alphaBasis.particles != 4 || alphaBasis.dim != 3 ||
      (int)alphaBasis.widths.size() != alphaBasis.shapes * 9 ||
      (int)alphaBasis.directions.size() != alphaBasis.shapes * 3)
    throw std::invalid_argument(
        "the alpha reference basis must hold A=4 shapes");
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
        basis.directions.push_back(alphaBasis.directions[(size_t)k]);
    }
    basis.shapes += (int)unique.size();
  }
  if (force.kind != "spin-local") {
    // SU(4) alpha reference: buildProblem adds the 3S1 S-S block of the
    // table to the A=4 spatial problem (old force.nn branch).
    std::vector<double> extra = su4TablePotential(4, basis, table);
    SolveExtras extras;
    extras.extraPotentials[0] = &extra;
    const SolveResult result = solveNucleus(
        4, traps, force, basis, 1, overlapTolerance, "0", diagonalFloor,
        nullptr, nullptr, nullptr, EigenOptions{}, nullptr, physConst, extras);
    if (result.levels.size() != traps.size())
      throw std::logic_error("tableAlphaGrounds: missing SU(4) alpha level");
    std::vector<double> grounds;
    grounds.reserve(traps.size());
    for (const LevelRow &row : result.levels)
      grounds.push_back(row.energyMev);
    return grounds;
  }
  Basis xb = basis;
  const double r2 = force.rangeFm * force.rangeFm;
  for (double &w : xb.widths)
    w *= r2;
  const bool hasL0Block =
      table.findBlock(0, 0, 0, 0, 1) || table.findBlock(0, 0, 1, 1, 0);
  std::vector<double> extra;
  if (hasL0Block)
    extra =
        explicitSectorTablePotential(4, xb, force, table, 0, 0, 0, physConst);
  std::vector<double> grounds;
  grounds.reserve(traps.size());
  for (double h0 : traps) {
    ExplicitSectorStates st;
    if (hasL0Block)
      st = explicitSectorStates(4, xb, force, 0, 0, h0, overlapTolerance,
                                physConst, 0, false, diagonalFloor,
                                extra.empty() ? nullptr : &extra);
    else if (force.separablePair)
      st = explicitSectorStates(4, xb, force, *force.separablePair, 0, 0, h0,
                                overlapTolerance, physConst, 0, false,
                                diagonalFloor);
    else
      st = explicitSectorStates(4, xb, force, 0, 0, h0, overlapTolerance,
                                physConst, 0, false, diagonalFloor);
    if (st.rank < 1 || st.values.empty())
      throw std::runtime_error("tableAlphaGrounds: empty alpha reference");
    grounds.push_back(st.values[0]);
  }
  return grounds;
}

} // namespace gausscode
