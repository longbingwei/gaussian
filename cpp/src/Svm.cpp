// P8a-2 reference-state SVM: SU(4) candidate rows from the existing spatial
// kernel (CG_FewBody [eq:primitive]), exact extended generalized-eigenvalue
// scoring (CG_FewBody [eq:ritz], [eq:svm-candidate]), full-objective
// acceptance (span rotations under the relative cutoff are recorded),
// deterministic tie-breaking and checkpoint/restart. The kernel currently
// assembles the accepted+candidate union and extracts the new rows; the
// public candidate-row API isolates this so a kernel row mode can replace
// the extraction later without changing the selector.
#include "gausscode/Svm.h"
#include "SvmInternal.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include "gausscode/BasisGen.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Geometry.h"
#include "gausscode/Hash.h"
#include "gausscode/MultiForce.h"
#include "gausscode/Perturbation.h"
#include "gausscode/Solver.h"
#include "gausscode/Version.h"
#include "gausscode/extended/TableForce.h"
#include "gausscode/extended/TableSolver.h"
namespace gausscode {
using namespace svm_detail;
namespace {
// Validate the channel/trap combination for the spatial SVM path and
// assemble the primitive overlap/hamiltonian of a basis. A=2..4 use ell=0
// with opt.diagonalFloor; A=5 (n-alpha) supports ell=0 (S) and ell=1 (P)
// with zero diagonal floor; A=6 uses ell=0 with the primitive normalization
// scale F = det(2B)^(3/4) applied to N and H and the fixed 1e-8 floor, as in
// solveNalpha/solveA6.
void validateSpatialOptions(int particles, const SvmOptions &opt) {
  if (particles < 2 || particles > 6)
    throw std::invalid_argument("SVM spatial path supports A=2..6");
  if (opt.referenceOrbitalL != 0)
    throw std::invalid_argument(
        "referenceOrbitalL is only supported on the explicit spin-local SVM "
        "path");
  if (opt.ell < 0 || opt.ell > 1)
    throw std::invalid_argument("SVM ell must be 0 or 1");
  if (particles != 5 && opt.ell != 0)
    throw std::invalid_argument(
        "the L=1 (P) channel is supported for A=5 only");
  if (particles >= 5 && !(opt.trapMev > 0.0))
    throw std::invalid_argument(
        "trapped SVM (A=5,6) requires a positive trap energy");
  if (!(std::isfinite(opt.diagonalFloor) && opt.diagonalFloor >= 0.0))
    throw std::invalid_argument(
        "SVM diagonal floor must be finite and nonnegative");
  if (opt.ell == 1 && opt.physConst.K() <= 0.0)
    throw std::invalid_argument("invalid physical constants");
}

void assembleSpatialPrimitive(int particles, const Basis &basis,
                              const Interaction &force, const SvmOptions &opt,
                              std::vector<double> &norm, std::vector<double> &h,
                              std::vector<double> *rhoOut = nullptr) {
  const int ell = opt.ell;
  const PhysConst &pc = opt.physConst;
  const Slots slots = spatialMatrices(particles, basis, force, true, nullptr);
  PrimitiveOperators ops = spatialOperators(slots, force, ell, pc);
  h.assign(ops.kinetic.size(), 0.0);
  const double cTrap = opt.trapMev * opt.trapMev / (2.0 * pc.K());
  for (size_t k = 0; k < h.size(); ++k)
    h[k] = ops.kinetic[k] + ops.potential[k] + cTrap * ops.rho[k];
  if (!force.terms.empty()) {
    const MultiForceSlots mf = multiForceMatrices(particles, basis, force);
    for (size_t ti = 0; ti < force.terms.size(); ++ti) {
      const auto &M = mf.matrices[ti][ell == 0 ? 0 : 1];
      const double g = force.terms[ti].strengthMev;
      for (size_t k = 0; k < h.size(); ++k)
        h[k] += g * M[k];
    }
  }
  if (opt.tableForce) {
    if (ell != 0)
      throw std::invalid_argument(
          "SVM spatial path: NN table enters the L=0 pair channel only");
    // SU(4) L=0 symmetric spin-isospin pair is (s,t)=(1,0): use the 3S1
    // S-S block, matching Solver.cpp buildProblem.
    const std::vector<double> vNN =
        su4TablePotential(particles, basis, resolvedTable(*opt.tableForce));
    for (size_t k = 0; k < h.size(); ++k)
      h[k] += vNN[k];
  }
  norm = ops.norm;
  std::vector<double> rho = ops.rho;
  if (particles == 6) {
    const int d = particles - 1;
    const int n = basis.shapes;
    std::vector<double> F((size_t)n, 1.0);
    for (int j = 0; j < n; ++j)
      F[(size_t)j] =
          primitiveNormalization(&basis.widths[(size_t)j * d * d], d);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j) {
        const double f = F[(size_t)i] * F[(size_t)j];
        norm[(size_t)i * n + j] *= f;
        h[(size_t)i * n + j] *= f;
        rho[(size_t)i * n + j] *= f;
      }
  }
  if (rhoOut)
    *rhoOut = std::move(rho);
}

void evaluateSpatial(int particles, const Basis &basis,
                     const Interaction &force, const SvmOptions &opt,
                     MetricMap &map, std::vector<double> &hRet, double &energy,
                     std::vector<double> *normOut = nullptr,
                     double *radiusOut = nullptr,
                     double *objectiveOut = nullptr) {
  validateSpatialOptions(particles, opt);
  std::vector<double> norm, h, rho;
  assembleSpatialPrimitive(particles, basis, force, opt, norm, h, &rho);
  const double floor =
      particles == 6 ? std::max(1e-8, opt.diagonalFloor) : opt.diagonalFloor;
  const CanonicalResult can =
      canonicalize(norm, {h, rho}, opt.overlapTolerance, floor);
  map = can.map;
  hRet = can.operators[0];
  if (normOut)
    *normOut = norm;
  const RetainedEigenSystem eig = retainedEigenSystem(hRet, map.rank);
  if ((int)eig.values.size() <= opt.targetLevel)
    throw std::invalid_argument("SVM targetLevel exceeds the retained rank");
  energy = eig.values[(size_t)opt.targetLevel];
  if (objectiveOut)
    *objectiveOut = subspaceObjective(eig.values, opt.targetLevel);
  if (radiusOut) {
    // Matter radius sqrt(<z|rho^2|z>/A) of the target retained state
    // (matches projectProblem's matterRadiusFm).
    const int rank = map.rank;
    const std::vector<double> &z = eig.vectors[(size_t)opt.targetLevel];
    const std::vector<double> &rhoRet = can.operators[1];
    double r2 = 0.0;
    for (int a = 0; a < rank; ++a) {
      double s = 0.0;
      for (int b = 0; b < rank; ++b)
        s += rhoRet[(size_t)a * rank + b] * z[(size_t)b];
      r2 += z[(size_t)a] * s;
    }
    *radiusOut = std::sqrt(std::max(0.0, r2 / particles));
  }
}

// Check that the previously retained orthonormal span is contained in the
// newly canonicalized retained span after appending primitive shapes (which
// can change the relative overlap cutoff and drop an earlier direction).
// Matrix form: X = N C_old (nNew x rOld), G = C_new^T X (rNew x rOld);
// G^T G must be the identity on the old retained directions.
bool retainedSpanContained(const MetricMap &oldMap, const MetricMap &newMap,
                           const std::vector<double> &newNorm,
                           int oldInputShapes, double tol = 1e-8) {
  const int rOld = oldMap.rank, rNew = newMap.rank;
  if (rOld == 0)
    return true;
  if (rNew < rOld)
    return false;
  const int nNew = newMap.inputShapes;
  auto oldC = [&](int i, int z) {
    return i < oldInputShapes ? oldMap.C[(size_t)i * rOld + z] : 0.0;
  };
  std::vector<double> X((size_t)nNew * rOld, 0.0);
  for (int i = 0; i < oldInputShapes; ++i)
    for (int j = 0; j < nNew; ++j) {
      const double nij = newNorm[(size_t)j * nNew + i];
      if (nij == 0.0)
        continue;
      for (int z = 0; z < rOld; ++z) {
        const double ci = oldC(i, z);
        if (ci != 0.0)
          X[(size_t)j * rOld + z] += nij * ci;
      }
    }
  std::vector<double> g((size_t)rNew * rOld, 0.0);
  for (int w = 0; w < rNew; ++w)
    for (int i = 0; i < nNew; ++i) {
      const double cw = newMap.C[(size_t)i * rNew + w];
      if (cw == 0.0)
        continue;
      for (int z = 0; z < rOld; ++z)
        g[(size_t)w * rOld + z] += cw * X[(size_t)i * rOld + z];
    }
  for (int a = 0; a < rOld; ++a)
    for (int b = 0; b < rOld; ++b) {
      double sum = 0.0;
      for (int w = 0; w < rNew; ++w)
        sum += g[(size_t)w * rOld + a] * g[(size_t)w * rOld + b];
      const double want = (a == b) ? 1.0 : 0.0;
      if (std::fabs(sum - want) > tol)
        return false;
    }
  return true;
}

} // namespace
std::string svmStatusName(SvmStatus status) {
  switch (status) {
  case SvmStatus::Converged:
    return "converged";
  case SvmStatus::Stagnated:
    return "stagnated";
  case SvmStatus::BudgetExhausted:
    return "budget-exhausted";
  }
  return "unknown";
}
SpatialCandidateRows spatialCandidateRows(int particles, const Basis &accepted,
                                          const Basis &candidates,
                                          const Interaction &force,
                                          double trapMev,
                                          const PhysConst &physConst, int ell,
                                          const SvmOptions *options) {
  SvmOptions tmp;
  tmp.trapMev = trapMev;
  tmp.physConst = physConst;
  tmp.ell = ell;
  if (options)
    tmp.tableForce = options->tableForce;
  validateSpatialOptions(particles, tmp);
  const int d = particles - 1;
  if (accepted.particles != particles || candidates.particles != particles ||
      accepted.dim != d || candidates.dim != d || accepted.shapes < 1 ||
      candidates.shapes < 1)
    throw std::invalid_argument("spatialCandidateRows: basis mismatch");
  Basis unionBasis = concatBasis(accepted, candidates);
  std::vector<double> norm, h;
  assembleSpatialPrimitive(particles, unionBasis, force, tmp, norm, h);
  const int nA = accepted.shapes, nC = candidates.shapes, N = nA + nC;
  SpatialCandidateRows out;
  out.acceptedShapes = nA;
  out.candidateShapes = nC;
  out.overlap.assign((size_t)nC * nA, 0.0);
  out.overlapSelf.assign((size_t)nC, 0.0);
  out.hamiltonian.assign((size_t)nC * nA, 0.0);
  out.hamiltonianSelf.assign((size_t)nC, 0.0);
  for (int c = 0; c < nC; ++c) {
    const int row = nA + c;
    for (int a = 0; a < nA; ++a) {
      out.overlap[(size_t)c * nA + a] = norm[(size_t)row * N + a];
      out.hamiltonian[(size_t)c * nA + a] = h[(size_t)row * N + a];
    }
    out.overlapSelf[(size_t)c] = norm[(size_t)row * N + row];
    out.hamiltonianSelf[(size_t)c] = h[(size_t)row * N + row];
  }
  return out;
}
namespace {
// Score one candidate against accepted map/hRet/energy using the extended
// generalized eigenproblem (CG_FewBody [eq:svm-candidate], [eq:ritz]);
// returns the energy-drop gain and the residual norm squared (set to 0 when
// the candidate is treated as dependent).
void scoreCandidate(const MetricMap &map, const std::vector<double> &hRet,
                    int rank, double currentObjective,
                    const std::vector<double> &nRow,
                    const std::vector<double> &hRow, double sSelf, double hSelf,
                    const SvmOptions &opt, double &gain, double &residual) {
  const int nA = (int)nRow.size();
  std::vector<double> v((size_t)rank, 0.0), w((size_t)rank, 0.0);
  for (int i = 0; i < nA; ++i)
    for (int z = 0; z < rank; ++z) {
      v[(size_t)z] += map.C[(size_t)i * rank + z] * nRow[(size_t)i];
      w[(size_t)z] += map.C[(size_t)i * rank + z] * hRow[(size_t)i];
    }
  double proj = 0.0;
  for (double x : v)
    proj += x * x;
  residual = sSelf - proj;
  gain = 0.0;
  if (!(sSelf > 0.0) ||
      residual <= opt.residualTolerance * std::max(sSelf, 1e-300)) {
    residual = 0.0;
    return;
  }
  const int m = rank + 1;
  std::vector<double> ov((size_t)m * m, 0.0), hm((size_t)m * m, 0.0);
  for (int a = 0; a < rank; ++a) {
    ov[(size_t)a * m + a] = 1.0;
    for (int b = 0; b < rank; ++b)
      hm[(size_t)a * m + b] = hRet[(size_t)a * rank + b];
    ov[(size_t)a * m + rank] = v[(size_t)a];
    ov[(size_t)rank * m + a] = v[(size_t)a];
    hm[(size_t)a * m + rank] = w[(size_t)a];
    hm[(size_t)rank * m + a] = w[(size_t)a];
  }
  ov[(size_t)rank * m + rank] = sSelf;
  hm[(size_t)rank * m + rank] = hSelf;
  const CanonicalResult can = canonicalize(ov, {hm}, opt.overlapTolerance);
  const RetainedEigenSystem eig =
      retainedEigenSystem(can.operators[0], can.map.rank);
  if ((int)eig.values.size() < opt.targetLevel + 1) {
    gain = 0.0;
    return;
  }
  const double newObjective = subspaceObjective(eig.values, opt.targetLevel);
  gain = currentObjective - newObjective;
}
} // namespace
SvmResult referenceSvm(int particles, const Interaction &force,
                       const Basis &initial, const SvmBasisGenerator &generator,
                       const SvmOptions &options) {
  if (!generator)
    throw std::invalid_argument("referenceSvm: null generator");
  if (initial.particles != particles || initial.shapes < 1)
    throw std::invalid_argument("referenceSvm: invalid initial basis");
  if (options.maxShapes < initial.shapes)
    throw std::invalid_argument("referenceSvm: maxShapes below initial shapes");
  SvmResult res;
  if (options.maxShapes == initial.shapes)
    res.status = SvmStatus::BudgetExhausted;
  res.basis = initial;
  MetricMap map;
  std::vector<double> hRet, acceptedNorm;
  double energy = 0.0, radius = 0.0, objective = 0.0;
  evaluateSpatial(particles, res.basis, force, options, map, hRet, energy,
                  &acceptedNorm, &radius, &objective);
  res.initialEnergy = energy;
  res.finalEnergy = energy;
  res.initialObjective = objective;
  res.finalObjective = objective;
  res.targetLevel = options.targetLevel;
  res.initialMatterRadius = radius;
  res.finalMatterRadius = radius;
  res.map = map;
  res.h0 = hRet;
  int batch = 0;
  int stagnation = 0;
  if (!options.checkpointPath.empty() && options.resumeCheckpoint) {
    Checkpoint ck;
    if (readCheckpoint(options.checkpointPath, ck)) {
      if (ck.basis.particles != particles)
        throw std::runtime_error(
            "SVM checkpoint particle count does not match this run");
      if (ck.optionsHash != svmOptionsHash(particles, force, options, -1, -1))
        throw std::runtime_error(
            "SVM checkpoint does not match the current options (seed, force, "
            "trap or tolerances changed)");
      if (ck.codeCommit != codeCommit())
        std::cerr << "gausscode: warning: SVM checkpoint was written by "
                     "commit "
                  << ck.codeCommit << " (current " << codeCommit() << ")\n";
      res.checkpointResumed = true;
      res.basis = ck.basis;
      batch = ck.batches;
      res.batches = ck.batches;
      res.accepted = ck.accepted;
      res.rejected = ck.rejected;
      res.spanChanges = ck.spanChanges;
      res.acceptedLabels = ck.labels;
      res.acceptedEnergies = ck.energies;
      res.acceptedRadii = ck.radii;
      res.acceptedObjectives = ck.objectives;
      evaluateSpatial(particles, res.basis, force, options, map, hRet, energy,
                      &acceptedNorm, &radius, &objective);
      if (std::fabs(energy - ck.energy) >
          1e-8 * std::max(1.0, std::fabs(energy)))
        throw std::runtime_error(
            "SVM checkpoint energy does not match the recomputed basis");
      if (ck.hasObjective && std::fabs(objective - ck.objective) >
                                 1e-8 * std::max(1.0, std::fabs(objective)))
        throw std::runtime_error(
            "SVM checkpoint objective does not match the recomputed basis");
      res.finalEnergy = energy;
      res.finalObjective = objective;
      res.finalMatterRadius = radius;
      res.map = map;
      res.h0 = hRet;
      if (res.basis.shapes >= options.maxShapes)
        res.status = SvmStatus::BudgetExhausted;
    }
  }
  int maxBatches = options.maxBatches > 0 ? options.maxBatches : 1000000;
  while (batch < maxBatches && res.basis.shapes < options.maxShapes) {
    Basis remaining = generator(batch, options.seed);
    if (remaining.shapes == 0) {
      res.status = SvmStatus::Converged;
      break;
    }
    if (remaining.particles != particles || remaining.dim != particles - 1 ||
        (int)remaining.widths.size() !=
            remaining.shapes * (particles - 1) * (particles - 1))
      throw std::invalid_argument("referenceSvm: bad candidate batch");
    if ((int)remaining.directions.size() != remaining.shapes * (particles - 1))
      remaining.directions.assign((size_t)remaining.shapes * (particles - 1),
                                  0.0);
    bool acceptedAny = false;
    while (remaining.shapes > 0 && res.basis.shapes < options.maxShapes) {
      SpatialCandidateRows rows = spatialCandidateRows(
          particles, res.basis, remaining, force, options.trapMev,
          options.physConst, options.ell, &options);
      int best = -1;
      double bestGain = options.energyTolerance;
      std::vector<int> dependent;
      for (int c = 0; c < remaining.shapes; ++c) {
        std::vector<double> nr(
            rows.overlap.begin() + (size_t)c * rows.acceptedShapes,
            rows.overlap.begin() + (size_t)(c + 1) * rows.acceptedShapes);
        std::vector<double> hr(
            rows.hamiltonian.begin() + (size_t)c * rows.acceptedShapes,
            rows.hamiltonian.begin() + (size_t)(c + 1) * rows.acceptedShapes);
        double gain = 0.0, residual = 0.0;
        scoreCandidate(res.map, res.h0, res.map.rank, res.finalObjective, nr,
                       hr, rows.overlapSelf[(size_t)c],
                       rows.hamiltonianSelf[(size_t)c], options, gain,
                       residual);
        if (residual <= 0.0) {
          dependent.push_back(c);
          continue;
        }
        if (gain > bestGain) {
          best = c;
          bestGain = gain;
        }
      }
      // Drop dependent candidates once, counting each distinct candidate
      // rejected; remaining below-tolerance candidates are counted if the
      // batch yields no improvement.
      for (auto it = dependent.rbegin(); it != dependent.rend(); ++it) {
        if (best >= 0 && *it < best)
          --best;
        remaining = removeShape(remaining, *it);
        ++res.rejected;
      }
      if (best < 0) {
        res.rejected += remaining.shapes;
        if (!acceptedAny)
          ++stagnation;
        break;
      }
      // Full-space recheck: the extended generalized-eigenvalue score
      // assumes the retained map stays nested. A repeated relative overlap
      // cutoff can drop an earlier direction; reject the candidate instead
      // of silently replacing the retained span, then rescore the batch.
      Basis trial = res.basis;
      appendShape(trial, remaining, best);
      MetricMap trialMap;
      std::vector<double> trialH, trialNorm;
      double trialEnergy = 0.0, trialRadius = 0.0, trialObjective = 0.0;
      evaluateSpatial(particles, trial, force, options, trialMap, trialH,
                      trialEnergy, &trialNorm, &trialRadius, &trialObjective);
      const bool nested =
          retainedSpanContained(res.map, trialMap, trialNorm, res.basis.shapes);
      if (!(trialObjective < res.finalObjective - options.energyTolerance)) {
        ++res.rejected;
        remaining = removeShape(remaining, best);
        continue;
      }
      if (!nested)
        ++res.spanChanges; // recorded; full-space energy was rechecked
      acceptedAny = true;
      stagnation = 0;
      res.basis = std::move(trial);
      res.map = std::move(trialMap);
      res.h0 = std::move(trialH);
      acceptedNorm = std::move(trialNorm);
      res.finalEnergy = trialEnergy;
      res.finalObjective = trialObjective;
      res.finalMatterRadius = trialRadius;
      res.accepted++;
      res.acceptedLabels.push_back("batch" + std::to_string(batch) +
                                   "-candidate" + std::to_string(best));
      res.acceptedEnergies.push_back(trialEnergy);
      res.acceptedRadii.push_back(trialRadius);
      res.acceptedObjectives.push_back(trialObjective);
      remaining = removeShape(remaining, best);
    }
    ++res.batches;
    ++batch;
    writeCheckpoint(options.checkpointPath, particles, force, options, res,
                    batch);
    if (res.basis.shapes >= options.maxShapes) {
      res.status = SvmStatus::BudgetExhausted;
      break;
    }
    if (stagnation >= options.stagnationWindow) {
      res.status = SvmStatus::Stagnated;
      break;
    }
    if (batch >= maxBatches) {
      res.status = SvmStatus::BudgetExhausted;
      break;
    }
  }
  if (options.observableTolerance > 0.0 && res.accepted > 0 &&
      !res.acceptedRadii.empty()) {
    const double prev = res.acceptedRadii.size() > 1
                            ? res.acceptedRadii[res.acceptedRadii.size() - 2]
                            : res.initialMatterRadius;
    res.observableConverged =
        std::fabs(res.finalMatterRadius - prev) <= options.observableTolerance;
  }
  return res;
}

namespace svm_detail {
// Deterministic nonzero global vectors for L=1 candidates when a generator
// supplies width-only shapes.
void ensureLinearDirections(Basis &basis, int particles) {
  const int d = particles - 1;
  if ((int)basis.directions.size() != basis.shapes * d)
    basis.directions.assign((size_t)basis.shapes * d, 0.0);
  const Geometry geo(particles);
  const auto &pairDirs = geo.directions();
  const int npair = geo.nPairs();
  for (int i = 0; i < basis.shapes; ++i) {
    double *dir = &basis.directions[(size_t)i * d];
    double n2 = 0.0;
    for (int k = 0; k < d; ++k) {
      if (!std::isfinite(dir[k]))
        throw std::invalid_argument(
            "explicitReferenceSvm: L=1 candidate directions must be finite");
      n2 += dir[k] * dir[k];
    }
    if (!std::isfinite(n2))
      throw std::invalid_argument(
          "explicitReferenceSvm: L=1 candidate directions overflow");
    if (n2 > 0.0)
      continue;
    const int slot = i % npair;
    for (int k = 0; k < d; ++k)
      dir[k] = pairDirs[(size_t)slot * d + k];
  }
}

SvmResult runExplicitReferenceSvm(
    int particles, const Interaction &force, const Basis &initial,
    const SvmBasisGenerator &generator, int twoS, int twoT,
    const SvmOptions &options, const std::string &tableKey,
    const std::function<ExplicitSectorStates(const Basis &)> &statesOf) {
  if (!generator)
    throw std::invalid_argument("explicitReferenceSvm: null generator");
  const bool clusterSpin = particles == 5 || particles == 6;
  if (!clusterSpin && particles != 3 && particles != 4)
    throw std::invalid_argument("explicitReferenceSvm supports A=3..6");
  if (initial.particles != particles || initial.shapes < 1)
    throw std::invalid_argument("explicitReferenceSvm: invalid initial basis");
  if (options.maxShapes < initial.shapes)
    throw std::invalid_argument(
        "explicitReferenceSvm: maxShapes below initial shapes");
  if (options.observableTolerance > 0.0)
    throw std::invalid_argument(
        "observableTolerance is only supported on the spatial SVM path");
  if (options.referenceOrbitalL != 0 && options.referenceOrbitalL != 1)
    throw std::invalid_argument(
        "explicitReferenceSvm: referenceOrbitalL must be 0 or 1");
  if (clusterSpin) {
    if (force.kind != "spin-local")
      throw std::invalid_argument(
          "explicitReferenceSvm: A=5,6 cluster SVM requires the spin-local "
          "force");
    if (options.ell < 0 || options.ell > 1)
      throw std::invalid_argument("SVM ell must be 0 or 1");
    if (particles == 6 && options.ell != 0)
      throw std::invalid_argument(
          "the L=1 (P) channel is supported for A=5 only");
    if (options.referenceOrbitalL != 0)
      throw std::invalid_argument(
          "referenceOrbitalL is only supported for A=3,4 spin-local SVM");
    if (!(options.trapMev > 0.0))
      throw std::invalid_argument(
          "A=5,6 spin-local SVM requires a positive trap");
  }
  const bool linear =
      options.referenceOrbitalL == 1 || (particles == 5 && options.ell == 1);
  if (linear) {
    const int d = particles - 1;
    if ((int)initial.directions.size() != initial.shapes * d)
      throw std::invalid_argument(
          "explicitReferenceSvm: L=1 reference requires nonzero directions");
    for (int i = 0; i < initial.shapes; ++i) {
      double n2 = 0.0;
      for (int k = 0; k < d; ++k) {
        const double v = initial.directions[(size_t)i * d + k];
        if (!std::isfinite(v))
          throw std::invalid_argument(
              "explicitReferenceSvm: L=1 reference requires finite "
              "directions");
        n2 += v * v;
      }
      if (!(std::isfinite(n2) && n2 > 0.0))
        throw std::invalid_argument(
            "explicitReferenceSvm: L=1 reference requires nonzero directions");
    }
  }
  SvmResult res;
  res.referenceOrbitalL = options.referenceOrbitalL;
  if (options.maxShapes == initial.shapes)
    res.status = SvmStatus::BudgetExhausted;
  res.basis = initial;
  auto evaluate = [&](const Basis &b, MetricMap &map, std::vector<double> &h0,
                      double &energy, double &objective) {
    ExplicitSectorStates st = statesOf(b);
    if ((int)st.values.size() <= options.targetLevel)
      throw std::invalid_argument(
          "explicitReferenceSvm: targetLevel exceeds the retained rank");
    map = st.map;
    h0 = st.h0;
    energy = st.values[(size_t)options.targetLevel];
    objective = subspaceObjective(st.values, options.targetLevel);
  };
  MetricMap map;
  std::vector<double> h0;
  double energy = 0.0, objective = 0.0;
  evaluate(res.basis, map, h0, energy, objective);
  res.initialEnergy = res.finalEnergy = energy;
  res.initialObjective = res.finalObjective = objective;
  res.targetLevel = options.targetLevel;
  res.map = map;
  res.h0 = h0;
  int batch = 0, stagnation = 0;
  if (!options.checkpointPath.empty() && options.resumeCheckpoint) {
    Checkpoint ck;
    if (readCheckpoint(options.checkpointPath, ck)) {
      if (ck.basis.particles != particles)
        throw std::runtime_error(
            "SVM checkpoint particle count does not match this run");
      if (ck.optionsHash !=
          svmOptionsHash(particles, force, options, twoS, twoT, tableKey))
        throw std::runtime_error(
            "SVM checkpoint does not match the current options (seed, force, "
            "trap, sector or tolerances changed)");
      if (ck.codeCommit != codeCommit())
        std::cerr << "gausscode: warning: SVM checkpoint was written by "
                     "commit "
                  << ck.codeCommit << " (current " << codeCommit() << ")\n";
      res.checkpointResumed = true;
      res.basis = ck.basis;
      batch = ck.batches;
      res.batches = ck.batches;
      res.accepted = ck.accepted;
      res.rejected = ck.rejected;
      res.spanChanges = ck.spanChanges;
      res.acceptedLabels = ck.labels;
      res.acceptedEnergies = ck.energies;
      res.acceptedObjectives = ck.objectives;
      evaluate(res.basis, map, h0, energy, objective);
      if (std::fabs(energy - ck.energy) >
          1e-8 * std::max(1.0, std::fabs(energy)))
        throw std::runtime_error(
            "SVM checkpoint energy does not match the recomputed basis");
      if (ck.hasObjective && std::fabs(objective - ck.objective) >
                                 1e-8 * std::max(1.0, std::fabs(objective)))
        throw std::runtime_error(
            "SVM checkpoint objective does not match the recomputed basis");
      res.finalEnergy = energy;
      res.finalObjective = objective;
      res.map = map;
      res.h0 = h0;
      if (res.basis.shapes >= options.maxShapes)
        res.status = SvmStatus::BudgetExhausted;
    }
  }
  const int maxBatches = options.maxBatches > 0 ? options.maxBatches : 1000000;
  while (batch < maxBatches && res.basis.shapes < options.maxShapes) {
    Basis remaining = generator(batch, options.seed);
    if (remaining.shapes == 0) {
      res.status = SvmStatus::Converged;
      break;
    }
    if (remaining.particles != particles || remaining.dim != particles - 1 ||
        (int)remaining.widths.size() !=
            remaining.shapes * (particles - 1) * (particles - 1))
      throw std::invalid_argument("explicitReferenceSvm: bad candidate batch");
    if ((int)remaining.directions.size() != remaining.shapes * (particles - 1))
      remaining.directions.assign((size_t)remaining.shapes * (particles - 1),
                                  0.0);
    if (linear)
      ensureLinearDirections(remaining, particles);
    bool acceptedAny = false;
    while (remaining.shapes > 0 && res.basis.shapes < options.maxShapes) {
      int best = -1;
      double bestObjective = res.finalObjective - options.energyTolerance;
      MetricMap bestMap;
      std::vector<double> bestH;
      double bestE = 0.0, bestO = 0.0;
      for (int c = 0; c < remaining.shapes; ++c) {
        Basis trial = res.basis;
        appendShape(trial, remaining, c);
        MetricMap tm;
        std::vector<double> th;
        double te = 0.0, to = 0.0;
        evaluate(trial, tm, th, te, to);
        if (to < bestObjective) {
          bestObjective = to;
          best = c;
          bestMap = std::move(tm);
          bestH = std::move(th);
          bestE = te;
          bestO = to;
        }
      }
      if (best < 0) {
        res.rejected += remaining.shapes;
        if (!acceptedAny)
          ++stagnation;
        break;
      }
      appendShape(res.basis, remaining, best);
      res.accepted++;
      res.acceptedLabels.push_back("batch" + std::to_string(batch) +
                                   "-candidate" + std::to_string(best));
      // Reuse the trial evaluation of the winning candidate.
      map = std::move(bestMap);
      h0 = std::move(bestH);
      energy = bestE;
      objective = bestO;
      res.finalEnergy = energy;
      res.finalObjective = objective;
      res.map = map;
      res.h0 = h0;
      res.acceptedEnergies.push_back(energy);
      res.acceptedObjectives.push_back(objective);
      acceptedAny = true;
      stagnation = 0;
      remaining = removeShape(remaining, best);
    }
    ++res.batches;
    ++batch;
    writeCheckpoint(options.checkpointPath, particles, force, options, res,
                    batch, twoS, twoT, tableKey);
    if (res.basis.shapes >= options.maxShapes) {
      res.status = SvmStatus::BudgetExhausted;
      break;
    }
    if (stagnation >= options.stagnationWindow) {
      res.status = SvmStatus::Stagnated;
      break;
    }
    if (batch >= maxBatches) {
      res.status = SvmStatus::BudgetExhausted;
      break;
    }
  }
  return res;
}
} // namespace svm_detail

namespace {
SvmResult runClusterL2ReferenceSvm(int particles, const Interaction &force,
                                   const Basis &initial, const Basis &l2Initial,
                                   const SvmBasisGenerator &generator,
                                   const SvmBasisGenerator &l2Generator,
                                   const SvmOptions &options) {
  if (particles != 5 && particles != 6)
    throw std::invalid_argument(
        "explicitReferenceSvm: cluster L=2 SVM supports A=5,6 only");
  if (!generator)
    throw std::invalid_argument("explicitReferenceSvm: null generator");
  if (options.clusterChannel != "D" && options.clusterChannel != "SD")
    throw std::invalid_argument(
        "explicitReferenceSvm: clusterChannel must be D or SD");
  if (force.kind != "spin-local")
    throw std::invalid_argument(
        "explicitReferenceSvm: A=5,6 cluster SVM requires the spin-local "
        "force");
  if (options.ell != 0)
    throw std::invalid_argument(
        "explicitReferenceSvm: D/SD cluster SVM does not use ell");
  if (options.referenceOrbitalL != 0)
    throw std::invalid_argument(
        "referenceOrbitalL is only supported for A=3,4 spin-local SVM");
  if (options.observableTolerance > 0.0)
    throw std::invalid_argument(
        "observableTolerance is only supported on the spatial SVM path");
  if (!(options.trapMev > 0.0))
    throw std::invalid_argument(
        "A=5,6 cluster L=2 SVM requires a positive trap");
  const int d = particles - 1;
  auto validBasis = [&](const Basis &b, const char *what, bool needDirs) {
    if (b.particles != particles || b.dim != d || b.shapes < 1 ||
        (int)b.widths.size() != b.shapes * d * d ||
        (needDirs && (int)b.directions.size() != b.shapes * d))
      throw std::invalid_argument(
          std::string("explicitReferenceSvm: invalid ") + what + " basis");
  };
  validBasis(initial, "initial L=0", false);
  Basis l2 = l2Initial.shapes > 0 ? l2Initial : initial;
  validBasis(l2, "L=2", true);
  if (options.maxShapes < initial.shapes || options.maxShapes < l2.shapes)
    throw std::invalid_argument(
        "explicitReferenceSvm: maxShapes below initial shapes");
  for (int i = 0; i < l2.shapes; ++i) {
    double n2 = 0.0;
    for (int k = 0; k < d; ++k) {
      const double v = l2.directions[(size_t)i * d + k];
      if (!std::isfinite(v))
        throw std::invalid_argument(
            "explicitReferenceSvm: L=2 reference requires finite directions");
      n2 += v * v;
    }
    if (!(std::isfinite(n2) && n2 > 0.0))
      throw std::invalid_argument(
          "explicitReferenceSvm: L=2 reference requires nonzero directions");
  }
  const bool includeL0 = options.clusterChannel == "SD";
  const double floor = particles == 6 ? std::max(1e-8, options.diagonalFloor)
                                      : options.diagonalFloor;
  SvmResult res;
  res.referenceOrbitalL = 0;
  res.targetLevel = options.targetLevel;
  if (initial.shapes == options.maxShapes || l2.shapes == options.maxShapes)
    res.status = SvmStatus::BudgetExhausted;
  res.basis = initial;
  if ((int)res.basis.directions.size() != res.basis.shapes * d)
    res.basis.directions.assign((size_t)res.basis.shapes * d, 0.0);
  res.l2Basis = l2;
  auto evaluate = [&](const Basis &b0, const Basis &b2, MetricMap &map,
                      std::vector<double> &h0, double &energy,
                      double &objective, double &radius) {
    SolveExtras extras;
    std::vector<double> extra;
    if (options.tableForce) {
      extra = clusterOrbitalTablePotential(
          particles, b0, b2, resolvedTable(*options.tableForce), includeL0);
      extras.clusterOrbitalPotential = &extra;
    }
    const ExplicitSectorStates st = clusterOrbitalReferenceStates(
        particles, b0, b2, force, includeL0, options.trapMev,
        options.overlapTolerance, options.physConst, nullptr, floor, extras);
    if (st.rank < 1 || (int)st.values.size() <= options.targetLevel)
      throw std::invalid_argument(
          "explicitReferenceSvm: targetLevel exceeds the retained rank");
    map = st.map;
    h0 = st.h0;
    energy = st.values[(size_t)options.targetLevel];
    objective = subspaceObjective(st.values, options.targetLevel);
    const int rank = st.rank;
    const std::vector<double> &z = st.vectors[(size_t)options.targetLevel];
    double r2 = 0.0;
    for (int a = 0; a < rank; ++a) {
      double s = 0.0;
      for (int b = 0; b < rank; ++b)
        s += st.rho[(size_t)a * rank + (size_t)b] * z[(size_t)b];
      r2 += z[(size_t)a] * s;
    }
    radius = std::sqrt(std::max(0.0, r2 / (double)particles));
  };
  MetricMap map;
  std::vector<double> h0;
  double energy = 0.0, objective = 0.0, radius = 0.0;
  evaluate(res.basis, res.l2Basis, map, h0, energy, objective, radius);
  res.initialEnergy = res.finalEnergy = energy;
  res.initialObjective = res.finalObjective = objective;
  res.initialMatterRadius = res.finalMatterRadius = radius;
  res.map = map;
  res.h0 = h0;
  res.referenceBlocks = 1;
  res.l2Rank = map.rank;
  int batch = 0, stagnation = 0;
  if (!options.checkpointPath.empty() && options.resumeCheckpoint) {
    Checkpoint ck;
    if (readCheckpoint(options.checkpointPath, ck)) {
      if (ck.basis.particles != particles)
        throw std::runtime_error(
            "SVM checkpoint particle count does not match this run");
      if (ck.optionsHash != svmOptionsHash(particles, force, options, 0, 0))
        throw std::runtime_error(
            "SVM checkpoint does not match the current options (seed, force, "
            "trap, sector or tolerances changed)");
      if (ck.codeCommit != codeCommit())
        std::cerr << "gausscode: warning: SVM checkpoint was written by "
                     "commit "
                  << ck.codeCommit << " (current " << codeCommit() << ")\n";
      res.checkpointResumed = true;
      if (!ck.hasL2Basis)
        throw std::runtime_error(
            "SVM checkpoint has no L=2 basis for a cluster D/SD run");
      res.basis = ck.basis;
      res.l2Basis = ck.l2Basis;
      batch = ck.batches;
      res.batches = ck.batches;
      res.accepted = ck.accepted;
      res.rejected = ck.rejected;
      res.spanChanges = ck.spanChanges;
      res.acceptedLabels = ck.labels;
      res.acceptedEnergies = ck.energies;
      res.acceptedRadii = ck.radii;
      res.acceptedObjectives = ck.objectives;
      evaluate(res.basis, res.l2Basis, map, h0, energy, objective, radius);
      if (std::fabs(energy - ck.energy) >
          1e-8 * std::max(1.0, std::fabs(energy)))
        throw std::runtime_error(
            "SVM checkpoint energy does not match the recomputed basis");
      if (ck.hasObjective && std::fabs(objective - ck.objective) >
                                 1e-8 * std::max(1.0, std::fabs(objective)))
        throw std::runtime_error(
            "SVM checkpoint objective does not match the recomputed basis");
      res.finalEnergy = energy;
      res.finalObjective = objective;
      res.finalMatterRadius = radius;
      res.map = map;
      res.h0 = h0;
      res.l2Rank = map.rank;
      if (res.basis.shapes >= options.maxShapes ||
          res.l2Basis.shapes >= options.maxShapes)
        res.status = SvmStatus::BudgetExhausted;
    }
  }
  const int maxBatches = options.maxBatches > 0 ? options.maxBatches : 1000000;
  const Geometry geo(particles);
  while (batch < maxBatches && res.basis.shapes < options.maxShapes &&
         res.l2Basis.shapes < options.maxShapes) {
    Basis remaining = generator(batch, options.seed);
    if (remaining.shapes == 0) {
      res.status = SvmStatus::Converged;
      break;
    }
    if (remaining.particles != particles || remaining.dim != d ||
        remaining.shapes < 1 ||
        (int)remaining.widths.size() != remaining.shapes * d * d)
      throw std::invalid_argument("explicitReferenceSvm: bad candidate batch");
    if ((int)remaining.directions.size() != remaining.shapes * d)
      remaining.directions.assign((size_t)remaining.shapes * d, 0.0);
    Basis remaining2;
    if (l2Generator) {
      remaining2 = l2Generator(batch, options.seed);
      if (remaining2.shapes != 0) {
        if (remaining2.shapes != remaining.shapes ||
            remaining2.particles != particles || remaining2.dim != d ||
            (int)remaining2.widths.size() != remaining2.shapes * d * d ||
            (!remaining2.directions.empty() &&
             (int)remaining2.directions.size() != remaining2.shapes * d))
          throw std::invalid_argument(
              "explicitReferenceSvm: L=2 candidate batch mismatch");
        if ((int)remaining2.directions.size() != remaining2.shapes * d)
          remaining2.directions.assign((size_t)remaining2.shapes * d, 0.0);
      }
    }
    bool acceptedAny = false;
    while (remaining.shapes > 0 && res.basis.shapes < options.maxShapes &&
           res.l2Basis.shapes < options.maxShapes) {
      int best = -1;
      double bestObjective = res.finalObjective - options.energyTolerance;
      Basis best0, best2;
      MetricMap bestMap;
      std::vector<double> bestH;
      double bestE = 0.0, bestO = 0.0, bestR = 0.0;
      for (int c = 0; c < remaining.shapes; ++c) {
        Basis trial0 = res.basis;
        appendStageBShape(trial0, remaining, c, nullptr);
        Basis trial2 = res.l2Basis;
        const bool useL2Batch = remaining2.shapes > 0;
        const Basis &l2Src = useL2Batch ? remaining2 : remaining;
        const std::vector<double> dir =
            stageBCandidateDirection(geo, l2Src, c, trial2.shapes * 7 + c);
        appendStageBShape(trial2, l2Src, c, &dir);
        MetricMap tm;
        std::vector<double> th;
        double te = 0.0, to = 0.0, tr = 0.0;
        bool trialOk = true;
        try {
          evaluate(trial0, trial2, tm, th, te, to, tr);
        } catch (const std::invalid_argument &) {
          throw;
        } catch (const std::runtime_error &) {
          trialOk = false;
        }
        if (trialOk && to < bestObjective) {
          bestObjective = to;
          best = c;
          best0 = std::move(trial0);
          best2 = std::move(trial2);
          bestMap = std::move(tm);
          bestH = std::move(th);
          bestE = te;
          bestO = to;
          bestR = tr;
        }
      }
      if (best < 0) {
        res.rejected += remaining.shapes;
        if (!acceptedAny)
          ++stagnation;
        break;
      }
      res.basis = std::move(best0);
      res.l2Basis = std::move(best2);
      res.accepted++;
      res.acceptedLabels.push_back("batch" + std::to_string(batch) +
                                   "-candidate" + std::to_string(best));
      map = std::move(bestMap);
      h0 = std::move(bestH);
      energy = bestE;
      objective = bestO;
      radius = bestR;
      res.finalEnergy = energy;
      res.finalObjective = objective;
      res.finalMatterRadius = radius;
      res.map = map;
      res.h0 = h0;
      res.l2Rank = map.rank;
      res.acceptedEnergies.push_back(energy);
      res.acceptedObjectives.push_back(objective);
      res.acceptedRadii.push_back(radius);
      acceptedAny = true;
      stagnation = 0;
      remaining = removeShape(remaining, best);
      if (remaining2.shapes > 0)
        remaining2 = removeShape(remaining2, best);
    }
    ++res.batches;
    ++batch;
    writeCheckpoint(options.checkpointPath, particles, force, options, res,
                    batch, 0, 0, std::string(), &res.l2Basis, false);
    if (res.basis.shapes >= options.maxShapes ||
        res.l2Basis.shapes >= options.maxShapes) {
      res.status = SvmStatus::BudgetExhausted;
      break;
    }
    if (stagnation >= options.stagnationWindow) {
      res.status = SvmStatus::Stagnated;
      break;
    }
    if (batch >= maxBatches) {
      res.status = SvmStatus::BudgetExhausted;
      break;
    }
  }
  return res;
}

} // namespace

SvmResult explicitReferenceSvm(int particles, const Interaction &force,
                               const Basis &initial,
                               const SvmBasisGenerator &generator, int twoS,
                               int twoT, const SvmOptions &options,
                               const SvmBasisGenerator &l2Generator) {
  if (!(std::isfinite(options.diagonalFloor) && options.diagonalFloor >= 0.0))
    throw std::invalid_argument("explicitReferenceSvm: invalid diagonal floor");
  if (particles == 5 || particles == 6) {
    if (options.clusterChannel == "D" || options.clusterChannel == "SD")
      return runClusterL2ReferenceSvm(
          particles, force, initial,
          options.l2Basis.shapes > 0 ? options.l2Basis : initial, generator,
          l2Generator, options);
    if (!options.clusterChannel.empty())
      throw std::invalid_argument(
          "explicitReferenceSvm: clusterChannel must be D or SD");
    const double floor = particles == 6 ? std::max(1e-8, options.diagonalFloor)
                                        : options.diagonalFloor;
    return runExplicitReferenceSvm(
        particles, force, initial, generator, twoS, twoT, options,
        std::string(), [&](const Basis &b) {
          SolveExtras extras;
          std::vector<double> extra;
          if (options.tableForce) {
            extra = clusterTablePotential(
                particles, b, resolvedTable(*options.tableForce), options.ell);
            extras.extraPotentials[(size_t)options.ell] = &extra;
          }
          return clusterSpinReferenceStates(
              particles, b, force, options.ell, options.trapMev,
              options.overlapTolerance, floor, options.physConst, extras);
        });
  }
  if (!options.clusterChannel.empty())
    throw std::invalid_argument(
        "explicitReferenceSvm: clusterChannel is supported for A=5,6 only");
  if (options.tableForce)
    throw std::invalid_argument(
        "explicitReferenceSvm: tableForce is supported for A=5,6 cluster "
        "reference SVM only");
  return runExplicitReferenceSvm(
      particles, force, initial, generator, twoS, twoT, options, std::string(),
      [&](const Basis &b) {
        return explicitSectorStates(
            particles, b, force, twoS, twoT, options.trapMev,
            options.overlapTolerance, options.physConst,
            options.referenceOrbitalL, false, options.diagonalFloor);
      });
}

SvmBasisGenerator trialSvmGenerator(int particles, const Interaction &force,
                                    const Basis &initial,
                                    const PhysConst &physConst, int batchSize,
                                    int maxShapes, uint64_t seed) {
  if (batchSize < 1)
    throw std::invalid_argument(
        "trialSvmGenerator: batchSize must be positive");
  if (maxShapes < initial.shapes)
    throw std::invalid_argument(
        "trialSvmGenerator: maxShapes below the initial basis");
  if (initial.particles != particles || initial.dim != particles - 1)
    throw std::invalid_argument("trialSvmGenerator: invalid initial basis");
  return [initial, force, particles, physConst, batchSize, maxShapes,
          seed](int batch, uint64_t) -> Basis {
    const int d = particles - 1;
    const int fullCount =
        std::min(maxShapes, (int)initial.shapes + (batch + 1) * batchSize);
    const Basis full =
        trialShapes(particles, force, fullCount, seed, physConst);
    const int first = initial.shapes + batch * batchSize;
    Basis out;
    out.particles = particles;
    out.dim = d;
    out.shapes = 0;
    for (int k = 0;
         k < batchSize && first + k < full.shapes && first + k < maxShapes;
         ++k) {
      const int idx = first + k;
      out.widths.insert(out.widths.end(),
                        full.widths.begin() + (size_t)idx * d * d,
                        full.widths.begin() + (size_t)(idx + 1) * d * d);
      out.directions.insert(out.directions.end(),
                            full.directions.begin() + (size_t)idx * d,
                            full.directions.begin() + (size_t)(idx + 1) * d);
      ++out.shapes;
    }
    return out;
  };
}

} // namespace gausscode
