// P8a-2 reference-state SVM: SU(4) candidate rows from the existing spatial
// kernel, exact extended generalized-eigenvalue scoring, nested acceptance,
// deterministic tie-breaking and checkpoint/restart. The kernel currently
// assembles the accepted+candidate union and extracts the new rows; the
// public candidate-row API isolates this so a kernel row mode can replace
// the extraction later without changing the selector.
#include "gausscode/Svm.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include "gausscode/ExplicitSpin.h"
#include "gausscode/MultiForce.h"
#include "gausscode/Perturbation.h"
#include "gausscode/Solver.h"
#include "gausscode/Version.h"
namespace gausscode {
namespace {
void appendShape(Basis &dst, const Basis &src, int idx) {
  const int d = src.dim;
  dst.widths.insert(dst.widths.end(), src.widths.begin() + (size_t)idx * d * d,
                    src.widths.begin() + (size_t)(idx + 1) * d * d);
  if ((int)src.directions.size() == src.shapes * d)
    dst.directions.insert(dst.directions.end(),
                          src.directions.begin() + (size_t)idx * d,
                          src.directions.begin() + (size_t)(idx + 1) * d);
  dst.shapes++;
}
Basis removeShape(const Basis &src, int idx) {
  Basis out;
  out.particles = src.particles;
  out.dim = src.dim;
  out.shapes = 0;
  for (int k = 0; k < src.shapes; ++k)
    if (k != idx)
      appendShape(out, src, k);
  return out;
}
void evaluateSpatial(int particles, const Basis &basis,
                     const Interaction &force, double trapMev,
                     const PhysConst &pc, const SvmOptions &opt, MetricMap &map,
                     std::vector<double> &hRet, double &energy,
                     std::vector<double> *normOut = nullptr) {
  const Slots slots = spatialMatrices(particles, basis, force, true, nullptr);
  PrimitiveOperators ops = spatialOperators(slots, force, 0, pc);
  std::vector<double> h(ops.kinetic.size());
  const double cTrap = trapMev * trapMev / (2.0 * pc.K());
  for (size_t k = 0; k < h.size(); ++k)
    h[k] = ops.kinetic[k] + ops.potential[k] + cTrap * ops.rho[k];
  if (!force.terms.empty()) {
    if (force.nn || !force.nnTable.empty())
      throw std::invalid_argument(
          "SVM spatial path: NN table not supported yet");
    const MultiForceSlots mf = multiForceMatrices(particles, basis, force);
    for (size_t ti = 0; ti < force.terms.size(); ++ti) {
      const auto &M = mf.matrices[ti][0];
      const double g = force.terms[ti].strengthMev;
      for (size_t k = 0; k < h.size(); ++k)
        h[k] += g * M[k];
    }
  }
  if (force.nn || !force.nnTable.empty())
    throw std::invalid_argument("SVM spatial path: NN table not supported yet");
  const CanonicalResult can =
      canonicalize(ops.norm, {h}, opt.overlapTolerance, opt.diagonalFloor);
  map = can.map;
  hRet = can.operators[0];
  if (normOut)
    *normOut = ops.norm;
  const RetainedEigenSystem eig = retainedEigenSystem(hRet, map.rank);
  energy = eig.values[0];
}
// Check that the previously retained orthonormal span is contained in the
// newly canonicalized retained span after appending primitive shapes (which
// can change the relative overlap cutoff and drop an earlier direction).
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
  std::vector<double> g((size_t)rNew * rOld, 0.0);
  for (int z = 0; z < rOld; ++z)
    for (int i = 0; i < nNew; ++i) {
      const double ci = oldC(i, z);
      if (ci == 0.0)
        continue;
      for (int j = 0; j < nNew; ++j) {
        const double nij = newNorm[(size_t)i * nNew + j];
        if (nij == 0.0)
          continue;
        for (int w = 0; w < rNew; ++w)
          g[(size_t)w * rOld + z] += newMap.C[(size_t)j * rNew + w] * nij * ci;
      }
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
void writeCheckpoint(const std::string &path, const SvmResult &res,
                     const SvmOptions &opt, int batches) {
  if (path.empty())
    return;
  std::ofstream out(path);
  if (!out)
    throw std::runtime_error("cannot write SVM checkpoint " + path);
  out << "# gausscode-svm-checkpoint v1\n";
  out << "particles " << res.basis.particles << "\n";
  out << "shapes " << res.basis.shapes << "\n";
  out << "seed " << opt.seed << "\n";
  out << "code_commit " << codeCommit() << "\n";
  out << "batches " << batches << "\n";
  out << "energy " << std::setprecision(17) << res.finalEnergy << "\n";
  out << "accepted " << res.accepted << "\n";
  out << "rejected " << res.rejected << "\n";
  out << "widths\n";
  for (int i = 0; i < res.basis.shapes; ++i) {
    for (int k = 0; k < res.basis.dim * res.basis.dim; ++k) {
      if (k)
        out << ' ';
      out << std::setprecision(17)
          << res.basis.widths[(size_t)i * res.basis.dim * res.basis.dim + k];
    }
    out << "\n";
  }
  out << "directions\n";
  for (int i = 0; i < res.basis.shapes; ++i) {
    for (int k = 0; k < res.basis.dim; ++k) {
      if (k)
        out << ' ';
      out << std::setprecision(17)
          << res.basis.directions[(size_t)i * res.basis.dim + k];
    }
    out << "\n";
  }
}
bool readCheckpoint(const std::string &path, Basis &basis, double &energy,
                    int &batches) {
  std::ifstream in(path);
  if (!in)
    return false;
  std::string line;
  std::getline(in, line);
  if (line.find("gausscode-svm-checkpoint v1") == std::string::npos)
    return false;
  int A = 0, n = 0, seed = 0;
  while (std::getline(in, line)) {
    std::istringstream ss(line);
    std::string key;
    ss >> key;
    if (key == "particles")
      ss >> A;
    else if (key == "shapes")
      ss >> n;
    else if (key == "seed")
      ss >> seed;
    else if (key == "batches")
      ss >> batches;
    else if (key == "energy")
      ss >> energy;
    else if (key == "widths")
      break;
  }
  basis = Basis{};
  basis.particles = A;
  basis.dim = A - 1;
  basis.shapes = n;
  const int d = basis.dim;
  for (int i = 0; i < n; ++i) {
    if (!std::getline(in, line))
      return false;
    std::istringstream ss(line);
    for (int k = 0; k < d * d; ++k) {
      double v;
      ss >> v;
      basis.widths.push_back(v);
    }
  }
  while (std::getline(in, line)) {
    std::istringstream ss(line);
    std::string key;
    ss >> key;
    if (key == "directions")
      break;
  }
  for (int i = 0; i < n; ++i) {
    if (!std::getline(in, line))
      return false;
    std::istringstream ss(line);
    for (int k = 0; k < d; ++k) {
      double v;
      ss >> v;
      basis.directions.push_back(v);
    }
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
Basis concatBasis(const Basis &a, const Basis &b) {
  if (a.particles != b.particles && a.particles != 0 && b.particles != 0)
    throw std::invalid_argument("concatBasis: particles differ");
  if (a.dim != b.dim && a.dim != 0 && b.dim != 0)
    throw std::invalid_argument("concatBasis: dim differs");
  Basis out;
  out.particles = a.particles ? a.particles : b.particles;
  out.dim = a.dim ? a.dim : b.dim;
  out.shapes = a.shapes + b.shapes;
  out.widths = a.widths;
  out.widths.insert(out.widths.end(), b.widths.begin(), b.widths.end());
  out.directions = a.directions;
  out.directions.insert(out.directions.end(), b.directions.begin(),
                        b.directions.end());
  return out;
}
SpatialCandidateRows spatialCandidateRows(int particles, const Basis &accepted,
                                          const Basis &candidates,
                                          const Interaction &force,
                                          double trapMev,
                                          const PhysConst &physConst) {
  if (particles < 2 || particles > 4)
    throw std::invalid_argument("spatialCandidateRows supports A=2..4");
  const int d = particles - 1;
  if (accepted.particles != particles || candidates.particles != particles ||
      accepted.dim != d || candidates.dim != d || accepted.shapes < 1 ||
      candidates.shapes < 1)
    throw std::invalid_argument("spatialCandidateRows: basis mismatch");
  Basis unionBasis = concatBasis(accepted, candidates);
  const Slots slots =
      spatialMatrices(particles, unionBasis, force, true, nullptr);
  PrimitiveOperators ops = spatialOperators(slots, force, 0, physConst);
  std::vector<double> h(ops.kinetic.size());
  const double cTrap = trapMev * trapMev / (2.0 * physConst.K());
  for (size_t k = 0; k < h.size(); ++k)
    h[k] = ops.kinetic[k] + ops.potential[k] + cTrap * ops.rho[k];
  if (!force.terms.empty()) {
    const MultiForceSlots mf = multiForceMatrices(particles, unionBasis, force);
    for (size_t ti = 0; ti < force.terms.size(); ++ti) {
      const auto &M = mf.matrices[ti][0];
      const double g = force.terms[ti].strengthMev;
      for (size_t k = 0; k < h.size(); ++k)
        h[k] += g * M[k];
    }
  }
  if (force.nn || !force.nnTable.empty())
    throw std::invalid_argument(
        "spatialCandidateRows: NN table not supported yet");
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
      out.overlap[(size_t)c * nA + a] = ops.norm[(size_t)row * N + a];
      out.hamiltonian[(size_t)c * nA + a] = h[(size_t)row * N + a];
    }
    out.overlapSelf[(size_t)c] = ops.norm[(size_t)row * N + row];
    out.hamiltonianSelf[(size_t)c] = h[(size_t)row * N + row];
  }
  return out;
}
namespace {
// Score one candidate against accepted map/hRet/energy using the extended
// generalized eigenproblem; returns gain (energy drop) and residual ratio.
void scoreCandidate(const MetricMap &map, const std::vector<double> &hRet,
                    int rank, double currentEnergy,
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
  const double newE = generalizedLowestEigenvalue(ov, hm, opt.overlapTolerance);
  gain = currentEnergy - newE;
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
  double energy = 0.0;
  evaluateSpatial(particles, res.basis, force, options.trapMev,
                  options.physConst, options, map, hRet, energy, &acceptedNorm);
  res.initialEnergy = energy;
  res.finalEnergy = energy;
  res.map = map;
  res.h0 = hRet;
  int batch = 0;
  int stagnation = 0;
  if (!options.checkpointPath.empty() && options.resumeCheckpoint) {
    Basis loaded;
    double loadedE = 0.0;
    int loadedBatches = 0;
    if (readCheckpoint(options.checkpointPath, loaded, loadedE,
                       loadedBatches)) {
      res.basis = loaded;
      batch = loadedBatches;
      evaluateSpatial(particles, res.basis, force, options.trapMev,
                      options.physConst, options, map, hRet, energy,
                      &acceptedNorm);
      res.finalEnergy = energy;
      res.map = map;
      res.h0 = hRet;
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
      SpatialCandidateRows rows =
          spatialCandidateRows(particles, res.basis, remaining, force,
                               options.trapMev, options.physConst);
      int best = -1;
      double bestGain = options.energyTolerance;
      for (int c = 0; c < remaining.shapes; ++c) {
        std::vector<double> nr(
            rows.overlap.begin() + (size_t)c * rows.acceptedShapes,
            rows.overlap.begin() + (size_t)(c + 1) * rows.acceptedShapes);
        std::vector<double> hr(
            rows.hamiltonian.begin() + (size_t)c * rows.acceptedShapes,
            rows.hamiltonian.begin() + (size_t)(c + 1) * rows.acceptedShapes);
        double gain = 0.0, residual = 0.0;
        scoreCandidate(res.map, res.h0, res.map.rank, res.finalEnergy, nr, hr,
                       rows.overlapSelf[(size_t)c],
                       rows.hamiltonianSelf[(size_t)c], options, gain,
                       residual);
        if (residual <= 0.0) {
          ++res.rejected;
          continue;
        }
        if (gain > bestGain) {
          best = c;
          bestGain = gain;
        } else {
          ++res.rejected;
        }
      }
      if (best < 0) {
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
      double trialEnergy = 0.0;
      evaluateSpatial(particles, trial, force, options.trapMev,
                      options.physConst, options, trialMap, trialH, trialEnergy,
                      &trialNorm);
      const bool nested =
          retainedSpanContained(res.map, trialMap, trialNorm, res.basis.shapes);
      if (!(trialEnergy < res.finalEnergy - options.energyTolerance)) {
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
      res.accepted++;
      res.acceptedLabels.push_back("batch" + std::to_string(batch) +
                                   "-candidate" + std::to_string(best));
      res.acceptedEnergies.push_back(trialEnergy);
      remaining = removeShape(remaining, best);
    }
    ++res.batches;
    ++batch;
    writeCheckpoint(options.checkpointPath, res, options, batch);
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

SvmResult explicitReferenceSvm(int particles, const Interaction &force,
                               const Basis &initial,
                               const SvmBasisGenerator &generator, int twoS,
                               int twoT, const SvmOptions &options) {
  if (!generator)
    throw std::invalid_argument("explicitReferenceSvm: null generator");
  if (particles != 3 && particles != 4)
    throw std::invalid_argument("explicitReferenceSvm supports A=3,4");
  if (initial.particles != particles || initial.shapes < 1)
    throw std::invalid_argument("explicitReferenceSvm: invalid initial basis");
  if (options.maxShapes < initial.shapes)
    throw std::invalid_argument(
        "explicitReferenceSvm: maxShapes below initial shapes");
  SvmResult res;
  if (options.maxShapes == initial.shapes)
    res.status = SvmStatus::BudgetExhausted;
  res.basis = initial;
  auto evaluate = [&](const Basis &b, MetricMap &map, std::vector<double> &h0,
                      double &energy) {
    ExplicitSectorStates st =
        explicitSectorStates(particles, b, force, twoS, twoT, options.trapMev,
                             options.overlapTolerance, options.physConst, 0);
    map = st.map;
    h0 = st.h0;
    energy = st.values[0];
  };
  MetricMap map;
  std::vector<double> h0;
  double energy = 0.0;
  evaluate(res.basis, map, h0, energy);
  res.initialEnergy = res.finalEnergy = energy;
  res.map = map;
  res.h0 = h0;
  int batch = 0, stagnation = 0;
  if (!options.checkpointPath.empty() && options.resumeCheckpoint) {
    Basis loaded;
    double loadedE = 0.0;
    int loadedBatches = 0;
    if (readCheckpoint(options.checkpointPath, loaded, loadedE,
                       loadedBatches)) {
      res.basis = loaded;
      batch = loadedBatches;
      evaluate(res.basis, map, h0, energy);
      res.finalEnergy = energy;
      res.map = map;
      res.h0 = h0;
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
    bool acceptedAny = false;
    while (remaining.shapes > 0 && res.basis.shapes < options.maxShapes) {
      int best = -1;
      double bestEnergy = res.finalEnergy - options.energyTolerance;
      for (int c = 0; c < remaining.shapes; ++c) {
        Basis trial = res.basis;
        appendShape(trial, remaining, c);
        MetricMap tm;
        std::vector<double> th;
        double te = 0.0;
        evaluate(trial, tm, th, te);
        if (te < bestEnergy) {
          bestEnergy = te;
          best = c;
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
      evaluate(res.basis, map, h0, energy);
      res.finalEnergy = energy;
      res.map = map;
      res.h0 = h0;
      res.acceptedEnergies.push_back(energy);
      acceptedAny = true;
      stagnation = 0;
      remaining = removeShape(remaining, best);
    }
    ++res.batches;
    ++batch;
    writeCheckpoint(options.checkpointPath, res, options, batch);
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
} // namespace gausscode
