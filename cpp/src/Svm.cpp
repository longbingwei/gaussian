// P8a-2 reference-state SVM: SU(4) candidate rows from the existing spatial
// kernel (CG_FewBody [eq:primitive]), exact extended generalized-eigenvalue
// scoring (CG_FewBody [eq:ritz], [eq:svm-candidate]), full-objective
// acceptance (span rotations under the relative cutoff are recorded),
// deterministic tie-breaking and checkpoint/restart. The kernel currently
// assembles the accepted+candidate union and extracts the new rows; the
// public candidate-row API isolates this so a kernel row mode can replace
// the extraction later without changing the selector.
#include "gausscode/Svm.h"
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
#include "gausscode/TablePotential.h"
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
  if (opt.ell == 1 && opt.physConst.K() <= 0.0)
    throw std::invalid_argument("invalid physical constants");
}

// Cache disk-backed NN tables by path and content digest. In-memory tables
// still take precedence; repeated candidate evaluations reuse the parsed table
// while a content change invalidates it even at equal size/timestamp.
std::shared_ptr<const NNTable> resolveNNTable(const Interaction &force) {
  if (force.nn)
    return force.nn;
  if (force.nnTable.empty())
    return nullptr;
  // Content digest key: a rewrite with the same path/size/timestamp still
  // invalidates the cached table because every call hashes the current bytes.
  std::string digest;
  try {
    digest = sha256File(force.nnTable);
  } catch (const std::exception &) {
    return std::make_shared<NNTable>(readNNTable(force.nnTable));
  }
  struct Entry {
    std::string digest;
    std::shared_ptr<const NNTable> table;
  };
  static std::mutex mutex;
  static std::map<std::string, Entry> cache;
  std::lock_guard<std::mutex> lock(mutex);
  const auto it = cache.find(force.nnTable);
  if (it != cache.end() && it->second.digest == digest)
    return it->second.table;
  auto table = std::make_shared<NNTable>(readNNTable(force.nnTable));
  cache[force.nnTable] = {digest, table};
  return table;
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
  if (const std::shared_ptr<const NNTable> nn = resolveNNTable(force)) {
    if (ell != 0)
      throw std::invalid_argument(
          "SVM spatial path: NN table enters the L=0 pair channel only");
    // SU(4) L=0 symmetric spin-isospin pair is (s,t)=(1,0): use the 3S1
    // S-S block, matching Solver.cpp buildProblem.
    const std::vector<double> vNN =
        momentumPairOperator(particles, basis, *nn, NNBlock::S3S1);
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

// Sum of the lowest targetLevel+1 retained eigenvalues: the variational
// subspace objective for excited-state selection.
double subspaceObjective(const std::vector<double> &values, int targetLevel) {
  const int m = targetLevel + 1;
  if ((int)values.size() < m)
    throw std::invalid_argument("SVM targetLevel exceeds the retained rank");
  double sum = 0.0;
  for (int k = 0; k < m; ++k)
    sum += values[(size_t)k];
  return sum;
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
      particles == 6 ? 1e-8 : (particles == 5 ? 0.0 : opt.diagonalFloor);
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

// Content key of the optional SU(4) NN table (R63): the in-memory table
// takes precedence over the path, matching Solver.cpp buildProblem.
std::string nnTableOptionsKey(const Interaction &force) {
  if (const std::shared_ptr<const NNTable> nn = resolveNNTable(force))
    return tableContentDigest(*nn);
  return std::string();
}

// Canonical hash of the run settings a checkpoint depends on (particles,
// force, seed, trap, tolerances, constants and explicit-sector numbers).
std::string svmOptionsHash(int particles, const Interaction &force,
                           const SvmOptions &opt, int twoS, int twoT,
                           const std::string &tableKey = std::string(),
                           bool iterateTensor = false) {
  std::ostringstream os;
  os.precision(17);
  os << "particles=" << particles << ";seed=" << opt.seed
     << ";trap=" << opt.trapMev << ";ell=" << opt.ell
     << ";level=" << opt.targetLevel << ";obs=" << opt.observableTolerance
     << ";etol=" << opt.energyTolerance << ";rtol=" << opt.residualTolerance
     << ";otol=" << opt.overlapTolerance << ";floor=" << opt.diagonalFloor
     << ";maxShapes=" << opt.maxShapes << ";batch=" << opt.batchSize
     << ";stagnation=" << opt.stagnationWindow << ";force=" << force.kind << ','
     << force.rangeFm << ',' << force.strengthMev << ',' << force.spinMev;
  if (force.separablePair) {
    const SeparablePairForce &sp = *force.separablePair;
    os << ";sep=" << sp.singletMev << ',' << sp.singletRangeFm << ','
       << sp.tripletMev << ',' << sp.tripletRangeFm;
  }
  os << ";pc=" << opt.physConst.hbarC << ',' << opt.physConst.massN << ','
     << opt.physConst.massPi << ',' << opt.physConst.gA << ','
     << opt.physConst.fpi << ',' << opt.physConst.massP << ','
     << opt.physConst.protonChargeRadiusFm << ','
     << opt.physConst.neutronChargeRadiusSqFm2 << ";sector=" << twoS << ','
     << twoT;
  for (const ForceTerm &t : force.terms)
    os << ";term=" << t.bodyRank << ',' << t.kappa << ',' << t.strengthMev;
  const std::string nnKey = nnTableOptionsKey(force);
  if (!nnKey.empty())
    os << ";nn=" << nnKey;
  if (!tableKey.empty())
    os << ";tables=" << tableKey;
  if (iterateTensor)
    os << ";iterate=1";
  if (opt.referenceOrbitalL != 0)
    os << ";lref=" << opt.referenceOrbitalL;
  if (!opt.clusterChannel.empty())
    os << ";cluster=" << opt.clusterChannel;
  return sha256Hex(os.str());
}

// P6d-2: content key of a designated table set for the SVM checkpoint
// options hash (labels, piece convention and content digests; any table
// change invalidates a saved checkpoint).
std::string tableOptionsKey(const TablePotentialSet &tables) {
  std::ostringstream os;
  os << tablePiecesName(tables.pieces);
  for (int k = 0; k < 3; ++k) {
    os << '|' << (tables.label[k].empty() ? "-" : tables.label[k]) << ':';
    if (tables.table[k])
      os << tableContentDigest(*tables.table[k]);
    else
      os << "none";
  }
  return os.str();
}

// Version-2 checkpoint contents: basis, run counters and accepted history.
struct Checkpoint {
  Basis basis;
  double energy{0.0};
  int batches{0};
  int accepted{0};
  int rejected{0};
  int spanChanges{0};
  std::string optionsHash;
  std::string codeCommit;
  std::vector<std::string> labels;
  std::vector<double> energies;
  std::vector<double> radii;
  std::vector<double> objectives;
  double objective{0.0};
  bool hasObjective{false};
  Basis l2Basis;
  bool hasL2Basis{false};
};

void writeCheckpoint(const std::string &path, int particles,
                     const Interaction &force, const SvmOptions &opt,
                     const SvmResult &res, int batches, int twoS = -1,
                     int twoT = -1, const std::string &tableKey = std::string(),
                     const Basis *l2Basis = nullptr,
                     bool iterateTensor = false) {
  if (path.empty())
    return;
  std::ofstream out(path);
  if (!out)
    throw std::runtime_error("cannot write SVM checkpoint " + path);
  out << "# gausscode-svm-checkpoint v2\n";
  out << "particles " << particles << "\n";
  out << "shapes " << res.basis.shapes << "\n";
  out << "seed " << opt.seed << "\n";
  out << "code_commit " << codeCommit() << "\n";
  out << "options_hash "
      << svmOptionsHash(particles, force, opt, twoS, twoT, tableKey,
                        iterateTensor)
      << "\n";
  out << "batches " << batches << "\n";
  out << "energy " << std::setprecision(17) << res.finalEnergy << "\n";
  out << "objective " << std::setprecision(17) << res.finalObjective << "\n";
  out << "accepted " << res.accepted << "\n";
  out << "rejected " << res.rejected << "\n";
  out << "span_changes " << res.spanChanges << "\n";
  out << "labels " << res.acceptedLabels.size() << "\n";
  for (const std::string &label : res.acceptedLabels)
    out << label << "\n";
  out << "energies " << res.acceptedEnergies.size() << "\n";
  for (double e : res.acceptedEnergies)
    out << std::setprecision(17) << e << "\n";
  out << "radii " << res.acceptedRadii.size() << "\n";
  for (double r : res.acceptedRadii)
    out << std::setprecision(17) << r << "\n";
  out << "objectives " << res.acceptedObjectives.size() << "\n";
  for (double o : res.acceptedObjectives)
    out << std::setprecision(17) << o << "\n";
  out << std::setprecision(17);
  out << "widths\n";
  for (int i = 0; i < res.basis.shapes; ++i) {
    for (int k = 0; k < res.basis.dim * res.basis.dim; ++k) {
      if (k)
        out << ' ';
      out << res.basis.widths[(size_t)i * res.basis.dim * res.basis.dim + k];
    }
    out << "\n";
  }
  out << "directions\n";
  for (int i = 0; i < res.basis.shapes; ++i) {
    for (int k = 0; k < res.basis.dim; ++k) {
      if (k)
        out << ' ';
      out << res.basis.directions[(size_t)i * res.basis.dim + k];
    }
    out << "\n";
  }
  if (l2Basis) {
    const int d = res.basis.dim;
    out << "l2_shapes " << l2Basis->shapes << "\n";
    out << "l2_widths\n";
    for (int i = 0; i < l2Basis->shapes; ++i) {
      for (int k = 0; k < d * d; ++k) {
        if (k)
          out << ' ';
        out << l2Basis->widths[(size_t)i * d * d + k];
      }
      out << "\n";
    }
    out << "l2_directions\n";
    for (int i = 0; i < l2Basis->shapes; ++i) {
      for (int k = 0; k < d; ++k) {
        if (k)
          out << ' ';
        out << l2Basis->directions[(size_t)i * d + k];
      }
      out << "\n";
    }
  }
}

bool readCheckpoint(const std::string &path, Checkpoint &ck) {
  std::ifstream in(path);
  if (!in)
    return false;
  std::string line;
  std::getline(in, line);
  if (line.find("gausscode-svm-checkpoint v2") == std::string::npos)
    return false;
  ck = Checkpoint{};
  int A = 0, n = 0;
  auto readLine = [&]() {
    if (!std::getline(in, line))
      return false;
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    return true;
  };
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    std::istringstream ss(line);
    std::string key;
    ss >> key;
    if (key == "particles")
      ss >> A;
    else if (key == "shapes")
      ss >> n;
    else if (key == "energy")
      ss >> ck.energy;
    else if (key == "objective") {
      ss >> ck.objective;
      ck.hasObjective = true;
    } else if (key == "batches")
      ss >> ck.batches;
    else if (key == "accepted")
      ss >> ck.accepted;
    else if (key == "rejected")
      ss >> ck.rejected;
    else if (key == "span_changes")
      ss >> ck.spanChanges;
    else if (key == "options_hash")
      ss >> ck.optionsHash;
    else if (key == "code_commit")
      ss >> ck.codeCommit;
    else if (key == "labels") {
      size_t count = 0;
      ss >> count;
      ck.labels.clear();
      for (size_t i = 0; i < count; ++i) {
        if (!readLine())
          return false;
        ck.labels.push_back(line);
      }
    } else if (key == "energies" || key == "radii" || key == "objectives") {
      size_t count = 0;
      ss >> count;
      std::vector<double> &dst =
          key == "energies" ? ck.energies
                            : (key == "radii" ? ck.radii : ck.objectives);
      dst.clear();
      for (size_t i = 0; i < count; ++i) {
        if (!readLine())
          return false;
        std::istringstream es(line);
        double v = 0.0;
        if (!(es >> v))
          return false;
        dst.push_back(v);
      }
    } else if (key == "widths")
      break;
  }
  if (A < 2 || A > 6 || n < 1)
    return false;
  Basis basis;
  basis.particles = A;
  basis.dim = A - 1;
  basis.shapes = n;
  const int d = basis.dim;
  for (int i = 0; i < n; ++i) {
    if (!std::getline(in, line))
      return false;
    std::istringstream ss(line);
    for (int k = 0; k < d * d; ++k) {
      double v = 0.0;
      if (!(ss >> v))
        return false;
      basis.widths.push_back(v);
    }
  }
  bool foundDirections = false;
  while (std::getline(in, line)) {
    std::istringstream ss(line);
    std::string key;
    ss >> key;
    if (key == "directions") {
      foundDirections = true;
      break;
    }
  }
  if (!foundDirections)
    return false;
  for (int i = 0; i < n; ++i) {
    if (!std::getline(in, line))
      return false;
    std::istringstream ss(line);
    for (int k = 0; k < d; ++k) {
      double v = 0.0;
      if (!(ss >> v))
        return false;
      basis.directions.push_back(v);
    }
  }
  Basis l2;
  l2.particles = A;
  l2.dim = d;
  bool haveL2Shapes = false, haveL2Widths = false, haveL2Directions = false;
  int l2n = 0;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    std::istringstream ss(line);
    std::string key;
    if (!(ss >> key))
      continue;
    if (key == "l2_shapes") {
      if (!(ss >> l2n) || l2n < 1)
        return false;
      l2.shapes = l2n;
      l2.widths.clear();
      l2.directions.clear();
      haveL2Shapes = true;
    } else if (key == "l2_widths") {
      if (!haveL2Shapes || haveL2Widths)
        return false;
      l2.widths.clear();
      for (int i = 0; i < l2n; ++i) {
        if (!std::getline(in, line))
          return false;
        std::istringstream es(line);
        for (int k = 0; k < d * d; ++k) {
          double v = 0.0;
          if (!(es >> v))
            return false;
          l2.widths.push_back(v);
        }
      }
      haveL2Widths = true;
    } else if (key == "l2_directions") {
      if (!haveL2Shapes || haveL2Directions)
        return false;
      l2.directions.clear();
      for (int i = 0; i < l2n; ++i) {
        if (!std::getline(in, line))
          return false;
        std::istringstream es(line);
        for (int k = 0; k < d; ++k) {
          double v = 0.0;
          if (!(es >> v))
            return false;
          l2.directions.push_back(v);
        }
      }
      haveL2Directions = true;
    }
  }
  if (haveL2Shapes) {
    if (!haveL2Widths || !haveL2Directions)
      return false;
    ck.hasL2Basis = true;
    ck.l2Basis = l2;
  }
  if (ck.labels.size() != (size_t)ck.accepted ||
      ck.energies.size() != (size_t)ck.accepted)
    return false;
  if (!ck.radii.empty() && ck.radii.size() != (size_t)ck.accepted)
    return false;
  if (!ck.objectives.empty() && ck.objectives.size() != (size_t)ck.accepted)
    return false;
  ck.basis = basis;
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
                                          const PhysConst &physConst, int ell) {
  SvmOptions tmp;
  tmp.trapMev = trapMev;
  tmp.physConst = physConst;
  tmp.ell = ell;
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
      SpatialCandidateRows rows =
          spatialCandidateRows(particles, res.basis, remaining, force,
                               options.trapMev, options.physConst, options.ell);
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

namespace {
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
std::vector<double> stageBFallbackDirection(const Geometry &geo,
                                            int shapeIndex) {
  const int d = geo.dim();
  const auto &pairDirs = geo.directions();
  const auto &jac = geo.jacobiT();
  const int npair = geo.nPairs();
  const int total = npair + geo.particles();
  const int slot = ((shapeIndex % total) + total) % total;
  std::vector<double> dir((size_t)d, 0.0);
  if (slot < npair) {
    for (int k = 0; k < d; ++k)
      dir[(size_t)k] = pairDirs[(size_t)slot * d + k];
  } else {
    const int row = (slot - npair) % geo.particles();
    for (int k = 0; k < d; ++k)
      dir[(size_t)k] = jac[(size_t)row * d + k];
  }
  double n2 = 0.0;
  for (double x : dir)
    n2 += x * x;
  if (!(n2 > 0.0)) {
    dir.assign((size_t)d, 0.0);
    dir[0] = 1.0;
  }
  return dir;
}

std::vector<double> stageBCandidateDirection(const Geometry &geo,
                                             const Basis &batch, int idx,
                                             int l2Index) {
  const int d = batch.dim;
  if ((int)batch.directions.size() == batch.shapes * d) {
    std::vector<double> dir((size_t)d);
    double n2 = 0.0;
    for (int k = 0; k < d; ++k) {
      dir[(size_t)k] = batch.directions[(size_t)idx * d + k];
      n2 += dir[(size_t)k] * dir[(size_t)k];
    }
    if (n2 > 1e-28)
      return dir;
  }
  return stageBFallbackDirection(geo, l2Index);
}

void appendStageBShape(Basis &dst, const Basis &src, int idx,
                       const std::vector<double> *direction) {
  const int d = dst.dim;
  dst.widths.insert(dst.widths.end(), src.widths.begin() + (size_t)idx * d * d,
                    src.widths.begin() + (size_t)(idx + 1) * d * d);
  if (direction) {
    dst.directions.insert(dst.directions.end(), direction->begin(),
                          direction->end());
  } else if ((int)src.directions.size() == src.shapes * d) {
    dst.directions.insert(dst.directions.end(),
                          src.directions.begin() + (size_t)idx * d,
                          src.directions.begin() + (size_t)(idx + 1) * d);
  } else {
    dst.directions.insert(dst.directions.end(), (size_t)d, 0.0);
  }
  dst.shapes++;
}

SvmResult runStageBReferenceSvm(const PerturbativeSectorSpec &baseIn,
                                const Basis &initial,
                                const SvmBasisGenerator &generator,
                                const SvmOptions &options,
                                const SvmBasisGenerator *l2Generator) {
  const int particles = baseIn.particles;
  if (!generator)
    throw std::invalid_argument("explicitReferenceSvm: null generator");
  if (particles != 3 && particles != 4 && particles != 5 && particles != 6)
    throw std::invalid_argument("explicitReferenceSvm Stage B supports A=3..6");
  if (initial.particles != particles || initial.dim != particles - 1 ||
      initial.shapes < 1 ||
      (int)initial.widths.size() !=
          initial.shapes * (particles - 1) * (particles - 1))
    throw std::invalid_argument("explicitReferenceSvm: invalid initial basis");
  if (options.maxShapes < initial.shapes)
    throw std::invalid_argument(
        "explicitReferenceSvm: maxShapes below initial shapes");
  if (options.observableTolerance > 0.0)
    throw std::invalid_argument(
        "observableTolerance is only supported on the spatial SVM path");
  PerturbativeSectorSpec base = baseIn;
  base.basis0 = initial;
  base.iterateTensor = true;
  // SvmOptions controls the SVM run settings on every reference path,
  // including the table-driven and Stage B spec overloads.
  base.h0Mev = options.trapMev;
  base.overlapTolerance = options.overlapTolerance;
  base.ptOptions.overlapTolerance = options.overlapTolerance;
  base.physConst = options.physConst;
  const int d = particles - 1;
  if (base.basis2.particles != particles || base.basis2.dim != d ||
      base.basis2.shapes < 1 ||
      (int)base.basis2.widths.size() != base.basis2.shapes * d * d ||
      (int)base.basis2.directions.size() != base.basis2.shapes * d)
    throw std::invalid_argument(
        "explicitReferenceSvm Stage B: invalid L=2 basis");
  if (base.basis2.shapes > options.maxShapes)
    throw std::invalid_argument(
        "explicitReferenceSvm Stage B: maxShapes below initial L=2 shapes");
  if (!base.tables)
    throw std::invalid_argument(
        "explicitReferenceSvm Stage B: spec.tables is required");
  const std::string tableKey = tableOptionsKey(*base.tables);
  const Geometry geo(particles);
  SvmResult res;
  if (initial.shapes == options.maxShapes ||
      base.basis2.shapes == options.maxShapes)
    res.status = SvmStatus::BudgetExhausted;
  res.basis = initial;
  res.l2Basis = base.basis2;
  res.targetLevel = options.targetLevel;
  auto evaluate = [&](const Basis &b0, const Basis &b2, MetricMap &map,
                      std::vector<double> &h0, double &energy,
                      double &objective, double &dWave, double &radius,
                      int &refBlocks, int &l2Rank) {
    PerturbativeSectorSpec trial = base;
    trial.basis0 = b0;
    trial.basis2 = b2;
    const ReferenceGroup rg = buildReferenceGroup(trial);
    if ((int)rg.eigenvalues.size() <= options.targetLevel)
      throw std::invalid_argument(
          "explicitReferenceSvm: targetLevel exceeds the retained rank");
    const int blockCount = rg.space.blockCount;
    const int dim = rg.space.dim;
    const int rank0 = rg.space.offsets[1] - rg.space.offsets[0];
    if (rank0 < 1)
      throw std::logic_error("explicitReferenceSvm: empty L=0 reference block");
    map = rg.space.maps[0];
    h0.assign((size_t)rank0 * rank0, 0.0);
    for (int i = 0; i < rank0; ++i)
      for (int j = 0; j < rank0; ++j)
        h0[(size_t)i * rank0 + j] = rg.space.h0[(size_t)i * dim + (size_t)j];
    energy = rg.eigenvalues[(size_t)options.targetLevel];
    objective = subspaceObjective(rg.eigenvalues, options.targetLevel);
    dWave = rg.dWaveProbability;
    radius = rg.matterRadiusFm;
    refBlocks = rg.referenceBlocks;
    l2Rank = blockCount > 1 ? rg.space.maps[1].rank : 0;
  };
  MetricMap map;
  std::vector<double> h0;
  double energy = 0.0, objective = 0.0, dWave = 0.0, radius = 0.0;
  int refBlocks = 1, l2Rank = 0;
  evaluate(res.basis, res.l2Basis, map, h0, energy, objective, dWave, radius,
           refBlocks, l2Rank);
  res.initialEnergy = res.finalEnergy = energy;
  res.initialObjective = res.finalObjective = objective;
  res.initialDWaveProbability = res.finalDWaveProbability = dWave;
  res.initialMatterRadius = res.finalMatterRadius = radius;
  res.referenceBlocks = refBlocks;
  res.l2Rank = l2Rank;
  res.map = map;
  res.h0 = h0;
  int batch = 0, stagnation = 0;
  if (!options.checkpointPath.empty() && options.resumeCheckpoint) {
    Checkpoint ck;
    if (readCheckpoint(options.checkpointPath, ck)) {
      if (ck.basis.particles != particles)
        throw std::runtime_error(
            "SVM checkpoint particle count does not match this run");
      if (ck.optionsHash != svmOptionsHash(particles, base.force, options,
                                           base.twoS, base.twoT, tableKey,
                                           true))
        throw std::runtime_error(
            "SVM checkpoint does not match the current options (seed, force, "
            "trap, sector or tolerances changed)");
      if (ck.codeCommit != codeCommit())
        std::cerr << "gausscode: warning: SVM checkpoint was written by "
                     "commit "
                  << ck.codeCommit << " (current " << codeCommit() << ")\\n";
      res.checkpointResumed = true;
      if (!ck.hasL2Basis)
        throw std::runtime_error(
            "SVM checkpoint has no L=2 basis for a Stage B run");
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
      evaluate(res.basis, res.l2Basis, map, h0, energy, objective, dWave,
               radius, refBlocks, l2Rank);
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
      res.finalDWaveProbability = dWave;
      res.finalMatterRadius = radius;
      res.referenceBlocks = refBlocks;
      res.l2Rank = l2Rank;
      res.map = map;
      res.h0 = h0;
      if (res.basis.shapes >= options.maxShapes ||
          res.l2Basis.shapes >= options.maxShapes)
        res.status = SvmStatus::BudgetExhausted;
    }
  }
  const int maxBatches = options.maxBatches > 0 ? options.maxBatches : 1000000;
  while (batch < maxBatches && res.basis.shapes < options.maxShapes &&
         res.l2Basis.shapes < options.maxShapes) {
    Basis remaining = generator(batch, options.seed);
    if (remaining.shapes == 0) {
      res.status = SvmStatus::Converged;
      break;
    }
    if (remaining.particles != particles || remaining.dim != d ||
        (int)remaining.widths.size() != remaining.shapes * d * d ||
        (!remaining.directions.empty() &&
         (int)remaining.directions.size() != remaining.shapes * d))
      throw std::invalid_argument(
          "explicitReferenceSvm Stage B: bad candidate batch");
    Basis remaining2;
    if (l2Generator) {
      if (!*l2Generator)
        throw std::invalid_argument(
            "explicitReferenceSvm Stage B: null L=2 generator");
      remaining2 = (*l2Generator)(batch, options.seed);
      if (remaining2.shapes != 0) {
        if (remaining2.shapes != remaining.shapes ||
            remaining2.particles != particles || remaining2.dim != d ||
            (int)remaining2.widths.size() != remaining2.shapes * d * d ||
            (!remaining2.directions.empty() &&
             (int)remaining2.directions.size() != remaining2.shapes * d))
          throw std::invalid_argument(
              "explicitReferenceSvm Stage B: L=2 candidate batch mismatch");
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
      double bestE = 0.0, bestO = 0.0, bestD = 0.0, bestR = 0.0;
      int bestBlocks = 1, bestL2Rank = 0;
      for (int c = 0; c < remaining.shapes; ++c) {
        Basis trial0 = res.basis;
        appendStageBShape(trial0, remaining, c, nullptr);
        Basis trial2 = res.l2Basis;
        const bool useL2Batch = remaining2.shapes > 0;
        const Basis &l2Src = useL2Batch ? remaining2 : remaining;
        // Distinct candidates in one batch get distinct fallback directions
        // (the current L=2 shape count and candidate index shift the
        // geometry-direction cycle).
        const std::vector<double> dir =
            stageBCandidateDirection(geo, l2Src, c, trial2.shapes * 7 + c);
        appendStageBShape(trial2, l2Src, c, &dir);
        MetricMap tm;
        std::vector<double> th;
        double te = 0.0, to = 0.0, td = 0.0, tr = 0.0;
        int tb = 1, tl = 0;
        bool trialOk = true;
        try {
          evaluate(trial0, trial2, tm, th, te, to, td, tr, tb, tl);
        } catch (const std::invalid_argument &) {
          throw;
        } catch (const std::runtime_error &) {
          // A trial basis whose coupled reference group cannot be certified
          // (e.g. a degeneracy created by the candidate) is rejected rather
          // than aborting the SVM run.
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
          bestD = td;
          bestR = tr;
          bestBlocks = tb;
          bestL2Rank = tl;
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
      res.finalEnergy = energy;
      res.finalObjective = objective;
      res.finalDWaveProbability = bestD;
      res.finalMatterRadius = bestR;
      res.referenceBlocks = bestBlocks;
      res.l2Rank = bestL2Rank;
      res.map = map;
      res.h0 = h0;
      res.acceptedEnergies.push_back(energy);
      res.acceptedObjectives.push_back(objective);
      res.acceptedRadii.push_back(bestR);
      acceptedAny = true;
      stagnation = 0;
      remaining = removeShape(remaining, best);
      if (remaining2.shapes > 0)
        remaining2 = removeShape(remaining2, best);
    }
    ++res.batches;
    ++batch;
    writeCheckpoint(options.checkpointPath, particles, base.force, options, res,
                    batch, base.twoS, base.twoT, tableKey, &res.l2Basis, true);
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
    const ExplicitSectorStates st = clusterOrbitalReferenceStates(
        particles, b0, b2, force, includeL0, options.trapMev,
        options.overlapTolerance, options.physConst);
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
  if (particles == 5 || particles == 6) {
    if (options.clusterChannel == "D" || options.clusterChannel == "SD")
      return runClusterL2ReferenceSvm(
          particles, force, initial,
          options.l2Basis.shapes > 0 ? options.l2Basis : initial, generator,
          l2Generator, options);
    if (!options.clusterChannel.empty())
      throw std::invalid_argument(
          "explicitReferenceSvm: clusterChannel must be D or SD");
    const double floor = particles == 6 ? 1e-8 : 0.0;
    return runExplicitReferenceSvm(
        particles, force, initial, generator, twoS, twoT, options,
        std::string(), [&](const Basis &b) {
          return clusterSpinReferenceStates(
              particles, b, force, options.ell, options.trapMev,
              options.overlapTolerance, floor, options.physConst);
        });
  }
  if (!options.clusterChannel.empty())
    throw std::invalid_argument(
        "explicitReferenceSvm: clusterChannel is supported for A=5,6 only");
  return runExplicitReferenceSvm(
      particles, force, initial, generator, twoS, twoT, options, std::string(),
      [&](const Basis &b) {
        return explicitSectorStates(particles, b, force, twoS, twoT,
                                    options.trapMev, options.overlapTolerance,
                                    options.physConst,
                                    options.referenceOrbitalL);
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

SvmResult explicitReferenceSvm(const PerturbativeSectorSpec &spec,
                               const Basis &initial,
                               const SvmBasisGenerator &generator,
                               const SvmOptions &options) {
  return explicitReferenceSvm(spec, initial, generator, options,
                              SvmBasisGenerator());
}

SvmResult explicitReferenceSvm(const PerturbativeSectorSpec &spec,
                               const Basis &initial,
                               const SvmBasisGenerator &generator,
                               const SvmOptions &options,
                               const SvmBasisGenerator &l2Generator) {
  if (!spec.tables)
    throw std::invalid_argument(
        "explicitReferenceSvm(spec): spec.tables is required (table-driven "
        "H0)");
  PerturbativeSectorSpec base = spec;
  base.basis0 = initial;
  base.h0Mev = options.trapMev;
  base.overlapTolerance = options.overlapTolerance;
  base.ptOptions.overlapTolerance = options.overlapTolerance;
  base.physConst = options.physConst;
  if (base.iterateTensor) {
    if (options.referenceOrbitalL != 0)
      throw std::invalid_argument(
          "explicitReferenceSvm: referenceOrbitalL is not used with "
          "Stage B coupled reference");
    return runStageBReferenceSvm(base, initial, generator, options,
                                 l2Generator ? &l2Generator : nullptr);
  }
  const std::string tableKey = tableOptionsKey(*spec.tables);
  return runExplicitReferenceSvm(
      spec.particles, spec.force, initial, generator, spec.twoS, spec.twoT,
      options, tableKey, [&](const Basis &b) {
        PerturbativeSectorSpec trial = base;
        trial.basis0 = b;
        return buildReferenceSpace(trial, options.referenceOrbitalL);
      });
}
} // namespace gausscode
