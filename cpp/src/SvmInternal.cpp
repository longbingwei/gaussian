// R266: shared internal SVM helpers used by Svm.cpp and SvmSpec.cpp.
// Keeping the PerturbativeSystem/Stage-B and table-driven entry points in
// SvmSpec.cpp lets the two-runner analytic engine link the reference SVM
// without pulling the legacy PerturbativeSector or TablePotential objects.
#include "SvmInternal.h"

#include <fstream>
#include <iomanip>
#include <map>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Geometry.h"
#include "gausscode/Hash.h"
#include "gausscode/Momentum.h"
#include "gausscode/TablePotential.h"
#include "gausscode/Version.h"

namespace gausscode {
namespace svm_detail {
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
                           const std::string &tableKey, bool iterateTensor) {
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
  // R286: A=5/6 spin-dependent cluster pair assembly now pairs the rotated
  // spatial pair image with its spin-isospin block (image-v1). Include the
  // convention token so pre-R286 cluster checkpoints fail the options match
  // even before the recomputed-energy guard.
  if (particles == 5 || particles == 6)
    os << ";cluster_pair=image-v1";
  return sha256Hex(os.str());
}
void writeCheckpoint(const std::string &path, int particles,
                     const Interaction &force, const SvmOptions &opt,
                     const SvmResult &res, int batches, int twoS, int twoT,
                     const std::string &tableKey, const Basis *l2Basis,
                     bool iterateTensor) {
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
} // namespace svm_detail
} // namespace gausscode
