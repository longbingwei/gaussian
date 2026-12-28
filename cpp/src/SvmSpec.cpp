// R266: legacy PerturbativeSector/table-driven reference SVM entry points.
// Split out of Svm.cpp so the two-runner analytic engine does not pull the
// legacy PerturbativeSector driver or TablePotential object at link time.
#include "gausscode/SvmSpec.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "SvmInternal.h"
#include "gausscode/Geometry.h"
#include "gausscode/TablePotential.h"
#include "gausscode/Version.h"

namespace gausscode {
using namespace svm_detail;

namespace {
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
} // namespace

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
