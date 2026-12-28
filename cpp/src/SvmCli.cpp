// Native SVM CLI entry point, extracted from the cgv1 app in R229 so
// `gausscode-svm` and `gausscode svm` share one path.
#include "gausscode/SvmCli.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/BasisGen.h"
#include "gausscode/Cli.h"
#include "gausscode/Csv.h"
#include "gausscode/Fixture.h"
#include "gausscode/FixtureIo.h"
#include "gausscode/Hash.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/ResponseSvm.h"
#include "gausscode/Svm.h"
#include "gausscode/SvmSpec.h"
#include "gausscode/Version.h"
#include "gausscode/extended/TableForce.h"

namespace gausscode {

int runSvmCommand(const std::vector<std::string> &args,
                  const std::string &program) {
  if (args.size() < 2)
    throw std::runtime_error("usage: " + program +
                             " <deuteron|triton|alpha> "
                             "--basis FILE --out FILE ...");
  if (args[1] == "--help" || args[1] == "-h") {
    std::cout
        << "usage: " << program
        << " <deuteron|triton|alpha|n-alpha|a6> "
           "--basis FILE --out FILE\n"
           "       [--shapes N] [--batch B] [--seed N] "
           "[--tolerance T]\n"
           "       [--observable-tolerance T] [--seeds S1,S2,...]\n"
           "       [--level K] (excited-state subspace objective, default 0)\n"
           "       [--channel S|P|D|SD] (n-alpha; D/SD cluster L=2)\n"
           "       [--channel D|SD] (a6 cluster L=2)\n"
           "       [--separable-pair GS,RS,GT,RT] (direct-H0 separable "
           "2NF)\n"
           "       [--max-batches N] [--checkpoint PATH] [--resume]\n"
           "       [--inventory FILE] (table-driven H0 table, triton/"
           "alpha)\n"
           "       [--nn-table FILE] (SU(4) L=0 NN table, no inventory)\n"
           "       [--iterate-tensor] (Stage B coupled reference SVM)\n"
           "       [--l1-reference] (separate v6 L=1 linear reference SVM)\n"
           "       [--candidates FILE [--native-stream]] "
           "[--record PATH]\n";
    return 0;
  }
  const std::string system = args[1];
  const int particles = particleCount(system);
  if (particles < 2 || particles > 6)
    throw std::invalid_argument("svm command supports A=2..6 systems");
  std::string basisPath, outPath, recordPath, checkpointPath, candidatesPath;
  std::string inventoryPath, nnTablePath;
  std::optional<SeparablePairForce> svmSepPair;
  std::optional<PerturbativeSectorSpec> svmSpec;
  std::shared_ptr<const TablePotentialSet> svmTables;
  std::shared_ptr<const NNTable> svmNN;
  std::string svmConsumed = "none", svmIgnored = "none";
  std::string nnConsumed = "none", nnIgnored = "none";
  std::string svmChannel = particles == 5 ? "S" : "";
  int shapes = -1, batchSize = 4, maxBatches = 0;
  uint64_t seed = 0;
  bool hasSeed = false, resume = false;
  bool nativeStream = false, hasNativeStream = false;
  double tolerance = 1e-8, observableTolerance = 0.0;
  int targetLevel = 0;
  bool iterateTensor = false;
  bool l1Reference = false;
  std::vector<uint64_t> seedList;
  auto value = [&](size_t &i, const std::string &opt) {
    if (i + 1 >= args.size())
      throw std::runtime_error(opt + " needs a value");
    return args[++i];
  };
  for (size_t i = 2; i < args.size(); ++i) {
    const std::string &a = args[i];
    if (a == "--basis")
      basisPath = value(i, a);
    else if (a == "--out")
      outPath = value(i, a);
    else if (a == "--record")
      recordPath = value(i, a);
    else if (a == "--checkpoint")
      checkpointPath = value(i, a);
    else if (a == "--resume")
      resume = true;
    else if (a == "--shapes")
      shapes = parseInt(value(i, a), a);
    else if (a == "--batch")
      batchSize = parseInt(value(i, a), a);
    else if (a == "--max-batches")
      maxBatches = parseInt(value(i, a), a);
    else if (a == "--tolerance")
      tolerance = parseDouble(value(i, a), a);
    else if (a == "--level") {
      targetLevel = parseInt(value(i, a), a);
      if (targetLevel < 0)
        throw std::runtime_error("--level must be nonnegative");
    } else if (a == "--observable-tolerance") {
      observableTolerance = parseDouble(value(i, a), a);
      if (observableTolerance < 0.0)
        throw std::runtime_error("--observable-tolerance must be nonnegative");
    } else if (a == "--seeds") {
      const std::string list = value(i, a);
      seedList.clear();
      size_t start = 0;
      while (start <= list.size()) {
        const size_t comma = list.find(',', start);
        const std::string item =
            list.substr(start, comma == std::string::npos ? std::string::npos
                                                          : comma - start);
        if (item.empty())
          throw std::runtime_error("--seeds expects a comma-separated list");
        uint64_t v = 0;
        bool has = false;
        parseSeedFlag(item, v, has);
        seedList.push_back(v);
        if (comma == std::string::npos)
          break;
        start = comma + 1;
      }
    } else if (a == "--channel" && (particles == 5 || particles == 6)) {
      svmChannel = value(i, a);
      if (particles == 5) {
        if (svmChannel != "S" && svmChannel != "P" && svmChannel != "D" &&
            svmChannel != "SD")
          throw std::runtime_error("--channel expects S, P, D or SD");
      } else if (svmChannel != "D" && svmChannel != "SD") {
        throw std::runtime_error("a6 svm --channel expects D or SD");
      }
    } else if (a == "--candidates")
      candidatesPath = value(i, a);
    else if (a == "--inventory")
      inventoryPath = value(i, a);
    else if (a == "--nn-table")
      nnTablePath = value(i, a);
    else if (a == "--native-stream") {
      nativeStream = true;
      hasNativeStream = true;
    } else if (a == "--seed") {
      parseSeedFlag(value(i, a), seed, hasSeed);
    } else if (a == "--iterate-tensor" || a == "--iterate_tensor" ||
               a == "--stage-b") {
      iterateTensor = true;
    } else if (a == "--separable-pair") {
      svmSepPair = parseSeparablePair(value(i, a), a);
    } else if (a == "--l1-reference" || a == "--l1_reference") {
      l1Reference = true;
    } else {
      throw std::runtime_error("unrecognized svm option '" + a + "'");
    }
  }
  if (basisPath.empty() || outPath.empty())
    throw std::runtime_error("--basis FILE and --out FILE are required");
  if (batchSize < 1)
    throw std::runtime_error("--batch must be positive");
  if (maxBatches < 0)
    throw std::runtime_error("--max-batches must be nonnegative");
  if (!seedList.empty() && hasSeed)
    throw std::runtime_error("use either --seed or --seeds");
  if (seedList.size() > 1 && (!checkpointPath.empty() || resume))
    throw std::runtime_error(
        "--seeds cannot be combined with --checkpoint/--resume");
  if (!(tolerance > 0.0))
    throw std::runtime_error("--tolerance must be positive");
  const Fixture fx = readFixture(basisPath);
  if (fx.system != system)
    throw std::runtime_error("fixture system '" + fx.system +
                             "' does not match command '" + system + "'");
  Interaction force = fx.kernelForce;
  if (svmSepPair)
    force.separablePair = *svmSepPair;
  const bool spinLocal = force.kind == "spin-local";
  const bool stageB = iterateTensor;
  const bool clusterL2Svm =
      spinLocal && particles >= 5 && (svmChannel == "D" || svmChannel == "SD");
  if (!spinLocal && (svmChannel == "D" || svmChannel == "SD"))
    throw std::runtime_error("cluster D/SD SVM requires a spin-local fixture");
  if (clusterL2Svm && stageB && svmChannel != "SD")
    throw std::runtime_error("cluster Stage B SVM requires --channel SD");
  if (stageB && inventoryPath.empty())
    throw std::runtime_error(
        "Stage B SVM requires --inventory (table-driven tables)");
  if (l1Reference) {
    if (particles != 3 && particles != 4)
      throw std::runtime_error(
          "svm --l1-reference supports triton and alpha only");
    if (!spinLocal)
      throw std::runtime_error(
          "svm --l1-reference requires a spin-local fixture");
    if (stageB)
      throw std::runtime_error(
          "--l1-reference is not used with --iterate-tensor");
    if (!fx.hasL1Basis)
      throw std::runtime_error(
          "svm --l1-reference requires a v6 fixture with an L=1 basis "
          "(l1_shapes/l1_widths/l1_directions)");
  }
  if (!nnTablePath.empty()) {
    if (!inventoryPath.empty())
      throw std::runtime_error(
          "--nn-table is not used with --inventory (use table-driven "
          "inventory terms)");
    if (stageB)
      throw std::runtime_error(
          "--nn-table is not used with --iterate-tensor (Stage B takes tables "
          "from --inventory)");
    if (spinLocal && particles <= 4)
      throw std::runtime_error(
          "svm --nn-table requires an SU(4) fixture for A<=4 (separable or "
          "local)");
    if (!spinLocal && particles == 5 && svmChannel == "P")
      throw std::runtime_error(
          "svm --nn-table supports only the L=0 pair channel (--channel S)");
    svmNN = std::make_shared<NNTable>(readNNTable(nnTablePath));
    if (spinLocal) {
      if (clusterL2Svm) {
        if (svmNN->p.empty())
          throw std::runtime_error("svm --nn-table: empty spin-local table");
      } else if (svmNN->s1s0.empty() && svmNN->s3s1.empty()) {
        throw std::runtime_error(
            "svm --nn-table: spin-local table needs a 1S0 or 3S1 L=0 block");
      }
    } else if (svmNN->s3s1.empty()) {
      throw std::runtime_error("svm --nn-table: table has no 3S1 S-S block");
    }
    auto joinNN = [](const std::vector<std::string> &items) {
      if (items.empty())
        return std::string("none");
      std::string out = items.front();
      for (size_t k = 1; k < items.size(); ++k)
        out += "," + items[k];
      return out;
    };
    const TableCoverage cov = tableCoverage(*svmNN);
    std::vector<std::string> cons, ign;
    for (const TableBlockInfo &b : cov.blocks) {
      const bool consumed =
          spinLocal ? (clusterL2Svm ? b.consumed
                                    : (b.name == "1S0" || b.name == "3S1"))
                    : (b.name == "3S1");
      if (consumed) {
        cons.push_back(b.name);
      } else {
        ign.push_back(b.name);
        if (b.maxAbs > 0.0)
          std::cerr << "gausscode: warning: SVM NN table has non-zero "
                       "ignored block "
                    << b.name << " (max |V| = " << formatDouble(b.maxAbs)
                    << ")\n";
      }
    }
    nnConsumed = joinNN(cons);
    nnIgnored = joinNN(ign);
  }
  if (particles > 4 && !spinLocal) {
    if (!fx.hasAlphaBasis)
      throw std::runtime_error(
          "trapped SVM requires a fixture with an alpha reference basis");
  }
  const Basis initial = l1Reference ? fx.l1Basis : fx.basis;
  const Basis l2Initial =
      clusterL2Svm ? (fx.hasL2Basis ? fx.l2Basis : fx.basis) : Basis{};
  const PhysConst pc = fx.physConst;
  const double trap = fx.traps.empty() ? 0.0 : fx.traps[0];
  Sector sector{};
  std::string sectorLine;
  if (spinLocal) {
    if (particles <= 4) {
      if (fx.hasSector) {
        sector = fx.sector;
        if (sector.L != 0 && !(l1Reference && sector.L == 1))
          throw std::runtime_error(
              "spin-local SVM requires an L=0 fixture sector");
      } else {
        sector.particles = particles;
        sector.L = 0;
        sector.twoS = particles == 3 ? 1 : 0;
        sector.twoJ = sector.twoS;
        sector.twoT = particles == 3 ? 1 : 0;
        sector.parity = 1;
      }
      sectorLine =
          std::to_string(sector.L) + " " + std::to_string(sector.twoS) + " " +
          std::to_string(sector.twoJ) + " " + std::to_string(sector.twoT) +
          " " + std::to_string(sector.parity);
    } else {
      // A=5,6 spin-local cluster SVM is not selected by an A=3/4 explicit
      // (S,T,J) sector line; options.ell selects S/P for A=5.
      sector = Sector{};
      sector.particles = particles;
      sectorLine.clear();
    }
  }
  if (!inventoryPath.empty()) {
    // P6d-2 (R59): the reference SVM against a table-driven H0 (Stage A:
    // the H0 table's L=0 S-wave pair operator is the reference H0; R96:
    // A=5,6 cluster Stage B coupled L=0/L=2 reference group).
    const bool clusterInventory = particles == 5 || particles == 6;
    if (clusterInventory &&
        !(stageB && (svmChannel == "SD" || svmChannel.empty()))) {
      throw std::runtime_error(
          "svm --inventory for A=5,6 cluster requires --iterate-tensor "
          "--channel SD");
    }
    if (!spinLocal)
      throw std::runtime_error("svm --inventory requires a spin-local fixture");
    if (svmSepPair || force.separablePair)
      throw std::runtime_error(
          "svm --separable-pair is a direct-H0 option; --inventory defines "
          "the H0 force separately");
    if (!clusterInventory && sector.L != 0 && !(l1Reference && sector.L == 1))
      throw std::runtime_error(
          "svm --inventory requires the L=0 explicit fixture sector");
    const OperatorInventory inventory = readOperatorInventory(inventoryPath);
    if (inventory.prescription != OrderingPrescription::TableDriven)
      throw std::runtime_error(
          "svm --inventory supports table-driven inventories only (H0 "
          "table)");
    Interaction basisForce = makeInteraction(
        "spin-local", fx.kernelForce.rangeFm, 0.0, 0.0, true, true, true);
    basisForce.terms = fx.kernelForce.terms;
    force = basisForce;
    PerturbativeSectorSpec baseSpec;
    baseSpec.particles = particles;
    baseSpec.basis0 = initial;
    baseSpec.basis2 = fx.hasL2Basis ? fx.l2Basis : fx.basis;
    baseSpec.force = force;
    if (clusterInventory) {
      baseSpec.clusterChannel = "SD";
      baseSpec.clusterComponent = 0;
      baseSpec.twoS = 0;
      baseSpec.twoT = 0;
    } else {
      baseSpec.twoS = sector.twoS;
      baseSpec.twoT = sector.twoT;
    }
    baseSpec.h0Mev = trap;
    baseSpec.overlapTolerance = fx.overlapTolerance;
    baseSpec.physConst = pc;
    baseSpec.ptOptions.overlapTolerance = fx.overlapTolerance;
    svmSpec = sectorSpecFromInventory(inventory, baseSpec);
    svmSpec->iterateTensor = stageB;
    svmTables = svmSpec->tables;
    const TableCoverage cov =
        tableCoverage(*svmTables->table[0], l1Reference ? 1 : 0);
    std::vector<std::string> cons, ign;
    for (const TableBlockInfo &b : cov.blocks) {
      if (b.consumed) {
        cons.push_back(b.name);
      } else {
        ign.push_back(b.name);
        if (b.maxAbs > 0.0)
          std::cerr << "gausscode: warning: SVM H0 table '"
                    << (svmTables->label[0].empty() ? "nn-h0"
                                                    : svmTables->label[0])
                    << "' has non-zero ignored block " << b.name
                    << " (max |V| = " << formatDouble(b.maxAbs) << ")\n";
      }
    }
    auto join = [](const std::vector<std::string> &items) {
      if (items.empty())
        return std::string("none");
      std::string out = items.front();
      for (size_t k = 1; k < items.size(); ++k)
        out += "," + items[k];
      return out;
    };
    svmConsumed = join(cons);
    svmIgnored = join(ign);
  }
  Basis pool, l2Pool;
  bool hasL2Pool = false;
  if (!candidatesPath.empty()) {
    std::ifstream probe(candidatesPath);
    if (!probe)
      throw std::runtime_error("cannot open candidates " + candidatesPath);
    std::string first;
    std::getline(probe, first);
    if (first.rfind("# fewbody-cg basis fixture", 0) == 0) {
      const Fixture cf = readFixture(candidatesPath);
      if (cf.particles != particles || cf.basis.dim != particles - 1 ||
          cf.basis.shapes < 1)
        throw std::runtime_error("candidates fixture does not match " + system);
      if (l1Reference) {
        if (!cf.hasL1Basis)
          throw std::runtime_error(
              "l1-reference candidates fixture requires a v6 L=1 basis");
        pool = cf.l1Basis;
      } else {
        pool = cf.basis;
      }
      if (cf.hasL2Basis) {
        l2Pool = cf.l2Basis;
        hasL2Pool = true;
      }
    } else {
      pool = basisFromWidthsFile(candidatesPath, particles);
    }
  }
  if ((stageB || clusterL2Svm) && hasL2Pool && l2Pool.shapes != pool.shapes)
    throw std::runtime_error(
        "candidates fixture L=2 basis shape count must match its L=0 basis");
  if (!hasNativeStream)
    nativeStream = candidatesPath.empty();
  const std::string family = spinLocal ? "trial" : "compact";
  const std::string outFamily =
      candidatesPath.empty()
          ? family
          : (nativeStream ? family + "+import" : std::string("import"));
  if (!hasSeed)
    seed =
        fx.hasGeneratorSeed
            ? fx.generatorSeed
            : (particles == 2
                   ? 233
                   : (particles == 3
                          ? 513
                          : (particles == 4 ? 817
                                            : (particles == 5 ? 991 : 1669))));
  int initialMaxShapes = initial.shapes;
  if ((stageB || clusterL2Svm) && fx.hasL2Basis)
    initialMaxShapes = std::max(initialMaxShapes, fx.l2Basis.shapes);
  if (shapes < 0)
    shapes = candidatesPath.empty() ? initialMaxShapes + 4 * batchSize
                                    : initialMaxShapes + pool.shapes +
                                          (nativeStream ? 4 * batchSize : 0);
  if (shapes < initialMaxShapes)
    throw std::runtime_error(
        "--shapes cannot be below the initial shape count (including L=2)");
  if (particles > 4 && !(trap > 0.0))
    throw std::runtime_error(
        "trapped SVM requires a positive fixture trap (traps)");
  const int poolBatches = (pool.shapes + batchSize - 1) / batchSize;
  auto makeGenerator = [&](uint64_t runSeed) -> SvmBasisGenerator {
    if (spinLocal && pool.shapes == 0 && nativeStream)
      return trialSvmGenerator(particles, force, initial, pc, batchSize, shapes,
                               runSeed);
    return [initial, force, particles, pc, batchSize, runSeed, shapes,
            spinLocal, pool, poolBatches,
            nativeStream](int batch, uint64_t) -> Basis {
      const int d = particles - 1;
      if (batch < poolBatches) {
        Basis out;
        out.particles = particles;
        out.dim = d;
        out.shapes = 0;
        const int first = batch * batchSize;
        for (int k = 0; k < batchSize && first + k < pool.shapes; ++k) {
          const int idx = first + k;
          out.widths.insert(out.widths.end(),
                            pool.widths.begin() + (size_t)idx * d * d,
                            pool.widths.begin() + (size_t)(idx + 1) * d * d);
          out.directions.insert(
              out.directions.end(), pool.directions.begin() + (size_t)idx * d,
              pool.directions.begin() + (size_t)(idx + 1) * d);
          ++out.shapes;
        }
        return out;
      }
      if (!nativeStream)
        return Basis{};
      const int nb = batch - poolBatches;
      const int fullCount =
          std::min(shapes, (int)initial.shapes + (nb + 1) * batchSize);
      const Basis full =
          spinLocal ? trialShapes(particles, force, fullCount, runSeed, pc)
                    : compactBasis(particles, fullCount, runSeed, force, pc);
      const int first = initial.shapes + nb * batchSize;
      Basis out;
      out.particles = particles;
      out.dim = d;
      out.shapes = 0;
      for (int k = 0;
           k < batchSize && first + k < full.shapes && first + k < shapes;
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
  };
  const int l2PoolBatches = (l2Pool.shapes + batchSize - 1) / batchSize;
  auto makeL2Generator = [&]() -> SvmBasisGenerator {
    return [l2Pool, l2PoolBatches, batchSize, particles](int batch,
                                                         uint64_t) -> Basis {
      const int d = particles - 1;
      if (batch >= l2PoolBatches)
        return Basis{};
      Basis out;
      out.particles = particles;
      out.dim = d;
      out.shapes = 0;
      const int first = batch * batchSize;
      for (int k = 0; k < batchSize && first + k < l2Pool.shapes; ++k) {
        const int idx = first + k;
        out.widths.insert(out.widths.end(),
                          l2Pool.widths.begin() + (size_t)idx * d * d,
                          l2Pool.widths.begin() + (size_t)(idx + 1) * d * d);
        if ((int)l2Pool.directions.size() == l2Pool.shapes * d)
          out.directions.insert(
              out.directions.end(), l2Pool.directions.begin() + (size_t)idx * d,
              l2Pool.directions.begin() + (size_t)(idx + 1) * d);
        ++out.shapes;
      }
      return out;
    };
  };
  const SvmBasisGenerator l2Generator = ((stageB || clusterL2Svm) && hasL2Pool)
                                            ? makeL2Generator()
                                            : SvmBasisGenerator();
  SvmOptions opt;
  if (svmNN)
    opt.tableForce =
        std::make_shared<TableForce>(makeTableForce(svmNN, nnTablePath));
  opt.maxShapes = shapes;
  opt.batchSize = batchSize;
  opt.maxBatches = maxBatches;
  opt.energyTolerance = tolerance;
  opt.overlapTolerance = fx.overlapTolerance;
  opt.diagonalFloor = fx.diagonalFloor;
  opt.trapMev = trap;
  opt.ell = (particles == 5 && svmChannel == "P") ? 1 : 0;
  opt.clusterChannel = clusterL2Svm
                           ? (stageB && svmChannel.empty() ? "SD" : svmChannel)
                           : std::string();
  opt.l2Basis = l2Initial;
  opt.referenceOrbitalL = l1Reference ? 1 : 0;
  opt.seed = seed;
  opt.checkpointPath = checkpointPath;
  opt.resumeCheckpoint = resume;
  opt.observableTolerance = observableTolerance;
  opt.targetLevel = targetLevel;
  opt.physConst = pc;
  std::vector<uint64_t> runSeeds =
      seedList.empty() ? std::vector<uint64_t>{seed} : seedList;
  SvmResult res;
  uint64_t chosenSeed = runSeeds[0];
  double bestEnergy = 0.0, minSeedE = 0.0, maxSeedE = 0.0;
  bool haveBest = false;
  std::string seedSummary;
  for (size_t k = 0; k < runSeeds.size(); ++k) {
    const uint64_t runSeed = runSeeds[k];
    opt.seed = runSeed;
    const SvmBasisGenerator generator = makeGenerator(runSeed);
    SvmResult r =
        svmSpec
            ? explicitReferenceSvm(*svmSpec, initial, generator, opt,
                                   l2Generator)
            : (spinLocal
                   ? explicitReferenceSvm(particles, force, initial, generator,
                                          particles <= 4 ? sector.twoS : 0,
                                          particles <= 4 ? sector.twoT : 0, opt,
                                          l2Generator)
                   : referenceSvm(particles, force, initial, generator, opt));
    if (!seedSummary.empty())
      seedSummary += ",";
    seedSummary += std::to_string(runSeed) + ":" + formatDouble(r.finalEnergy) +
                   ":" + std::to_string(r.basis.shapes);
    if (k == 0) {
      minSeedE = maxSeedE = r.finalEnergy;
    } else {
      minSeedE = std::min(minSeedE, r.finalEnergy);
      maxSeedE = std::max(maxSeedE, r.finalEnergy);
    }
    if (!haveBest || r.finalEnergy < bestEnergy) {
      haveBest = true;
      bestEnergy = r.finalEnergy;
      chosenSeed = runSeed;
      res = std::move(r);
    }
  }
  FixtureSpec spec;
  spec.system = system;
  spec.particles = particles;
  spec.channel = fx.channel;
  spec.sectorLine = sectorLine;
  spec.force = svmSpec ? force : fx.force;
  spec.kernelForce = force;
  spec.physConst = pc;
  spec.overlapTolerance = fx.overlapTolerance;
  spec.diagonalFloor = fx.diagonalFloor;
  spec.traps = fx.traps;
  spec.levels = fx.levels;
  spec.permWeights = fx.permWeights;
  spec.terms = fx.terms;
  spec.basis = l1Reference ? fx.basis : res.basis;
  spec.l2Basis = (stageB || clusterL2Svm)
                     ? &res.l2Basis
                     : (fx.hasL2Basis ? &fx.l2Basis : nullptr);
  spec.l1Basis =
      l1Reference ? &res.basis : (fx.hasL1Basis ? &fx.l1Basis : nullptr);
  spec.writeV6 = fx.schemaVersion >= 6 || l1Reference;
  spec.alphaBasis = fx.hasAlphaBasis ? &fx.alphaBasis : nullptr;
  spec.generator = "native-svm-v1";
  spec.generatorFamily = outFamily;
  spec.generatorSeed = chosenSeed;
  spec.generatorRequested = shapes;
  writeFixtureFile(outPath, spec);
  const std::string outBasisHash =
      fixtureBasisHash(spec.basis, spec.l2Basis, spec.l1Basis);
  std::ostringstream record;
  record << "record: mode=svm basis_sha256=" << sha256File(basisPath)
         << " basis_hash=" << outBasisHash
         << " input_basis_hash=" << (fx.basisHash.empty() ? "-" : fx.basisHash)
         << " generator=native-svm-v1 generator_family=" << outFamily
         << " generator_seed=" << chosenSeed << " max_shapes=" << shapes
         << " status=" << svmStatusName(res.status)
         << " shapes=" << res.basis.shapes << " rank=" << res.map.rank
         << " accepted=" << res.accepted << " rejected=" << res.rejected
         << " batches=" << res.batches << " span_changes=" << res.spanChanges
         << " initial_energy=" << formatDouble(res.initialEnergy)
         << " final_energy=" << formatDouble(res.finalEnergy);
  if (spinLocal && particles <= 4)
    record << " sector=" << sector.L << ',' << sector.twoS << ',' << sector.twoJ
           << ',' << sector.twoT << ',' << sector.parity;
  if (particles == 5)
    record << " svm_channel=" << svmChannel;
  else if (clusterL2Svm)
    record << " svm_channel=" << svmChannel;
  if (!checkpointPath.empty())
    record << " checkpoint=" << checkpointPath;
  if (!candidatesPath.empty()) {
    record << " candidate_pool=" << pool.shapes
           << " native_stream=" << (nativeStream ? "on" : "off");
    if (stageB && hasL2Pool)
      record << " candidate_l2_pool=" << l2Pool.shapes;
  }
  if (svmSpec) {
    record << " h0=table h0_table_sha256="
           << (svmTables->table[0]->sha256.empty()
                   ? tableContentDigest(*svmTables->table[0])
                   : svmTables->table[0]->sha256)
           << " nn_parameters_h0="
           << (svmTables->table[0]->parametersSha256.empty()
                   ? "-"
                   : svmTables->table[0]->parametersSha256)
           << " pieces=" << tablePiecesName(svmTables->pieces)
           << " consumed_blocks=" << svmConsumed
           << " ignored_blocks=" << svmIgnored
           << " l2_shapes=" << (stageB ? res.l2Basis.shapes : 0);
    if (stageB)
      record << " l2_rank=" << res.l2Rank << " tensor_mode=iterated"
             << " d_wave_probability="
             << formatDouble(res.finalDWaveProbability)
             << " reference_blocks=" << res.referenceBlocks;
  }
  if (svmNN) {
    record << " h0=nn_table nn_table_sha256="
           << (svmNN->sha256.empty() ? tableContentDigest(*svmNN)
                                     : svmNN->sha256)
           << " nn_preset=" << (svmNN->preset.empty() ? "-" : svmNN->preset)
           << " nn_parameters="
           << (svmNN->parametersSha256.empty() ? "-" : svmNN->parametersSha256)
           << " nn_consumed_blocks=" << nnConsumed
           << " nn_ignored_blocks=" << nnIgnored;
  }
  if (clusterL2Svm)
    record << " cluster_channel=" << svmChannel
           << " l2_shapes=" << res.l2Basis.shapes << " l2_rank=" << res.l2Rank;
  if (l1Reference)
    record << " reference_orbital_l=1 l1_shapes=" << res.basis.shapes
           << " l1_rank=" << res.map.rank;
  else if (svmSpec)
    record << " l1_shapes=" << (fx.hasL1Basis ? fx.l1Basis.shapes : 0);
  else if (fx.hasL1Basis)
    record << " l1_shapes=" << fx.l1Basis.shapes;
  record << " observable_tolerance=" << formatDouble(observableTolerance)
         << " observable_converged=" << (res.observableConverged ? "on" : "off")
         << " matter_radius_fm=" << formatDouble(res.finalMatterRadius)
         << " target_level=" << opt.targetLevel
         << " subspace_energy=" << formatDouble(res.finalObjective);
  if (runSeeds.size() > 1)
    record << " seed_repeats=" << seedSummary
           << " seed_spread=" << formatDouble(maxSeedE - minSeedE);
  record << " code_version=" << codeVersion()
         << " code_commit=" << codeCommit();
  record << "\n";
  if (!recordPath.empty()) {
    std::ofstream rec(recordPath);
    if (!rec)
      throw std::runtime_error("cannot write " + recordPath);
    rec << record.str();
  }
  std::cout << "svm " << system << ": status=" << svmStatusName(res.status)
            << " shapes=" << res.basis.shapes << " rank=" << res.map.rank
            << " accepted=" << res.accepted << " rejected=" << res.rejected
            << " E " << formatDouble(res.initialEnergy) << " -> "
            << formatDouble(res.finalEnergy) << "\n";
  return 0;
}

// Peak resident set size in MiB; ru_maxrss is bytes on macOS and KiB on
// Linux, hence the platform-specific divisor.

} // namespace gausscode
