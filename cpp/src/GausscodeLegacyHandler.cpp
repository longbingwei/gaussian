// Legacy perturbative handler (R232 audit decomposition). Owns the
// prescription/table-driven/PPI/W2 perturbative validation, inventory
// handling, solve loop and pt-report writer; invoked in-process by the
// facade and gausscode-legacy.
#include "gausscode/GausscodeInternal.h"

#include <algorithm>
#include <chrono>
#include <fstream>
#include <iostream>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Csv.h"
#include "gausscode/Cluster.h"
#include "gausscode/Fixture.h"
#include "gausscode/Hash.h"
#include "gausscode/Memory.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/ResponseSvm.h"
#include "gausscode/ResponseSvmSpec.h"
#include "gausscode/Svm.h"
#include "gausscode/TableOutput.h"
#include "gausscode/TablePotential.h"
#include "gausscode/Version.h"

namespace gausscode {

// P6d-2 (R58): plain-text perturbation report (--pt-report PATH). Writes
// the table provenance and coverage, the H0/W1/W2 definitions and, per
// trap, the placement-resolved energies, radii, source splits and diagnostics.
void writePerturbativeReport(
    std::ostream &os, const std::string &command, const std::string &sectorText,
    const std::string &basisPath, const std::string &basisHash,
    const std::string &inventoryPath, const OperatorInventory &inventory,
    const OrderingSummary &ordering,
    const std::shared_ptr<const TablePotentialSet> &tables,
    const std::shared_ptr<const TableW1Source> &w1Table,
    const std::string &consumed, const std::string &ignored,
    const std::vector<PerturbativeRow> &rows,
    const std::vector<PerturbativeLevel> &levels) {
  os << "gausscode perturbative report\n";
  os << "system=" << command << " sector=" << sectorText << "\n";
  os << "basis_sha256=" << sha256File(basisPath)
     << " basis_hash=" << (basisHash.empty() ? "-" : basisHash) << "\n";
  if (!ordering.forceSet.empty()) {
    os << "force_set=" << ordering.forceSet << " h0_model=" << ordering.h0Model
       << " parameter_set=" << inventory.parameterSet
       << " ordering=" << ordering.compact() << "\n";
  } else {
    os << "prescription=" << ordering.prescription
       << " ordering=" << ordering.compact() << "\n";
  }
  os << "inventory_sha256=" << sha256File(inventoryPath)
     << " inventory_tables=" << inventoryTableManifest(inventory)
     << " inventory_tables_sha256=" << inventoryTableHash(inventory) << "\n";
  os << "code_version=" << codeVersion() << " code_commit=" << codeCommit()
     << "\n";
  auto writeTable = [&](const char *slot, const std::string &label,
                        const NNTable &t, const TableCoverage &cov) {
    os << "table " << slot << " label=" << (label.empty() ? "-" : label)
       << " preset=" << (t.preset.empty() ? "-" : t.preset)
       << " sha256=" << (t.sha256.empty() ? "-" : t.sha256)
       << " parameters_sha256="
       << (t.parametersSha256.empty() ? "-" : t.parametersSha256)
       << " regulator=" << (t.regulator.empty() ? "-" : t.regulator)
       << " gaussian_power=" << t.gaussianPower << " nz=" << t.nz
       << " lambda_reg=" << formatDouble(t.lambdaRegMev)
       << " channels=" << (t.channels.empty() ? "-" : t.channels) << "\n";
    os << "  producer=" << (t.producer.empty() ? "-" : t.producer)
       << " job=" << (t.job.empty() ? "-" : t.job)
       << " code_version=" << (t.codeVersion.empty() ? "-" : t.codeVersion)
       << " code_commit=" << (t.codeCommit.empty() ? "-" : t.codeCommit)
       << "\n";
    for (const TableBlockInfo &b : cov.blocks)
      os << "  block " << b.name << " " << (b.consumed ? "consumed" : "ignored")
         << " max_abs=" << formatDouble(b.maxAbs) << "\n";
  };
  if (tables) {
    os << "pieces=" << tablePiecesName(tables->pieces) << "\n";
    const char *names[3] = {"H0", "W1", "W2"};
    for (int k = 0; k < 3; ++k) {
      if (!tables->table[k])
        continue;
      const NNTable &t = *tables->table[k];
      writeTable(names[k], tables->label[k], t, tableCoverage(t));
    }
    os << "consumed_blocks=" << consumed << " ignored_blocks=" << ignored
       << "\n";
  } else if (w1Table && w1Table->table) {
    os << "pieces=" << tablePiecesName(w1Table->pieces) << "\n";
    writeTable("W1", w1Table->label, *w1Table->table, w1Table->coverage);
    os << "consumed_blocks=" << consumed << " ignored_blocks=" << ignored
       << "\n";
  } else if (!ordering.forceSet.empty()) {
    os << "tables=none (force_set " << ordering.forceSet << ")\n";
  } else {
    os << "tables=none (prescription " << ordering.prescription << ")\n";
  }
  if (!rows.empty())
    os << "tensor_mode=" << rows.front().tensorMode
       << " d_wave_probability=" << formatDouble(rows.front().dWaveProbability)
       << " reference_blocks=" << rows.front().referenceBlocks
       << " l2_reference_blocks="
       << (rows.front().referenceBlocks > 1 ? rows.front().referenceBlocks - 1
                                            : 0)
       << "\n";
  for (size_t k = 0; k < rows.size() && k < levels.size(); ++k) {
    const PerturbativeRow &r = rows[k];
    const PerturbativeLevel &lv = levels[k];
    os << "level h0_mev=" << formatDouble(r.h0Mev) << " shapes=" << r.shapes
       << " reference_rank=" << r.referenceRank << " total_rank=" << r.totalRank
       << " response_dimension=" << r.responseDimension << "\n";
    os << "  e_h0_mev=" << formatDouble(r.eH0Mev)
       << " e_w1_mev=" << formatDouble(r.eW1Mev)
       << " e_w2_mev=" << formatDouble(r.eW2Mev)
       << " delta_e_w1_mev=" << formatDouble(r.deltaW1Mev)
       << " delta_e_w2_mev=" << formatDouble(r.deltaW2Mev)
       << " e2_direct_mev=" << formatDouble(r.e2DirectMev)
       << " e2_iter_mev=" << formatDouble(r.e2IterMev) << "\n";
    os << "  matter_radius_fm=" << formatDouble(r.matterRadiusFm)
       << " delta_matter_radius_fm=" << formatDouble(r.deltaMatterRadiusFm);
    if (r.pointProtonRadiusFm)
      os << " point_proton_radius_fm=" << formatDouble(*r.pointProtonRadiusFm)
         << " delta_point_proton_radius_fm="
         << formatDouble(*r.deltaPointProtonRadiusFm);
    if (r.chargeRadiusFm)
      os << " charge_radius_fm=" << formatDouble(*r.chargeRadiusFm)
         << " delta_charge_radius_fm=" << formatDouble(*r.deltaChargeRadiusFm);
    os << "\n";
    os << "  has_w2=" << (r.hasW2 ? "true" : "false")
       << " w2_deferred_terms=" << r.w2DeferredTerms
       << " response_svm=" << r.responseSvm
       << " response_svm_kets=" << r.responseSvmKets << "\n";
    const size_t n = lv.sourceNames.size();
    os << "  e1_split:";
    if (n == 0)
      os << " none";
    for (size_t a = 0; a < n && a < lv.pt.e1Split.size(); ++a)
      os << " " << lv.sourceNames[a] << "=" << formatDouble(lv.pt.e1Split[a]);
    os << "\n";
    os << "  w2_direct_split:";
    if (lv.w2SourceNames.empty())
      os << " none";
    for (size_t a = 0; a < lv.w2SourceNames.size(); ++a)
      os << " " << lv.w2SourceNames[a] << "="
         << formatDouble(lv.w2DirectSplit[a]);
    os << "\n";
    os << "  e2_iter_split (rows a, cols b; T_ab = s_a^T x_b):\n";
    for (size_t a = 0; a < n; ++a) {
      os << "    " << lv.sourceNames[a] << ":";
      for (size_t b = 0; b < n; ++b)
        os << " " << formatDouble(lv.sourceSplit[a * n + b]);
      os << "\n";
    }
    os << "  diagnostics: reference_residual="
       << formatDouble(lv.referenceResidual)
       << " solve_residual=" << formatDouble(lv.solveResidual)
       << " min_gap=" << formatDouble(lv.minGap)
       << " certified_gap=" << formatDouble(lv.certifiedGap)
       << " insufficient_basis=" << (lv.pt.insufficientBasis ? "true" : "false")
       << "\n";
  }
}

PerturbativeSolveResult runPerturbativeSolve(const SolveInput &in) {
  const Options &opt = in.opt;
  const std::string &command = in.command;
  const Fixture &fx = in.fx;
  const std::vector<double> &traps = in.traps;
  const int lev = in.lev;
  const double cut = in.cut;
  const std::optional<Sector> &sector = in.sector;
  Interaction solveForce = in.solveForce;
  using clock = std::chrono::steady_clock;

  MemoryEstimate estimate;
  Basis responseCandidateBasis;
  Basis perturbativeBasis2;
  bool haveResponseCandidates = false;
  bool perturbativeStageB = false;
  perturbativeBasis2 = fx.hasL2Basis ? fx.l2Basis : fx.basis;
  perturbativeStageB = opt.iterateTensor;
  if ((fx.particles == 5 || fx.particles == 6) &&
      !opt.responseCandidatesPath.empty())
    throw std::runtime_error(
        "--response-candidates is not used with A=5,6 cluster "
        "perturbation (O30)");
  if (!opt.responseCandidatesPath.empty()) {
    const Fixture cf = readFixture(opt.responseCandidatesPath);
    if (cf.particles != fx.particles || cf.basis.dim != fx.basis.dim ||
        cf.basis.shapes < 1)
      throw std::runtime_error(
          "--response-candidates fixture does not match the sector");
    responseCandidateBasis = cf.hasL2Basis ? cf.l2Basis : cf.basis;
    haveResponseCandidates = true;
  }
  if (fx.kernelForce.kind == "spin-local" &&
      (fx.particles == 2 ||
       (sector && (fx.particles == 3 || fx.particles == 4)))) {
    const Basis estimateBasis2 =
        haveResponseCandidates
            ? concatBasis(perturbativeBasis2, responseCandidateBasis)
            : perturbativeBasis2;
    estimate = estimatePerturbativeMemory(
        fx.particles, fx.basis, estimateBasis2, solveForce,
        fx.particles == 2 ? 0 : sector->twoS,
        fx.particles == 2 ? 2 : sector->twoT, perturbativeStageB);
  } else {
    Interaction estimateForce = solveForce;
    estimateForce.terms.clear();
    estimate = estimateMemory(fx.particles, fx.basis, estimateForce);
  }

  // Convert the GiB option to bytes: negative means default (75% of RAM),
  // exactly zero disables the cap, positive is an explicit budget.
  const std::size_t limit =
      opt.maxMemoryGb < 0.0
          ? defaultMemoryLimitBytes()
          : (opt.maxMemoryGb == 0.0
                 ? 0
                 : static_cast<std::size_t>(opt.maxMemoryGb * 1024.0 * 1024.0 *
                                            1024.0));
  enforceMemoryBudget(estimate, limit);

  SolveTimings timings;
  std::optional<OrderingSummary> ordering;
  std::optional<std::string> inventoryManifest, inventoryTablesHash;
  std::vector<std::string> responseSvmStatus, responseSvmKets,
      responseSvmCandidates, responseShapeStatus, responseShapeSelected,
      responseShapeCandidates;
  std::vector<PerturbativeRow> ptRows;
  std::vector<PerturbativeLevel> ptLevels;
  std::shared_ptr<const TablePotentialSet> tableSet;
  std::shared_ptr<const TableW1Source> w1TableSource;
  std::string tableConsumed = "none", tableIgnored = "none";
  bool forceSetMode = false;
  std::string forceSetParameterSet;
  std::string pairH0Record = "none", pairW1Record = "none";
  Interaction displayForce;
  const bool clusterPt = fx.particles == 5 || fx.particles == 6;
  if (!clusterPt && fx.particles != 2 && fx.particles != 3 && fx.particles != 4)
    throw std::invalid_argument(
        "perturbative runs support A=2..6 explicit/channel/cluster "
        "sectors");
  if (opt.twoMT) {
    if (fx.particles != 3 && fx.particles != 4)
      throw std::invalid_argument(
          "--two-mt/two_mt is only supported for A=3,4 explicit "
          "perturbative runs");
    if (perturbativeStageB)
      throw std::invalid_argument(
          "two_mt supports the Stage A explicit path only");
  }
  if (clusterPt && opt.sectorArg)
    throw std::invalid_argument(
        "perturbative A=5,6 cluster runs do not take --sector/sector "
        "(use --channel S|P|SD; a fixture sector line stays SU(4) "
        "metadata only)");
  int ptOrbitalL = 0;
  std::string clusterChannel;
  if (clusterPt) {
    if (fx.kernelForce.kind != "spin-local")
      throw std::invalid_argument(
          "A=5,6 perturbative runs require a spin-local basis fixture");
    if (fx.particles == 5) {
      const std::string ch = opt.channelArg ? *opt.channelArg : "S";
      if (ch == "S") {
        ptOrbitalL = 0;
      } else if (ch == "P") {
        ptOrbitalL = 1;
      } else if (ch == "SD") {
        clusterChannel = "SD";
      } else if (ch == "D") {
        throw std::invalid_argument(
            "A=5 cluster perturbative L=2 support uses --channel SD "
            "(coupled L=0/L=2 response); --channel D is the dense solver "
            "without --inventory");
      } else {
        throw std::invalid_argument(
            "A=5 cluster perturbative runs use --channel S, P or SD");
      }
    } else if (opt.channelArg) {
      if (*opt.channelArg == "SD")
        clusterChannel = "SD";
      else if (*opt.channelArg == "D")
        throw std::invalid_argument(
            "A=6 cluster perturbative L=2 support uses --channel SD "
            "(coupled L=0/L=2 response); --channel D is the dense solver "
            "without --inventory");
      else
        throw std::invalid_argument(
            "A=6 cluster perturbative runs use default L=0 or --channel "
            "SD");
    }
    if (perturbativeStageB) {
      if (clusterChannel.empty())
        clusterChannel = "SD";
      if (clusterChannel != "SD")
        throw std::invalid_argument(
            "A=5,6 cluster Stage B requires --channel SD");
    }
    if (fx.particles == 5 && ptOrbitalL == 1 && fx.hasSector &&
        fx.sector.L > 0) {
      // The cluster sector line is SU(4) metadata; --channel controls
      // the spin-local A=5 S/P reference.
    }
  } else if (fx.particles == 2) {
    if (sector)
      throw std::invalid_argument(
          "deuteron perturbative runs use the channel-resolved A=2 path "
          "and do not take --sector");
    if (perturbativeStageB)
      throw std::invalid_argument(
          "--iterate-tensor is not supported for A=2 (no L=2 Stage B)");
    if (opt.responseSvm || !opt.responseCandidatesPath.empty())
      throw std::invalid_argument(
          "response SVM is not supported for the A=2 channel path");
  } else {
    if (!sector)
      throw std::invalid_argument(
          "perturbative runs require an explicit L=0 sector (--sector "
          "L,twoS,twoJ,twoT,parity or fixture sector)");
    if (sector->L != 0)
      throw std::invalid_argument(
          "perturbative runs use the L=0 reference sector (--sector)");
  }
  if (lev != 1)
    throw std::invalid_argument(
        "perturbative runs compute the ground-state level only (levels "
        "must be 1)");
  if (!clusterPt && fx.kernelForce.kind != "spin-local")
    throw std::invalid_argument(
        "perturbative runs require a spin-local basis fixture");
  if (opt.eigen.solver == EigenSolver::Lanczos)
    throw std::invalid_argument(
        "perturbative runs use the perturbation driver, not the Lanczos "
        "eigensolver");
  InventoryReadOptions invOptions;
  invOptions.forceSet = opt.forceSet;
  invOptions.noW1ThreeNf = opt.noW1ThreeNf;
  invOptions.noW1FourNf = opt.noW1FourNf;
  invOptions.nnTableW1Path = opt.nnTableW1Path;
  if (!opt.cliTerms.empty())
    invOptions.h0ManyBodyTerms = opt.cliTerms;
  if (!opt.cliTermsW1.empty())
    invOptions.w1ManyBodyTerms = opt.cliTermsW1;
  const OperatorInventory inventory =
      readOperatorInventory(*opt.inventoryPath, invOptions);
  forceSetMode = inventory.forceSet.has_value();
  if (fx.particles == 2 && !forceSetMode)
    throw std::invalid_argument(
        "deuteron perturbative runs require a force_set inventory "
        "(Set 0/1/2 channel path)");
  if (forceSetMode) {
    forceSetParameterSet = inventory.parameterSet;
    pairH0Record = pairForceRecord(inventory, InventoryPlacement::H0);
    pairW1Record = pairForceRecord(inventory, InventoryPlacement::W1);
    if (*inventory.forceSet == ForceSetId::Set1) {
      auto w1Source = std::make_shared<TableW1Source>(
          tableW1SourceFromInventory(inventory));
      const bool l0Only =
          fx.particles == 2 ||
          ((fx.particles == 5 || fx.particles == 6) && clusterChannel.empty() &&
           !(fx.particles == 5 && ptOrbitalL == 1));
      const TableCoverage cov = l0Only ? tableCoverage(*w1Source->table, 1)
                                       : tableCoverage(*w1Source->table, 0);
      w1Source->coverage = cov;
      tableConsumed = cov.consumedText();
      tableIgnored = cov.ignoredText();
      w1TableSource = w1Source;
    }
  }
  if (perturbativeStageB && forceSetMode)
    throw std::invalid_argument(
        "--iterate-tensor (Stage B) is not supported with force-set "
        "inventories (legacy table-driven only)");
  if (perturbativeStageB &&
      inventory.prescription != OrderingPrescription::TableDriven)
    throw std::runtime_error("Stage B (--iterate-tensor) requires a "
                             "table-driven inventory");
  ordering = orderingSummary(inventory);
  inventoryManifest = inventoryTableManifest(inventory);
  inventoryTablesHash = inventoryTableHash(inventory);
  if (inventory.prescription == OrderingPrescription::TableDriven) {
    // P6d-2: validate the designated set and report partial-wave
    // coverage (ignored non-zero blocks warn; strict mode fails).
    tableSet = std::make_shared<TablePotentialSet>(
        tablePotentialSetFromInventory(inventory));
    std::vector<std::string> consumed, ignored;
    auto addUnique = [](std::vector<std::string> &v, const std::string &s) {
      if (std::find(v.begin(), v.end(), s) == v.end())
        v.push_back(s);
    };
    for (int k = 0; k < 3; ++k) {
      if (!tableSet->table[k])
        continue;
      const NNTable &t = *tableSet->table[k];
      const TableCoverage cov = tableCoverage(t);
      double ignoredMax = 0.0;
      std::string ignoredNames;
      for (const TableBlockInfo &b : cov.blocks) {
        const bool clusterCoupledL2 = clusterPt && !clusterChannel.empty();
        const bool clusterL0Only = clusterPt && !clusterCoupledL2 &&
                                   !(fx.particles == 5 && ptOrbitalL == 1);
        const bool clusterConsumed =
            clusterPt &&
            (clusterCoupledL2
                 ? b.consumed
                 : (clusterL0Only ? (b.name == "1S0" || b.name == "3S1")
                                  : b.consumed));
        const bool taken = clusterPt ? clusterConsumed : b.consumed;
        if (taken) {
          addUnique(consumed, b.name);
        } else {
          addUnique(ignored, b.name);
          if (b.maxAbs > 0.0) {
            if (!ignoredNames.empty())
              ignoredNames += ",";
            ignoredNames += b.name + "(max=" + formatDouble(b.maxAbs) + ")";
            ignoredMax = std::max(ignoredMax, b.maxAbs);
          }
        }
      }
      if (ignoredMax > 0.0) {
        const std::string label =
            tableSet->label[k].empty()
                ? (k == 0 ? std::string("H0")
                          : (k == 1 ? std::string("W1") : std::string("W2")))
                : tableSet->label[k];
        const std::string msg =
            "NN table '" + label +
            "' has non-zero ignored blocks: " + ignoredNames;
        if (opt.requireCoverage)
          throw std::runtime_error("coverage check failed: " + msg +
                                   " (nn_require_coverage=yes)");
        std::cerr << "gausscode: warning: " << msg << "\n";
      }
    }
    auto joinList = [](const std::vector<std::string> &v) {
      if (v.empty())
        return std::string("none");
      std::string s = v.front();
      for (size_t i = 1; i < v.size(); ++i)
        s += "," + v[i];
      return s;
    };
    tableConsumed = joinList(consumed);
    tableIgnored = joinList(ignored);
  }
  if (inventory.forceSet) {
    // New force-set inventories are authoritative for the H0 pair force
    // and many-body terms (Set 0/1 map NNCommon to the common separable
    // H0 force, Set 2 supplies the H0 SeparablePair). The fixture
    // supplies the zero-strength spin-local basis scale.
    Interaction basisForce = makeInteraction(
        "spin-local", fx.kernelForce.rangeFm, 0.0, 0.0, true, true, true);
    basisForce.terms.clear();
    for (const InventoryTerm &term : inventory.terms) {
      if (!isIterated(term))
        continue;
      if (term.kind == InventoryKind::Scalar3NF)
        basisForce.terms.push_back({3, term.kappaFm2, term.strength});
      else if (term.kind == InventoryKind::Model4NF)
        basisForce.terms.push_back({4, term.kappaFm2, term.strength});
    }
    solveForce = basisForce;
  } else if (inventory.prescription == OrderingPrescription::PPIInspired ||
             inventory.prescription == OrderingPrescription::TableDriven) {
    // The PPI-inspired and table-driven H0 NN forces come from the
    // inventory (separable terms / designated tables); the fixture
    // supplies only the basis scale R (X/R widths) and any explicit
    // many-body force terms.
    Interaction basisForce = makeInteraction(
        "spin-local", fx.kernelForce.rangeFm, 0.0, 0.0, true, true, true);
    basisForce.terms = solveForce.terms;
    solveForce = basisForce;
  }
  displayForce = fx.force;
  displayForce.kind = forceSetMode ? "perturbative:set" + ordering->forceSet
                                   : "perturbative:" + ordering->prescription;
  const auto ptStart = clock::now();
  const std::string ptSectorText =
      fx.particles == 2
          ? std::string("A=2 channels")
          : (clusterPt ? (fx.particles == 5
                              ? (clusterChannel.empty()
                                     ? (ptOrbitalL == 0 ? "A=5 cluster S"
                                                        : "A=5 cluster P")
                                     : "A=5 cluster " + clusterChannel)
                              : (clusterChannel.empty()
                                     ? "A=6 cluster L=0"
                                     : "A=6 cluster " + clusterChannel))
                       : sectorLabel(*sector));
  for (double trap : traps) {
    struct ChannelCase {
      int twoS;
      int twoT;
      std::string label;
    };
    std::vector<ChannelCase> cases;
    if (fx.particles == 2) {
      cases = {{0, 2, "1S0"}, {2, 0, "3S1"}};
    } else {
      cases = {{clusterPt ? 0 : sector->twoS, clusterPt ? 0 : sector->twoT,
                ptSectorText}};
    }
    for (const ChannelCase &cc : cases) {
      PerturbativeSectorSpec spec;
      spec.particles = fx.particles;
      spec.basis0 = fx.basis;
      spec.basis2 = perturbativeBasis2;
      spec.force = solveForce;
      spec.twoS = cc.twoS;
      spec.twoT = cc.twoT;
      spec.orbitalL = clusterPt ? ptOrbitalL : 0;
      spec.clusterChannel = clusterChannel;
      spec.clusterComponent = 0;
      spec.twoMT = opt.twoMT;
      spec.stop = opt.stopAt;
      spec.h0Mev = trap;
      spec.overlapTolerance = cut;
      spec.physConst = opt.physConst;
      spec.ptOptions = opt.ptOptions;
      spec.ptOptions.overlapTolerance = cut;
      PerturbativeSectorSpec enriched =
          sectorSpecFromInventory(inventory, spec);
      enriched.iterateTensor = perturbativeStageB;
      PerturbativeSystem system = buildPerturbativeSystem(enriched);
      PerturbativeLevel lv;
      PerturbativeRow row;
      if (haveResponseCandidates) {
        ResponseShapeSvmOptions sopt;
        const ResponseShapeSvmResult sres =
            selectResponseShapes(enriched, responseCandidateBasis, sopt);
        system = sres.system;
        lv = sres.level;
        const ResponseSvmResult &sel = sres.ketSelection;
        if (sel.responseKets == 0 && lv.pt.insufficientBasis)
          throw std::runtime_error(
              "response SVM selected no response kets while the source is "
              "not symmetry zero (h0=" +
              formatDouble(trap) + ")");
        row.responseSvm = svmStatusName(sel.status);
        row.responseSvmKets = sel.responseKets;
        const std::string tag = formatDouble(trap) + ":";
        responseSvmStatus.push_back(tag + svmStatusName(sel.status));
        responseSvmKets.push_back(tag + std::to_string(sel.responseKets));
        responseSvmCandidates.push_back(tag +
                                        std::to_string(sel.fullResponseKets));
        responseShapeStatus.push_back(tag + svmStatusName(sres.status));
        responseShapeSelected.push_back(tag +
                                        std::to_string(sres.selected.size()));
        responseShapeCandidates.push_back(
            tag + std::to_string(responseCandidateBasis.shapes));
      } else if (opt.responseSvm) {
        ResponseSvmOptions ropt;
        const ResponseSvmResult sel = selectResponseSvm(system, ropt);
        lv = solvePerturbativeSystemWithResponse(system, sel.response,
                                                 sel.responseKets);
        if (sel.responseKets == 0 && lv.pt.insufficientBasis)
          throw std::runtime_error(
              "response SVM selected no response kets while the source is "
              "not symmetry zero (h0=" +
              formatDouble(trap) + ")");
        row.responseSvm = svmStatusName(sel.status);
        row.responseSvmKets = sel.responseKets;
        const std::string tag = formatDouble(trap) + ":";
        responseSvmStatus.push_back(tag + svmStatusName(sel.status));
        responseSvmKets.push_back(tag + std::to_string(sel.responseKets));
        responseSvmCandidates.push_back(tag +
                                        std::to_string(sel.fullResponseKets));
      } else {
        lv = solvePerturbativeSystem(system);
      }
      row.system = command;
      row.channel = cc.label;
      row.h0Mev = trap;
      row.index = 0;
      row.shapes = fx.basis.shapes;
      row.referenceRank = system.referenceStates.rank;
      row.totalRank = system.space.dim;
      row.responseDimension = lv.responseDimension;
      row.e0Mev = lv.e0;
      row.e1Mev = lv.e1;
      row.e2DirectMev = lv.e2Direct;
      row.e2IterMev = lv.e2Iter;
      row.e2Mev = lv.e2;
      row.cumulativeMev = lv.cumulative;
      row.matterRadiusFm = lv.matterRadius.r;
      row.deltaMatterRadiusFm = lv.matterRadius.delta;
      if (lv.pointProtonRadius) {
        row.pointProtonRadiusFm = lv.pointProtonRadius->r;
        row.deltaPointProtonRadiusFm = lv.pointProtonRadius->delta;
      }
      if (lv.chargeRadius) {
        row.chargeRadiusFm = lv.chargeRadius->r;
        row.deltaChargeRadiusFm = lv.chargeRadius->delta;
      }
      row.hasW2 = lv.hasW2;
      row.w2DeferredTerms = lv.w2DeferredTerms;
      row.prescription = ordering->prescription;
      row.fourNf = ordering->fourNf;
      row.iteration = ordering->iteration;
      if (forceSetMode) {
        row.forceSet = ordering->forceSet;
        row.h0Model = ordering->h0Model;
        row.parameterSet = inventory.parameterSet;
        row.threeNf = ordering->threeNf;
        row.pairH0 = pairForceRecord(inventory, InventoryPlacement::H0);
        row.pairW1 = pairForceRecord(inventory, InventoryPlacement::W1);
      }
      row.eH0Mev = lv.e0;
      row.eW1Mev = lv.e0 + lv.e1;
      row.eW2Mev = lv.cumulative;
      row.deltaW1Mev = lv.e1;
      row.deltaW2Mev = lv.e2;
      row.dWaveProbability = lv.dWaveProbability;
      row.tensorMode = system.tensorMode;
      row.pieces =
          tableSet
              ? tablePiecesName(tableSet->pieces)
              : (w1TableSource ? tablePiecesName(w1TableSource->pieces) : "");
      row.h0TableSha256 =
          tableSet && tableSet->table[0] ? tableSet->table[0]->sha256 : "";
      if (tableSet) {
        row.w1TableSha256 =
            tableSet->table[1] ? tableSet->table[1]->sha256 : "";
        row.w2TableSha256 =
            tableSet->table[2] ? tableSet->table[2]->sha256 : "";
      } else if (w1TableSource && w1TableSource->table) {
        row.w1TableSha256 = w1TableSource->table->sha256.empty()
                                ? tableContentDigest(*w1TableSource->table)
                                : w1TableSource->table->sha256;
      }
      row.consumedBlocks = (tableSet || w1TableSource) ? tableConsumed : "none";
      row.ignoredBlocks = (tableSet || w1TableSource) ? tableIgnored : "none";
      row.referenceBlocks = lv.referenceBlocks;
      ptRows.push_back(std::move(row));
      ptLevels.push_back(lv);
    }
  }
  if (opt.ptReportPath) {
    std::ofstream rep(*opt.ptReportPath);
    if (!rep)
      throw std::runtime_error("cannot write " + *opt.ptReportPath);
    writePerturbativeReport(rep, command, ptSectorText, *opt.basisPath,
                            fx.basisHash, *opt.inventoryPath, inventory,
                            *ordering, tableSet, w1TableSource, tableConsumed,
                            tableIgnored, ptRows, ptLevels);
  }
  timings.solveMs =
      std::chrono::duration<double, std::milli>(clock::now() - ptStart).count();

  PerturbativeSolveResult out;
  out.timings = timings;
  out.estimate = estimate;
  out.limit = limit;
  out.displayForce = displayForce;
  out.solveForce = solveForce;
  out.perturbativeBasis2 = perturbativeBasis2;
  out.perturbativeStageB = perturbativeStageB;
  out.ordering = ordering;
  out.inventoryManifest = inventoryManifest;
  out.inventoryTablesHash = inventoryTablesHash;
  out.responseSvmStatus = responseSvmStatus;
  out.responseSvmKets = responseSvmKets;
  out.responseSvmCandidates = responseSvmCandidates;
  out.responseShapeStatus = responseShapeStatus;
  out.responseShapeSelected = responseShapeSelected;
  out.responseShapeCandidates = responseShapeCandidates;
  out.rows = std::move(ptRows);
  out.levels = std::move(ptLevels);
  out.tableSet = tableSet;
  out.w1TableSource = w1TableSource;
  out.tableConsumed = tableConsumed;
  out.tableIgnored = tableIgnored;
  out.forceSetMode = forceSetMode;
  out.forceSetParameterSet = forceSetParameterSet;
  out.pairH0Record = pairH0Record;
  out.pairW1Record = pairW1Record;
  return out;
}

} // namespace gausscode
