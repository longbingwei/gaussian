#ifndef GAUSSCODE_GAUSSCODEINTERNAL_H
#define GAUSSCODE_GAUSSCODEINTERNAL_H

// Internal interface shared by the cgv1 facade, direct handler and legacy
// handler (R232 audit decomposition). Not a public application API.

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "gausscode/Cli.h"
#include "gausscode/Csv.h"
#include "gausscode/Fixture.h"
#include "gausscode/Interaction.h"
#include "gausscode/Memory.h"
#include "gausscode/Momentum.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/Perturbation.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Sector.h"
#include "gausscode/Solver.h"
#include "gausscode/TablePotential.h"

namespace gausscode {

struct TableForce;

// Parsed CLI/job options. Optional fields track whether the user supplied a
// value; fixture values fill the rest later in the run. maxMemoryGb is -1
// for the default policy (75% of physical RAM), 0 for no cap, positive in
// GiB. jobSource is the job filename, "<stdin>" or "-" in flag mode.
struct Options {
  std::optional<std::string> basisPath, csvPath, channelArg, recordPath;
  OutputFormat format = OutputFormat::Csv;
  std::optional<std::string> nnTablePath, inventoryPath, ptReportPath;
  bool requireCoverage = false;
  std::optional<Sector> sectorArg;
  std::optional<int> twoMT;
  PerturbationStop stopAt{PerturbationStop::W2};
  std::vector<double> omega;
  bool hasOmega = false, hasLevels = false, hasOverlapTolerance = false;
  bool profile = false;
  bool responseSvm = false;
  std::string responseCandidatesPath;
  int levels = 0;
  double overlapTolerance = 0.0;
  EigenOptions eigen;
  PerturbationOptions ptOptions;
  bool iterateTensor = false;
  std::optional<ForceSetId> forceSet;
  bool noW1ThreeNf = false, noW1FourNf = false;
  std::optional<std::string> nnTableW1Path;
  std::vector<ForceTerm> cliTerms, cliTermsW1;
  std::optional<SeparablePairForce> separablePair;
  double maxMemoryGb = -1.0;
  PhysConst physConst;
  std::string jobSource = "-";
};

struct SolveInput {
  const Options &opt;
  const std::string &command;
  const Fixture &fx;
  const std::vector<double> &traps;
  int lev;
  double cut;
  const std::shared_ptr<const TableForce> &tableForce;
  const Interaction &solveForce;
  const Basis *solveBasis;
  const std::optional<Sector> &sector;
  bool clusterSectorMode;
};

struct DirectSolveResult {
  SolveResult result;
  SolveTimings timings;
  EigensolveInfo info;
  MemoryEstimate estimate;
  std::size_t limit{0};
  Interaction displayForce;
};

struct PerturbativeSolveResult {
  SolveTimings timings;
  MemoryEstimate estimate;
  std::size_t limit{0};
  Interaction displayForce;
  Interaction solveForce;
  Basis perturbativeBasis2;
  bool perturbativeStageB{false};
  std::optional<OrderingSummary> ordering;
  std::optional<std::string> inventoryManifest;
  std::optional<std::string> inventoryTablesHash;
  std::vector<std::string> responseSvmStatus;
  std::vector<std::string> responseSvmKets;
  std::vector<std::string> responseSvmCandidates;
  std::vector<std::string> responseShapeStatus;
  std::vector<std::string> responseShapeSelected;
  std::vector<std::string> responseShapeCandidates;
  std::vector<PerturbativeRow> rows;
  std::vector<PerturbativeLevel> levels;
  std::shared_ptr<const TablePotentialSet> tableSet;
  std::shared_ptr<const TableW1Source> w1TableSource;
  std::string tableConsumed{"none"};
  std::string tableIgnored{"none"};
  bool forceSetMode{false};
  std::string forceSetParameterSet;
  std::string pairH0Record{"none"};
  std::string pairW1Record{"none"};
};

DirectSolveResult runDirectSolve(const SolveInput &in);
PerturbativeSolveResult runPerturbativeSolve(const SolveInput &in);

} // namespace gausscode

#endif
