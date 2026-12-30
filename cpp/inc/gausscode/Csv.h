#ifndef GAUSSCODE_CSV_H
#define GAUSSCODE_CSV_H

#include <optional>
#include <ostream>
#include <string>
#include <vector>

#include "Interaction.h"
#include "Solver.h"

namespace gausscode {

// Shortest round-trip formatting of a double (std::to_chars), with a
// trailing ".0" for integral values to mirror Python repr.
std::string formatDouble(double value);

// Header line of the Level CSV (same column order as the Python CLI).
std::string csvHeader();

// One CSV row per Level with the force parameters (cli.write_levels:
// same column order as the Python CLI, CRLF line endings, empty fields
// for the unset optional values).
void writeLevels(std::ostream &stream, const std::vector<LevelRow> &levels,
                 const Interaction &force);

// P6c-3 perturbative run row: explicit-sector perturbation driver result
// plus the ordering summary fields. Energies are separate E0, E1, E2
// direct, E2 iterated, E2 and cumulative (all MeV); radii are the
// reference values and first-order corrections (fm; optional fields empty
// when the sector carries no physical proton radius).
struct PerturbativeRow {
  std::string system;
  std::string channel;
  double h0Mev{0.0};
  int index{0};         // H0 level index within the requested levels
  int referenceLevel{0}; // selected 0-based perturbation/NTE reference root
  int shapes{0};
  int referenceRank{0};
  int totalRank{0};
  int responseDimension{0};
  double e0Mev{0.0};
  double e1Mev{0.0};
  double e2DirectMev{0.0};
  double e2IterMev{0.0};
  double e2Mev{0.0};
  double cumulativeMev{0.0};
  double matterRadiusFm{0.0};
  double deltaMatterRadiusFm{0.0};
  std::optional<double> pointProtonRadiusFm;
  std::optional<double> deltaPointProtonRadiusFm;
  std::optional<double> chargeRadiusFm;
  std::optional<double> deltaChargeRadiusFm;
  bool hasW2{false};
  int w2DeferredTerms{0};
  std::string prescription;
  std::string fourNf;
  std::string iteration;
  // Force-set refactor (O44): new force-set provenance columns appended to
  // the CSV (empty for legacy rows). For new rows prescription is empty and
  // fourNf carries the many-body placement list.
  std::string forceSet;
  std::string h0Model;
  std::string parameterSet;
  std::string threeNf;
  std::string pairH0;
  std::string pairW1;
  std::string responseSvm{
      "off"}; // off | converged | stagnated | budget-exhausted
  int responseSvmKets{0};
  // P6d-2 (R58) placement-resolved and table-driven outputs. eH0Mev,
  // eW1Mev and eW2Mev are the cumulative energies through H0, H0+W1 and
  // H0+W1+W2 (E0, E0+E1, E0+E1+E2); deltaW1Mev = E1 and deltaW2Mev = E2.
  // The table provenance strings are empty for non-table prescriptions.
  double eH0Mev{0.0};
  double eW1Mev{0.0};
  double eW2Mev{0.0};
  double deltaW1Mev{0.0};
  double deltaW2Mev{0.0};
  double dWaveProbability{0.0};
  std::string tensorMode{"none"};
  std::string pieces;
  std::string h0TableSha256, w1TableSha256, w2TableSha256;
  std::string consumedBlocks{"none"};
  std::string ignoredBlocks{"none"};
  int referenceBlocks{1};
  // R252: new analytic engine is energy-only in the first slice; legacy
  // rows keep radiiComputed=true and radius fields stay numeric. When false
  // renderers print explicit n/a (O64).
  bool radiiComputed{true};
  // R252: engine source split diagnostics (not serialized in legacy CSV).
  std::vector<std::string> sourceNames;
  std::vector<double> sourceSplit;
};

// Header of the perturbative CSV (P6c-3 + P8b-2 + R58 + O44): 47 columns,
// CRLF line endings; columns 26-27 report response-SVM status and selected
// kets, 28-41 the placement-resolved energies and table-driven provenance,
// 42-47 the new force-set provenance columns. String fields with commas
// (block lists) are double-quoted. The optional trailing reference_level
// column is emitted by the two-runner writer (48 columns) and keeps the
// legacy 47-column header/layout unchanged by default.
std::string perturbativeCsvHeader(bool includeReferenceLevel = false);
void writePerturbativeLevels(std::ostream &stream,
                             const std::vector<PerturbativeRow> &rows,
                             bool includeReferenceLevel = false);

} // namespace gausscode

#endif
