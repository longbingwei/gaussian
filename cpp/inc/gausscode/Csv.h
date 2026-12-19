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
  int index{0};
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
  std::string responseSvm{
      "off"}; // off | converged | stagnated | budget-exhausted
  int responseSvmKets{0};
};

// Header of the perturbative CSV (P6c-3 + P8b-2): 27 columns, CRLF line
// endings; the last two report response-SVM status and selected kets.
std::string perturbativeCsvHeader();
void writePerturbativeLevels(std::ostream &stream,
                             const std::vector<PerturbativeRow> &rows);

} // namespace gausscode

#endif
