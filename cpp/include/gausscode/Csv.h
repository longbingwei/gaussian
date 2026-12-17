#ifndef GAUSSCODE_CSV_H
#define GAUSSCODE_CSV_H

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

} // namespace gausscode

#endif
