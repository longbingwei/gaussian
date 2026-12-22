#ifndef GAUSSCODE_TABLEOUTPUT_H
#define GAUSSCODE_TABLEOUTPUT_H

#include <ostream>
#include <vector>

#include "Csv.h"
#include "Interaction.h"
#include "Solver.h"

namespace gausscode {

// Human-readable fixed-width table renderers for solve and perturbative
// rows (O47). They consume the row structs directly (no CSV parsing and no
// physics recomputation), print six fixed decimals with aligned columns and
// show only the columns present in the rows ("-" for missing optional
// values). Full provenance stays in the CSV, run record and --pt-report
// outputs; the table adds a short force/provenance footer.
void writeLevelTable(std::ostream &stream, const std::vector<LevelRow> &levels,
                     const Interaction &force);
void writePerturbativeTable(std::ostream &stream,
                            const std::vector<PerturbativeRow> &rows);

} // namespace gausscode

#endif
