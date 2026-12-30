#ifndef GAUSSCODE_TABLEOUTPUT_H
#define GAUSSCODE_TABLEOUTPUT_H

#include <ostream>
#include <string>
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

// One resolved many-body term included in the compact cgv2 summary.
struct PerturbativeSummaryManyBody {
  std::string placement;
  int bodyRank{0};
  std::string label;
  double kappaFm2{0.0};
  double strengthMev{0.0};
  std::string source;
};

// Context for the compact cgv2 `--format table` summary (R236/R240). The
// stop level, H0 pair observables and many-body terms are run-level
// metadata not present in PerturbativeRow; empty values omit their lines.
struct PerturbativeSummaryContext {
  std::string stopLevel;
  std::string pairObservables;
  std::vector<PerturbativeSummaryManyBody> manyBody;
  // Two-runner runs print the H0 level index and selected reference level
  // per row; legacy summaries omit the line to keep their layout unchanged.
  bool includeReferenceLevel{false};
};

// Compact vertical summary for the cgv2 `--format table` mode: one
// channel block per row with physics labels and units, pair records
// formatted like the Python UI summary, and a short provenance footer.
// The full 47-column values remain available through CSV and --format wide.
void writePerturbativeSummary(std::ostream &stream,
                              const std::vector<PerturbativeRow> &rows,
                              const PerturbativeSummaryContext &context = {});

} // namespace gausscode

#endif
