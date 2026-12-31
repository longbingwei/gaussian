#ifndef GAUSSCODE_TABLEPOTENTIAL_H
#define GAUSSCODE_TABLEPOTENTIAL_H

#include <memory>
#include <string>
#include <vector>

#include "gausscode/Momentum.h"

namespace gausscode {

// P6d-1: designated H0/W1/W2 two-body potential tables
// (`prescription = table-driven` in the operator inventory). Each table is
// a gausscode-nn-table v1 file read by readNNTable; placement is carried by
// the inventory term, not by the table file. All designated tables must
// share one grid, channel list, regulator and physical constants. Tables
// come from any producer that writes the schema (fdv2 ExportNN or external
// code).
enum class TablePieces {
  Incremental, // each designated table is the perturbation piece at its slot
  Cumulative,  // each designated table is the potential through its slot
};
std::string tablePiecesName(TablePieces pieces);

// Block coverage of one table for the explicit-sector consumers (A=3,4
// spin-local L=0/L=1/L=2 sectors): the named 1S0, 3S1, SD, DS and D3D1
// blocks are consumed; Stage C additionally consumes the 3P0 named block, all
// generic `pw:` blocks with orbital l <= 6, and spin-independent
// `scalar:<l>` blocks with l <= 6 (mapped to the allowed physical pair
// channels). Other unconsumed blocks are ignored and reported with their
// max |entry| so truncation is visible in the outputs.
// `orbitalL = 1` describes the separate L=1 reference H0 consumer, which
// currently consumes only the named S-wave blocks 1S0 and 3S1; P-wave
// and other pair-orbital-excited table blocks are reported as ignored
// (no total-J/component-aware L=1 H0 consumer yet).
struct TableBlockInfo {
  std::string name;
  double maxAbs{0.0};
  bool consumed{false};
};
struct TableCoverage {
  std::vector<TableBlockInfo> blocks; // present blocks in storage order
  std::vector<std::string> consumed;
  std::vector<std::string> ignored;
  // Comma-separated names ("none" when empty).
  std::string consumedText() const;
  std::string ignoredText() const;
};
TableCoverage tableCoverage(const NNTable &table, int orbitalL = 0);

// O44 Set-1 standalone W1 table source: one incremental W1 momentum table
// with no H0 table (the legacy TablePotentialSet remains the H0/W1/W2
// table-driven path). Coverage defaults to the full-table block report;
// the per-system capability matrix is validated when translating the
// inventory and the CLI narrows coverage to the selected system/channel
// mode for records/reports.
struct TableW1Source {
  std::string label;
  std::shared_ptr<const NNTable> table;
  TablePieces pieces{TablePieces::Incremental};
  TableCoverage coverage;
};

// Deterministic SHA-256 of a table's grid and blocks (no header fields):
// used for content-keyed caches, checkpoint option hashes and the inventory
// manifest fallback when NNTable::sha256 is empty.
std::string tableContentDigest(const NNTable &table);

// Component-wise difference a - b on a shared grid for cumulative sets:
// named blocks (1S0, 3S1, SD, DS, D3D1, 3P0), scalar:<l> and `pw:` blocks
// must match one-to-one (a block present in only one table throws). The
// result keeps a's header fields, marks the producer as a difference, and
// clears the text hashes (rewritten on writeNNTable).
NNTable tableDifference(const NNTable &a, const NNTable &b);

// One designated table set. slot 0 = H0 (required), slot 1 = W1, slot 2 =
// W2. w1/w2 are the perturbation pieces handed to the driver: they alias
// table[1]/table[2] for Incremental sets and hold table[1]-table[0] /
// table[2]-table[1] for Cumulative sets (nullptr when the slot is absent).
struct TablePotentialSet {
  TablePieces pieces{TablePieces::Incremental};
  std::shared_ptr<const NNTable> table[3];
  std::string label[3]; // inventory term label of each table
  std::shared_ptr<const NNTable> w1, w2;
};

// Build a designated set from H0/W1/W2 tables and validate it with
// validateTablePotentialSet: shared metadata across the designated tables,
// H0 S-wave content, named/scalar/pw block sizes and block presence at
// earlier slots, the cumulative W1 requirement, and w1/w2 presence/content
// matching the piece convention. Throws std::invalid_argument naming the
// offending table/field.
TablePotentialSet makeTablePotentialSet(TablePieces pieces,
                                        std::shared_ptr<const NNTable> h0,
                                        std::shared_ptr<const NNTable> w1,
                                        std::shared_ptr<const NNTable> w2);

// Validate an already-assembled designated table set without rebuilding it:
// H0 present, identical grid/channels/preset/regulator/gaussian_power/nz/
// lambda_reg/physconst across the set, non-empty H0 S-wave content,
// named/scalar/pw block sizes, every block present at a later slot also
// present at every earlier present slot, cumulative W1 requirement, and
// w1/w2 presence/content matching the incremental pieces (incremental
// aliases, cumulative differences). Throws std::invalid_argument naming the
// offending table/field.
void validateTablePotentialSet(const TablePotentialSet &set);

} // namespace gausscode

#endif
