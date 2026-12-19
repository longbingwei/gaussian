#ifndef GAUSSCODE_TABLEPOTENTIAL_H
#define GAUSSCODE_TABLEPOTENTIAL_H

#include <memory>
#include <string>
#include <vector>

#include "Momentum.h"

namespace gausscode {

// P6d-1: designated LO/NLO/N2LO two-body potential tables
// (`prescription = table-driven` in the operator inventory). Each table is
// a gausscode-nn-table v1 file read by readNNTable; its `order` header must
// equal its designation (0 = LO, 1 = NLO, 2 = N2LO) and all designated
// tables must share one grid, channel list, regulator and physical
// constants. Tables come from any producer that writes the schema (fdv2
// ExportNN or external code).
enum class TablePieces {
  Incremental, // order-n table is the order-n correction (fdv2 native)
  Cumulative,  // order-n table is the potential through order n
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
// currently consumes only the LO named S-wave blocks 1S0 and 3S1; P-wave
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

// Deterministic SHA-256 of a table's grid and blocks (no header fields):
// used for content-keyed caches, checkpoint option hashes and the inventory
// manifest fallback when NNTable::sha256 is empty.
std::string tableContentDigest(const NNTable &table);

// Component-wise difference a - b (higher order minus lower order) on a
// shared grid for cumulative sets: named blocks (1S0, 3S1, SD, DS, D3D1,
// 3P0), scalar:<l> and `pw:` blocks must match one-to-one (a block present
// in only one table throws). The result keeps a's header fields, marks the
// producer as a difference, and clears the text hashes (rewritten on
// writeNNTable).
NNTable tableDifference(const NNTable &a, const NNTable &b);

// One designated table set. table[0] = LO (required), table[1] = NLO,
// table[2] = N2LO (optional). w1/w2 are the incremental perturbation
// pieces handed to the driver: they alias table[1]/table[2] for
// Incremental sets and hold table[1]-table[0] / table[2]-table[1] for
// Cumulative sets (nullptr when the order is absent).
struct TablePotentialSet {
  TablePieces pieces{TablePieces::Incremental};
  std::shared_ptr<const NNTable> table[3];
  std::string label[3]; // inventory term label of each table
  std::shared_ptr<const NNTable> w1, w2;
};

// Build a designated set from LO/NLO/N2LO tables and validate it with
// validateTablePotentialSet: order headers, shared metadata across the
// designated tables, LO S-wave content, named/scalar/pw block sizes and
// block presence at lower orders, the cumulative NLO requirement, and
// w1/w2 presence/content matching the piece convention. Throws
// std::invalid_argument naming the offending table/field.
TablePotentialSet makeTablePotentialSet(TablePieces pieces,
                                        std::shared_ptr<const NNTable> lo,
                                        std::shared_ptr<const NNTable> nlo,
                                        std::shared_ptr<const NNTable> n2lo);

// Validate an already-assembled designated table set without rebuilding it:
// LO present (order 0), present NLO/N2LO order headers (1/2), identical
// grid/channels/preset/regulator/gaussian_power/nz/lambda_reg/physconst
// across the set, non-empty LO S-wave content, named/scalar/pw block sizes,
// every block present at a higher order also present at every lower present
// order, cumulative NLO requirement, and w1/w2 presence/content matching the
// incremental pieces (incremental aliases, cumulative differences). Throws
// std::invalid_argument naming the offending table/field.
void validateTablePotentialSet(const TablePotentialSet &set);

} // namespace gausscode

#endif
