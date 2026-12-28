#ifndef GAUSSCODE_EXTENDED_TABLEFORCE_H
#define GAUSSCODE_EXTENDED_TABLEFORCE_H

// Extended-backend table-force handle for the single-table direct/SVM
// options. Designated H0/W1/W2 table sets remain TablePotentialSet, and
// Set-1 standalone W1 tables remain TableW1Source.

#include <memory>
#include <string>

namespace gausscode {

struct NNTable;

struct TableForce {
  std::shared_ptr<const NNTable> table;
  std::string source;        // path or inventory label, for provenance
  std::string contentDigest; // optional content fingerprint
};

TableForce makeTableForce(std::shared_ptr<const NNTable> table,
                          std::string source = {});
TableForce loadTableForce(const std::string &path);
const NNTable &resolvedTable(const TableForce &force);

} // namespace gausscode

#endif
