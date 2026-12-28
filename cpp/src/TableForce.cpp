// Extended table-force handle and loader.
#include "gausscode/extended/TableForce.h"

#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <utility>

#include "gausscode/Hash.h"
#include "gausscode/Momentum.h"
#include "gausscode/TablePotential.h"

namespace gausscode {

TableForce makeTableForce(std::shared_ptr<const NNTable> table,
                          std::string source) {
  TableForce force;
  force.table = std::move(table);
  force.source = std::move(source);
  if (force.table)
    force.contentDigest = tableContentDigest(*force.table);
  return force;
}

// Cache disk-backed tables by path and file digest. Every call hashes the
// current file bytes so a rewrite with the same size/mtime still invalidates
// the cached parse; repeated evaluations reuse the parsed table.
TableForce loadTableForce(const std::string &path) {
  std::string digest;
  try {
    digest = sha256File(path);
  } catch (const std::exception &) {
    return makeTableForce(std::make_shared<NNTable>(readNNTable(path)), path);
  }
  struct Entry {
    std::string digest;
    std::shared_ptr<const NNTable> table;
  };
  static std::mutex mutex;
  static std::map<std::string, Entry> cache;
  std::lock_guard<std::mutex> lock(mutex);
  const auto it = cache.find(path);
  if (it != cache.end() && it->second.digest == digest)
    return makeTableForce(it->second.table, path);
  auto table = std::make_shared<NNTable>(readNNTable(path));
  cache[path] = {digest, table};
  return makeTableForce(table, path);
}

const NNTable &resolvedTable(const TableForce &force) {
  if (!force.table)
    throw std::invalid_argument("resolvedTable: empty TableForce");
  return *force.table;
}

} // namespace gausscode
