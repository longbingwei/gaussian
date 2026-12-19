// P6d-1: designated LO/NLO/N2LO potential tables for the table-driven
// perturbative driver: consistency validation, cumulative differences and
// partial-wave coverage reporting. Units follow NNTable (p fm^-1, V MeV
// fm^3 in the Y-projected convention [eq:nn2b-adapter]).
#include "gausscode/TablePotential.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "gausscode/Hash.h"

namespace gausscode {

namespace {

bool nearValue(double a, double b) {
  return std::fabs(a - b) <=
         1e-12 * std::max({1.0, std::fabs(a), std::fabs(b)});
}

std::vector<std::string> channelTokens(const std::string &channels) {
  std::istringstream in(channels);
  std::vector<std::string> out;
  std::string token;
  while (in >> token)
    out.push_back(token);
  return out;
}

std::string joinNames(const std::vector<std::string> &names) {
  if (names.empty())
    return "none";
  std::string out = names.front();
  for (size_t i = 1; i < names.size(); ++i)
    out += "," + names[i];
  return out;
}

double maxAbsBlock(const std::vector<double> &block) {
  double m = 0.0;
  for (double v : block)
    m = std::max(m, std::fabs(v));
  return m;
}

std::string pwName(const PWBlock &b) {
  return "pw:" + std::to_string(b.lp) + "," + std::to_string(b.l) + "," +
         std::to_string(b.s) + "," + std::to_string(b.j) + "," +
         std::to_string(b.t);
}

std::string pwKey(const PWBlock &b) {
  return std::to_string(b.lp) + "," + std::to_string(b.l) + "," +
         std::to_string(b.s) + "," + std::to_string(b.j) + "," +
         std::to_string(b.t);
}

} // namespace

std::string tablePiecesName(TablePieces pieces) {
  switch (pieces) {
  case TablePieces::Incremental:
    return "incremental";
  case TablePieces::Cumulative:
    return "cumulative";
  }
  throw std::logic_error("unknown table pieces convention");
}

TableCoverage tableCoverage(const NNTable &table, int orbitalL) {
  if (orbitalL != 0 && orbitalL != 1)
    throw std::invalid_argument("tableCoverage: orbitalL must be 0 or 1");
  const bool full = orbitalL == 0;
  TableCoverage out;
  auto add = [&](const std::string &name, const std::vector<double> &block,
                 bool consumed) {
    if (block.empty())
      return;
    out.blocks.push_back({name, maxAbsBlock(block), consumed});
    if (consumed)
      out.consumed.push_back(name);
    else
      out.ignored.push_back(name);
  };
  add("1S0", table.s1s0, true);
  add("3S1", table.s3s1, true);
  add("SD", table.sd, full);
  add("DS", table.ds, full);
  add("D3D1", table.d3d1, full);
  add("3P0", table.p30, full);
  for (size_t l = 0; l < table.scalar.size(); ++l)
    add("scalar:" + std::to_string(l), table.scalar[l], full && l <= 6);
  for (const PWBlock &b : table.pw) {
    const bool pwOk = b.lp >= 0 && b.l >= 0 && b.lp <= 6 && b.l <= 6 &&
                      b.s >= 0 && b.s <= 1 && b.j >= 0 && b.t >= 0 &&
                      b.t <= 1 && b.j >= std::abs(b.lp - b.s) &&
                      b.j <= b.lp + b.s && b.j >= std::abs(b.l - b.s) &&
                      b.j <= b.l + b.s && ((b.lp + b.s + b.t) % 2) == 1 &&
                      ((b.l + b.s + b.t) % 2) == 1;
    add(pwName(b), b.values, full && pwOk);
  }
  return out;
}

std::string tableContentDigest(const NNTable &table) {
  std::ostringstream os;
  os.precision(17);
  auto append = [&](const char *name, const std::vector<double> &v) {
    os << name << '=';
    for (double x : v)
      os << x << ',';
    os << ';';
  };
  append("p", table.p);
  append("w", table.w);
  append("s1s0", table.s1s0);
  append("s3s1", table.s3s1);
  append("sd", table.sd);
  append("ds", table.ds);
  append("d3d1", table.d3d1);
  append("p30", table.p30);
  for (size_t l = 0; l < table.scalar.size(); ++l)
    append(("scalar" + std::to_string(l)).c_str(), table.scalar[l]);
  for (const PWBlock &b : table.pw) {
    os << "pw=" << b.lp << ',' << b.l << ',' << b.s << ',' << b.j << ',' << b.t
       << ':';
    for (double x : b.values)
      os << x << ',';
    os << ';';
  }
  return sha256Hex(os.str());
}

std::string TableCoverage::consumedText() const { return joinNames(consumed); }

std::string TableCoverage::ignoredText() const { return joinNames(ignored); }

NNTable tableDifference(const NNTable &a, const NNTable &b) {
  if (a.p.size() != b.p.size() || a.w.size() != b.w.size() || a.p != b.p ||
      a.w != b.w)
    throw std::invalid_argument(
        "tableDifference: tables are on different grids");
  if (channelTokens(a.channels) != channelTokens(b.channels))
    throw std::invalid_argument("tableDifference: channel lists differ");
  auto diff = [](const std::string &name, const std::vector<double> &x,
                 const std::vector<double> &y) {
    if (x.empty() != y.empty())
      throw std::invalid_argument("tableDifference: block " + name +
                                  " is present in only one table");
    if (x.size() != y.size())
      throw std::invalid_argument("tableDifference: block " + name +
                                  " sizes differ");
    std::vector<double> out(x.size());
    for (size_t k = 0; k < x.size(); ++k)
      out[k] = x[k] - y[k];
    return out;
  };
  NNTable out = a;
  out.s1s0 = diff("1S0", a.s1s0, b.s1s0);
  out.s3s1 = diff("3S1", a.s3s1, b.s3s1);
  out.sd = diff("SD", a.sd, b.sd);
  out.ds = diff("DS", a.ds, b.ds);
  out.d3d1 = diff("D3D1", a.d3d1, b.d3d1);
  out.p30 = diff("3P0", a.p30, b.p30);
  if (a.scalar.size() != b.scalar.size())
    throw std::invalid_argument(
        "tableDifference: scalar blocks are present in only one table");
  out.scalar.clear();
  for (size_t l = 0; l < a.scalar.size(); ++l)
    out.scalar.push_back(
        diff("scalar:" + std::to_string(l), a.scalar[l], b.scalar[l]));
  std::map<std::string, const PWBlock *> bPw;
  for (const PWBlock &q : b.pw)
    bPw[pwKey(q)] = &q;
  if (a.pw.size() != b.pw.size())
    throw std::invalid_argument(
        "tableDifference: pw blocks are present in only one table");
  out.pw.clear();
  for (const PWBlock &q : a.pw) {
    const auto it = bPw.find(pwKey(q));
    if (it == bPw.end() || it->second->values.size() != q.values.size())
      throw std::invalid_argument("tableDifference: pw block " + pwName(q) +
                                  " is present in only one table");
    PWBlock r = q;
    r.values = diff(pwName(q), q.values, it->second->values);
    out.pw.push_back(std::move(r));
  }
  const std::string aProd = a.producer.empty() ? "table" : a.producer;
  const std::string bProd = b.producer.empty() ? "table" : b.producer;
  out.producer = "difference(" + bProd + "->" + aProd + ")";
  out.job =
      "difference " + std::to_string(b.order) + "-" + std::to_string(a.order);
  out.sha256.clear();
  out.manifestSha256.clear();
  return out;
}

namespace {

void validateBlockSizes(const NNTable &table, const std::string &name) {
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument("table potential set: " + name +
                                " table has an inconsistent grid");
  const size_t expected = (size_t)np * np;
  auto check = [&](const std::vector<double> &block, const std::string &what) {
    if (!block.empty() && block.size() != expected)
      throw std::invalid_argument("table potential set: " + name +
                                  " table block " + what + " size mismatch");
  };
  check(table.s1s0, "1S0");
  check(table.s3s1, "3S1");
  check(table.sd, "SD");
  check(table.ds, "DS");
  check(table.d3d1, "D3D1");
  check(table.p30, "3P0");
  for (size_t l = 0; l < table.scalar.size(); ++l)
    check(table.scalar[l], "scalar:" + std::to_string(l));
  for (const PWBlock &b : table.pw)
    check(b.values, pwName(b));
}

std::vector<std::string> presentBlockNames(const NNTable &table) {
  std::vector<std::string> out;
  for (const TableBlockInfo &b : tableCoverage(table).blocks)
    out.push_back(b.name);
  return out;
}

bool containsBlock(const std::vector<std::string> &names,
                   const std::string &name) {
  return std::find(names.begin(), names.end(), name) != names.end();
}

} // namespace

void validateTablePotentialSet(const TablePotentialSet &set) {
  if (!set.table[0])
    throw std::invalid_argument(
        "table potential set: the LO (order 0) table is required");
  auto checkOrder = [](const std::shared_ptr<const NNTable> &table,
                       const char *name, int order) {
    if (table && table->order != order)
      throw std::invalid_argument(
          std::string("table potential set: ") + name + " table order header " +
          std::to_string(table->order) + " does not match order " +
          std::to_string(order));
  };
  checkOrder(set.table[0], "LO", 0);
  checkOrder(set.table[1], "NLO", 1);
  checkOrder(set.table[2], "N2LO", 2);
  const NNTable &ref = *set.table[0];
  validateBlockSizes(ref, "LO");
  if (ref.s1s0.empty() && ref.s3s1.empty())
    throw std::invalid_argument(
        "table potential set: the LO table has no 1S0 or 3S1 block");
  for (int k = 1; k < 3; ++k) {
    if (!set.table[k])
      continue;
    const NNTable &t = *set.table[k];
    const std::string name = k == 1 ? "NLO" : "N2LO";
    validateBlockSizes(t, name);
    if (t.p != ref.p || t.w != ref.w)
      throw std::invalid_argument("table potential set: " + name +
                                  " table grid differs from the LO table");
    if (channelTokens(t.channels) != channelTokens(ref.channels))
      throw std::invalid_argument("table potential set: " + name +
                                  " table channels differ from the LO table");
    if (t.preset != ref.preset)
      throw std::invalid_argument("table potential set: " + name +
                                  " table preset differs from the LO table");
    if (t.regulator != ref.regulator)
      throw std::invalid_argument("table potential set: " + name +
                                  " table regulator differs from the LO table");
    if (t.gaussianPower != ref.gaussianPower)
      throw std::invalid_argument(
          "table potential set: " + name +
          " table gaussian_power differs from the LO table");
    if (t.nz != ref.nz)
      throw std::invalid_argument("table potential set: " + name +
                                  " table nz differs from the LO table");
    if (!nearValue(t.lambdaRegMev, ref.lambdaRegMev))
      throw std::invalid_argument(
          "table potential set: " + name +
          " table lambda_reg differs from the LO table");
    if (!nearValue(t.hbarC, ref.hbarC) || !nearValue(t.massN, ref.massN))
      throw std::invalid_argument("table potential set: " + name +
                                  " table physconst differs from the LO table");
    const std::vector<std::string> high = presentBlockNames(t);
    for (int lower = 0; lower < k; ++lower) {
      if (!set.table[lower])
        continue;
      const std::vector<std::string> low = presentBlockNames(*set.table[lower]);
      for (const std::string &block : high)
        if (!containsBlock(low, block))
          throw std::invalid_argument(
              "table potential set: " + name + " table block " + block +
              " is not present in the lower-order table " +
              std::to_string(lower) + " (order " + std::to_string(lower) + ")");
    }
  }
  if (set.pieces == TablePieces::Cumulative && set.table[2] && !set.table[1])
    throw std::invalid_argument(
        "table potential set: cumulative pieces need the NLO table when "
        "the N2LO table is given");

  auto checkPiece = [&](int order, const std::shared_ptr<const NNTable> &piece,
                        const char *name) {
    const std::shared_ptr<const NNTable> &table = set.table[order];
    if (!table) {
      if (piece)
        throw std::invalid_argument(
            std::string("table potential set: ") + name +
            " piece is present without the corresponding table");
      return;
    }
    if (!piece)
      throw std::invalid_argument(std::string("table potential set: ") + name +
                                  " piece is missing");
    validateBlockSizes(*piece, name);
    if (piece->order != order)
      throw std::invalid_argument(std::string("table potential set: ") + name +
                                  " piece order header does not match order " +
                                  std::to_string(order));
    if (piece->p != table->p || piece->w != table->w)
      throw std::invalid_argument(std::string("table potential set: ") + name +
                                  " piece grid differs from the designated "
                                  "table");
    if (channelTokens(piece->channels) != channelTokens(table->channels))
      throw std::invalid_argument(std::string("table potential set: ") + name +
                                  " piece channels differ from the designated "
                                  "table");
    if (piece->preset != table->preset)
      throw std::invalid_argument(std::string("table potential set: ") + name +
                                  " piece preset differs from the designated "
                                  "table");
    if (piece->regulator != table->regulator)
      throw std::invalid_argument(std::string("table potential set: ") + name +
                                  " piece regulator differs from the "
                                  "designated table");
    if (piece->gaussianPower != table->gaussianPower)
      throw std::invalid_argument(std::string("table potential set: ") + name +
                                  " piece gaussian_power differs from the "
                                  "designated table");
    if (piece->nz != table->nz)
      throw std::invalid_argument(std::string("table potential set: ") + name +
                                  " piece nz differs from the designated "
                                  "table");
    if (!nearValue(piece->lambdaRegMev, table->lambdaRegMev))
      throw std::invalid_argument(std::string("table potential set: ") + name +
                                  " piece lambda_reg differs from the "
                                  "designated table");
    if (!nearValue(piece->hbarC, table->hbarC) ||
        !nearValue(piece->massN, table->massN))
      throw std::invalid_argument(std::string("table potential set: ") + name +
                                  " piece physconst differs from the "
                                  "designated table");
    std::shared_ptr<const NNTable> expected;
    if (set.pieces == TablePieces::Cumulative)
      expected = std::make_shared<NNTable>(
          tableDifference(*table, *set.table[order - 1]));
    else
      expected = table;
    if (tableContentDigest(*piece) != tableContentDigest(*expected))
      throw std::invalid_argument(std::string("table potential set: ") + name +
                                  " piece content does not match the "
                                  "designated table piece");
  };
  checkPiece(1, set.w1, "W1");
  checkPiece(2, set.w2, "W2");
}

TablePotentialSet makeTablePotentialSet(TablePieces pieces,
                                        std::shared_ptr<const NNTable> lo,
                                        std::shared_ptr<const NNTable> nlo,
                                        std::shared_ptr<const NNTable> n2lo) {
  TablePotentialSet out;
  out.pieces = pieces;
  out.table[0] = std::move(lo);
  out.table[1] = std::move(nlo);
  out.table[2] = std::move(n2lo);
  if (!out.table[0])
    validateTablePotentialSet(out); // reports the missing LO table
  if (pieces == TablePieces::Cumulative) {
    if (out.table[1])
      out.w1 = std::make_shared<NNTable>(
          tableDifference(*out.table[1], *out.table[0]));
    if (out.table[2] && out.table[1])
      out.w2 = std::make_shared<NNTable>(
          tableDifference(*out.table[2], *out.table[1]));
  } else {
    out.w1 = out.table[1];
    out.w2 = out.table[2];
  }
  validateTablePotentialSet(out);
  return out;
}

} // namespace gausscode
