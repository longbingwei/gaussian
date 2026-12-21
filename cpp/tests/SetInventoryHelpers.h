#ifndef GAUSSCODE_TEST_SET_INVENTORY_HELPERS_H
#define GAUSSCODE_TEST_SET_INVENTORY_HELPERS_H

#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <unistd.h>

#include "TestHarness.h"
#include "gausscode/Csv.h"
#include "gausscode/Momentum.h"
#include "gausscode/OperatorInventory.h"

namespace set_test {

using namespace gausscode;
namespace fs = std::filesystem;

inline InventoryTerm baseTerm(const std::string &label, InventoryKind kind,
                              const std::string &channel, double strength) {
  InventoryTerm term;
  term.label = label;
  term.kind = kind;
  term.channel = channel;
  term.strength = strength;
  term.regulator = "none";
  term.source = "none";
  return term;
}

inline InventoryTerm pairTerm(const std::string &label,
                              InventoryPlacement placement, double singlet,
                              double triplet, double rangeFm) {
  InventoryTerm term = baseTerm(label, InventoryKind::SeparablePair, "", 1.0);
  term.placement = placement;
  term.singletStrengthMev = singlet;
  term.tripletStrengthMev = triplet;
  term.rangeFm = rangeFm;
  term.regulator = "separable";
  term.source = "test";
  return term;
}

inline InventoryTerm contactTerm(const std::string &label,
                                 const std::string &channel, double strength,
                                 std::shared_ptr<const NNTable> table) {
  InventoryTerm term =
      baseTerm(label, InventoryKind::DerivativeContact, channel, strength);
  term.placement = InventoryPlacement::W1;
  term.regulator = "gaussian2:Lambda=600MeV";
  term.source = "analytic-contacts";
  term.table = std::move(table);
  return term;
}

inline InventoryTerm manyBodyTerm(const std::string &label, InventoryKind kind,
                                  InventoryPlacement placement, double kappa,
                                  double strength) {
  InventoryTerm term = baseTerm(label, kind, "", strength);
  term.placement = placement;
  term.kappaFm2 = kappa;
  term.source = "model";
  return term;
}

inline std::shared_ptr<const NNTable> tinyTable() {
  const RadialGrid grid = glTailGrid(8, 4, 600.0 / 197.3269804);
  return std::make_shared<NNTable>(separableTable(grid, -10.0, 1.8));
}

inline void writeFile(const fs::path &path, const std::string &text) {
  std::ofstream out(path);
  out << text;
}

inline void expectInvalid(const std::function<void()> &fn,
                          const char *fragment) {
  bool caught = false;
  std::string message;
  try {
    fn();
  } catch (const std::exception &e) {
    caught = true;
    message = e.what();
  }
  CHECK(caught);
  if (caught && message.find(fragment) == std::string::npos) {
    std::printf("  message mismatch: '%s' (wanted '%s')\n", message.c_str(),
                fragment);
    CHECK(false);
  }
}

inline void expectInvalidArg(const std::function<void()> &fn,
                             const char *fragment) {
  bool caught = false;
  std::string message;
  try {
    fn();
  } catch (const std::invalid_argument &e) {
    caught = true;
    message = e.what();
  }
  CHECK(caught);
  if (caught && message.find(fragment) == std::string::npos) {
    std::printf("  message mismatch: '%s' (wanted '%s')\n", message.c_str(),
                fragment);
    CHECK(false);
  }
}

inline fs::path tempDir(const std::string &tag) {
  const fs::path dir =
      fs::temp_directory_path() /
      ("gausscode_" + tag + "_" + std::to_string((long long)getpid()));
  fs::remove_all(dir);
  fs::create_directories(dir);
  return dir;
}

inline void
checkForceSetColumns(const PerturbativeRow &row, const std::string &forceSet,
                     const std::string &h0Model,
                     const std::string &parameterSet,
                     const std::string &threeNf, const std::string &fourNf,
                     const std::string &pairH0, const std::string &pairW1) {
  CHECK(row.prescription.empty());
  CHECK(row.forceSet == forceSet);
  CHECK(row.h0Model == h0Model);
  CHECK(row.parameterSet == parameterSet);
  CHECK(row.threeNf == threeNf);
  CHECK(row.fourNf == fourNf);
  CHECK(row.pairH0 == pairH0);
  CHECK(row.pairW1 == pairW1);
}

inline std::vector<std::string> parseCsvLine(const std::string &line) {
  std::vector<std::string> fields;
  std::string field;
  bool quoted = false;
  for (size_t i = 0; i < line.size(); ++i) {
    const char c = line[i];
    if (quoted) {
      if (c == '"') {
        if (i + 1 < line.size() && line[i + 1] == '"') {
          field += '"';
          ++i;
        } else {
          quoted = false;
        }
      } else {
        field += c;
      }
    } else if (c == '"') {
      quoted = true;
    } else if (c == ',') {
      fields.push_back(field);
      field.clear();
    } else {
      field += c;
    }
  }
  fields.push_back(field);
  return fields;
}

inline void
checkForceSetCsvColumns(const PerturbativeRow &row, const std::string &forceSet,
                        const std::string &h0Model,
                        const std::string &parameterSet,
                        const std::string &threeNf, const std::string &fourNf,
                        const std::string &pairH0, const std::string &pairW1) {
  std::ostringstream out;
  writePerturbativeLevels(out, {row});
  std::string text = out.str();
  const size_t firstNl = text.find("\r\n");
  CHECK(firstNl != std::string::npos);
  const std::vector<std::string> header = parseCsvLine(text.substr(0, firstNl));
  CHECK(header.size() == 47);
  CHECK(header[41] == "force_set" && header[42] == "h0_model" &&
        header[43] == "parameter_set" && header[44] == "three_nf" &&
        header[45] == "pair_h0" && header[46] == "pair_w1");
  const std::string rest = text.substr(firstNl + 2);
  const size_t secondNl = rest.find("\r\n");
  CHECK(secondNl != std::string::npos);
  const std::vector<std::string> fields =
      parseCsvLine(rest.substr(0, secondNl));
  CHECK(fields.size() == 47);
  if (fields.size() != 47)
    return;
  CHECK(fields[22].empty());
  CHECK(fields[23] == fourNf);
  CHECK(fields[41] == forceSet);
  CHECK(fields[42] == h0Model);
  CHECK(fields[43] == parameterSet);
  CHECK(fields[44] == threeNf);
  CHECK(fields[45] == pairH0);
  CHECK(fields[46] == pairW1);
}

} // namespace set_test

#endif
