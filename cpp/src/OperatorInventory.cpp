// P6c-2a operator inventory: ordering defaults and validation, the
// canonical ordering record, C0/projector conversions and the translation
// into the explicit-sector perturbation driver (plan sec. 7; O33).
#include "gausscode/OperatorInventory.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Csv.h"
#include "gausscode/ForceSetMaterialize.h"
#include "gausscode/Hash.h"

namespace gausscode {

namespace {

constexpr double kPi = 3.14159265358979323846264338327950288;

bool near(double a, double b) {
  return std::fabs(a - b) <=
         1e-12 * std::max({1.0, std::fabs(a), std::fabs(b)});
}

int placementRank(InventoryPlacement placement) {
  switch (placement) {
  case InventoryPlacement::H0:
    return 0;
  case InventoryPlacement::W1:
    return 1;
  case InventoryPlacement::W2:
    return 2;
  }
  throw std::logic_error("operator inventory: unknown placement");
}

std::string kindName(InventoryKind kind) {
  switch (kind) {
  case InventoryKind::NNCommon:
    return "NNCommon";
  case InventoryKind::NNSinglet:
    return "NNSinglet";
  case InventoryKind::NNTriplet:
    return "NNTriplet";
  case InventoryKind::SeparablePair:
    return "SeparablePair";
  case InventoryKind::Scalar3NF:
    return "Scalar3NF";
  case InventoryKind::Model4NF:
    return "Model4NF";
  case InventoryKind::OPE:
    return "OPE";
  case InventoryKind::DerivativeContact:
    return "DerivativeContact";
  case InventoryKind::FittedShift:
    return "FittedShift";
  case InventoryKind::NNTablePotential:
    return "NNTablePotential";
  }
  throw std::logic_error("operator inventory: unknown kind");
}

const InventoryTerm *findTerm(const OperatorInventory &inventory,
                              const std::string &label) {
  for (const InventoryTerm &term : inventory.terms)
    if (term.label == label)
      return &term;
  return nullptr;
}

// Operator identifier for the source cache: includes the strength, source
// and regulator provenance so distinct terms never share a cache key.
std::string operatorId(const InventoryTerm &term) {
  std::ostringstream os;
  os.precision(12);
  os << "inventory|" << term.label << "|" << term.source << "|"
     << term.regulator << "|g=" << term.strength;
  return os.str();
}

// Add one non-H0 pair-operator term as a SectorOperatorGroup on its unit
// table scaled by strength.
SectorOperatorGroup makeGroup(const InventoryTerm &term,
                              InventoryKind baseKind) {
  SectorOperatorGroup group;
  group.name = term.label;
  group.operatorId = operatorId(term);
  if (!term.table)
    throw std::invalid_argument(
        "sectorSpecFromInventory: term '" + term.label +
        "' has no attached NNTable (table-coupled kinds need a unit table)");
  const NNTable &table = *term.table;
  if (baseKind == InventoryKind::OPE) {
    if (term.channel == "central") {
      group.pairTerms = {{&table.s1s0, 0, 0, 1, term.strength, &table},
                         {&table.s3s1, 0, 1, 0, term.strength, &table}};
    } else if (term.channel == "3P0") {
      if (table.p30.empty())
        throw std::invalid_argument("sectorSpecFromInventory: OPE 3P0 term '" +
                                    term.label +
                                    "' needs a non-empty p30 block");
      group.pairWaveTerms = {
          {&table.p30, 1, 1, 1, 0, 1, term.strength, &table}};
    } else {
      group.tensorTerms = {{&table.sd, 0, 2, 1, 1, 0, term.strength, &table},
                           {&table.ds, 2, 0, 1, 1, 0, term.strength, &table},
                           {&table.d3d1, 2, 2, 1, 1, 0, term.strength, &table}};
    }
    return group;
  }
  // DerivativeContact channel.
  if (term.channel == "1S0") {
    group.pairTerms = {{&table.s1s0, 0, 0, 1, term.strength, &table}};
  } else if (term.channel == "3S1") {
    group.pairTerms = {{&table.s3s1, 0, 1, 0, term.strength, &table}};
  } else if (term.channel == "3P0") {
    group.pairWaveTerms = {{&table.p30, 1, 1, 1, 0, 1, term.strength, &table}};
  } else if (term.channel == "SD") {
    group.tensorTerms = {{&table.sd, 0, 2, 1, 1, 0, term.strength, &table},
                         {&table.ds, 2, 0, 1, 1, 0, term.strength, &table}};
  } else {
    throw std::invalid_argument(
        "sectorSpecFromInventory: term '" + term.label +
        "' uses an unknown derivative-contact channel '" + term.channel + "'");
  }
  return group;
}

} // namespace

std::string prescriptionName(OrderingPrescription prescription) {
  switch (prescription) {
  case OrderingPrescription::SU4Study:
    return "su4-study";
  case OrderingPrescription::PPIInspired:
    return "ppi-inspired";
  case OrderingPrescription::TableDriven:
    return "table-driven";
  }
  throw std::invalid_argument("unknown ordering prescription");
}

std::string placementName(InventoryPlacement placement) {
  switch (placement) {
  case InventoryPlacement::H0:
    return "H0";
  case InventoryPlacement::W1:
    return "W1";
  case InventoryPlacement::W2:
    return "W2";
  }
  throw std::invalid_argument("unknown inventory placement");
}

std::string forceSetName(ForceSetId forceSet) {
  switch (forceSet) {
  case ForceSetId::Set0:
    return "0";
  case ForceSetId::Set1:
    return "1";
  case ForceSetId::Set2:
    return "2";
  }
  throw std::invalid_argument("unknown force set");
}

std::string h0ModelName(H0Model model) {
  switch (model) {
  case H0Model::Su4Common:
    return "su4-common";
  case H0Model::SeparableSingletTriplet:
    return "separable-singlet-triplet";
  }
  throw std::invalid_argument("unknown H0 model");
}

void applyOrdering(OperatorInventory &inventory) {
  // New force-set inventories are fully resolved: every term states its
  // placement explicitly. Legacy placement defaults are not applied.
  if (inventory.forceSet)
    return;
  for (InventoryTerm &term : inventory.terms) {
    if (term.placement)
      continue;
    switch (term.kind) {
    case InventoryKind::NNCommon:
    case InventoryKind::NNSinglet:
    case InventoryKind::NNTriplet:
    case InventoryKind::Scalar3NF:
      term.placement = InventoryPlacement::H0;
      break;
    case InventoryKind::SeparablePair:
      // New force-set terms must carry an explicit placement; legacy files
      // do not use this kind.
      break;
    case InventoryKind::Model4NF:
      term.placement = inventory.prescription == OrderingPrescription::SU4Study
                           ? InventoryPlacement::H0
                           : InventoryPlacement::W1;
      break;
    case InventoryKind::OPE:
    case InventoryKind::DerivativeContact:
    case InventoryKind::FittedShift:
      term.placement = InventoryPlacement::W1;
      break;
    case InventoryKind::NNTablePotential:
      // A designated table must state whether it is the H0, W1 or W2
      // piece; there is no implicit placement default.
      break;
    }
  }
}

void setFourBodyPlacement(OperatorInventory &inventory,
                          InventoryPlacement placement) {
  InventoryTerm *found = nullptr;
  for (InventoryTerm &term : inventory.terms) {
    if (term.kind == InventoryKind::Model4NF) {
      if (found != nullptr)
        throw std::invalid_argument(
            "setFourBodyPlacement: more than one Model4NF term");
      found = &term;
    }
  }
  if (found == nullptr)
    throw std::invalid_argument(
        "setFourBodyPlacement: the inventory has no Model4NF term");
  found->placement = placement;
}

namespace {

void validateForceSetInventory(const OperatorInventory &inventory) {
  const ForceSetId fs = *inventory.forceSet;
  if (!inventory.h0Model)
    throw std::invalid_argument("force-set inventory needs h0_model");
  if (inventory.parameterSet.empty())
    throw std::invalid_argument("force-set inventory needs parameter_set");
  if (inventory.parameterSet.find_first_of(" \t\r\n,;=") != std::string::npos)
    throw std::invalid_argument(
        "force-set inventory: parameter_set must be a single token");
  const H0Model expectedH0 = fs == ForceSetId::Set2
                                 ? H0Model::SeparableSingletTriplet
                                 : H0Model::Su4Common;
  if (*inventory.h0Model != expectedH0)
    throw std::invalid_argument(
        "force-set inventory h0_model does not match force_set");
  if (inventory.pieces != TablePieces::Incremental)
    throw std::invalid_argument(
        "force-set inventory only supports incremental table pieces");

  for (size_t i = 0; i < inventory.terms.size(); ++i) {
    const InventoryTerm &term = inventory.terms[i];
    if (term.label.empty())
      throw std::invalid_argument("force-set inventory: term needs a label");
    if (term.label.find_first_of(" \t\r\n,;=") != std::string::npos)
      throw std::invalid_argument(
          "force-set inventory: term label must not contain whitespace or "
          "separators");
    for (size_t j = 0; j < i; ++j)
      if (inventory.terms[j].label == term.label)
        throw std::invalid_argument("force-set inventory: duplicate label '" +
                                    term.label + "'");
  }

  int nnCommonH0 = 0, pairH0 = 0, pairW1 = 0;
  int scalar3H0 = 0, scalar3W1 = 0, model4H0 = 0, model4W1 = 0;
  int contactsW1 = 0, tableW1 = 0;
  std::vector<std::string> keys;
  for (const InventoryTerm &term : inventory.terms) {
    const std::string id = "force-set inventory: term '" + term.label + "' ";
    if (!term.placement)
      throw std::invalid_argument(id + "needs an explicit placement");
    const InventoryPlacement p = *term.placement;
    if (p == InventoryPlacement::W2)
      throw std::invalid_argument(id + "placement W2 is not used by Set 0/1/2");
    if (!std::isfinite(term.strength) || !std::isfinite(term.rangeFm) ||
        !std::isfinite(term.kappaFm2) || term.rangeFm < 0.0 ||
        term.kappaFm2 < 0.0)
      throw std::invalid_argument(id + "has invalid strength/range/kappa");
    if (term.regulator.empty() || term.source.empty())
      throw std::invalid_argument(id + "needs regulator and source provenance");
    switch (term.kind) {
    case InventoryKind::NNCommon:
      if (p != InventoryPlacement::H0 || fs == ForceSetId::Set2 ||
          !(term.rangeFm > 0.0))
        throw std::invalid_argument(
            id + "NNCommon is only valid in Set 0/1 H0 with rangeFm > 0");
      ++nnCommonH0;
      break;
    case InventoryKind::SeparablePair:
      if (!term.channel.empty())
        throw std::invalid_argument(id + "SeparablePair takes no channel");
      if (!near(term.strength, 1.0))
        throw std::invalid_argument(id +
                                    "SeparablePair does not take strength");
      if (!term.singletStrengthMev || !term.tripletStrengthMev ||
          !std::isfinite(*term.singletStrengthMev) ||
          !std::isfinite(*term.tripletStrengthMev) || !(term.rangeFm > 0.0))
        throw std::invalid_argument(
            id + "SeparablePair needs finite singlet/triplet strengths and "
                 "range_fm > 0");
      if (p == InventoryPlacement::H0) {
        if (fs != ForceSetId::Set2)
          throw std::invalid_argument(
              id + "SeparablePair H0 is only valid in Set 2");
        ++pairH0;
      } else {
        ++pairW1;
      }
      break;
    case InventoryKind::Scalar3NF:
      if (!(term.kappaFm2 > 0.0))
        throw std::invalid_argument(id + "Scalar3NF needs kappa_fm2 > 0");
      if (p == InventoryPlacement::H0)
        ++scalar3H0;
      else
        ++scalar3W1;
      break;
    case InventoryKind::Model4NF:
      if (!(term.kappaFm2 > 0.0))
        throw std::invalid_argument(id + "Model4NF needs kappa_fm2 > 0");
      if (p == InventoryPlacement::H0)
        ++model4H0;
      else
        ++model4W1;
      break;
    case InventoryKind::DerivativeContact:
      if (p != InventoryPlacement::W1)
        throw std::invalid_argument(
            id + "DerivativeContact must be placed in W1 in force-set schema");
      if (term.channel != "1S0" && term.channel != "3S1")
        throw std::invalid_argument(
            id + "DerivativeContact needs channel 1S0 or 3S1 in the "
                 "force-set schema");
      if (!term.table)
        throw std::invalid_argument(id + "DerivativeContact needs a table");
      ++contactsW1;
      break;
    case InventoryKind::NNTablePotential:
      if (fs != ForceSetId::Set1 || p != InventoryPlacement::W1)
        throw std::invalid_argument(
            id + "NNTablePotential is only valid as a Set-1 W1 term");
      if (!term.table)
        throw std::invalid_argument(id + "NNTablePotential needs a table");
      if (!near(term.strength, 1.0))
        throw std::invalid_argument(
            id + "NNTablePotential does not take a strength (must be 1)");
      if (!term.channel.empty())
        throw std::invalid_argument(id + "NNTablePotential takes no channel");
      ++tableW1;
      break;
    case InventoryKind::NNSinglet:
    case InventoryKind::NNTriplet:
    case InventoryKind::OPE:
    case InventoryKind::FittedShift:
      throw std::invalid_argument(
          id + "kind " + kindName(term.kind) +
          " is not supported in the new force-set schema");
    }
    const std::string key =
        kindName(term.kind) + "|" + term.channel + "|" + placementName(p);
    for (const std::string &k : keys)
      if (k == key)
        throw std::invalid_argument(
            id + "double counting: the same operator is already present in "
                 "this placement");
    keys.push_back(key);
  }

  if (nnCommonH0 > 1 || pairH0 > 1 || pairW1 > 1 || scalar3H0 > 1 ||
      scalar3W1 > 1 || model4H0 > 1 || model4W1 > 1 || tableW1 > 1)
    throw std::invalid_argument(
        "force-set inventory: at most one term of each kind per placement");
  if (fs == ForceSetId::Set2) {
    if (nnCommonH0 != 0 || pairH0 != 1 || pairW1 != 1)
      throw std::invalid_argument(
          "Set 2 needs one SeparablePair in H0 and one in W1, no NNCommon");
  } else {
    if (nnCommonH0 != 1 || pairH0 != 0 || pairW1 != 1)
      throw std::invalid_argument(
          "Set 0/1 needs one NNCommon in H0 and one SeparablePair in W1");
  }
  if (fs == ForceSetId::Set1) {
    if (tableW1 != 1)
      throw std::invalid_argument(
          "Set 1 needs exactly one incremental W1 NNTablePotential term");
  } else if (tableW1 != 0) {
    throw std::invalid_argument("Set 0/2 does not use NNTablePotential");
  }
  if (inventory.noW1ThreeNf) {
    if (scalar3W1 != 0)
      throw std::invalid_argument(
          "no_w1_3nf is set but a W1 Scalar3NF term is present");
  } else if (scalar3W1 != 1) {
    throw std::invalid_argument(
        "Set 0/1/2 needs one W1 Scalar3NF unless no_w1_3nf is set");
  }
  if (inventory.noW1FourNf) {
    if (model4W1 != 0)
      throw std::invalid_argument(
          "no_w1_4nf is set but a W1 Model4NF term is present");
  } else if (model4W1 != 1) {
    throw std::invalid_argument(
        "Set 0/1/2 needs one W1 Model4NF unless no_w1_4nf is set");
  }
  if (contactsW1 == 0)
    throw std::invalid_argument(
        "Set 0/1/2 needs at least one W1 DerivativeContact term");
}

bool containsString(const std::vector<std::string> &items,
                    const std::string &value) {
  return std::find(items.begin(), items.end(), value) != items.end();
}

void validateForceSetW1Table(const NNTable &table, int A, int orbitalL,
                             const std::string &clusterChannel) {
  const bool sdResponse = (A == 5 || A == 6) && clusterChannel == "SD";
  const bool l0Only =
      A == 2 || ((A == 5 || A == 6) && !sdResponse && orbitalL == 0);
  const bool fullP = A == 5 && !sdResponse && orbitalL == 1;
  const bool fullExplicit = A == 3 || A == 4;
  auto reject = [&](const std::string &name) {
    throw std::invalid_argument(
        "force-set A=" + std::to_string(A) +
        " first-cut capability: W1 table block '" + name +
        "' is not supported in this system/channel mode");
  };
  auto allowNamed = [&](const std::string &name) {
    if (A == 2 || l0Only)
      return name == "1S0" || name == "3S1";
    if (sdResponse)
      return name == "1S0" || name == "3S1" || name == "SD" || name == "DS" ||
             name == "D3D1";
    return true; // A=3,4 or A=5 P: all named blocks allowed
  };
  auto checkNamed = [&](const std::vector<double> &block,
                        const std::string &name) {
    if (!block.empty() && !allowNamed(name))
      reject(name);
  };
  checkNamed(table.s1s0, "1S0");
  checkNamed(table.s3s1, "3S1");
  checkNamed(table.sd, "SD");
  checkNamed(table.ds, "DS");
  checkNamed(table.d3d1, "D3D1");
  checkNamed(table.p30, "3P0");
  for (size_t l = 0; l < table.scalar.size(); ++l) {
    if (table.scalar[l].empty())
      continue;
    const std::string name = "scalar:" + std::to_string(l);
    if (A == 2 || l0Only)
      reject(name);
    if (l > 6)
      reject(name);
    if (sdResponse && l != 0 && l != 2)
      reject(name);
  }
  for (const PWBlock &b : table.pw) {
    if (b.values.empty())
      continue;
    const std::string name = "pw:" + std::to_string(b.lp) + "," +
                             std::to_string(b.l) + "," + std::to_string(b.s) +
                             "," + std::to_string(b.j) + "," +
                             std::to_string(b.t);
    if (A == 2 || l0Only)
      reject(name);
    const bool pwOk = b.lp >= 0 && b.l >= 0 && b.lp <= 6 && b.l <= 6 &&
                      b.s >= 0 && b.s <= 1 && b.j >= 0 && b.t >= 0 &&
                      b.t <= 1 && b.j >= std::abs(b.lp - b.s) &&
                      b.j <= b.lp + b.s && b.j >= std::abs(b.l - b.s) &&
                      b.j <= b.l + b.s && ((b.lp + b.s + b.t) % 2) == 1 &&
                      ((b.l + b.s + b.t) % 2) == 1;
    if (!pwOk)
      reject(name);
    if (sdResponse) {
      const bool involvesL0OrL2 =
          b.lp == 0 || b.l == 0 || b.lp == 2 || b.l == 2;
      if (!involvesL0OrL2)
        reject(name);
    }
  }
  (void)fullP;
  (void)fullExplicit;
}

void validateForceSetCapabilities(const OperatorInventory &inventory,
                                  const PerturbativeSectorSpec &spec) {
  const int A = spec.particles;
  if (A < 2 || A > 6)
    throw std::invalid_argument(
        "force-set perturbative driver supports A=2..6");
  const std::vector<std::string> allowed = {"1S0", "3S1"};
  const std::vector<std::string> required = {"1S0", "3S1"};
  if (A == 5) {
    if (!spec.clusterChannel.empty()) {
      if (spec.clusterChannel != "SD")
        throw std::invalid_argument(
            "force-set A=5 cluster channel must be SD or empty");
    } else if (spec.orbitalL != 0 && spec.orbitalL != 1) {
      throw std::invalid_argument(
          "force-set A=5 supports orbitalL 0 (S) or 1 (P)");
    }
  } else if (A == 6) {
    if (spec.orbitalL != 0)
      throw std::invalid_argument(
          "force-set A=6 supports L=0 (default or SD response)");
    if (!spec.clusterChannel.empty() && spec.clusterChannel != "SD")
      throw std::invalid_argument(
          "force-set A=6 cluster channel must be SD or empty");
  }
  std::vector<std::string> present;
  bool haveManyBody = false;
  for (const InventoryTerm &term : inventory.terms) {
    if (term.kind == InventoryKind::DerivativeContact) {
      present.push_back(term.channel);
      if (!containsString(allowed, term.channel))
        throw std::invalid_argument(
            "force-set A=" + std::to_string(A) +
            " first-cut capability: W1 DerivativeContact channel '" +
            term.channel + "' is not supported in this system/channel mode");
    } else if (term.kind == InventoryKind::Scalar3NF ||
               term.kind == InventoryKind::Model4NF) {
      haveManyBody = true;
    }
  }
  if (A == 2 && haveManyBody)
    throw std::invalid_argument(
        "force-set A=2 has no 3NF/4NF terms in the first-cut capability");
  for (const std::string &ch : required)
    if (!containsString(present, ch))
      throw std::invalid_argument(
          "force-set A=" + std::to_string(A) +
          " requires a W1 DerivativeContact term for channel '" + ch +
          "' (complete applicable contact set)");
  if (inventory.forceSet && *inventory.forceSet == ForceSetId::Set1) {
    const InventoryTerm *tableTerm = nullptr;
    for (const InventoryTerm &term : inventory.terms)
      if (term.kind == InventoryKind::NNTablePotential)
        tableTerm = &term;
    if (tableTerm == nullptr || !tableTerm->table)
      throw std::invalid_argument(
          "force-set Set 1 needs a W1 NNTablePotential table");
    validateForceSetW1Table(*tableTerm->table, A, spec.orbitalL,
                            spec.clusterChannel);
  }
}

} // namespace

void validateInventory(const OperatorInventory &inventory) {
  if (inventory.forceSet) {
    validateForceSetInventory(inventory);
    return;
  }
  for (size_t i = 0; i < inventory.terms.size(); ++i) {
    const InventoryTerm &term = inventory.terms[i];
    if (term.label.empty())
      throw std::invalid_argument("operator inventory: term needs a label");
    if (term.label.find_first_of(" \t\r\n,;=") != std::string::npos)
      throw std::invalid_argument(
          "operator inventory: term label must not contain whitespace or "
          "separators");
    for (size_t j = 0; j < i; ++j)
      if (inventory.terms[j].label == term.label)
        throw std::invalid_argument("operator inventory: duplicate label '" +
                                    term.label + "'");
  }

  int nnCommon = 0, nnSinglet = 0, nnTriplet = 0, scalar3 = 0, model4 = 0;
  int nnTable[3] = {0, 0, 0};
  std::vector<std::string> keys;
  for (const InventoryTerm &term : inventory.terms) {
    const std::string id = "operator inventory: term '" + term.label + "' ";
    if (!term.placement)
      throw std::invalid_argument(
          id + "has no placement (call applyOrdering or set it)");
    const InventoryPlacement p = *term.placement;
    if (!std::isfinite(term.strength) || !std::isfinite(term.rangeFm) ||
        !std::isfinite(term.kappaFm2) || term.rangeFm < 0.0 ||
        term.kappaFm2 < 0.0)
      throw std::invalid_argument(id + "has invalid strength/range/kappa");
    if (term.regulator.empty() || term.source.empty())
      throw std::invalid_argument(id + "needs regulator and source provenance");
    const bool perturbative = p != InventoryPlacement::H0;
    switch (term.kind) {
    case InventoryKind::NNCommon:
      if (perturbative || !(term.rangeFm > 0.0))
        throw std::invalid_argument(
            id + "(NNCommon) must be an H0 term with rangeFm > 0");
      ++nnCommon;
      break;
    case InventoryKind::NNSinglet:
      if (perturbative || !(term.rangeFm > 0.0))
        throw std::invalid_argument(
            id + "(NNSinglet) must be an H0 term with rangeFm > 0");
      ++nnSinglet;
      break;
    case InventoryKind::NNTriplet:
      if (perturbative || !(term.rangeFm > 0.0))
        throw std::invalid_argument(
            id + "(NNTriplet) must be an H0 term with rangeFm > 0");
      ++nnTriplet;
      break;
    case InventoryKind::SeparablePair:
      throw std::invalid_argument(
          id + "(SeparablePair) is only valid in the new force-set schema");
    case InventoryKind::Scalar3NF:
      if (perturbative || !(term.kappaFm2 > 0.0))
        throw std::invalid_argument(
            id + "(Scalar3NF) must be an H0 term with kappaFm2 > 0");
      ++scalar3;
      break;
    case InventoryKind::Model4NF:
      if (!(term.kappaFm2 > 0.0))
        throw std::invalid_argument(id + "(Model4NF) needs kappaFm2 > 0");
      ++model4;
      break;
    case InventoryKind::OPE:
      if (!perturbative)
        throw std::invalid_argument(id + "(OPE) must be placed in W1 or W2");
      if (term.channel != "central" && term.channel != "tensor" &&
          term.channel != "3P0")
        throw std::invalid_argument(
            id + "(OPE) needs channel \"central\", \"tensor\" or \"3P0\"");
      break;
    case InventoryKind::DerivativeContact:
      if (!perturbative)
        throw std::invalid_argument(
            id + "(DerivativeContact) must be placed in W1 or W2");
      if (term.channel != "1S0" && term.channel != "3S1" &&
          term.channel != "3P0" && term.channel != "SD")
        throw std::invalid_argument(
            id + "(DerivativeContact) needs channel 1S0, 3S1, 3P0 or SD");
      break;
    case InventoryKind::FittedShift: {
      if (!perturbative)
        throw std::invalid_argument(id +
                                    "(FittedShift) must be placed in W1 or W2");
      if (term.shifts.empty())
        throw std::invalid_argument(
            id + "(FittedShift) needs the shifted term label in `shifts`");
      const InventoryTerm *base = findTerm(inventory, term.shifts);
      if (base == nullptr)
        throw std::invalid_argument(id + "(FittedShift) shifts unknown term '" +
                                    term.shifts + "'");
      if (base->kind == InventoryKind::FittedShift)
        throw std::invalid_argument(
            id + "(FittedShift) cannot shift another FittedShift");
      if (base->kind == InventoryKind::NNTablePotential)
        throw std::invalid_argument(
            id + "(FittedShift) cannot shift an NNTablePotential term");
      if (!base->placement)
        throw std::invalid_argument(
            id + "(FittedShift) shifted term has no placement");
      if (!(placementRank(*base->placement) < placementRank(p)))
        throw std::invalid_argument(
            id + "(FittedShift) must shift a term in an earlier placement");
      if (!base->fitted)
        throw std::invalid_argument(
            id + "(FittedShift) shifts a term that is not marked fitted");
      if (base->channel != term.channel)
        throw std::invalid_argument(
            id + "(FittedShift) channel differs from its shifted term");
      if (base->kind == InventoryKind::Scalar3NF ||
          base->kind == InventoryKind::Model4NF) {
        if (!(base->kappaFm2 > 0.0))
          throw std::invalid_argument(
              id + "(FittedShift) many-body base needs kappaFm2 > 0");
        if (term.kappaFm2 > 0.0 && !near(term.kappaFm2, base->kappaFm2))
          throw std::invalid_argument(
              id + "(FittedShift) many-body kappaFm2 differs from its "
                   "shifted term");
      }
      break;
    }
    case InventoryKind::NNTablePotential: {
      if (!term.table)
        throw std::invalid_argument(
            id + "(NNTablePotential) needs an attached table (table=PATH)");
      if (!near(term.strength, 1.0))
        throw std::invalid_argument(
            id + "(NNTablePotential) does not take a strength (must be 1)");
      if (!term.channel.empty())
        throw std::invalid_argument(
            id + "(NNTablePotential) does not take a channel");
      ++nnTable[placementRank(p)];
      break;
    }
    }
    const std::string key =
        kindName(term.kind) + "|" + term.channel + "|" +
        (term.kind == InventoryKind::FittedShift ? term.shifts : "") + "|" +
        placementName(p);
    for (const std::string &k : keys)
      if (k == key)
        throw std::invalid_argument(
            id + "double counting: the same operator (kind, channel, shifts, "
                 "placement) is already present");
    keys.push_back(key);
  }

  if (inventory.prescription == OrderingPrescription::SU4Study) {
    if (nnTable[0] + nnTable[1] + nnTable[2] != 0)
      throw std::invalid_argument(
          "operator inventory: the SU(4) study does not use NNTablePotential "
          "terms");
    if (nnSinglet != 0 || nnTriplet != 0)
      throw std::invalid_argument(
          "operator inventory: the SU(4) study uses the common NN strength, "
          "not NNSinglet/NNTriplet");
    if (nnCommon != 1)
      throw std::invalid_argument(
          "operator inventory: the SU(4) study needs exactly one NNCommon "
          "term");
    if (scalar3 > 1 || model4 > 1)
      throw std::invalid_argument(
          "operator inventory: at most one Scalar3NF and one Model4NF term");
  } else if (inventory.prescription == OrderingPrescription::PPIInspired) {
    if (nnTable[0] + nnTable[1] + nnTable[2] != 0)
      throw std::invalid_argument(
          "operator inventory: PPI-inspired counting does not use "
          "NNTablePotential terms");
    if (nnCommon != 0)
      throw std::invalid_argument(
          "operator inventory: PPI-inspired counting uses NNSinglet/NNTriplet, "
          "not NNCommon");
    if (nnSinglet != 1 || nnTriplet != 1)
      throw std::invalid_argument(
          "operator inventory: PPI-inspired counting needs exactly one "
          "NNSinglet and one NNTriplet term");
    if (scalar3 != 1)
      throw std::invalid_argument(
          "operator inventory: PPI-inspired counting needs exactly one "
          "Scalar3NF term in H0");
    if (model4 > 1)
      throw std::invalid_argument(
          "operator inventory: at most one Model4NF term");
  } else {
    if (nnCommon != 0 || nnSinglet != 0 || nnTriplet != 0)
      throw std::invalid_argument(
          "operator inventory: table-driven counting takes the NN force from "
          "NNTablePotential terms, not NNCommon/NNSinglet/NNTriplet");
    if (nnTable[0] != 1)
      throw std::invalid_argument(
          "operator inventory: table-driven counting needs exactly one H0 "
          "NNTablePotential term");
    if (nnTable[1] > 1 || nnTable[2] > 1)
      throw std::invalid_argument(
          "operator inventory: at most one W1 and one W2 "
          "NNTablePotential term");
    if (scalar3 > 1)
      throw std::invalid_argument(
          "operator inventory: at most one Scalar3NF term");
    if (model4 != 0)
      throw std::invalid_argument(
          "operator inventory: table-driven counting does not use Model4NF");
  }
}

void applyW1DisableFlags(OperatorInventory &inventory) {
  if (!inventory.forceSet)
    return;
  inventory.terms.erase(
      std::remove_if(
          inventory.terms.begin(), inventory.terms.end(),
          [&](const InventoryTerm &term) {
            if (!term.placement || *term.placement != InventoryPlacement::W1)
              return false;
            if (inventory.noW1ThreeNf && term.kind == InventoryKind::Scalar3NF)
              return true;
            if (inventory.noW1FourNf && term.kind == InventoryKind::Model4NF)
              return true;
            return false;
          }),
      inventory.terms.end());
}

bool isIterated(const InventoryTerm &term) {
  return term.placement && *term.placement == InventoryPlacement::H0;
}

std::string OrderingSummary::str() const {
  if (!forceSet.empty())
    return "force_set=" + forceSet + "; h0_model=" + h0Model +
           "; iterated=" + iterated + "; w1=" + w1 + "; w2=" + w2 +
           "; 3nf=" + threeNf + "; 4nf=" + fourNf + "; iteration=" + iteration;
  return "prescription=" + prescription + "; iterated=" + iterated +
         "; w1=" + w1 + "; w2=" + w2 + "; 4nf=" + fourNf +
         "; iteration=" + iteration;
}

std::string OrderingSummary::compact() const {
  if (!forceSet.empty())
    return "force_set=" + forceSet + ";h0_model=" + h0Model +
           ";iterated=" + iterated + ";w1=" + w1 + ";w2=" + w2 +
           ";3nf=" + threeNf + ";4nf=" + fourNf + ";iteration=" + iteration;
  return "prescription=" + prescription + ";iterated=" + iterated +
         ";w1=" + w1 + ";w2=" + w2 + ";4nf=" + fourNf +
         ";iteration=" + iteration;
}

std::string manyBodyPlacements(const OperatorInventory &inventory,
                               int bodyRank) {
  const InventoryKind kind =
      bodyRank == 3 ? InventoryKind::Scalar3NF : InventoryKind::Model4NF;
  bool have[3] = {false, false, false};
  for (const InventoryTerm &term : inventory.terms) {
    if (term.kind != kind || !term.placement)
      continue;
    const int rank = placementRank(*term.placement);
    if (rank >= 0 && rank < 3)
      have[rank] = true;
  }
  std::string out;
  for (int rank = 0; rank < 3; ++rank) {
    if (!have[rank])
      continue;
    if (!out.empty())
      out += ",";
    out += placementName(static_cast<InventoryPlacement>(rank));
  }
  return out.empty() ? "none" : out;
}

std::string pairForceRecord(const OperatorInventory &inventory,
                            InventoryPlacement placement) {
  for (const InventoryTerm &term : inventory.terms) {
    if (!term.placement || *term.placement != placement)
      continue;
    if (term.kind == InventoryKind::NNCommon)
      return "common:" + formatDouble(term.strength) +
             ",range:" + formatDouble(term.rangeFm);
    if (term.kind == InventoryKind::SeparablePair && term.singletStrengthMev &&
        term.tripletStrengthMev)
      return "singlet:" + formatDouble(*term.singletStrengthMev) +
             ",triplet:" + formatDouble(*term.tripletStrengthMev) +
             ",range:" + formatDouble(term.rangeFm);
  }
  return "none";
}

OrderingSummary orderingSummary(const OperatorInventory &inventory) {
  validateInventory(inventory);
  auto list = [&](InventoryPlacement placement) {
    std::vector<std::string> entries;
    for (const InventoryTerm &term : inventory.terms)
      if (term.placement == placement)
        entries.push_back(term.label);
    std::sort(entries.begin(), entries.end());
    if (entries.empty())
      return std::string("none");
    std::string text = entries[0];
    for (size_t i = 1; i < entries.size(); ++i)
      text += "," + entries[i];
    return text;
  };
  OrderingSummary out;
  if (inventory.forceSet) {
    out.forceSet = forceSetName(*inventory.forceSet);
    out.h0Model = h0ModelName(*inventory.h0Model);
    out.threeNf = manyBodyPlacements(inventory, 3);
    out.fourNf = manyBodyPlacements(inventory, 4);
  } else {
    out.prescription = prescriptionName(inventory.prescription);
    out.fourNf = "none";
    for (const InventoryTerm &term : inventory.terms)
      if (term.kind == InventoryKind::Model4NF && term.placement)
        out.fourNf = placementName(*term.placement);
  }
  out.iterated = list(InventoryPlacement::H0);
  out.w1 = list(InventoryPlacement::W1);
  out.w2 = list(InventoryPlacement::W2);
  bool haveW2 = false;
  for (const InventoryTerm &term : inventory.terms)
    if (term.placement == InventoryPlacement::W2)
      haveW2 = true;
  out.iteration = haveW2 ? "W1+W2" : "W1-only";
  return out;
}

std::string orderingRecord(const OperatorInventory &inventory) {
  return orderingSummary(inventory).str();
}

namespace {

std::string tableFingerprint(const NNTable &table) {
  return table.sha256.empty() ? tableContentDigest(table) : table.sha256;
}

} // namespace

std::string inventoryTableManifest(const OperatorInventory &inventory) {
  std::vector<std::string> entries;
  for (const InventoryTerm &term : inventory.terms) {
    if (!term.table)
      continue;
    if (inventory.forceSet && term.kind != InventoryKind::NNTablePotential)
      continue;
    entries.push_back(term.label + ":" + tableFingerprint(*term.table));
  }
  std::sort(entries.begin(), entries.end());
  if (entries.empty())
    return "none";
  std::string out = entries[0];
  for (size_t i = 1; i < entries.size(); ++i)
    out += "," + entries[i];
  return out;
}

std::string inventoryTableHash(const OperatorInventory &inventory) {
  return sha256Hex(inventoryTableManifest(inventory));
}

TablePotentialSet
tablePotentialSetFromInventory(const OperatorInventory &inventory) {
  validateInventory(inventory);
  if (inventory.prescription != OrderingPrescription::TableDriven)
    throw std::invalid_argument(
        "tablePotentialSetFromInventory: inventory prescription '" +
        prescriptionName(inventory.prescription) + "' is not table-driven");
  std::shared_ptr<const NNTable> tables[3];
  std::string labels[3];
  for (const InventoryTerm &term : inventory.terms) {
    if (term.kind != InventoryKind::NNTablePotential)
      continue;
    const int slot = placementRank(*term.placement);
    tables[slot] = term.table;
    labels[slot] = term.label;
  }
  TablePotentialSet set =
      makeTablePotentialSet(inventory.pieces, tables[0], tables[1], tables[2]);
  for (int k = 0; k < 3; ++k)
    set.label[k] = labels[k];
  return set;
}

TableW1Source tableW1SourceFromInventory(const OperatorInventory &inventory) {
  validateInventory(inventory);
  if (!inventory.forceSet || *inventory.forceSet != ForceSetId::Set1)
    throw std::invalid_argument(
        "tableW1SourceFromInventory: only Set-1 force-set inventories have a "
        "W1 table source");
  const InventoryTerm *tableTerm = nullptr;
  for (const InventoryTerm &term : inventory.terms)
    if (term.kind == InventoryKind::NNTablePotential) {
      if (tableTerm != nullptr)
        throw std::logic_error("multiple Set-1 NNTablePotential terms");
      tableTerm = &term;
    }
  if (tableTerm == nullptr || !tableTerm->table)
    throw std::logic_error("Set-1 inventory has no W1 table term");
  TableW1Source out;
  out.label = tableTerm->label;
  out.table = tableTerm->table;
  out.pieces = inventory.pieces;
  out.coverage = tableCoverage(*tableTerm->table);
  return out;
}

namespace {

std::string uniqueTermLabel(const OperatorInventory &inventory,
                            const std::string &base) {
  auto used = [&](const std::string &candidate) {
    for (const InventoryTerm &term : inventory.terms)
      if (term.label == candidate)
        return true;
    return false;
  };
  if (!used(base))
    return base;
  for (int n = 2;; ++n) {
    const std::string candidate = base + "-" + std::to_string(n);
    if (!used(candidate))
      return candidate;
  }
}

// CLI/job --term (H0) and --term-w1 (W1) override the resolved force-set
// many-body list for that placement: replace every Scalar3NF/Model4NF term
// and keep an existing same-kind label so value-only overrides preserve the
// ordering record labels. Validation runs after disable flags are applied.
void applyForceSetManyBodyOverride(OperatorInventory &inventory,
                                   InventoryPlacement placement,
                                   const std::vector<ForceTerm> &terms,
                                   const char *what) {
  std::string oldThree, oldFour;
  for (const InventoryTerm &term : inventory.terms) {
    if (!term.placement || *term.placement != placement)
      continue;
    if (term.kind == InventoryKind::Scalar3NF && oldThree.empty())
      oldThree = term.label;
    if (term.kind == InventoryKind::Model4NF && oldFour.empty())
      oldFour = term.label;
  }
  for (const ForceTerm &term : terms)
    if (term.bodyRank != 3 && term.bodyRank != 4)
      throw std::invalid_argument(std::string(what) +
                                  " force-set override expects body rank 3 "
                                  "or 4");
  inventory.terms.erase(
      std::remove_if(inventory.terms.begin(), inventory.terms.end(),
                     [&](const InventoryTerm &term) {
                       if (!term.placement || *term.placement != placement)
                         return false;
                       return term.kind == InventoryKind::Scalar3NF ||
                              term.kind == InventoryKind::Model4NF;
                     }),
      inventory.terms.end());
  for (const ForceTerm &overrideTerm : terms) {
    const bool three = overrideTerm.bodyRank == 3;
    const InventoryKind kind =
        three ? InventoryKind::Scalar3NF : InventoryKind::Model4NF;
    InventoryTerm term;
    const std::string &oldLabel = three ? oldThree : oldFour;
    const char *suffix = placement == InventoryPlacement::H0 ? "h0" : "w1";
    term.label =
        !oldLabel.empty()
            ? oldLabel
            : uniqueTermLabel(inventory,
                              std::string(three ? "3nf-" : "4nf-") + suffix);
    term.kind = kind;
    term.placement = placement;
    term.kappaFm2 = overrideTerm.kappa;
    term.strength = overrideTerm.strengthMev;
    term.regulator = "none";
    term.source = "cli";
    inventory.terms.push_back(std::move(term));
  }
}

constexpr const char *kInventoryHeader = "gausscode operator inventory v1";

std::string trim(const std::string &s) {
  size_t b = 0, e = s.size();
  while (b < e && std::isspace(static_cast<unsigned char>(s[b])))
    ++b;
  while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1])))
    --e;
  return s.substr(b, e - b);
}

std::vector<std::string> splitWords(const std::string &s) {
  std::istringstream in(s);
  std::vector<std::string> out;
  std::string word;
  while (in >> word)
    out.push_back(word);
  return out;
}

double parseStrictDouble(const std::string &s, const std::string &where) {
  size_t used = 0;
  double v = 0.0;
  try {
    v = std::stod(s, &used);
  } catch (const std::exception &) {
    throw std::runtime_error(where + ": expected a number, got '" + s + "'");
  }
  if (used != s.size())
    throw std::runtime_error(where + ": expected a number, got '" + s + "'");
  return v;
}

InventoryKind parseInventoryKind(const std::string &s,
                                 const std::string &where) {
  if (s == "NNCommon" || s == "nn-common")
    return InventoryKind::NNCommon;
  if (s == "NNSinglet" || s == "nn-singlet")
    return InventoryKind::NNSinglet;
  if (s == "NNTriplet" || s == "nn-triplet")
    return InventoryKind::NNTriplet;
  if (s == "SeparablePair" || s == "separable-pair" || s == "separable")
    return InventoryKind::SeparablePair;
  if (s == "Scalar3NF" || s == "scalar-3nf")
    return InventoryKind::Scalar3NF;
  if (s == "Model4NF" || s == "model-4nf")
    return InventoryKind::Model4NF;
  if (s == "OPE" || s == "ope")
    return InventoryKind::OPE;
  if (s == "DerivativeContact" || s == "derivative-contact")
    return InventoryKind::DerivativeContact;
  if (s == "FittedShift" || s == "fitted-shift")
    return InventoryKind::FittedShift;
  if (s == "NNTablePotential" || s == "nn-table-potential" || s == "nn-table")
    return InventoryKind::NNTablePotential;
  throw std::runtime_error(where + ": unknown inventory kind '" + s + "'");
}

std::optional<InventoryPlacement> parsePlacement(const std::string &s,
                                                 const std::string &where) {
  if (s == "auto")
    return std::nullopt;
  std::string upper = s;
  std::transform(upper.begin(), upper.end(), upper.begin(),
                 [](unsigned char c) { return (char)std::toupper(c); });
  if (upper == "H0")
    return InventoryPlacement::H0;
  if (upper == "W1")
    return InventoryPlacement::W1;
  if (upper == "W2")
    return InventoryPlacement::W2;
  throw std::runtime_error(where + ": unknown placement '" + s +
                           "' (use auto, H0, W1 or W2)");
}

bool parseBool(const std::string &s, const std::string &where) {
  std::string lower = s;
  std::transform(lower.begin(), lower.end(), lower.begin(),
                 [](unsigned char c) { return (char)std::tolower(c); });
  if (lower == "true" || lower == "yes" || lower == "on" || lower == "1")
    return true;
  if (lower == "false" || lower == "no" || lower == "off" || lower == "0")
    return false;
  throw std::runtime_error(where + ": expected a boolean, got '" + s + "'");
}

OrderingPrescription parsePrescription(const std::string &s,
                                       const std::string &where) {
  if (s == "su4-study" || s == "SU4Study")
    return OrderingPrescription::SU4Study;
  if (s == "ppi-inspired" || s == "PPIInspired")
    return OrderingPrescription::PPIInspired;
  if (s == "table-driven" || s == "TableDriven" || s == "nn-table")
    return OrderingPrescription::TableDriven;
  throw std::runtime_error(where + ": unknown prescription '" + s +
                           "' (use su4-study, ppi-inspired or table-driven)");
}

ForceSetId parseForceSetId(const std::string &s, const std::string &where) {
  if (s == "0" || s == "set0" || s == "Set0")
    return ForceSetId::Set0;
  if (s == "1" || s == "set1" || s == "Set1")
    return ForceSetId::Set1;
  if (s == "2" || s == "set2" || s == "Set2")
    return ForceSetId::Set2;
  throw std::runtime_error(where + ": unknown force_set '" + s +
                           "' (use 0, 1 or 2)");
}

H0Model parseH0Model(const std::string &s, const std::string &where) {
  if (s == "su4-common" || s == "Su4Common")
    return H0Model::Su4Common;
  if (s == "separable-singlet-triplet" || s == "SeparableSingletTriplet")
    return H0Model::SeparableSingletTriplet;
  throw std::runtime_error(where + ": unknown h0_model '" + s +
                           "' (use su4-common or separable-singlet-triplet)");
}

TablePieces parsePieces(const std::string &s, const std::string &where) {
  if (s == "incremental" || s == "Incremental")
    return TablePieces::Incremental;
  if (s == "cumulative" || s == "Cumulative")
    return TablePieces::Cumulative;
  throw std::runtime_error(where + ": unknown pieces convention '" + s +
                           "' (use incremental or cumulative)");
}

} // namespace

OperatorInventory readOperatorInventory(const std::string &path) {
  return readOperatorInventory(path, InventoryReadOptions{});
}

OperatorInventory readOperatorInventory(const std::string &path,
                                        const InventoryReadOptions &options) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("readOperatorInventory: cannot open inventory '" +
                             path + "'");
  const std::filesystem::path base = std::filesystem::path(path).parent_path();
  OperatorInventory inv;
  bool haveHeader = false, havePrescription = false, havePieces = false;
  bool haveForceSet = false, haveH0Model = false, haveParameterSet = false;
  int lineNo = 0;
  std::string line;
  while (std::getline(in, line)) {
    ++lineNo;
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    const size_t hash = line.find('#');
    if (hash != std::string::npos)
      line.erase(hash);
    line = trim(line);
    if (line.empty())
      continue;
    const std::string where =
        "readOperatorInventory: " + path + ":" + std::to_string(lineNo);
    if (!haveHeader) {
      if (line != kInventoryHeader)
        throw std::runtime_error(where + ": expected header '" +
                                 kInventoryHeader + "', got '" + line + "'");
      haveHeader = true;
      continue;
    }
    const std::vector<std::string> words = splitWords(line);
    if (!words.empty() && words[0] == "term") {
      InventoryTerm term;
      bool haveLabel = false, haveKind = false;
      bool haveStrength = false;
      std::optional<double> singletStrength, tripletStrength, vc, vsigma;
      std::vector<std::string> seenKeys;
      for (size_t i = 1; i < words.size(); ++i) {
        const std::string &token = words[i];
        const size_t eq = token.find('=');
        if (eq == std::string::npos || eq == 0 || eq + 1 >= token.size())
          throw std::runtime_error(where +
                                   ": term field expects key=value, "
                                   "got '" +
                                   token + "'");
        const std::string key = token.substr(0, eq);
        const std::string val = token.substr(eq + 1);
        if (std::find(seenKeys.begin(), seenKeys.end(), key) != seenKeys.end())
          throw std::runtime_error(where + ": duplicate term field '" + key +
                                   "'");
        seenKeys.push_back(key);
        if (key == "label") {
          term.label = val;
          haveLabel = true;
        } else if (key == "kind") {
          term.kind = parseInventoryKind(val, where);
          haveKind = true;
        } else if (key == "channel") {
          term.channel = val == "-" ? std::string() : val;
        } else if (key == "placement") {
          term.placement = parsePlacement(val, where);
        } else if (key == "fitted") {
          term.fitted = parseBool(val, where);
        } else if (key == "strength") {
          term.strength = parseStrictDouble(val, where);
          haveStrength = true;
        } else if (key == "range_fm") {
          term.rangeFm = parseStrictDouble(val, where);
        } else if (key == "kappa_fm2") {
          term.kappaFm2 = parseStrictDouble(val, where);
        } else if (key == "singlet_strength") {
          singletStrength = parseStrictDouble(val, where);
        } else if (key == "triplet_strength") {
          tripletStrength = parseStrictDouble(val, where);
        } else if (key == "vc") {
          vc = parseStrictDouble(val, where);
        } else if (key == "vsigma") {
          vsigma = parseStrictDouble(val, where);
        } else if (key == "regulator") {
          term.regulator = val;
        } else if (key == "source") {
          term.source = val;
        } else if (key == "shifts") {
          term.shifts = val == "-" ? std::string() : val;
        } else if (key == "table") {
          const std::filesystem::path tablePath =
              std::filesystem::path(val).is_absolute()
                  ? std::filesystem::path(val)
                  : base / val;
          auto table =
              std::make_shared<NNTable>(readNNTable(tablePath.string()));
          term.table = std::move(table);
        } else {
          throw std::runtime_error(where + ": unknown term field '" + key +
                                   "'");
        }
      }
      if (!haveLabel || !haveKind)
        throw std::runtime_error(where +
                                 ": term needs label=... and kind=... fields");
      const bool anyPairField =
          singletStrength || tripletStrength || vc || vsigma;
      if (term.kind == InventoryKind::SeparablePair) {
        if (haveStrength)
          throw std::runtime_error(
              where + ": kind SeparablePair does not take strength=... "
                      "(use singlet_strength/triplet_strength or vc/vsigma)");
        const bool canonical = singletStrength || tripletStrength;
        const bool central = vc || vsigma;
        if (canonical && central)
          throw std::runtime_error(
              where + ": SeparablePair mixes singlet/triplet and vc/vsigma");
        if (!canonical && !central)
          throw std::runtime_error(where +
                                   ": SeparablePair needs singlet_strength and "
                                   "triplet_strength (or vc and vsigma)");
        if (canonical) {
          if (!singletStrength || !tripletStrength)
            throw std::runtime_error(
                where + ": SeparablePair needs both singlet_strength and "
                        "triplet_strength");
          term.singletStrengthMev = *singletStrength;
          term.tripletStrengthMev = *tripletStrength;
        } else {
          if (!vc || !vsigma)
            throw std::runtime_error(
                where + ": SeparablePair needs both vc and vsigma");
          const SingletTripletStrengths st =
              singletTripletFromSpin(*vc, *vsigma);
          term.singletStrengthMev = st.singlet;
          term.tripletStrengthMev = st.triplet;
        }
      } else if (anyPairField) {
        throw std::runtime_error(
            where + ": singlet_strength/triplet_strength/vc/vsigma are only "
                    "valid for kind SeparablePair");
      }
      inv.terms.push_back(std::move(term));
    } else {
      const size_t eq = line.find('=');
      if (eq == std::string::npos)
        throw std::runtime_error(where + ": expected key = value or term line");
      const std::string key = trim(line.substr(0, eq));
      const std::string val = trim(line.substr(eq + 1));
      if (key == "prescription") {
        if (havePrescription)
          throw std::runtime_error(where + ": duplicate prescription line");
        if (haveForceSet)
          throw std::runtime_error(
              where + ": prescription and force_set are mutually exclusive");
        inv.prescription = parsePrescription(val, where);
        havePrescription = true;
      } else if (key == "force_set") {
        if (haveForceSet)
          throw std::runtime_error(where + ": duplicate force_set line");
        if (havePrescription)
          throw std::runtime_error(
              where + ": prescription and force_set are mutually exclusive");
        inv.forceSet = parseForceSetId(val, where);
        haveForceSet = true;
      } else if (key == "h0_model") {
        if (haveH0Model)
          throw std::runtime_error(where + ": duplicate h0_model line");
        inv.h0Model = parseH0Model(val, where);
        haveH0Model = true;
      } else if (key == "parameter_set") {
        if (haveParameterSet)
          throw std::runtime_error(where + ": duplicate parameter_set line");
        inv.parameterSet = val;
        haveParameterSet = true;
      } else if (key == "pieces") {
        if (havePieces)
          throw std::runtime_error(where + ": duplicate pieces line");
        inv.pieces = parsePieces(val, where);
        havePieces = true;
      } else {
        throw std::runtime_error(where + ": unknown inventory key '" + key +
                                 "'");
      }
    }
  }
  if (!haveHeader)
    throw std::runtime_error("readOperatorInventory: missing header '" +
                             std::string(kInventoryHeader) + "' in " + path);
  if (!havePrescription && !haveForceSet)
    throw std::runtime_error(
        "readOperatorInventory: missing prescription or force_set in " + path);
  if (haveForceSet) {
    if (haveH0Model != (inv.h0Model.has_value()))
      throw std::logic_error("unreachable h0_model state");
  } else {
    if (haveH0Model || haveParameterSet)
      throw std::runtime_error(
          "readOperatorInventory: h0_model/parameter_set require force_set "
          "in " +
          path);
    if (havePieces && inv.prescription != OrderingPrescription::TableDriven)
      throw std::runtime_error(
          "readOperatorInventory: pieces is only valid for table-driven "
          "inventories");
  }
  applyOrdering(inv);
  if (inv.forceSet) {
    if (options.forceSet && *options.forceSet != *inv.forceSet)
      throw std::runtime_error("readOperatorInventory: --force-set " +
                               forceSetName(*options.forceSet) +
                               " does not match inventory " + path +
                               " force_set=" + forceSetName(*inv.forceSet));
    if (options.nnTableW1Path) {
      if (*inv.forceSet != ForceSetId::Set1)
        throw std::runtime_error(
            "readOperatorInventory: --nn-table-w1 is only valid for Set 1");
      InventoryTerm *target = nullptr;
      for (InventoryTerm &term : inv.terms) {
        if (term.kind != InventoryKind::NNTablePotential)
          continue;
        if (target != nullptr)
          throw std::runtime_error(
              "readOperatorInventory: multiple NNTablePotential terms");
        target = &term;
      }
      auto table =
          std::make_shared<NNTable>(readNNTable(*options.nnTableW1Path));
      if (target == nullptr) {
        InventoryTerm term;
        term.label = "table-w1";
        term.kind = InventoryKind::NNTablePotential;
        term.placement = InventoryPlacement::W1;
        term.strength = 1.0;
        term.regulator = table->regulator.empty() ? std::string("nn-table")
                                                  : table->regulator;
        term.source = "nn-table";
        term.table = table;
        inv.terms.push_back(std::move(term));
      } else {
        if (!target->placement || *target->placement != InventoryPlacement::W1)
          throw std::runtime_error(
              "readOperatorInventory: --nn-table-w1 target is not W1");
        target->table = table;
        if (target->regulator.empty())
          target->regulator = table->regulator.empty() ? std::string("nn-table")
                                                       : table->regulator;
        if (target->source.empty())
          target->source = "nn-table";
      }
    }
    if (options.h0ManyBodyTerms)
      applyForceSetManyBodyOverride(inv, InventoryPlacement::H0,
                                    *options.h0ManyBodyTerms, "--term");
    if (options.w1ManyBodyTerms)
      applyForceSetManyBodyOverride(inv, InventoryPlacement::W1,
                                    *options.w1ManyBodyTerms, "--term-w1");
    if (options.noW1ThreeNf)
      inv.noW1ThreeNf = true;
    if (options.noW1FourNf)
      inv.noW1FourNf = true;
    applyW1DisableFlags(inv);
  } else if (options.forceSet || options.noW1ThreeNf || options.noW1FourNf ||
             options.nnTableW1Path || options.w1ManyBodyTerms) {
    throw std::runtime_error(
        "readOperatorInventory: force-set overrides require a force_set "
        "inventory");
  }
  validateInventory(inv);
  if (!inv.forceSet && inv.prescription == OrderingPrescription::TableDriven)
    (void)tablePotentialSetFromInventory(inv);
  return inv;
}
// Physics [eq:sep-pair-transform]: singlet/triplet <-> central/spin-spin.
SingletTripletStrengths singletTripletFromSpin(double cSpinIndependent,
                                               double cSpinSpin) {
  SingletTripletStrengths out;
  out.singlet = cSpinIndependent - 3.0 * cSpinSpin;
  out.triplet = cSpinIndependent + cSpinSpin;
  return out;
}

void spinFromSingletTriplet(double singlet, double triplet,
                            double &cSpinIndependent, double &cSpinSpin) {
  cSpinSpin = 0.25 * (triplet - singlet);
  cSpinIndependent = triplet - cSpinSpin;
}

double contactFromProjector(double projectorMev, double rangeFm) {
  if (!(rangeFm > 0.0) || !std::isfinite(rangeFm) ||
      !std::isfinite(projectorMev))
    throw std::invalid_argument(
        "contactFromProjector: range must be positive and finite");
  // Lambda = 2/R; C_0 = 4 pi (2/(pi Lambda^2))^(3/2) g = sqrt(2/pi) R^3 g.
  const double lambda = 2.0 / rangeFm;
  return 4.0 * kPi * std::pow(2.0 / (kPi * lambda * lambda), 1.5) *
         projectorMev;
}

double projectorFromContact(double contactMevFm3, double rangeFm) {
  if (!(rangeFm > 0.0) || !std::isfinite(rangeFm) ||
      !std::isfinite(contactMevFm3))
    throw std::invalid_argument(
        "projectorFromContact: range must be positive and finite");
  const double lambda = 2.0 / rangeFm;
  return contactMevFm3 /
         (4.0 * kPi * std::pow(2.0 / (kPi * lambda * lambda), 1.5));
}

PerturbativeSectorSpec
sectorSpecFromInventory(const OperatorInventory &inventory,
                        PerturbativeSectorSpec spec) {
  validateInventory(inventory);
  if (inventory.forceSet) {
    validateForceSetCapabilities(inventory, spec);
    ForceSetMaterialization material;
    switch (*inventory.forceSet) {
    case ForceSetId::Set0:
      material.set = ForceSetMaterialKind::Set0;
      break;
    case ForceSetId::Set1:
      material.set = ForceSetMaterialKind::Set1;
      break;
    case ForceSetId::Set2:
      material.set = ForceSetMaterialKind::Set2;
      break;
    }
    for (const InventoryTerm &term : inventory.terms) {
      const bool inH0 =
          term.placement && *term.placement == InventoryPlacement::H0;
      const bool inW1 =
          term.placement && *term.placement == InventoryPlacement::W1;
      if (term.kind == InventoryKind::NNCommon) {
        material.h0Pair = {term.label,   term.strength,  term.strength,
                           term.rangeFm, term.regulator, term.source};
      } else if (term.kind == InventoryKind::SeparablePair) {
        if (!term.singletStrengthMev || !term.tripletStrengthMev)
          throw std::logic_error(
              "sectorSpecFromInventory: SeparablePair lacks strengths");
        ForceSetPairMaterial pair{
            term.label,   *term.singletStrengthMev, *term.tripletStrengthMev,
            term.rangeFm, term.regulator,           term.source};
        if (inH0)
          material.h0Pair = std::move(pair);
        else if (inW1)
          material.w1Pair = std::move(pair);
      } else if (term.kind == InventoryKind::Scalar3NF ||
                 term.kind == InventoryKind::Model4NF) {
        ForceSetManyBodyMaterial body{
            term.label,     term.kind == InventoryKind::Scalar3NF ? 3 : 4,
            term.kappaFm2,  term.strength,
            term.regulator, term.source};
        if (inH0)
          material.h0ManyBody.push_back(std::move(body));
        else if (inW1)
          material.w1ManyBody.push_back(std::move(body));
      } else if (term.kind == InventoryKind::DerivativeContact) {
        if (!inW1)
          throw std::invalid_argument(
              "sectorSpecFromInventory: DerivativeContact must be in W1");
        material.w1Contacts.push_back({term.label, term.channel, term.strength,
                                       term.table, term.regulator,
                                       term.source});
      } else if (term.kind == InventoryKind::NNTablePotential) {
        if (!inW1)
          throw std::invalid_argument(
              "sectorSpecFromInventory: NNTablePotential must be in W1");
        if (!term.table)
          throw std::invalid_argument(
              "sectorSpecFromInventory: NNTablePotential needs a table");
        material.w1Table = ForceSetTableMaterial{term.label, term.table,
                                                 term.regulator, term.source};
      }
    }
    return materializeForceSet(material, spec);
  }

  // Scalar separable many-body H0 terms of the inventory (Scalar3NF body
  // rank 3, Model4NF body rank 4) must match spec.force.terms.
  std::vector<ForceTerm> expected;
  for (const InventoryTerm &term : inventory.terms) {
    if (!isIterated(term))
      continue;
    if (term.kind == InventoryKind::Scalar3NF)
      expected.push_back({3, term.kappaFm2, term.strength});
    else if (term.kind == InventoryKind::Model4NF)
      expected.push_back({4, term.kappaFm2, term.strength});
  }
  auto sameForceTerm = [](const ForceTerm &a, const ForceTerm &b) {
    return a.bodyRank == b.bodyRank && near(a.kappa, b.kappa) &&
           near(a.strengthMev, b.strengthMev);
  };
  bool manyBodyOk = spec.force.terms.size() == expected.size();
  if (manyBodyOk) {
    std::vector<bool> used(expected.size(), false);
    for (const ForceTerm &ft : spec.force.terms) {
      bool found = false;
      for (size_t i = 0; i < expected.size(); ++i)
        if (!used[i] && sameForceTerm(ft, expected[i])) {
          used[i] = true;
          found = true;
          break;
        }
      if (!found) {
        manyBodyOk = false;
        break;
      }
    }
  }
  if (!manyBodyOk)
    throw std::invalid_argument(
        "sectorSpecFromInventory: spec.force.terms does not match the H0 "
        "many-body terms of the inventory");

  if (inventory.forceSet) {
    const ForceSetId fs = *inventory.forceSet;
    const InventoryTerm *h0Pair = nullptr;
    for (const InventoryTerm &term : inventory.terms) {
      if (!isIterated(term))
        continue;
      if (term.kind == InventoryKind::SeparablePair) {
        h0Pair = &term;
        continue;
      }
      if (term.kind == InventoryKind::NNCommon)
        continue;
      if (term.kind == InventoryKind::Scalar3NF ||
          term.kind == InventoryKind::Model4NF)
        continue; // matched against spec.force.terms above
      throw std::invalid_argument("sectorSpecFromInventory: H0 term '" +
                                  term.label + "' (" + kindName(term.kind) +
                                  ") is not supported in the force-set H0");
    }
    if (fs == ForceSetId::Set2) {
      if (spec.force.kind != "spin-local" || spec.force.strengthMev != 0.0 ||
          spec.force.spinMev != 0.0)
        throw std::invalid_argument(
            "sectorSpecFromInventory: the Set-2 H0 needs the zero-strength "
            "spin-local basis force (strengthMev = spinMev = 0); the NN "
            "force comes from the H0 SeparablePair term");
      if (h0Pair == nullptr)
        throw std::logic_error("sectorSpecFromInventory: missing H0 pair");
      SeparablePairForce sep;
      sep.singletMev = *h0Pair->singletStrengthMev;
      sep.singletRangeFm = h0Pair->rangeFm;
      sep.tripletMev = *h0Pair->tripletStrengthMev;
      sep.tripletRangeFm = h0Pair->rangeFm;
      validateSeparablePairForce(sep);
      spec.separableH0 = sep;
    } else {
      // Set 0/1: SU(4) common separable Gaussian 2NF with equal singlet and
      // triplet strengths/ranges at the NNCommon strength/range. The
      // fixture/spec force is the zero-strength spin-local basis force.
      if (spec.force.kind != "spin-local" || spec.force.strengthMev != 0.0 ||
          spec.force.spinMev != 0.0 || !std::isfinite(spec.force.rangeFm) ||
          !(spec.force.rangeFm > 0.0))
        throw std::invalid_argument(
            "sectorSpecFromInventory: the Set-0/1 H0 needs the zero-strength "
            "spin-local basis force (strengthMev = spinMev = 0)");
      const InventoryTerm *nn = nullptr;
      for (const InventoryTerm &term : inventory.terms)
        if (isIterated(term) && term.kind == InventoryKind::NNCommon)
          nn = &term;
      if (nn == nullptr)
        throw std::logic_error(
            "sectorSpecFromInventory: missing NNCommon term");
      SeparablePairForce sep;
      sep.singletMev = nn->strength;
      sep.singletRangeFm = nn->rangeFm;
      sep.tripletMev = nn->strength;
      sep.tripletRangeFm = nn->rangeFm;
      validateSeparablePairForce(sep);
      spec.separableH0 = sep;
    }
  } else if (inventory.prescription == OrderingPrescription::SU4Study) {
    if (spec.separableH0)
      throw std::invalid_argument(
          "sectorSpecFromInventory: the SU(4) study inventory does not use "
          "the separable singlet/triplet H0 (separableH0)");
    const InventoryTerm *nn = nullptr;
    for (const InventoryTerm &term : inventory.terms) {
      if (!isIterated(term))
        continue;
      if (term.kind == InventoryKind::NNCommon) {
        nn = &term;
        continue;
      }
      if (term.kind == InventoryKind::Scalar3NF ||
          term.kind == InventoryKind::Model4NF)
        continue; // matched against spec.force.terms above
      throw std::invalid_argument("sectorSpecFromInventory: H0 term '" +
                                  term.label + "' (" + kindName(term.kind) +
                                  ") is not supported in the SU(4)-study H0");
    }
    if (nn == nullptr)
      throw std::logic_error("sectorSpecFromInventory: missing NNCommon term");
    if (spec.force.spinMev != 0.0)
      throw std::invalid_argument(
          "sectorSpecFromInventory: the SU(4) study H0 needs spinMev = 0 "
          "(common NN strength)");
    if (!near(spec.force.strengthMev, nn->strength) ||
        !near(spec.force.rangeFm, nn->rangeFm))
      throw std::invalid_argument(
          "sectorSpecFromInventory: H0 force strength/range does not match "
          "inventory term '" +
          nn->label + "'");
  } else if (inventory.prescription == OrderingPrescription::PPIInspired) {
    if (spec.force.strengthMev != 0.0 || spec.force.spinMev != 0.0)
      throw std::invalid_argument(
          "sectorSpecFromInventory: the PPI-inspired H0 needs the "
          "zero-strength spin-local basis-scale force (strengthMev = "
          "spinMev = 0); the NN force comes from the separable H0 terms");
    const InventoryTerm *singlet = nullptr;
    const InventoryTerm *triplet = nullptr;
    for (const InventoryTerm &term : inventory.terms) {
      if (term.kind == InventoryKind::NNSinglet)
        singlet = &term;
      else if (term.kind == InventoryKind::NNTriplet)
        triplet = &term;
      else if (isIterated(term) && term.kind != InventoryKind::Scalar3NF &&
               term.kind != InventoryKind::Model4NF)
        throw std::invalid_argument("sectorSpecFromInventory: H0 term '" +
                                    term.label + "' (" + kindName(term.kind) +
                                    ") is not part of the PPI-inspired H0");
    }
    if (singlet == nullptr || triplet == nullptr)
      throw std::logic_error(
          "sectorSpecFromInventory: missing separable NN H0 terms");
    SeparablePairForce sep;
    sep.singletMev = singlet->strength;
    sep.singletRangeFm = singlet->rangeFm;
    sep.tripletMev = triplet->strength;
    sep.tripletRangeFm = triplet->rangeFm;
    spec.separableH0 = sep;
  } else {
    // P6d-2 (R58): table-driven H0. The H0 table comes from the designated
    // NNTablePotential terms (validated as a set); the fixture supplies only
    // the zero-strength spin-local basis scale, and H0 may carry scalar 3NF
    // terms matched against spec.force.terms above.
    if (spec.separableH0)
      throw std::invalid_argument(
          "sectorSpecFromInventory: the table-driven H0 does not use "
          "separableH0");
    if (spec.force.kind != "spin-local" || spec.force.strengthMev != 0.0 ||
        spec.force.spinMev != 0.0)
      throw std::invalid_argument(
          "sectorSpecFromInventory: the table-driven H0 needs the "
          "zero-strength spin-local basis-scale force (strengthMev = "
          "spinMev = 0); the NN force comes from the H0 table");
    if (!std::isfinite(spec.force.rangeFm) || !(spec.force.rangeFm > 0.0))
      throw std::invalid_argument(
          "sectorSpecFromInventory: the table-driven H0 needs a positive "
          "basis-scale range");
    for (const InventoryTerm &term : inventory.terms) {
      if (!isIterated(term))
        continue;
      if (term.kind == InventoryKind::Scalar3NF ||
          term.kind == InventoryKind::NNTablePotential)
        continue;
      throw std::invalid_argument("sectorSpecFromInventory: H0 term '" +
                                  term.label + "' (" + kindName(term.kind) +
                                  ") is not supported in the table-driven H0");
    }
    spec.tables = std::make_shared<TablePotentialSet>(
        tablePotentialSetFromInventory(inventory));
  }

  std::vector<SectorOperatorGroup> w1, w2;
  for (const InventoryTerm &term : inventory.terms) {
    if (isIterated(term))
      continue;
    if (term.kind == InventoryKind::NNTablePotential)
      continue; // table pieces are appended by buildPerturbativeSystem
    InventoryKind baseKind = term.kind;
    const InventoryTerm *shiftBase = nullptr;
    if (term.kind == InventoryKind::FittedShift) {
      shiftBase = findTerm(inventory, term.shifts);
      baseKind = shiftBase->kind;
    }
    SectorOperatorGroup group;
    if (term.kind == InventoryKind::Scalar3NF ||
        term.kind == InventoryKind::Model4NF) {
      group.name = term.label;
      group.operatorId = operatorId(term);
      group.manyBodyTerms.push_back(
          {term.kind == InventoryKind::Scalar3NF ? 3 : 4, term.kappaFm2,
           term.strength});
    } else if (term.kind == InventoryKind::SeparablePair) {
      group.name = term.label;
      std::ostringstream id;
      id.precision(12);
      id << "inventory|" << term.label << "|" << term.source << "|"
         << term.regulator << "|gs=" << formatDouble(*term.singletStrengthMev)
         << ",gt=" << formatDouble(*term.tripletStrengthMev)
         << ",R=" << formatDouble(term.rangeFm);
      group.operatorId = id.str();
      SeparablePairForce sep;
      sep.singletMev = *term.singletStrengthMev;
      sep.singletRangeFm = term.rangeFm;
      sep.tripletMev = *term.tripletStrengthMev;
      sep.tripletRangeFm = term.rangeFm;
      validateSeparablePairForce(sep);
      group.separablePair = sep;
    } else if (term.kind == InventoryKind::FittedShift &&
               (baseKind == InventoryKind::Scalar3NF ||
                baseKind == InventoryKind::Model4NF)) {
      // Perturbative many-body coupling shift: same projector kappa as the
      // base term, delta strength carried by the shift term. A zero shift
      // kappaFm2 inherits the base value (legacy inventories).
      group.name = term.label;
      group.operatorId = operatorId(term);
      const double kappa =
          term.kappaFm2 > 0.0 ? term.kappaFm2 : shiftBase->kappaFm2;
      group.manyBodyTerms.push_back(
          {baseKind == InventoryKind::Scalar3NF ? 3 : 4, kappa, term.strength});
    } else if (baseKind == InventoryKind::OPE ||
               baseKind == InventoryKind::DerivativeContact) {
      group = makeGroup(term, baseKind);
    } else if (baseKind == InventoryKind::NNSinglet ||
               baseKind == InventoryKind::NNTriplet) {
      // Fitted shift of the separable NN coupling: a pair term on the
      // shift's attached unit separable table in the matching (1S0 or 3S1)
      // block.
      if (!term.table)
        throw std::invalid_argument(
            "sectorSpecFromInventory: separable NN shift '" + term.label +
            "' needs an attached unit NNTable");
      const NNTable &table = *term.table;
      group.name = term.label;
      group.operatorId = operatorId(term);
      if (baseKind == InventoryKind::NNSinglet)
        group.pairTerms = {{&table.s1s0, 0, 0, 1, term.strength, &table}};
      else
        group.pairTerms = {{&table.s3s1, 0, 1, 0, term.strength, &table}};
    } else {
      throw std::invalid_argument(
          "sectorSpecFromInventory: term '" + term.label + "' (" +
          kindName(term.kind) + " of " + kindName(baseKind) +
          ") needs a many-body / separable perturbation source that is not "
          "available in the explicit-sector driver (O33)");
    }
    if (*term.placement == InventoryPlacement::W1)
      w1.push_back(std::move(group));
    else
      w2.push_back(std::move(group));
  }
  spec.w1 = std::move(w1);
  spec.w2 = std::move(w2);
  return spec;
}

} // namespace gausscode
