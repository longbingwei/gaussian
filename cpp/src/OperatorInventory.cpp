// P6c-2a operator inventory: ordering defaults and validation, the
// canonical ordering record, C0/projector conversions and the translation
// into the explicit-sector perturbation driver (plan sec. 7; O33).
#include "gausscode/OperatorInventory.h"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace gausscode {

namespace {

constexpr double kPi = 3.14159265358979323846264338327950288;

bool near(double a, double b) {
  return std::fabs(a - b) <=
         1e-12 * std::max({1.0, std::fabs(a), std::fabs(b)});
}

std::string kindName(InventoryKind kind) {
  switch (kind) {
  case InventoryKind::NNCommon:
    return "NNCommon";
  case InventoryKind::NNSinglet:
    return "NNSinglet";
  case InventoryKind::NNTriplet:
    return "NNTriplet";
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
  } else if (term.channel == "SD") {
    group.tensorTerms = {{&table.sd, 0, 2, 1, 1, 0, term.strength, &table},
                         {&table.ds, 2, 0, 1, 1, 0, term.strength, &table}};
  } else {
    throw std::invalid_argument(
        "sectorSpecFromInventory: term '" + term.label +
        "' uses the 3P0 contact, which needs L=1 channels; not available in "
        "the explicit-sector driver (O33)");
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

std::string orderName(int order) {
  switch (order) {
  case 0:
    return "LO";
  case 1:
    return "NLO";
  case 2:
    return "N2LO";
  }
  throw std::invalid_argument("unknown EFT order label");
}

void applyOrdering(OperatorInventory &inventory) {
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
    case InventoryKind::Model4NF:
      term.placement = inventory.prescription == OrderingPrescription::SU4Study
                           ? InventoryPlacement::H0
                           : InventoryPlacement::W1;
      break;
    case InventoryKind::OPE:
    case InventoryKind::DerivativeContact:
    case InventoryKind::FittedShift:
      term.placement =
          term.order >= 2 ? InventoryPlacement::W2 : InventoryPlacement::W1;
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

void validateInventory(const OperatorInventory &inventory) {
  for (size_t i = 0; i < inventory.terms.size(); ++i) {
    const InventoryTerm &term = inventory.terms[i];
    if (term.label.empty())
      throw std::invalid_argument("operator inventory: term needs a label");
    for (size_t j = 0; j < i; ++j)
      if (inventory.terms[j].label == term.label)
        throw std::invalid_argument("operator inventory: duplicate label '" +
                                    term.label + "'");
  }

  int nnCommon = 0, nnSinglet = 0, nnTriplet = 0, scalar3 = 0, model4 = 0;
  std::vector<std::string> keys;
  std::vector<std::string> shiftKeys;
  for (const InventoryTerm &term : inventory.terms) {
    const std::string id = "operator inventory: term '" + term.label + "' ";
    if (!term.placement)
      throw std::invalid_argument(
          id + "has no placement (call applyOrdering or set it)");
    const InventoryPlacement p = *term.placement;
    if (term.order < 0 || term.order > 2)
      throw std::invalid_argument(id + "has an invalid order label");
    if (!std::isfinite(term.strength) || !std::isfinite(term.rangeFm) ||
        !std::isfinite(term.kappaFm2) || term.rangeFm < 0.0 ||
        term.kappaFm2 < 0.0)
      throw std::invalid_argument(id + "has invalid strength/range/kappa");
    if (term.regulator.empty() || term.source.empty())
      throw std::invalid_argument(id + "needs regulator and source provenance");
    const bool perturbative = p != InventoryPlacement::H0;
    switch (term.kind) {
    case InventoryKind::NNCommon:
      if (perturbative || term.order != 0 || !(term.rangeFm > 0.0))
        throw std::invalid_argument(
            id + "(NNCommon) must be an LO (order 0) H0 term with rangeFm > 0");
      ++nnCommon;
      break;
    case InventoryKind::NNSinglet:
      if (perturbative || term.order != 0 || !(term.rangeFm > 0.0))
        throw std::invalid_argument(
            id +
            "(NNSinglet) must be an LO (order 0) H0 term with rangeFm > 0");
      ++nnSinglet;
      break;
    case InventoryKind::NNTriplet:
      if (perturbative || term.order != 0 || !(term.rangeFm > 0.0))
        throw std::invalid_argument(
            id +
            "(NNTriplet) must be an LO (order 0) H0 term with rangeFm > 0");
      ++nnTriplet;
      break;
    case InventoryKind::Scalar3NF:
      if (perturbative || term.order != 0 || !(term.kappaFm2 > 0.0))
        throw std::invalid_argument(
            id +
            "(Scalar3NF) must be an LO (order 0) H0 term with kappaFm2 > 0");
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
      if (term.channel != "central" && term.channel != "tensor")
        throw std::invalid_argument(
            id + "(OPE) needs channel \"central\" or \"tensor\"");
      break;
    case InventoryKind::DerivativeContact:
      if (!perturbative)
        throw std::invalid_argument(
            id + "(DerivativeContact) must be placed in W1 or W2");
      if (term.channel != "1S0" && term.channel != "3S1" &&
          term.channel != "3P0" && term.channel != "SD")
        throw std::invalid_argument(
            id + "(DerivativeContact) needs channel 1S0, 3S1, 3P0 or SD");
      if (term.order < 1)
        throw std::invalid_argument(id +
                                    "(DerivativeContact) must have order >= 1");
      break;
    case InventoryKind::FittedShift: {
      if (!perturbative)
        throw std::invalid_argument(id +
                                    "(FittedShift) must be placed in W1 or W2");
      if (term.order < 1)
        throw std::invalid_argument(id + "(FittedShift) must have order >= 1");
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
      if (!(base->order < term.order))
        throw std::invalid_argument(
            id + "(FittedShift) must be at a higher order than its shifted "
                 "term");
      if (!base->fitted)
        throw std::invalid_argument(
            id + "(FittedShift) shifts a term that is not marked fitted");
      if (base->channel != term.channel)
        throw std::invalid_argument(
            id + "(FittedShift) channel differs from its shifted term");
      const std::string skey = term.shifts + "|" + term.channel + "|" +
                               std::to_string(term.order) + "|" +
                               placementName(p);
      for (const std::string &k : shiftKeys)
        if (k == skey)
          throw std::invalid_argument(
              id + "double counting: a FittedShift of '" + term.shifts +
              "' at order " + orderName(term.order) + " is already in " +
              placementName(p));
      shiftKeys.push_back(skey);
      break;
    }
    }
    const std::string key =
        kindName(term.kind) + "|" + term.channel + "|" +
        (term.kind == InventoryKind::FittedShift ? term.shifts : "") + "|" +
        std::to_string(term.order);
    for (const std::string &k : keys)
      if (k == key)
        throw std::invalid_argument(
            id + "double counting: the same operator (kind, channel, order) "
                 "is already present");
    keys.push_back(key);
  }

  if (inventory.prescription == OrderingPrescription::SU4Study) {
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
  } else {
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
  }
}

bool isIterated(const InventoryTerm &term) {
  return term.placement && *term.placement == InventoryPlacement::H0;
}

std::string orderingRecord(const OperatorInventory &inventory) {
  validateInventory(inventory);
  auto list = [&](InventoryPlacement placement) {
    std::vector<std::string> entries;
    for (const InventoryTerm &term : inventory.terms)
      if (term.placement == placement)
        entries.push_back(term.label + "(" + orderName(term.order) + ")");
    std::sort(entries.begin(), entries.end());
    if (entries.empty())
      return std::string("none");
    std::string text = entries[0];
    for (size_t i = 1; i < entries.size(); ++i)
      text += "," + entries[i];
    return text;
  };
  std::string four = "none";
  bool haveW2 = false;
  for (const InventoryTerm &term : inventory.terms) {
    if (term.kind == InventoryKind::Model4NF)
      four = placementName(*term.placement);
    if (term.placement == InventoryPlacement::W2)
      haveW2 = true;
  }
  return "prescription=" + prescriptionName(inventory.prescription) +
         "; iterated=" + list(InventoryPlacement::H0) +
         "; w1=" + list(InventoryPlacement::W1) +
         "; w2=" + list(InventoryPlacement::W2) + "; 4nf=" + four +
         "; iteration=" + (haveW2 ? "W1+W2" : "W1-only");
}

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

  // Scalar separable many-body H0 terms of the inventory (Scalar3NF body
  // rank 3, Model4NF body rank 4) must match spec.force.terms (1-based
  // ForceTerm order label).
  std::vector<ForceTerm> expected;
  for (const InventoryTerm &term : inventory.terms) {
    if (!isIterated(term))
      continue;
    if (term.kind == InventoryKind::Scalar3NF)
      expected.push_back({3, term.kappaFm2, term.strength, term.order + 1});
    else if (term.kind == InventoryKind::Model4NF)
      expected.push_back({4, term.kappaFm2, term.strength, term.order + 1});
  }
  auto sameForceTerm = [](const ForceTerm &a, const ForceTerm &b) {
    return a.bodyRank == b.bodyRank && a.order == b.order &&
           near(a.kappa, b.kappa) && near(a.strengthMev, b.strengthMev);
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

  if (inventory.prescription == OrderingPrescription::SU4Study) {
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
  } else {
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
  }

  std::vector<SectorOperatorGroup> w1, w2;
  for (const InventoryTerm &term : inventory.terms) {
    if (isIterated(term))
      continue;
    const std::string where = placementName(*term.placement);
    if (term.kind == InventoryKind::Model4NF)
      throw std::invalid_argument(
          "sectorSpecFromInventory: model 4NF term '" + term.label + "' in " +
          where +
          " needs a many-body perturbation source; not available in the "
          "explicit-sector driver (O33)");
    InventoryKind baseKind = term.kind;
    if (term.kind == InventoryKind::FittedShift) {
      const InventoryTerm *base = findTerm(inventory, term.shifts);
      baseKind = base->kind;
    }
    SectorOperatorGroup group;
    if (baseKind == InventoryKind::OPE ||
        baseKind == InventoryKind::DerivativeContact) {
      group = makeGroup(term, baseKind);
    } else if (baseKind == InventoryKind::NNSinglet ||
               baseKind == InventoryKind::NNTriplet) {
      // Order-specific fitted shift of the LO separable NN coupling: a pair
      // term on the shift's attached unit separable table in the matching
      // (1S0 or 3S1) block.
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
