// Neutral Set 0/1/2 force-set materialization seam: shared by the cgv1
// operator-inventory translator and the cgv2 F3 adapter.
#include "gausscode/ForceSetMaterialize.h"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "gausscode/Csv.h"
#include "gausscode/Interaction.h"
#include "gausscode/TablePotential.h"

namespace gausscode {
namespace {

bool near(double a, double b) {
  return std::fabs(a - b) <=
         1e-12 * std::max({1.0, std::fabs(a), std::fabs(b)});
}

std::string materialOperatorId(const std::string &label,
                               const std::string &source,
                               const std::string &regulator, double strength) {
  std::ostringstream os;
  os.precision(12);
  os << "inventory|" << label << "|" << source << "|" << regulator
     << "|g=" << strength;
  return os.str();
}

std::string pairOperatorId(const ForceSetPairMaterial &pair) {
  std::ostringstream id;
  id.precision(12);
  id << "inventory|" << pair.label << "|" << pair.source << "|"
     << pair.regulator << "|gs=" << formatDouble(pair.singletMev)
     << ",gt=" << formatDouble(pair.tripletMev);
  if (near(pair.singletRangeFm, pair.tripletRangeFm))
    id << ",R=" << formatDouble(pair.singletRangeFm);
  else
    id << ",Rs=" << formatDouble(pair.singletRangeFm)
       << ",Rt=" << formatDouble(pair.tripletRangeFm);
  return id.str();
}

void validatePair(const ForceSetPairMaterial &pair, const char *what) {
  if (pair.label.empty())
    throw std::invalid_argument(std::string("materializeForceSet: ") + what +
                                " needs a label");
  if (!std::isfinite(pair.singletMev) || !std::isfinite(pair.tripletMev) ||
      !std::isfinite(pair.singletRangeFm) || !(pair.singletRangeFm > 0.0) ||
      !std::isfinite(pair.tripletRangeFm) || !(pair.tripletRangeFm > 0.0))
    throw std::invalid_argument(
        std::string("materializeForceSet: ") + what +
        " needs finite strengths and positive singlet/triplet ranges");
}

void validateManyBody(const ForceSetManyBodyMaterial &body, const char *what) {
  if (body.label.empty())
    throw std::invalid_argument(std::string("materializeForceSet: ") + what +
                                " needs a label");
  if (body.bodyRank != 3 && body.bodyRank != 4)
    throw std::invalid_argument(std::string("materializeForceSet: ") + what +
                                " body rank must be 3 or 4");
  if (!std::isfinite(body.kappaFm2) || !(body.kappaFm2 > 0.0) ||
      !std::isfinite(body.strengthMev))
    throw std::invalid_argument(std::string("materializeForceSet: ") + what +
                                " needs kappa_fm2 > 0 and finite strength");
}

bool sameForceTerm(const ForceTerm &a, const ForceTerm &b) {
  return a.bodyRank == b.bodyRank && near(a.kappa, b.kappa) &&
         near(a.strengthMev, b.strengthMev);
}

} // namespace

PerturbativeSectorSpec
materializeForceSet(const ForceSetMaterialization &material,
                    PerturbativeSectorSpec spec) {
  // Set 0/1/2 has no table-driven H0, base NN table, separablePair base
  // field or Stage B iterateTensor; reject contaminated run configuration
  // here so both the cgv1 translator and cgv2 adapter share the guard.
  if (spec.tables)
    throw std::invalid_argument(
        "materializeForceSet: base run tables are not supported by the "
        "Set 0/1/2 materialization");
  if (spec.iterateTensor)
    throw std::invalid_argument(
        "materializeForceSet: Stage B iterateTensor is not supported by the "
        "Set 0/1/2 materialization");
  if (spec.force.nn || !spec.force.nnTable.empty())
    throw std::invalid_argument(
        "materializeForceSet: base run NN table is not supported by the "
        "Set 0/1/2 materialization");
  if (spec.force.separablePair)
    throw std::invalid_argument(
        "materializeForceSet: base run separable pair is not supported by the "
        "Set 0/1/2 materialization");
  // H0 many-body terms must match the run spec's force contributions.
  std::vector<ForceTerm> expected;
  expected.reserve(material.h0ManyBody.size());
  for (const ForceSetManyBodyMaterial &body : material.h0ManyBody) {
    validateManyBody(body, "H0 many-body");
    expected.push_back({body.bodyRank, body.kappaFm2, body.strengthMev});
  }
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
        "materializeForceSet: spec.force.terms does not match the H0 "
        "many-body terms of the force set");

  // H0 pair force and the required zero-strength spin-local basis force.
  validatePair(material.h0Pair, "H0 pair");
  if (material.set == ForceSetMaterialKind::Set2) {
    if (spec.force.kind != "spin-local" || spec.force.strengthMev != 0.0 ||
        spec.force.spinMev != 0.0)
      throw std::invalid_argument(
          "materializeForceSet: the Set-2 H0 needs the zero-strength "
          "spin-local basis force (strengthMev = spinMev = 0); the NN force "
          "comes from the H0 SeparablePair contribution");
    SeparablePairForce sep;
    sep.singletMev = material.h0Pair.singletMev;
    sep.singletRangeFm = material.h0Pair.singletRangeFm;
    sep.tripletMev = material.h0Pair.tripletMev;
    sep.tripletRangeFm = material.h0Pair.tripletRangeFm;
    validateSeparablePairForce(sep);
    spec.separableH0 = sep;
  } else {
    if (spec.force.kind != "spin-local" || spec.force.strengthMev != 0.0 ||
        spec.force.spinMev != 0.0 || !std::isfinite(spec.force.rangeFm) ||
        !(spec.force.rangeFm > 0.0))
      throw std::invalid_argument(
          "materializeForceSet: the Set-0/1 H0 needs the zero-strength "
          "spin-local basis force (strengthMev = spinMev = 0)");
    if (!near(material.h0Pair.singletMev, material.h0Pair.tripletMev) ||
        !near(material.h0Pair.singletRangeFm, material.h0Pair.tripletRangeFm))
      throw std::invalid_argument(
          "materializeForceSet: Set 0/1 common H0 pair needs equal singlet "
          "and triplet strengths and ranges");
    SeparablePairForce sep;
    sep.singletMev = material.h0Pair.singletMev;
    sep.singletRangeFm = material.h0Pair.singletRangeFm;
    sep.tripletMev = material.h0Pair.singletMev;
    sep.tripletRangeFm = material.h0Pair.singletRangeFm;
    validateSeparablePairForce(sep);
    spec.separableH0 = sep;
  }

  // W1 operator groups in cgv1 force-set order: pair, contacts, many-body.
  validatePair(material.w1Pair, "W1 pair");
  std::vector<SectorOperatorGroup> w1;
  {
    SectorOperatorGroup group;
    group.name = material.w1Pair.label;
    group.operatorId = pairOperatorId(material.w1Pair);
    SeparablePairForce sep;
    sep.singletMev = material.w1Pair.singletMev;
    sep.singletRangeFm = material.w1Pair.singletRangeFm;
    sep.tripletMev = material.w1Pair.tripletMev;
    sep.tripletRangeFm = material.w1Pair.tripletRangeFm;
    validateSeparablePairForce(sep);
    group.separablePair = sep;
    w1.push_back(std::move(group));
  }
  for (const ForceSetContactMaterial &contact : material.w1Contacts) {
    if (contact.label.empty())
      throw std::invalid_argument(
          "materializeForceSet: W1 contact needs a label");
    if (!contact.table)
      throw std::invalid_argument(
          "materializeForceSet: W1 contact needs an attached NNTable");
    if (!std::isfinite(contact.strengthMev))
      throw std::invalid_argument(
          "materializeForceSet: W1 contact strength must be finite");
    SectorOperatorGroup group;
    group.name = contact.label;
    group.operatorId = materialOperatorId(
        contact.label, contact.source, contact.regulator, contact.strengthMev);
    const NNTable &table = *contact.table;
    if (contact.channel == "1S0") {
      if (table.s1s0.empty())
        throw std::invalid_argument("materializeForceSet: W1 contact '" +
                                    contact.label + "' table has no 1S0 block");
      group.pairTerms = {{&table.s1s0, 0, 0, 1, contact.strengthMev, &table}};
    } else if (contact.channel == "3S1") {
      if (table.s3s1.empty())
        throw std::invalid_argument("materializeForceSet: W1 contact '" +
                                    contact.label + "' table has no 3S1 block");
      group.pairTerms = {{&table.s3s1, 0, 1, 0, contact.strengthMev, &table}};
    } else {
      throw std::invalid_argument(
          "materializeForceSet: W1 contact channel must be 1S0 or 3S1");
    }
    w1.push_back(std::move(group));
  }
  for (const ForceSetManyBodyMaterial &body : material.w1ManyBody) {
    validateManyBody(body, "W1 many-body");
    SectorOperatorGroup group;
    group.name = body.label;
    group.operatorId = materialOperatorId(body.label, body.source,
                                          body.regulator, body.strengthMev);
    group.manyBodyTerms.push_back(
        {body.bodyRank, body.kappaFm2, body.strengthMev});
    w1.push_back(std::move(group));
  }
  spec.w1 = std::move(w1);
  spec.w2.clear();

  // Set-1 standalone W1 table source; Sets 0/2 have no table.
  spec.tableW1.reset();
  if (material.set == ForceSetMaterialKind::Set1) {
    if (!material.w1Table || !material.w1Table->table)
      throw std::invalid_argument(
          "materializeForceSet: Set 1 needs one W1 NNTablePotential table");
    auto source = std::make_shared<TableW1Source>();
    source->label = material.w1Table->label;
    source->table = material.w1Table->table;
    source->pieces = TablePieces::Incremental;
    source->coverage = tableCoverage(*material.w1Table->table);
    spec.tableW1 = std::move(source);
  } else if (material.w1Table) {
    throw std::invalid_argument(
        "materializeForceSet: Set 0/2 does not use a W1 table");
  }
  return spec;
}

} // namespace gausscode
