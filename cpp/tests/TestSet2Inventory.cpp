// O44 split 2: Set-2 inventory schema (separable H0 pair model), reader and
// record/CSV provenance gates.
#include "SetInventoryHelpers.h"

#include <filesystem>
#include <fstream>
#include <memory>
#include <string>

using namespace gausscode;
using namespace set_test;

namespace {

OperatorInventory set2Inventory() {
  OperatorInventory inv;
  inv.forceSet = ForceSetId::Set2;
  inv.h0Model = H0Model::SeparableSingletTriplet;
  inv.parameterSet = "set2-v1";
  auto table = tinyTable();
  inv.terms.push_back(
      pairTerm("pair-h0", InventoryPlacement::H0, -20.0, -11.0, 2.0));
  inv.terms.push_back(
      pairTerm("pair-w1", InventoryPlacement::W1, -15.0, -7.0, 1.7));
  inv.terms.push_back(contactTerm("c1s0-w1", "1S0", -0.4, table));
  inv.terms.push_back(contactTerm("c3s1-w1", "3S1", -0.4, table));
  inv.terms.push_back(contactTerm("csd-w1", "SD", 0.2, table));
  inv.terms.push_back(manyBodyTerm("3nf-w1", InventoryKind::Scalar3NF,
                                   InventoryPlacement::W1, 2.0, -4.0));
  inv.terms.push_back(manyBodyTerm("4nf-w1", InventoryKind::Model4NF,
                                   InventoryPlacement::W1, 1.4, 1.5));
  return inv;
}

std::string set2Text(const std::string &extra = "") {
  return "gausscode operator inventory v1\n"
         "force_set = 2\n"
         "parameter_set = set2-v1\n"
         "h0_model = separable-singlet-triplet\n"
         "term label=pair-h0 kind=SeparablePair placement=H0 "
         "singlet_strength=-20.0 triplet_strength=-11.0 range_fm=2.0 "
         "regulator=separable source=test\n"
         "term label=pair-w1 kind=SeparablePair placement=W1 "
         "singlet_strength=-15.0 triplet_strength=-7.0 range_fm=1.7 "
         "regulator=separable source=test\n"
         "term label=c1s0-w1 kind=DerivativeContact channel=1S0 placement=W1 "
         "strength=-0.4 regulator=gaussian2:Lambda=600MeV "
         "source=analytic-contacts table=unit.txt\n"
         "term label=c3s1-w1 kind=DerivativeContact channel=3S1 placement=W1 "
         "strength=-0.4 regulator=gaussian2:Lambda=600MeV "
         "source=analytic-contacts table=unit.txt\n"
         "term label=csd-w1 kind=DerivativeContact channel=SD placement=W1 "
         "strength=0.2 regulator=gaussian2:Lambda=600MeV "
         "source=analytic-contacts table=unit.txt\n"
         "term label=3nf-w1 kind=Scalar3NF placement=W1 kappa_fm2=2.0 "
         "strength=-4.0 regulator=none source=model\n"
         "term label=4nf-w1 kind=Model4NF placement=W1 kappa_fm2=1.4 "
         "strength=1.5 regulator=none source=model\n" +
         extra;
}

} // namespace

int main() {
  const std::string modelRecord =
      "force_set=2; h0_model=separable-singlet-triplet; "
      "iterated=pair-h0; "
      "w1=3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,csd-w1,pair-w1; w2=none; "
      "3nf=W1; 4nf=W1; iteration=W1-only";
  const std::string pairH0 = "singlet:-20.0,triplet:-11.0,range:2.0";
  const std::string pairW1 = "singlet:-15.0,triplet:-7.0,range:1.7";

  // 1. Struct validation and records.
  {
    OperatorInventory inv = set2Inventory();
    validateInventory(inv);
    CHECK(forceSetName(ForceSetId::Set2) == "2");
    const OrderingSummary summary = orderingSummary(inv);
    CHECK(summary.forceSet == "2");
    CHECK(summary.h0Model == "separable-singlet-triplet");
    CHECK(summary.prescription.empty());
    CHECK(summary.iterated == "pair-h0");
    CHECK(summary.w1 == "3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,csd-w1,pair-w1");
    CHECK(orderingRecord(inv) == modelRecord);
    CHECK(summary.str() == modelRecord);
    CHECK(summary.compact() ==
          "force_set=2;h0_model=separable-singlet-triplet;"
          "iterated=pair-h0;"
          "w1=3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,csd-w1,pair-w1;"
          "w2=none;3nf=W1;4nf=W1;iteration=W1-only");
    CHECK(pairForceRecord(inv, InventoryPlacement::H0) == pairH0);
    CHECK(pairForceRecord(inv, InventoryPlacement::W1) == pairW1);

    // Record/CSV row columns.
    PerturbativeRow row;
    row.system = "deuteron";
    row.channel = "1S0";
    row.prescription = summary.prescription;
    row.fourNf = summary.fourNf;
    row.iteration = summary.iteration;
    row.forceSet = summary.forceSet;
    row.h0Model = summary.h0Model;
    row.parameterSet = inv.parameterSet;
    row.threeNf = summary.threeNf;
    row.pairH0 = pairForceRecord(inv, InventoryPlacement::H0);
    row.pairW1 = pairForceRecord(inv, InventoryPlacement::W1);
    checkForceSetColumns(row, "2", "separable-singlet-triplet", "set2-v1", "W1",
                         "W1", pairH0, pairW1);
    checkForceSetCsvColumns(row, "2", "separable-singlet-triplet", "set2-v1",
                            "W1", "W1", pairH0, pairW1);
  }

  // 2. Reader: vc/vsigma H0 pair, disable flags, rejections.
  {
    const fs::path dir = tempDir("set2_inventory");
    writeNNTable((dir / "unit.txt").string(), *tinyTable());
    writeFile(dir / "set2.inv", set2Text());
    const OperatorInventory read =
        readOperatorInventory((dir / "set2.inv").string());
    CHECK(read.forceSet && *read.forceSet == ForceSetId::Set2);
    CHECK(read.h0Model && *read.h0Model == H0Model::SeparableSingletTriplet);
    CHECK(read.parameterSet == "set2-v1");
    CHECK(orderingRecord(read) == modelRecord);

    // H0 pair may be supplied as vc/vsigma and is stored canonically.
    std::string vcText = set2Text();
    const std::string from = "singlet_strength=-20.0 triplet_strength=-11.0 ";
    const size_t pos = vcText.find(from);
    CHECK(pos != std::string::npos);
    vcText.replace(pos, from.size(), "vc=-12.0 vsigma=-2.5 ");
    writeFile(dir / "set2_vc.inv", vcText);
    const OperatorInventory vc =
        readOperatorInventory((dir / "set2_vc.inv").string());
    CHECK(pairForceRecord(vc, InventoryPlacement::H0) ==
          "singlet:-4.5,triplet:-14.5,range:2.0");

    // A=2-style inventory with no W1 many-body terms via both disable flags.
    std::string deuteronText = "gausscode operator inventory v1\n"
                               "force_set = 2\n"
                               "parameter_set = set2-deuteron\n"
                               "h0_model = separable-singlet-triplet\n"
                               "term label=pair-h0 kind=SeparablePair "
                               "placement=H0 singlet_strength=-20.0 "
                               "triplet_strength=-11.0 range_fm=2.0 "
                               "regulator=separable source=test\n"
                               "term label=pair-w1 kind=SeparablePair "
                               "placement=W1 singlet_strength=-15.0 "
                               "triplet_strength=-7.0 range_fm=1.7 "
                               "regulator=separable source=test\n"
                               "term label=c1s0-w1 kind=DerivativeContact "
                               "channel=1S0 placement=W1 strength=-0.4 "
                               "regulator=gaussian2:Lambda=600MeV "
                               "source=analytic-contacts table=unit.txt\n"
                               "term label=c3s1-w1 kind=DerivativeContact "
                               "channel=3S1 placement=W1 strength=-0.4 "
                               "regulator=gaussian2:Lambda=600MeV "
                               "source=analytic-contacts table=unit.txt\n";
    writeFile(dir / "set2_deuteron.inv", deuteronText);
    expectInvalid(
        [&] {
          (void)readOperatorInventory((dir / "set2_deuteron.inv").string());
        },
        "no_w1_3nf");
    InventoryReadOptions opt;
    opt.noW1ThreeNf = true;
    opt.noW1FourNf = true;
    const OperatorInventory a2 =
        readOperatorInventory((dir / "set2_deuteron.inv").string(), opt);
    CHECK(a2.forceSet && *a2.forceSet == ForceSetId::Set2);
    CHECK(orderingRecord(a2).find("3nf=none; 4nf=none") != std::string::npos);

    // Reader rejections.
    {
      auto badText = [&](const std::string &text, const char *fragment) {
        writeFile(dir / "bad.inv", text);
        expectInvalid(
            [&] { (void)readOperatorInventory((dir / "bad.inv").string()); },
            fragment);
      };
      badText("gausscode operator inventory v1\n"
              "force_set = 2\n"
              "parameter_set = s\n"
              "h0_model = su4-common\n"
              "term label=pair-h0 kind=SeparablePair placement=H0 "
              "singlet_strength=-20.0 triplet_strength=-11.0 range_fm=2.0 "
              "regulator=separable source=test\n",
              "h0_model does not match");
      // Set 2 with NNCommon is rejected.
      badText("gausscode operator inventory v1\n"
              "force_set = 2\n"
              "parameter_set = s\n"
              "h0_model = separable-singlet-triplet\n"
              "term label=nn-h0 kind=NNCommon placement=H0 strength=-30 "
              "range_fm=2.0 regulator=none source=x\n"
              "term label=pair-h0 kind=SeparablePair placement=H0 "
              "singlet_strength=-20.0 triplet_strength=-11.0 range_fm=2.0 "
              "regulator=separable source=test\n"
              "term label=pair-w1 kind=SeparablePair placement=W1 "
              "singlet_strength=-15.0 triplet_strength=-7.0 range_fm=1.7 "
              "regulator=separable source=test\n",
              "NNCommon");
      // Set 2 with a W1 table is rejected.
      badText(set2Text("term label=table-w1 kind=NNTablePotential "
                       "placement=W1 strength=1 regulator=gaussian "
                       "source=fdv2 table=unit.txt\n"),
              "only valid as a Set-1 W1 term");
    }
    fs::remove_all(dir);
  }

  // 3. Validation rejections.
  {
    auto expectInvalid = [&](const std::function<void(OperatorInventory &)> &f,
                             const char *fragment) {
      OperatorInventory inv = set2Inventory();
      f(inv);
      set_test::expectInvalidArg([&] { validateInventory(inv); }, fragment);
    };
    expectInvalid(
        [](OperatorInventory &inv) { inv.terms.erase(inv.terms.begin()); },
        "needs one SeparablePair in H0 and one in W1");
    expectInvalid(
        [](OperatorInventory &inv) {
          inv.terms[0].placement = InventoryPlacement::W1;
        },
        "double counting");
    expectInvalid(
        [](OperatorInventory &inv) { inv.h0Model = H0Model::Su4Common; },
        "h0_model does not match");
    expectInvalid(
        [](OperatorInventory &inv) {
          InventoryTerm nn =
              baseTerm("nn-h0", InventoryKind::NNCommon, "", -30.0);
          nn.placement = InventoryPlacement::H0;
          nn.rangeFm = 2.0;
          inv.terms.push_back(nn);
        },
        "NNCommon");
    expectInvalid(
        [](OperatorInventory &inv) {
          InventoryTerm table =
              baseTerm("table-w1", InventoryKind::NNTablePotential, "", 1.0);
          table.placement = InventoryPlacement::W1;
          table.regulator = "gaussian";
          table.source = "fdv2";
          table.table = tinyTable();
          inv.terms.push_back(table);
        },
        "only valid as a Set-1 W1 term");
    expectInvalid([](OperatorInventory &inv) { inv.terms[0].channel = "1S0"; },
                  "SeparablePair takes no channel");
    expectInvalid([](OperatorInventory &inv) { inv.terms[0].rangeFm = 0.0; },
                  "range_fm > 0");
  }

  return gausscode_test::finish("TestSet2Inventory");
}
