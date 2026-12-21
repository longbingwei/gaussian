// O44 split 2: Set-0 inventory schema, reader, validation and record/CSV
// provenance gates.
#include "SetInventoryHelpers.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

using namespace gausscode;
using namespace set_test;

namespace {

OperatorInventory set0Inventory() {
  OperatorInventory inv;
  inv.forceSet = ForceSetId::Set0;
  inv.h0Model = H0Model::Su4Common;
  inv.parameterSet = "set0-v1";
  auto table = tinyTable();
  InventoryTerm nn = baseTerm("nn-h0", InventoryKind::NNCommon, "", -33.801424);
  nn.placement = InventoryPlacement::H0;
  nn.rangeFm = 2.06472;
  nn.source = "default-local";
  inv.terms.push_back(nn);
  inv.terms.push_back(
      pairTerm("pair-w1", InventoryPlacement::W1, -17.0, -9.0, 1.77479439));
  inv.terms.push_back(contactTerm("c1s0-w1", "1S0", -0.5, table));
  inv.terms.push_back(contactTerm("c3s1-w1", "3S1", -0.5, table));
  inv.terms.push_back(manyBodyTerm("3nf-w1", InventoryKind::Scalar3NF,
                                   InventoryPlacement::W1, 2.0, -5.0));
  inv.terms.push_back(manyBodyTerm("4nf-w1", InventoryKind::Model4NF,
                                   InventoryPlacement::W1, 1.5, 2.0));
  return inv;
}

std::string set0Text(const std::string &termSuffix = "",
                     const std::string &tablePath = "unit.txt") {
  const std::string table = tablePath;
  return "gausscode operator inventory v1\n"
         "force_set = 0\n"
         "parameter_set = set0-v1\n"
         "h0_model = su4-common\n"
         "term label=nn-h0 kind=NNCommon placement=H0 strength=-33.801424 "
         "range_fm=2.06472 fitted=yes regulator=none source=default-local\n"
         "term label=pair-w1 kind=SeparablePair placement=W1 "
         "singlet_strength=-17.0 triplet_strength=-9.0 range_fm=1.77479439 "
         "regulator=separable source=test\n"
         "term label=c1s0-w1 kind=DerivativeContact channel=1S0 placement=W1 "
         "strength=-0.5 regulator=gaussian2:Lambda=600MeV "
         "source=analytic-contacts table=" +
         table +
         "\n"
         "term label=c3s1-w1 kind=DerivativeContact channel=3S1 placement=W1 "
         "strength=-0.5 regulator=gaussian2:Lambda=600MeV "
         "source=analytic-contacts table=" +
         table +
         "\n"
         "term label=3nf-w1 kind=Scalar3NF placement=W1 kappa_fm2=2.0 "
         "strength=-5.0 regulator=none source=model\n"
         "term label=4nf-w1 kind=Model4NF placement=W1 kappa_fm2=1.5 "
         "strength=2.0 regulator=none source=model\n" +
         termSuffix;
}

} // namespace

int main() {
  const std::string modelRecord =
      "force_set=0; h0_model=su4-common; iterated=nn-h0; "
      "w1=3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,pair-w1; w2=none; "
      "3nf=W1; 4nf=W1; iteration=W1-only";
  const std::string pairH0 = "common:-33.801424,range:2.06472";
  const std::string pairW1 = "singlet:-17.0,triplet:-9.0,range:1.77479439";

  // 1. Struct validation, ordering record, helper fields.
  {
    OperatorInventory inv = set0Inventory();
    validateInventory(inv);
    CHECK(forceSetName(ForceSetId::Set0) == "0");
    CHECK(h0ModelName(H0Model::Su4Common) == "su4-common");
    CHECK(h0ModelName(H0Model::SeparableSingletTriplet) ==
          "separable-singlet-triplet");
    const OrderingSummary summary = orderingSummary(inv);
    CHECK(summary.forceSet == "0");
    CHECK(summary.h0Model == "su4-common");
    CHECK(summary.prescription.empty());
    CHECK(summary.iterated == "nn-h0");
    CHECK(summary.w1 == "3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,pair-w1");
    CHECK(summary.w2 == "none");
    CHECK(summary.threeNf == "W1");
    CHECK(summary.fourNf == "W1");
    CHECK(summary.iteration == "W1-only");
    const std::string record = orderingRecord(inv);
    CHECK(record == modelRecord);
    CHECK(summary.str() == modelRecord);
    CHECK(summary.compact() ==
          "force_set=0;h0_model=su4-common;iterated=nn-h0;"
          "w1=3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,pair-w1;w2=none;"
          "3nf=W1;4nf=W1;iteration=W1-only");
    CHECK(pairForceRecord(inv, InventoryPlacement::H0) == pairH0);
    CHECK(pairForceRecord(inv, InventoryPlacement::W1) == pairW1);
    CHECK(manyBodyPlacements(inv, 3) == "W1");
    CHECK(manyBodyPlacements(inv, 4) == "W1");

    // Optional H0 many-body terms appear explicitly and make placement lists.
    OperatorInventory withH0 = inv;
    withH0.terms.push_back(manyBodyTerm("3nf-h0", InventoryKind::Scalar3NF,
                                        InventoryPlacement::H0, 2.0, -1.0));
    withH0.terms.push_back(manyBodyTerm("4nf-h0", InventoryKind::Model4NF,
                                        InventoryPlacement::H0, 1.5, 0.0));
    validateInventory(withH0);
    CHECK(manyBodyPlacements(withH0, 3) == "H0,W1");
    CHECK(manyBodyPlacements(withH0, 4) == "H0,W1");
    CHECK(orderingRecord(withH0).find("iterated=3nf-h0,4nf-h0,nn-h0") !=
          std::string::npos);

    // Explicit zero strengths are valid and distinct from absent/disabled.
    OperatorInventory zero = inv;
    zero.terms[1].singletStrengthMev = 0.0;
    zero.terms[1].tripletStrengthMev = 0.0;
    zero.terms[4].strength = 0.0;
    zero.terms[5].strength = 0.0;
    validateInventory(zero);
    CHECK(pairForceRecord(zero, InventoryPlacement::W1)
              .find("singlet:0.0,triplet:0.0") == 0);
    CHECK(orderingRecord(zero).find("3nf=W1") != std::string::npos);
  }

  // 2. Record and CSV columns for a new force-set row.
  {
    OperatorInventory inv = set0Inventory();
    const OrderingSummary summary = orderingSummary(inv);
    PerturbativeRow row;
    row.system = "triton";
    row.channel = "A=3 L=0";
    row.prescription = summary.prescription;
    row.fourNf = summary.fourNf;
    row.iteration = summary.iteration;
    row.forceSet = summary.forceSet;
    row.h0Model = summary.h0Model;
    row.parameterSet = inv.parameterSet;
    row.threeNf = summary.threeNf;
    row.pairH0 = pairForceRecord(inv, InventoryPlacement::H0);
    row.pairW1 = pairForceRecord(inv, InventoryPlacement::W1);
    checkForceSetColumns(row, "0", "su4-common", "set0-v1", "W1", "W1", pairH0,
                         pairW1);
    checkForceSetCsvColumns(row, "0", "su4-common", "set0-v1", "W1", "W1",
                            pairH0, pairW1);
  }

  // 3. Reader: canonical fields, vc/vsigma conversion, disable flags.
  {
    const fs::path dir = tempDir("set0_inventory");
    const fs::path tablePath = dir / "unit.txt";
    writeNNTable(tablePath.string(), *tinyTable());
    writeFile(dir / "set0.inv", set0Text("", tablePath.string()));
    const OperatorInventory read =
        readOperatorInventory((dir / "set0.inv").string());
    CHECK(read.forceSet && *read.forceSet == ForceSetId::Set0);
    CHECK(read.h0Model && *read.h0Model == H0Model::Su4Common);
    CHECK(read.parameterSet == "set0-v1");
    CHECK(orderingRecord(read) == modelRecord);
    CHECK(inventoryTableManifest(read) == "none");
    CHECK(inventoryTableHash(read).size() == 64);
    // vc/vsigma conversion into canonical singlet/triplet fields.
    std::string vcText = set0Text("", tablePath.string());
    const std::string pairLine =
        "singlet_strength=-17.0 triplet_strength=-9.0 ";
    const size_t pos = vcText.find(pairLine);
    CHECK(pos != std::string::npos);
    vcText.replace(pos, pairLine.size(), "vc=2.5 vsigma=-0.5 ");
    writeFile(dir / "set0_vc.inv", vcText);
    const OperatorInventory vc =
        readOperatorInventory((dir / "set0_vc.inv").string());
    CHECK(vc.terms[1].singletStrengthMev.has_value() &&
          vc.terms[1].tripletStrengthMev.has_value());
    if (vc.terms[1].singletStrengthMev && vc.terms[1].tripletStrengthMev) {
      // singlet = Vc - 3 Vsig = 2.5 - 3(-0.5) = 4.0
      // triplet = Vc + Vsig = 2.5 - 0.5 = 2.0
      CHECK_CLOSE(*vc.terms[1].singletStrengthMev, 4.0, 1e-14);
      CHECK_CLOSE(*vc.terms[1].tripletStrengthMev, 2.0, 1e-14);
    }
    CHECK(pairForceRecord(vc, InventoryPlacement::W1) ==
          "singlet:4.0,triplet:2.0,range:1.77479439");

    // CLI/job --term (H0) and --term-w1 (W1) overrides replace the
    // placement's many-body list, keep existing same-kind labels, and are
    // applied before disable flags and validation.
    {
      std::string h0Text = set0Text();
      h0Text += "term label=my-3nf-h0 kind=Scalar3NF placement=H0 "
                "kappa_fm2=2.5 strength=-1.0 regulator=none source=test\n";
      writeFile(dir / "set0_h0.inv", h0Text);
      InventoryReadOptions opt;
      opt.h0ManyBodyTerms =
          std::vector<ForceTerm>{{3, 3.0, -7.0}, {4, 2.5, -1.5}};
      const OperatorInventory overridden =
          readOperatorInventory((dir / "set0_h0.inv").string(), opt);
      const OrderingSummary summary = orderingSummary(overridden);
      CHECK(summary.threeNf == "H0,W1");
      CHECK(summary.fourNf == "H0,W1");
      CHECK(summary.iterated == "4nf-h0,my-3nf-h0,nn-h0");
      int h0Three = 0, h0Four = 0;
      for (const InventoryTerm &term : overridden.terms) {
        if (term.placement != InventoryPlacement::H0)
          continue;
        if (term.kind == InventoryKind::Scalar3NF) {
          ++h0Three;
          CHECK(term.label == "my-3nf-h0");
          CHECK_CLOSE(term.kappaFm2, 3.0, 1e-14);
          CHECK_CLOSE(term.strength, -7.0, 1e-14);
          CHECK(term.source == "cli");
        } else if (term.kind == InventoryKind::Model4NF) {
          ++h0Four;
          CHECK(term.label == "4nf-h0");
          CHECK_CLOSE(term.kappaFm2, 2.5, 1e-14);
          CHECK_CLOSE(term.strength, -1.5, 1e-14);
          CHECK(term.source == "cli");
        }
      }
      CHECK(h0Three == 1 && h0Four == 1);

      InventoryReadOptions optW1;
      optW1.w1ManyBodyTerms =
          std::vector<ForceTerm>{{3, 2.5, -6.0}, {4, 1.1, 3.0}};
      const OperatorInventory w1 =
          readOperatorInventory((dir / "set0.inv").string(), optW1);
      CHECK(orderingRecord(w1).find("w1=3nf-w1,4nf-w1,") != std::string::npos);
      int w1Three = 0, w1Four = 0;
      for (const InventoryTerm &term : w1.terms) {
        if (term.placement != InventoryPlacement::W1)
          continue;
        if (term.kind == InventoryKind::Scalar3NF) {
          ++w1Three;
          CHECK(term.label == "3nf-w1");
          CHECK_CLOSE(term.kappaFm2, 2.5, 1e-14);
          CHECK_CLOSE(term.strength, -6.0, 1e-14);
        } else if (term.kind == InventoryKind::Model4NF) {
          ++w1Four;
          CHECK(term.label == "4nf-w1");
          CHECK_CLOSE(term.kappaFm2, 1.1, 1e-14);
          CHECK_CLOSE(term.strength, 3.0, 1e-14);
        }
      }
      CHECK(w1Three == 1 && w1Four == 1);

      // An override may supply missing required W1 terms.
      std::string noW1Many = set0Text();
      const std::string line3 =
          "term label=3nf-w1 kind=Scalar3NF placement=W1 kappa_fm2=2.0 "
          "strength=-5.0 regulator=none source=model\n";
      const std::string line4 =
          "term label=4nf-w1 kind=Model4NF placement=W1 kappa_fm2=1.5 "
          "strength=2.0 regulator=none source=model\n";
      noW1Many.erase(noW1Many.find(line3), line3.size());
      noW1Many.erase(noW1Many.find(line4), line4.size());
      writeFile(dir / "set0_no_many.inv", noW1Many);
      expectInvalid(
          [&] {
            (void)readOperatorInventory((dir / "set0_no_many.inv").string());
          },
          "needs one W1 Scalar3NF");
      const OperatorInventory supplied =
          readOperatorInventory((dir / "set0_no_many.inv").string(), optW1);
      CHECK(orderingRecord(supplied).find("w1=3nf-w1,4nf-w1,") !=
            std::string::npos);

      // A partial W1 override still needs the other required term/disable.
      InventoryReadOptions partial;
      partial.w1ManyBodyTerms = std::vector<ForceTerm>{{3, 2.5, -6.0}};
      expectInvalid(
          [&] {
            (void)readOperatorInventory((dir / "set0.inv").string(), partial);
          },
          "needs one W1 Model4NF");
      partial.noW1FourNf = true;
      const OperatorInventory partialOk =
          readOperatorInventory((dir / "set0.inv").string(), partial);
      CHECK(orderingRecord(partialOk).find("3nf=W1; 4nf=none") !=
            std::string::npos);

      // Body rank 2 is not representable as Scalar3NF/Model4NF.
      InventoryReadOptions badRank;
      badRank.h0ManyBodyTerms = std::vector<ForceTerm>{{2, 2.0, -1.0}};
      expectInvalid(
          [&] {
            (void)readOperatorInventory((dir / "set0.inv").string(), badRank);
          },
          "body rank 3 or 4");
    }

    // W1 disable flags remove the corresponding terms before validation.
    {
      std::string no3 = set0Text();
      const std::string line3 =
          "term label=3nf-w1 kind=Scalar3NF placement=W1 kappa_fm2=2.0 "
          "strength=-5.0 regulator=none source=model\n";
      no3.erase(no3.find(line3), line3.size());
      writeFile(dir / "set0_no3.inv", no3);
      expectInvalid(
          [&] { (void)readOperatorInventory((dir / "set0_no3.inv").string()); },
          "no_w1_3nf");
      InventoryReadOptions opt;
      opt.noW1ThreeNf = true;
      const OperatorInventory readNo3 =
          readOperatorInventory((dir / "set0_no3.inv").string(), opt);
      CHECK(orderingRecord(readNo3).find("3nf=none") != std::string::npos);
      CHECK(orderingRecord(readNo3).find("w1=4nf-w1,") != std::string::npos);

      const std::string line4 =
          "term label=4nf-w1 kind=Model4NF placement=W1 kappa_fm2=1.5 "
          "strength=2.0 regulator=none source=model\n";
      std::string no4 = set0Text();
      no4.erase(no4.find(line4), line4.size());
      writeFile(dir / "set0_no4.inv", no4);
      expectInvalid(
          [&] { (void)readOperatorInventory((dir / "set0_no4.inv").string()); },
          "no_w1_4nf");
      InventoryReadOptions opt4;
      opt4.noW1FourNf = true;
      const OperatorInventory readNo4 =
          readOperatorInventory((dir / "set0_no4.inv").string(), opt4);
      CHECK(orderingRecord(readNo4).find("4nf=none") != std::string::npos);

      // Present term + disable flag is removed, not double counted.
      writeFile(dir / "set0_full.inv", set0Text());
      InventoryReadOptions optAll;
      optAll.noW1ThreeNf = true;
      optAll.noW1FourNf = true;
      const OperatorInventory resolved =
          readOperatorInventory((dir / "set0_full.inv").string(), optAll);
      CHECK(resolved.terms.size() == 4);
      CHECK(orderingRecord(resolved).find("3nf=none") != std::string::npos);
      CHECK(orderingRecord(resolved).find("4nf=none") != std::string::npos);
    }

    // Reader rejections.
    {
      auto badText = [&](const std::string &text, const char *fragment) {
        writeFile(dir / "bad.inv", text);
        expectInvalid(
            [&] { (void)readOperatorInventory((dir / "bad.inv").string()); },
            fragment);
      };
      badText("gausscode operator inventory v1\n"
              "force_set = 0\n"
              "parameter_set = s\n"
              "h0_model = su4-common\n"
              "prescription = su4-study\n",
              "mutually exclusive");
      badText("gausscode operator inventory v1\n"
              "parameter_set = s\n"
              "h0_model = su4-common\n",
              "missing prescription or force_set");
      badText("gausscode operator inventory v1\n"
              "force_set = 0\n"
              "h0_model = su4-common\n"
              "term label=nn-h0 kind=NNCommon placement=H0 strength=-33 "
              "range_fm=2.0 regulator=none source=x\n",
              "parameter_set");
      badText("gausscode operator inventory v1\n"
              "force_set = 0\n"
              "parameter_set = s\n"
              "term label=nn-h0 kind=NNCommon placement=H0 strength=-33 "
              "range_fm=2.0 regulator=none source=x\n",
              "h0_model");
      badText("gausscode operator inventory v1\n"
              "force_set = 1\n"
              "parameter_set = s\n"
              "h0_model = separable-singlet-triplet\n"
              "term label=nn-h0 kind=NNCommon placement=H0 strength=-33 "
              "range_fm=2.0 regulator=none source=x\n",
              "h0_model does not match");
      badText("gausscode operator inventory v1\n"
              "force_set = 0\n"
              "parameter_set = s\n"
              "h0_model = su4-common\n"
              "pieces = cumulative\n"
              "term label=nn-h0 kind=NNCommon placement=H0 strength=-33 "
              "range_fm=2.0 regulator=none source=x\n",
              "incremental");
      // strength= rejected for SeparablePair and missing pair fields rejected.
      {
        std::string text = set0Text();
        const std::string from =
            "term label=pair-w1 kind=SeparablePair placement=W1 "
            "singlet_strength=-17.0 triplet_strength=-9.0 range_fm=1.77479439 "
            "regulator=separable source=test\n";
        std::string to = from;
        to.replace(to.find("placement=W1"), 12, "placement=W1 strength=-17.0");
        text.replace(text.find(from), from.size(), to);
        badText(text, "does not take strength");
      }
      {
        std::string text = set0Text();
        const std::string from =
            "singlet_strength=-17.0 triplet_strength=-9.0 ";
        text.erase(text.find(from), from.size());
        badText(text, "needs singlet_strength and triplet_strength");
      }
      {
        std::string text = set0Text();
        const std::string from =
            "singlet_strength=-17.0 triplet_strength=-9.0 ";
        text.replace(text.find(from), from.size(), "vc=2.0 ");
        badText(text, "needs both vc and vsigma");
      }
      {
        std::string text = set0Text();
        const std::string from =
            "singlet_strength=-17.0 triplet_strength=-9.0 ";
        text.replace(text.find(from), from.size(), "vc=2.0 vsigma=0.1 ");
        // mixing canonical and central fields
        const std::string extra = "singlet_strength=-1.0 ";
        text.insert(text.find("range_fm=1.77479439"), extra);
        badText(text, "mixes singlet/triplet and vc/vsigma");
      }
    }
    fs::remove_all(dir);
  }

  // 4. Validation rejections (struct-level).
  {
    auto expectInvalid = [&](const std::function<void(OperatorInventory &)> &f,
                             const char *fragment) {
      OperatorInventory inv = set0Inventory();
      f(inv);
      set_test::expectInvalidArg([&] { validateInventory(inv); }, fragment);
    };
    expectInvalid(
        [](OperatorInventory &inv) { inv.terms.erase(inv.terms.begin()); },
        "NNCommon");
    expectInvalid(
        [](OperatorInventory &inv) {
          InventoryTerm dup = inv.terms[0];
          dup.label = "nn2";
          inv.terms.push_back(dup);
        },
        "double counting");
    expectInvalid(
        [](OperatorInventory &inv) {
          inv.terms[0].placement = InventoryPlacement::W1;
        },
        "NNCommon");
    expectInvalid(
        [](OperatorInventory &inv) {
          inv.terms[1].placement = InventoryPlacement::H0;
        },
        "H0 is only valid in Set 2");
    expectInvalid(
        [](OperatorInventory &inv) { inv.terms[0].placement.reset(); },
        "explicit placement");
    expectInvalid(
        [](OperatorInventory &inv) { inv.terms[1].singletStrengthMev.reset(); },
        "singlet/triplet");
    expectInvalid([](OperatorInventory &inv) { inv.terms[1].strength = -17.0; },
                  "does not take strength");
    expectInvalid(
        [](OperatorInventory &inv) { inv.terms[2].regulator.clear(); },
        "provenance");
    expectInvalid(
        [](OperatorInventory &inv) { inv.terms[2].label = "bad label"; },
        "whitespace");
    expectInvalid(
        [](OperatorInventory &inv) {
          InventoryTerm dup = inv.terms[2];
          dup.label = "c1s0-dup";
          inv.terms.push_back(dup);
        },
        "double counting");
    expectInvalid(
        [](OperatorInventory &inv) {
          inv.terms.erase(inv.terms.begin() + 2,
                          inv.terms.begin() + 4); // remove all contacts
        },
        "at least one W1 DerivativeContact");
    expectInvalid(
        [](OperatorInventory &inv) {
          InventoryTerm bad = contactTerm("cp0-w1", "3P0", 0.1, tinyTable());
          bad.table = inv.terms[2].table;
          inv.terms.push_back(bad);
        },
        "DerivativeContact needs channel 1S0 or 3S1");
    expectInvalid(
        [](OperatorInventory &inv) {
          InventoryTerm bad = contactTerm("csd-w1", "SD", 0.2, tinyTable());
          bad.table = inv.terms[2].table;
          inv.terms.push_back(bad);
        },
        "DerivativeContact needs channel 1S0 or 3S1");
    expectInvalid(
        [](OperatorInventory &inv) {
          InventoryTerm shift =
              baseTerm("shift", InventoryKind::FittedShift, "1S0", -0.1);
          shift.placement = InventoryPlacement::W1;
          shift.shifts = "c1s0-w1";
          inv.terms.push_back(shift);
        },
        "not supported in the new force-set schema");
    expectInvalid(
        [](OperatorInventory &inv) {
          InventoryTerm table =
              baseTerm("table-h0", InventoryKind::NNTablePotential, "", 1.0);
          table.placement = InventoryPlacement::W1;
          table.table = tinyTable();
          inv.terms.push_back(table);
        },
        "only valid as a Set-1 W1 term");
    expectInvalid([](OperatorInventory &inv) { inv.parameterSet = "bad id"; },
                  "single token");
    expectInvalid([](OperatorInventory &inv) { inv.h0Model.reset(); },
                  "h0_model");

    OperatorInventory zero = set0Inventory();
    zero.terms[4].strength = 0.0;
    validateInventory(zero);
    CHECK(pairForceRecord(zero, InventoryPlacement::W1) == pairW1);
  }

  return gausscode_test::finish("TestSet0Inventory");
}
