// O44 split 2: Set-1 inventory schema (independent W1 table), reader and
// record/CSV provenance gates.
#include "SetInventoryHelpers.h"

#include <filesystem>
#include <fstream>
#include <memory>
#include <string>

using namespace gausscode;
using namespace set_test;

namespace {

std::shared_ptr<const NNTable> w1Table() {
  const RadialGrid grid = glTailGrid(8, 4, 600.0 / 197.3269804);
  NNTable table = separableTable(grid, -12.0, 1.6);
  table.preset = "unit-w1";
  table.regulator = "gaussian";
  table.gaussianPower = 2;
  table.lambdaRegMev = 600.0;
  return std::make_shared<NNTable>(table);
}

OperatorInventory set1Inventory() {
  OperatorInventory inv;
  inv.forceSet = ForceSetId::Set1;
  inv.h0Model = H0Model::Su4Common;
  inv.parameterSet = "set1-p1";
  auto table = tinyTable();
  InventoryTerm nn = baseTerm("nn-h0", InventoryKind::NNCommon, "", -30.0);
  nn.placement = InventoryPlacement::H0;
  nn.rangeFm = 2.0;
  nn.source = "default-local";
  inv.terms.push_back(nn);
  inv.terms.push_back(
      pairTerm("pair-w1", InventoryPlacement::W1, -16.0, -8.0, 1.7));
  InventoryTerm wt =
      baseTerm("table-w1", InventoryKind::NNTablePotential, "", 1.0);
  wt.placement = InventoryPlacement::W1;
  wt.regulator = "gaussian";
  wt.source = "fdv2";
  wt.table = w1Table();
  inv.terms.push_back(wt);
  inv.terms.push_back(contactTerm("c1s0-w1", "1S0", -0.4, table));
  inv.terms.push_back(contactTerm("c3s1-w1", "3S1", -0.4, table));
  inv.terms.push_back(contactTerm("csd-w1", "SD", 0.2, table));
  inv.terms.push_back(manyBodyTerm("3nf-w1", InventoryKind::Scalar3NF,
                                   InventoryPlacement::W1, 2.0, -4.0));
  inv.terms.push_back(manyBodyTerm("4nf-w1", InventoryKind::Model4NF,
                                   InventoryPlacement::W1, 1.4, 1.5));
  return inv;
}

std::string set1Text(const std::string &tableName,
                     const std::string &extra = "") {
  return "gausscode operator inventory v1\n"
         "force_set = 1\n"
         "parameter_set = set1-p1\n"
         "h0_model = su4-common\n"
         "term label=nn-h0 kind=NNCommon placement=H0 strength=-30.0 "
         "range_fm=2.0 regulator=none source=default-local\n"
         "term label=pair-w1 kind=SeparablePair placement=W1 "
         "singlet_strength=-16.0 triplet_strength=-8.0 range_fm=1.7 "
         "regulator=separable source=test\n"
         "term label=table-w1 kind=NNTablePotential placement=W1 strength=1 "
         "regulator=gaussian source=fdv2 table=" +
         tableName +
         "\n"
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
      "force_set=1; h0_model=su4-common; iterated=nn-h0; "
      "w1=3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,csd-w1,pair-w1,table-w1; "
      "w2=none; 3nf=W1; 4nf=W1; iteration=W1-only";
  const std::string pairH0 = "common:-30.0,range:2.0";
  const std::string pairW1 = "singlet:-16.0,triplet:-8.0,range:1.7";

  // 1. Struct validation and records.
  {
    OperatorInventory inv = set1Inventory();
    validateInventory(inv);
    const OrderingSummary summary = orderingSummary(inv);
    CHECK(summary.forceSet == "1");
    CHECK(summary.h0Model == "su4-common");
    CHECK(orderingRecord(inv) == modelRecord);
    CHECK(summary.str() == modelRecord);
    CHECK(summary.w1 ==
          "3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,csd-w1,pair-w1,table-w1");
    CHECK(pairForceRecord(inv, InventoryPlacement::H0) == pairH0);
    CHECK(pairForceRecord(inv, InventoryPlacement::W1) == pairW1);
    // Force-set manifest is the designated W1 table only: no H0 entry and
    // no contact source tables.
    const std::string manifest = inventoryTableManifest(inv);
    CHECK(manifest.rfind("table-w1:", 0) == 0);
    CHECK(manifest.find(',') == std::string::npos);
    CHECK(manifest.find("c1s0-w1:") == std::string::npos);
    CHECK(inventoryTableHash(inv).size() == 64);

    // Record/CSV row columns.
    PerturbativeRow row;
    row.system = "alpha";
    row.channel = "A=4 L=0";
    row.prescription = summary.prescription;
    row.fourNf = summary.fourNf;
    row.iteration = summary.iteration;
    row.forceSet = summary.forceSet;
    row.h0Model = summary.h0Model;
    row.parameterSet = inv.parameterSet;
    row.threeNf = summary.threeNf;
    row.pairH0 = pairForceRecord(inv, InventoryPlacement::H0);
    row.pairW1 = pairForceRecord(inv, InventoryPlacement::W1);
    checkForceSetColumns(row, "1", "su4-common", "set1-p1", "W1", "W1", pairH0,
                         pairW1);
    checkForceSetCsvColumns(row, "1", "su4-common", "set1-p1", "W1", "W1",
                            pairH0, pairW1);
  }

  // 2. Reader and W1 table override.
  {
    const fs::path dir = tempDir("set1_inventory");
    writeNNTable((dir / "unit.txt").string(), *tinyTable());
    writeNNTable((dir / "nn_w1.txt").string(), *w1Table());
    writeFile(dir / "set1.inv", set1Text("nn_w1.txt"));
    const OperatorInventory read =
        readOperatorInventory((dir / "set1.inv").string());
    CHECK(read.forceSet && *read.forceSet == ForceSetId::Set1);
    CHECK(read.parameterSet == "set1-p1");
    CHECK(orderingRecord(read) == modelRecord);
    CHECK(read.terms[2].kind == InventoryKind::NNTablePotential);
    CHECK(read.terms[2].placement &&
          *read.terms[2].placement == InventoryPlacement::W1);

    // --nn-table-w1 overrides the attached table and keeps the label.
    NNTable alt = *w1Table();
    alt.s1s0[0] += -1.0;
    alt.preset = "unit-w1-alt";
    writeNNTable((dir / "alt_w1.txt").string(), alt);
    InventoryReadOptions opt;
    opt.forceSet = ForceSetId::Set1;
    opt.nnTableW1Path = (dir / "alt_w1.txt").string();
    const OperatorInventory overridden =
        readOperatorInventory((dir / "set1.inv").string(), opt);
    CHECK(overridden.terms[2].label == "table-w1");
    CHECK(overridden.terms[2].table != nullptr);
    if (overridden.terms[2].table)
      CHECK(overridden.terms[2].table->preset == "unit-w1-alt");
    CHECK(inventoryTableManifest(overridden) != inventoryTableManifest(read));

    // --nn-table-w1 supplies a missing W1 table term.
    std::string noTable = set1Text("nn_w1.txt");
    const std::string tableLine =
        "term label=table-w1 kind=NNTablePotential placement=W1 strength=1 "
        "regulator=gaussian source=fdv2 table=nn_w1.txt\n";
    noTable.erase(noTable.find(tableLine), tableLine.size());
    writeFile(dir / "set1_notable.inv", noTable);
    expectInvalid(
        [&] {
          (void)readOperatorInventory((dir / "set1_notable.inv").string());
        },
        "Set 1 needs exactly one");
    const OperatorInventory supplied =
        readOperatorInventory((dir / "set1_notable.inv").string(), opt);
    CHECK(supplied.terms.size() == 8);
    bool haveTable = false;
    for (const InventoryTerm &t : supplied.terms)
      if (t.kind == InventoryKind::NNTablePotential) {
        haveTable = true;
        CHECK(t.label == "table-w1");
        CHECK(t.placement && *t.placement == InventoryPlacement::W1);
        CHECK(t.table != nullptr && t.table->preset == "unit-w1-alt");
      }
    CHECK(haveTable);

    // Mismatched force_set selector rejected.
    InventoryReadOptions wrong;
    wrong.forceSet = ForceSetId::Set0;
    expectInvalid(
        [&] {
          (void)readOperatorInventory((dir / "set1.inv").string(), wrong);
        },
        "does not match inventory");

    // Reader rejections.
    {
      auto badText = [&](const std::string &text, const char *fragment) {
        writeFile(dir / "bad.inv", text);
        expectInvalid(
            [&] { (void)readOperatorInventory((dir / "bad.inv").string()); },
            fragment);
      };
      // Set 1 without NNTablePotential.
      {
        std::string text = set1Text("nn_w1.txt");
        const std::string line =
            "term label=table-w1 kind=NNTablePotential placement=W1 strength=1 "
            "regulator=gaussian source=fdv2 table=nn_w1.txt\n";
        text.erase(text.find(line), line.size());
        badText(text, "Set 1 needs exactly one");
      }
      // Two W1 tables -> double counting.
      {
        std::string text =
            set1Text("nn_w1.txt",
                     "term label=table-w1-b kind=NNTablePotential placement=W1 "
                     "strength=1 regulator=gaussian source=fdv2 "
                     "table=nn_w1.txt\n");
        badText(text, "double counting");
      }
      // H0 table rejected.
      {
        std::string text = set1Text("nn_w1.txt");
        text += "term label=table-h0 kind=NNTablePotential placement=H0 "
                "strength=1 regulator=gaussian source=fdv2 "
                "table=nn_w1.txt\n";
        badText(text, "only valid as a Set-1 W1 term");
      }
      // Cumulative pieces rejected.
      {
        std::string text = set1Text("nn_w1.txt");
        text.insert(text.find("term "), "pieces = cumulative\n");
        badText(text, "incremental");
      }
      // Table strength must be 1 and channel absent.
      {
        std::string text = set1Text("nn_w1.txt");
        const std::string from = "term label=table-w1 kind=NNTablePotential "
                                 "placement=W1 strength=1 ";
        text.replace(text.find(from), from.size(),
                     "term label=table-w1 kind=NNTablePotential placement=W1 "
                     "strength=2 ");
        badText(text, "does not take a strength");
      }
      {
        std::string text = set1Text("nn_w1.txt");
        const std::string from = "term label=table-w1 kind=NNTablePotential ";
        text.replace(text.find(from), from.size(),
                     "term label=table-w1 kind=NNTablePotential channel=1S0 ");
        badText(text, "takes no channel");
      }
      // Missing table file is rejected by readNNTable.
      {
        std::string text = set1Text("missing.txt");
        badText(text, "cannot open");
      }
    }
    fs::remove_all(dir);
  }

  // 3. Validation rejections.
  {
    auto expectInvalid = [&](const std::function<void(OperatorInventory &)> &f,
                             const char *fragment) {
      OperatorInventory inv = set1Inventory();
      f(inv);
      set_test::expectInvalidArg([&] { validateInventory(inv); }, fragment);
    };
    expectInvalid(
        [](OperatorInventory &inv) {
          for (auto it = inv.terms.begin(); it != inv.terms.end(); ++it)
            if (it->kind == InventoryKind::NNTablePotential) {
              inv.terms.erase(it);
              break;
            }
        },
        "Set 1 needs exactly one");
    expectInvalid(
        [](OperatorInventory &inv) {
          inv.h0Model = H0Model::SeparableSingletTriplet;
        },
        "h0_model does not match");
    expectInvalid(
        [](OperatorInventory &inv) {
          InventoryTerm table =
              baseTerm("table-h0", InventoryKind::NNTablePotential, "", 1.0);
          table.placement = InventoryPlacement::H0;
          table.regulator = "gaussian";
          table.source = "fdv2";
          table.table = w1Table();
          inv.terms.push_back(table);
        },
        "only valid as a Set-1 W1 term");
    expectInvalid(
        [](OperatorInventory &inv) { inv.pieces = TablePieces::Cumulative; },
        "incremental");
    expectInvalid(
        [](OperatorInventory &inv) {
          for (InventoryTerm &t : inv.terms)
            if (t.kind == InventoryKind::NNTablePotential)
              t.strength = 2.0;
        },
        "strength");
    expectInvalid(
        [](OperatorInventory &inv) {
          for (InventoryTerm &t : inv.terms)
            if (t.kind == InventoryKind::NNTablePotential)
              t.table.reset();
        },
        "needs a table");
  }

  return gausscode_test::finish("TestSet1Inventory");
}
