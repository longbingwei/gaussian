// O44 split 5: Set-1 A=3,4 explicit driver with the standalone incremental
// W1 nn2b table source plus Set-0 W1 pair/contact/many-body terms.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/EftOperators.h"
#include "gausscode/Momentum.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Solver.h"

using namespace gausscode;

namespace {

Basis makeBasis(int A, const std::vector<std::vector<double>> &widths,
                const std::vector<double> &directions) {
  Basis b;
  b.particles = A;
  b.dim = A - 1;
  b.shapes = (int)widths.size();
  for (const auto &w : widths)
    b.widths.insert(b.widths.end(), w.begin(), w.end());
  b.directions = directions;
  return b;
}

int sourceIndex(const PerturbativeLevel &lv, const std::string &name) {
  for (size_t i = 0; i < lv.sourceNames.size(); ++i)
    if (lv.sourceNames[i] == name)
      return (int)i;
  return -1;
}

OperatorInventory set1Inventory() {
  const PhysConst pc;
  const EftRegulator reg{600.0, 2, pc.hbarC};
  const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
  EftContactCoefficients cc;
  cc.c2sMevFm5 = 1.0;
  cc.c2tMevFm5 = 1.0;
  cc.cp0MevFm5 = 0.5;
  cc.c2sdMevFm5 = 0.5;
  NNTable w1 = eftContactTable(grid, cc, reg);
  w1.scalar.assign(1, w1.s1s0);
  for (double &v : w1.scalar[0])
    v *= 0.1;
  auto w1Table = std::make_shared<NNTable>(w1);
  const NNTable contact =
      eftContactTable(grid, EftContactCoefficients{1.0, 1.0, 1.0, 1.0}, reg);
  auto table = std::make_shared<NNTable>(contact);

  OperatorInventory inv;
  inv.forceSet = ForceSetId::Set1;
  inv.h0Model = H0Model::Su4Common;
  inv.parameterSet = "set1-a34";
  InventoryTerm nn;
  nn.label = "nn-h0";
  nn.kind = InventoryKind::NNCommon;
  nn.placement = InventoryPlacement::H0;
  nn.strength = -17.0;
  nn.rangeFm = 1.77479439;
  nn.regulator = "none";
  nn.source = "test";
  inv.terms.push_back(nn);
  InventoryTerm pair;
  pair.label = "pair-w1";
  pair.kind = InventoryKind::SeparablePair;
  pair.placement = InventoryPlacement::W1;
  pair.strength = 1.0;
  pair.singletStrengthMev = -12.0;
  pair.tripletStrengthMev = -6.0;
  pair.rangeFm = 1.7;
  pair.regulator = "separable";
  pair.source = "test";
  inv.terms.push_back(pair);
  InventoryTerm wt;
  wt.label = "table-w1";
  wt.kind = InventoryKind::NNTablePotential;
  wt.placement = InventoryPlacement::W1;
  wt.strength = 1.0;
  wt.regulator = "gaussian";
  wt.source = "fdv2";
  wt.table = w1Table;
  inv.terms.push_back(wt);
  struct ContactDef {
    const char *label;
    const char *channel;
    double strength;
  };
  const ContactDef contacts[4] = {{"c1s0-w1", "1S0", -0.5},
                                  {"c3s1-w1", "3S1", -0.5},
                                  {"csd-w1", "SD", 0.3},
                                  {"cp0-w1", "3P0", 0.1}};
  for (const ContactDef &c : contacts) {
    InventoryTerm t;
    t.label = c.label;
    t.kind = InventoryKind::DerivativeContact;
    t.channel = c.channel;
    t.placement = InventoryPlacement::W1;
    t.strength = c.strength;
    t.regulator = "gaussian2:Lambda=600MeV";
    t.source = "analytic-contacts";
    t.table = table;
    inv.terms.push_back(t);
  }
  InventoryTerm t3;
  t3.label = "3nf-w1";
  t3.kind = InventoryKind::Scalar3NF;
  t3.placement = InventoryPlacement::W1;
  t3.kappaFm2 = 2.0;
  t3.strength = -4.0;
  t3.regulator = "none";
  t3.source = "test";
  inv.terms.push_back(t3);
  InventoryTerm t4;
  t4.label = "4nf-w1";
  t4.kind = InventoryKind::Model4NF;
  t4.placement = InventoryPlacement::W1;
  t4.kappaFm2 = 1.2;
  t4.strength = 1.5;
  t4.regulator = "none";
  t4.source = "test";
  inv.terms.push_back(t4);
  validateInventory(inv);
  return inv;
}

} // namespace

int main() {
  const PhysConst pc;
  const double tol = 1e-8;
  const double Rbase = 1.77479439;
  const OperatorInventory inv = set1Inventory();
  const TableW1Source desc = tableW1SourceFromInventory(inv);
  CHECK(desc.label == "table-w1");
  CHECK(desc.table != nullptr);
  CHECK(desc.pieces == TablePieces::Incremental);
  CHECK(desc.coverage.consumedText().find("1S0") != std::string::npos);
  CHECK(desc.coverage.consumedText().find("SD") != std::string::npos);
  CHECK(inventoryTableManifest(inv).find("table-w1:") != std::string::npos);

  const Interaction force =
      makeInteraction("spin-local", Rbase, 0.0, 0.0, true, true, true);
  const std::vector<std::vector<double>> W3 = {{1.1, 0.4, 0.4, 0.9},
                                               {0.7, -0.25, -0.25, 1.3}};
  const Basis tri0 = makeBasis(3, W3, {0, 0, 0, 0});
  const Basis tri2 = makeBasis(3, W3, {1.0, 0.0, 0.6, 0.8});
  const std::vector<std::vector<double>> W4 = {
      {0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8},
      {0.6, -0.15, 0.05, -0.15, 1.3, 0.1, 0.05, 0.1, 1.0}};
  const Basis alp0 = makeBasis(4, W4, {0, 0, 0, 0, 0, 0});
  const Basis alp2 = makeBasis(4, W4, {1, 0, 0, 0, 1, 0});

  struct Case {
    const char *name;
    int A;
    int twoS;
    int twoT;
    const Basis *b0;
    const Basis *b2;
    double pinE0, pinE1, pinE2, pinRm, pinDRm;
  };
  Case cases[2] = {{"triton", 3, 1, 1, &tri0, &tri2, -6.654347842,
                    -12.364468559, -0.204341572, 1.847488439, -0.012576938},
                   {"alpha", 4, 0, 0, &alp0, &alp2, -21.848213356,
                    -25.282226718, -0.633987749, 1.955462531, -0.020363392}};
  for (Case &c : cases) {
    PerturbativeSectorSpec base;
    base.particles = c.A;
    base.basis0 = *c.b0;
    base.basis2 = *c.b2;
    base.force = force;
    base.twoS = c.twoS;
    base.twoT = c.twoT;
    base.h0Mev = 0.0;
    base.overlapTolerance = tol;
    base.physConst = pc;
    const PerturbativeSectorSpec spec = sectorSpecFromInventory(inv, base);
    CHECK(spec.separableH0.has_value());
    CHECK(spec.tableW1 != nullptr);
    if (spec.tableW1) {
      CHECK(spec.tableW1->label == "table-w1");
      CHECK(spec.tableW1->pieces == TablePieces::Incremental);
    }
    const PerturbativeLevel lv = perturbSector(spec);
    CHECK(sourceIndex(lv, "pair-w1") >= 0);
    CHECK(sourceIndex(lv, "table-w1:1S0") >= 0);
    CHECK(sourceIndex(lv, "table-w1:3S1") >= 0);
    CHECK(sourceIndex(lv, "table-w1:SD") >= 0);
    CHECK(sourceIndex(lv, "table-w1:DS") >= 0);
    CHECK(sourceIndex(lv, "table-w1:3P0") >= 0);
    CHECK(sourceIndex(lv, "table-w1:scalar:0") >= 0);

    // Removing the W1 table changes E1/E2 but not E0.
    PerturbativeSectorSpec noTable = spec;
    noTable.tableW1.reset();
    const PerturbativeLevel lvNoTable = perturbSector(noTable);
    CHECK_CLOSE(lvNoTable.e0, lv.e0, 1e-10 * std::max(1.0, std::fabs(lv.e0)));
    CHECK(std::fabs(lvNoTable.e1 - lv.e1) > 1e-6);
    CHECK(std::fabs(lvNoTable.e2 - lv.e2) > 1e-8);

    CHECK_CLOSE(lv.e0, c.pinE0, 2e-5 * std::max(1.0, std::fabs(c.pinE0)));
    CHECK_CLOSE(lv.e1, c.pinE1, 2e-5 * std::max(1.0, std::fabs(c.pinE1)));
    CHECK_CLOSE(lv.e2, c.pinE2, 2e-5 * std::max(1.0, std::fabs(c.pinE2)));
    CHECK_CLOSE(lv.matterRadius.r, c.pinRm,
                2e-5 * std::max(1.0, std::fabs(c.pinRm)));
    CHECK_CLOSE(lv.matterRadius.delta, c.pinDRm, 2e-5);
    std::printf("  Set1 %s: E0 %.9f E1 %.9f E2 %.9f r %.6f dr %.6f "
                "sources %zu\n",
                c.name, lv.e0, lv.e1, lv.e2, lv.matterRadius.r,
                lv.matterRadius.delta, lv.sourceNames.size());
  }

  // W1 table capability rejection for a malformed/out-of-coverage block.
  {
    OperatorInventory bad = inv;
    NNTable t = *std::static_pointer_cast<const NNTable>(bad.terms[2].table);
    t.scalar.assign(8, t.s1s0);
    bad.terms[2].table = std::make_shared<NNTable>(t);
    validateInventory(bad);
    PerturbativeSectorSpec base;
    base.particles = 3;
    base.basis0 = tri0;
    base.basis2 = tri2;
    base.force = force;
    base.twoS = 1;
    base.twoT = 1;
    base.overlapTolerance = tol;
    base.physConst = pc;
    bool threw = false;
    std::string msg;
    try {
      (void)sectorSpecFromInventory(bad, base);
    } catch (const std::invalid_argument &e) {
      threw = true;
      msg = e.what();
    }
    CHECK(threw && msg.find("W1 table block") != std::string::npos);
  }

  return gausscode_test::finish("TestSet1A3A4");
}
