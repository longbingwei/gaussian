// O44 split 5: Set-1 A=5,6 selected-component rows with a standalone
// incremental S-wave W1 table source (plus W1 pair/contacts/many-body).
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/Cluster.h"
#include "gausscode/EftOperators.h"
#include "gausscode/Momentum.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"

using namespace gausscode;

namespace {

Basis anisotropicBasis(int A) {
  Basis b;
  b.particles = A;
  b.dim = A - 1;
  b.shapes = 2;
  b.widths.assign((size_t)2 * b.dim * b.dim, 0.0);
  b.directions.assign((size_t)2 * b.dim, 0.0);
  for (int s = 0; s < 2; ++s) {
    const double scale = s == 0 ? 1.0 : 1.6;
    for (int a = 0; a < b.dim; ++a)
      for (int c = 0; c < b.dim; ++c)
        b.widths[(size_t)s * b.dim * b.dim + (size_t)a * b.dim + c] =
            scale * ((a == c) ? 1.0 + 0.13 * a : 0.015 * (a + c + 1));
    for (int a = 0; a < b.dim; ++a)
      b.directions[(size_t)s * b.dim + (size_t)a] = 0.11 * (a + 1);
  }
  return b;
}

int sourceIndex(const PerturbativeLevel &lv, const std::string &name) {
  for (size_t i = 0; i < lv.sourceNames.size(); ++i)
    if (lv.sourceNames[i] == name)
      return (int)i;
  return -1;
}

OperatorInventory set1ClusterInventory() {
  const PhysConst pc;
  const EftRegulator reg{600.0, 2, pc.hbarC};
  const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
  EftContactCoefficients cc;
  cc.c2sMevFm5 = 1.0;
  cc.c2tMevFm5 = 1.0;
  const NNTable contact = eftContactTable(grid, cc, reg);
  auto contactTable = std::make_shared<NNTable>(contact);
  NNTable w1 = separableTable(grid, -8.0, 1.5);
  w1.scalar.clear();
  auto w1Table = std::make_shared<NNTable>(w1);

  OperatorInventory inv;
  inv.forceSet = ForceSetId::Set1;
  inv.h0Model = H0Model::Su4Common;
  inv.parameterSet = "set1-a56";
  InventoryTerm nn;
  nn.label = "nn-h0";
  nn.kind = InventoryKind::NNCommon;
  nn.placement = InventoryPlacement::H0;
  nn.strength = -10.0;
  nn.rangeFm = 2.0;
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
  InventoryTerm c1;
  c1.label = "c1s0-w1";
  c1.kind = InventoryKind::DerivativeContact;
  c1.channel = "1S0";
  c1.placement = InventoryPlacement::W1;
  c1.strength = -0.5;
  c1.regulator = "gaussian2:Lambda=600MeV";
  c1.source = "analytic-contacts";
  c1.table = contactTable;
  inv.terms.push_back(c1);
  InventoryTerm c3;
  c3.label = "c3s1-w1";
  c3.kind = InventoryKind::DerivativeContact;
  c3.channel = "3S1";
  c3.placement = InventoryPlacement::W1;
  c3.strength = -0.5;
  c3.regulator = "gaussian2:Lambda=600MeV";
  c3.source = "analytic-contacts";
  c3.table = contactTable;
  inv.terms.push_back(c3);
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
  const OperatorInventory inv = set1ClusterInventory();
  const Interaction force =
      makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);

  struct Case {
    const char *name;
    int A;
    int comp;
    double pinE0, pinE1, pinE2, pinRm, pinDRm;
  };
  Case cases[2] = {{"n-alpha S", 5, 0, 161.179669559, -55.551869550,
                    -26.811220538, 1.183144275, -0.116707751},
                   {"a6 L0", 6, 0, 191.409466952, -116.313263075, -12.520024297,
                    1.162720135, -0.054922519}};
  for (Case &c : cases) {
    const Basis basis = anisotropicBasis(c.A);
    PerturbativeSectorSpec base;
    base.particles = c.A;
    base.basis0 = basis;
    base.basis2 = basis;
    base.force = force;
    base.h0Mev = 20.0;
    base.overlapTolerance = tol;
    base.physConst = pc;
    base.clusterComponent = c.comp;
    const PerturbativeSectorSpec spec = sectorSpecFromInventory(inv, base);
    CHECK(spec.separableH0.has_value());
    CHECK(spec.tableW1 != nullptr);
    const PerturbativeLevel lv = perturbSector(spec);
    CHECK(sourceIndex(lv, "pair-w1") >= 0);
    CHECK(sourceIndex(lv, "table-w1:1S0") >= 0);
    CHECK(sourceIndex(lv, "table-w1:3S1") >= 0);
    CHECK(sourceIndex(lv, "3nf-w1") >= 0);
    CHECK(sourceIndex(lv, "4nf-w1") >= 0);
    CHECK(sourceIndex(lv, "c1s0-w1") >= 0);
    CHECK(sourceIndex(lv, "c3s1-w1") >= 0);

    PerturbativeSectorSpec noTable = spec;
    noTable.tableW1.reset();
    const PerturbativeLevel lvNoTable = perturbSector(noTable);
    CHECK_CLOSE(lvNoTable.e0, lv.e0, 1e-9 * std::max(1.0, std::fabs(lv.e0)));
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

  // Capability rejections: S-wave-selected A=5/6 modes reject SD table
  // blocks and non-S-wave contacts.
  {
    OperatorInventory withSD = inv;
    const PhysConst pc;
    const EftRegulator reg{600.0, 2, pc.hbarC};
    const RadialGrid grid = glTailGrid(8, 4, reg.lambdaFm());
    NNTable t =
        eftContactTable(grid, EftContactCoefficients{1.0, 1.0, 0.0, 1.0}, reg);
    t.p30.clear();
    withSD.terms[2].table = std::make_shared<NNTable>(t);
    validateInventory(withSD);
    PerturbativeSectorSpec base;
    base.particles = 5;
    const Basis basis = anisotropicBasis(5);
    base.basis0 = basis;
    base.basis2 = basis;
    base.force = force;
    base.h0Mev = 20.0;
    base.overlapTolerance = tol;
    base.physConst = pc;
    bool threw = false;
    std::string msg;
    try {
      (void)sectorSpecFromInventory(withSD, base);
    } catch (const std::invalid_argument &e) {
      threw = true;
      msg = e.what();
    }
    CHECK(threw && msg.find("W1 table block 'SD'") != std::string::npos);

    OperatorInventory withP = inv;
    InventoryTerm p;
    p.label = "cp0-w1";
    p.kind = InventoryKind::DerivativeContact;
    p.channel = "3P0";
    p.placement = InventoryPlacement::W1;
    p.strength = 0.1;
    p.regulator = "gaussian2:Lambda=600MeV";
    p.source = "analytic-contacts";
    p.table = inv.terms[3].table;
    withP.terms.push_back(p);
    validateInventory(withP);
    threw = false;
    try {
      (void)sectorSpecFromInventory(withP, base);
    } catch (const std::invalid_argument &e) {
      threw = true;
      msg = e.what();
    }
    CHECK(threw && msg.find("A=5 first-cut capability") != std::string::npos);

    // A=5 SD response accepts SD table blocks and requires the complete
    // 1S0/3S1/SD contact set.
    OperatorInventory sdInv = withSD;
    InventoryTerm csd;
    csd.label = "csd-w1";
    csd.kind = InventoryKind::DerivativeContact;
    csd.channel = "SD";
    csd.placement = InventoryPlacement::W1;
    csd.strength = 0.2;
    csd.regulator = "gaussian2:Lambda=600MeV";
    csd.source = "analytic-contacts";
    csd.table = inv.terms[3].table;
    sdInv.terms.push_back(csd);
    validateInventory(sdInv);
    PerturbativeSectorSpec sd = base;
    sd.clusterChannel = "SD";
    const PerturbativeSectorSpec sdSpec = sectorSpecFromInventory(sdInv, sd);
    CHECK(sdSpec.tableW1 != nullptr);
    const PerturbativeSystem sys = buildPerturbativeSystem(sdSpec);
    CHECK(sys.space.blockCount == 2);
    CHECK(sourceIndex(solvePerturbativeSystem(sys), "table-w1:SD") >= 0);
  }

  return gausscode_test::finish("TestSet1A5A6");
}
