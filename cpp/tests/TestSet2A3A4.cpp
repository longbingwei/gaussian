// O44 split 6: Set-2 A=3,4 explicit driver with separable central+spin-spin
// H0 and independent W1 separable pair/contact/many-body terms.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/EftOperators.h"
#include "gausscode/Momentum.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"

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

OperatorInventory set2Inventory() {
  const PhysConst pc;
  const EftRegulator reg{600.0, 2, pc.hbarC};
  const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
  EftContactCoefficients cc;
  cc.c2sMevFm5 = 1.0;
  cc.c2tMevFm5 = 1.0;
  cc.cp0MevFm5 = 1.0;
  cc.c2sdMevFm5 = 1.0;
  const NNTable contact = eftContactTable(grid, cc, reg);
  auto table = std::make_shared<NNTable>(contact);

  OperatorInventory inv;
  inv.forceSet = ForceSetId::Set2;
  inv.h0Model = H0Model::SeparableSingletTriplet;
  inv.parameterSet = "set2-a34";
  InventoryTerm p0;
  p0.label = "pair-h0";
  p0.kind = InventoryKind::SeparablePair;
  p0.placement = InventoryPlacement::H0;
  p0.strength = 1.0;
  p0.singletStrengthMev = -20.0;
  p0.tripletStrengthMev = -11.0;
  p0.rangeFm = 2.0;
  p0.regulator = "separable";
  p0.source = "test";
  inv.terms.push_back(p0);
  InventoryTerm p1;
  p1.label = "pair-w1";
  p1.kind = InventoryKind::SeparablePair;
  p1.placement = InventoryPlacement::W1;
  p1.strength = 1.0;
  p1.singletStrengthMev = -15.0;
  p1.tripletStrengthMev = -7.0;
  p1.rangeFm = 1.7;
  p1.regulator = "separable";
  p1.source = "test";
  inv.terms.push_back(p1);
  struct ContactDef {
    const char *label;
    const char *channel;
    double strength;
  };
  const ContactDef contacts[4] = {{"c1s0-w1", "1S0", -0.4},
                                  {"c3s1-w1", "3S1", -0.4},
                                  {"csd-w1", "SD", 0.2},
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
  const double Rbase = 2.0;
  const OperatorInventory inv = set2Inventory();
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
  Case cases[2] = {{"triton", 3, 1, 1, &tri0, &tri2, -8.710961067,
                    -12.680092516, -0.227495460, 2.089297617, -0.005181652},
                   {"alpha", 4, 0, 0, &alp0, &alp2, -23.871965571,
                    -25.433730951, -0.791374018, 2.204596071, -0.015114755}};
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
    if (spec.separableH0) {
      CHECK_CLOSE(spec.separableH0->singletMev, -20.0, 1e-14);
      CHECK_CLOSE(spec.separableH0->tripletMev, -11.0, 1e-14);
      CHECK_CLOSE(spec.separableH0->singletRangeFm, 2.0, 1e-14);
      CHECK_CLOSE(spec.separableH0->tripletRangeFm, 2.0, 1e-14);
    }
    const PerturbativeLevel lv = perturbSector(spec);
    CHECK(sourceIndex(lv, "pair-w1") >= 0);
    CHECK(sourceIndex(lv, "3nf-w1") >= 0);
    CHECK(sourceIndex(lv, "4nf-w1") >= 0);
    CHECK(lv.sourceNames.size() == 7);

    // H0 is independent of W1: changing W1 pair strengths leaves E0 fixed.
    PerturbativeSectorSpec changed = spec;
    changed.w1[0].separablePair->singletMev *= 2.0;
    changed.w1[0].separablePair->tripletMev *= 2.0;
    const PerturbativeLevel lvChanged = perturbSector(changed);
    CHECK_CLOSE(lvChanged.e0, lv.e0, 1e-10 * std::max(1.0, std::fabs(lv.e0)));
    CHECK(std::fabs(lvChanged.e1 - lv.e1) > 1e-6);

    CHECK_CLOSE(lv.e0, c.pinE0, 2e-5 * std::max(1.0, std::fabs(c.pinE0)));
    CHECK_CLOSE(lv.e1, c.pinE1, 2e-5 * std::max(1.0, std::fabs(c.pinE1)));
    CHECK_CLOSE(lv.e2, c.pinE2, 2e-5 * std::max(1.0, std::fabs(c.pinE2)));
    CHECK_CLOSE(lv.matterRadius.r, c.pinRm,
                2e-5 * std::max(1.0, std::fabs(c.pinRm)));
    CHECK_CLOSE(lv.matterRadius.delta, c.pinDRm, 2e-5);
    std::printf("  Set2 %s: E0 %.9f E1 %.9f E2 %.9f r %.6f dr %.6f\n", c.name,
                lv.e0, lv.e1, lv.e2, lv.matterRadius.r, lv.matterRadius.delta);
  }

  return gausscode_test::finish("TestSet2A3A4");
}
