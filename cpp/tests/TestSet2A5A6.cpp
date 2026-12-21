// O44 split 6: Set-2 A=5,6 selected-component rows with separable
// central+spin-spin H0 and independent W1 pair/contacts/many-body terms.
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

OperatorInventory set2ClusterInventory() {
  const PhysConst pc;
  const EftRegulator reg{600.0, 2, pc.hbarC};
  const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
  EftContactCoefficients cc;
  cc.c2sMevFm5 = 1.0;
  cc.c2tMevFm5 = 1.0;
  const NNTable contact = eftContactTable(grid, cc, reg);
  auto table = std::make_shared<NNTable>(contact);

  OperatorInventory inv;
  inv.forceSet = ForceSetId::Set2;
  inv.h0Model = H0Model::SeparableSingletTriplet;
  inv.parameterSet = "set2-a56";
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
  InventoryTerm c1;
  c1.label = "c1s0-w1";
  c1.kind = InventoryKind::DerivativeContact;
  c1.channel = "1S0";
  c1.placement = InventoryPlacement::W1;
  c1.strength = -0.4;
  c1.regulator = "gaussian2:Lambda=600MeV";
  c1.source = "analytic-contacts";
  c1.table = table;
  inv.terms.push_back(c1);
  InventoryTerm c3;
  c3.label = "c3s1-w1";
  c3.kind = InventoryKind::DerivativeContact;
  c3.channel = "3S1";
  c3.placement = InventoryPlacement::W1;
  c3.strength = -0.4;
  c3.regulator = "gaussian2:Lambda=600MeV";
  c3.source = "analytic-contacts";
  c3.table = table;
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
  const OperatorInventory inv = set2ClusterInventory();
  const Interaction force =
      makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);

  struct Case {
    const char *name;
    int A;
    int comp;
    double pinE0, pinE1, pinE2, pinRm, pinDRm;
  };
  Case cases[2] = {{"n-alpha S", 5, 0, 124.582671289, -54.478256476,
                    -8.219201022, 1.151500501, -0.067192876},
                   {"a6 L0", 6, 0, 149.595578710, -89.268181130, -4.394109321,
                    1.157326915, -0.033165767}};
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
    if (spec.separableH0) {
      CHECK_CLOSE(spec.separableH0->singletMev, -20.0, 1e-14);
      CHECK_CLOSE(spec.separableH0->tripletMev, -11.0, 1e-14);
    }
    const PerturbativeLevel lv = perturbSector(spec);
    CHECK(sourceIndex(lv, "pair-w1") >= 0);
    CHECK(sourceIndex(lv, "3nf-w1") >= 0);
    CHECK(sourceIndex(lv, "4nf-w1") >= 0);
    CHECK(lv.sourceNames.size() == 5);

    PerturbativeSectorSpec changed = spec;
    changed.w1[0].separablePair->singletMev *= 2.0;
    changed.w1[0].separablePair->tripletMev *= 2.0;
    const PerturbativeLevel lvChanged = perturbSector(changed);
    CHECK_CLOSE(lvChanged.e0, lv.e0, 1e-9 * std::max(1.0, std::fabs(lv.e0)));
    CHECK(std::fabs(lvChanged.e1 - lv.e1) > 1e-6);

    CHECK_CLOSE(lv.e0, c.pinE0, 2e-5 * std::max(1.0, std::fabs(c.pinE0)));
    CHECK_CLOSE(lv.e1, c.pinE1, 2e-5 * std::max(1.0, std::fabs(c.pinE1)));
    CHECK_CLOSE(lv.e2, c.pinE2, 2e-5 * std::max(1.0, std::fabs(c.pinE2)));
    CHECK_CLOSE(lv.matterRadius.r, c.pinRm,
                2e-5 * std::max(1.0, std::fabs(c.pinRm)));
    CHECK_CLOSE(lv.matterRadius.delta, c.pinDRm, 2e-5);
    std::printf("  Set2 %s: E0 %.9f E1 %.9f E2 %.9f r %.6f dr %.6f\n", c.name,
                lv.e0, lv.e1, lv.e2, lv.matterRadius.r, lv.matterRadius.delta);

    // A=5 SD response with the separable H0 also builds and solves (needs
    // the complete 1S0/3S1/SD contact set for the SD mode).
    if (c.A == 5) {
      OperatorInventory sdInv = inv;
      InventoryTerm csd;
      csd.label = "csd-w1";
      csd.kind = InventoryKind::DerivativeContact;
      csd.channel = "SD";
      csd.placement = InventoryPlacement::W1;
      csd.strength = 0.2;
      csd.regulator = "gaussian2:Lambda=600MeV";
      csd.source = "analytic-contacts";
      csd.table = inv.terms[2].table;
      sdInv.terms.push_back(csd);
      validateInventory(sdInv);
      PerturbativeSectorSpec sd = base;
      sd.clusterChannel = "SD";
      const PerturbativeSectorSpec sdSpec = sectorSpecFromInventory(sdInv, sd);
      const PerturbativeLevel lvSd = perturbSector(sdSpec);
      CHECK(std::isfinite(lvSd.e0) && std::isfinite(lvSd.e1) &&
            std::isfinite(lvSd.e2));
      CHECK(lvSd.sourceNames.size() == 6);
      CHECK_CLOSE(lvSd.e0, lv.e0, 1e-8 * std::max(1.0, std::fabs(lv.e0)));
      std::printf("  Set2 n-alpha SD: E0 %.9f E1 %.9f E2 %.9f\n", lvSd.e0,
                  lvSd.e1, lvSd.e2);
    }
  }

  return gausscode_test::finish("TestSet2A5A6");
}
