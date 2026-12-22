// O44 split 3: Set-0 A=3,4 explicit perturbative driver with the W1
// separable central+spin-spin pair source, contacts and many-body terms.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <unistd.h>

#include "gausscode/Basis.h"
#include "gausscode/EftOperators.h"
#include "gausscode/ExplicitSpin.h"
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

double quadForm(const std::vector<double> &m, int n,
                const std::vector<double> &a, const std::vector<double> &b) {
  double s = 0.0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      s += a[(size_t)i] * m[(size_t)i * n + j] * b[(size_t)j];
  return s;
}

int sourceIndex(const PerturbativeLevel &lv, const std::string &name) {
  for (size_t i = 0; i < lv.sourceNames.size(); ++i)
    if (lv.sourceNames[i] == name)
      return (int)i;
  return -1;
}

} // namespace

int main() {
  const double tol = 1e-8;
  const PhysConst pc;
  const EftRegulator reg{600.0, 2, 197.3269804};
  const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
  EftContactCoefficients cc;
  cc.c2sMevFm5 = 1.0;
  cc.c2tMevFm5 = 1.0;
  const NNTable contact = eftContactTable(grid, cc, reg);
  auto table = std::make_shared<NNTable>(contact);

  OperatorInventory inv;
  inv.forceSet = ForceSetId::Set0;
  inv.h0Model = H0Model::Su4Common;
  inv.parameterSet = "set0-test";
  InventoryTerm nn;
  nn.label = "nn-h0";
  nn.kind = InventoryKind::NNCommon;
  nn.placement = InventoryPlacement::H0;
  nn.strength = -33.801424;
  nn.rangeFm = 2.06472;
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
  struct ContactDef {
    const char *label;
    const char *channel;
    double strength;
  };
  const ContactDef contacts[2] = {{"c1s0-w1", "1S0", -0.5},
                                  {"c3s1-w1", "3S1", -0.5}};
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

  const Interaction force =
      makeInteraction("spin-local", nn.rangeFm, 0.0, 0.0, true, true, true);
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
    double pinE0;
    double pinE1;
    double pinE2;
    double pinDRm;
  };
  Case cases[2] = {{"triton", 3, 1, 1, &tri0, &tri2, -36.641608043,
                    -9.633037904, -0.096758195, -0.001344711},
                   {"alpha", 4, 0, 0, &alp0, &alp2, -80.524644824,
                    -20.203542976, -0.206882333, 0.004200152}};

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
      CHECK_CLOSE(spec.separableH0->singletMev, nn.strength, 1e-14);
      CHECK_CLOSE(spec.separableH0->tripletMev, nn.strength, 1e-14);
      CHECK_CLOSE(spec.separableH0->singletRangeFm, nn.rangeFm, 1e-14);
      CHECK_CLOSE(spec.separableH0->tripletRangeFm, nn.rangeFm, 1e-14);
    }
    CHECK(spec.w1.size() == 5);
    CHECK(spec.w1[0].name == "pair-w1" && spec.w1[0].separablePair.has_value());
    CHECK(!spec.w1[0].operatorId.empty());
    if (spec.w1[0].separablePair) {
      CHECK_CLOSE(spec.w1[0].separablePair->singletMev, -12.0, 1e-14);
      CHECK_CLOSE(spec.w1[0].separablePair->tripletMev, -6.0, 1e-14);
      CHECK_CLOSE(spec.w1[0].separablePair->singletRangeFm, 1.7, 1e-14);
      CHECK_CLOSE(spec.w1[0].separablePair->tripletRangeFm, 1.7, 1e-14);
    }
    const PerturbativeLevel lv = perturbSector(spec);
    CHECK(sourceIndex(lv, "pair-w1") >= 0);
    CHECK(lv.sourceNames.size() == 5);
    CHECK(std::isfinite(lv.e0) && std::isfinite(lv.e1) && std::isfinite(lv.e2));

    // Pair-only source expectation matches the explicit separable-pair
    // primitive matrix on the retained reference state.
    PerturbativeSectorSpec onlyPair = spec;
    onlyPair.w1 = {spec.w1[0]};
    const PerturbativeLevel lvPair = perturbSector(onlyPair);
    const PerturbativeSystem sys = buildPerturbativeSystem(onlyPair);
    const int N = sys.referenceStates.map.inputShapes;
    const int rank = sys.referenceStates.rank;
    const auto &C = sys.referenceStates.map.C;
    const auto &z0 = sys.referenceStates.vectors[0];
    std::vector<double> prim =
        explicitSeparablePairPotential(c.A, *c.b0, force.rangeFm, c.twoS,
                                       c.twoT, 0, *spec.w1[0].separablePair);
    CHECK((int)prim.size() == N * N);
    std::vector<double> coef((size_t)N, 0.0);
    for (int a = 0; a < N; ++a)
      for (int r = 0; r < rank; ++r)
        coef[(size_t)a] += C[(size_t)a * rank + r] * z0[(size_t)r];
    const double expect = quadForm(prim, N, coef, coef);
    CHECK_CLOSE(lvPair.e1, expect, 1e-8 * std::max(1.0, std::fabs(expect)));
    const double fullPairE1 = lv.pt.e1Split[(size_t)sourceIndex(lv, "pair-w1")];
    CHECK_CLOSE(fullPairE1, expect, 1e-8 * std::max(1.0, std::fabs(expect)));

    // Zero W1 pair strength leaves a zero pair source while preserving E0.
    PerturbativeSectorSpec zeroPair = onlyPair;
    zeroPair.w1[0].separablePair->singletMev = 0.0;
    zeroPair.w1[0].separablePair->tripletMev = 0.0;
    const PerturbativeLevel lvZero = perturbSector(zeroPair);
    CHECK_CLOSE(lvZero.e0, lvPair.e0,
                1e-10 * std::max(1.0, std::fabs(lvZero.e0)));
    CHECK(std::fabs(lvZero.e1) < 1e-12 * std::max(1.0, std::fabs(lvPair.e0)));

    std::printf("  Set0 %s: E0 %.9f E1 %.9f E2 %.9f drm %.9f "
                "pairE1 %.9f\n",
                c.name, lv.e0, lv.e1, lv.e2, lv.matterRadius.delta, expect);
    CHECK_CLOSE(lv.e0, c.pinE0, 2e-5 * std::max(1.0, std::fabs(c.pinE0)));
    CHECK_CLOSE(lv.e1, c.pinE1, 2e-5 * std::max(1.0, std::fabs(c.pinE1)));
    CHECK_CLOSE(lv.e2, c.pinE2, 2e-5 * std::max(1.0, std::fabs(c.pinE2)));
    CHECK_CLOSE(lv.matterRadius.delta, c.pinDRm, 2e-5);
  }

  // R178: explicit A=3/4 M_T. Unset keeps the legacy triton insertion;
  // twoMT=-1 reproduces it directly; twoMT=+1 gives the charge-conjugate
  // helion radii with the same matter radius/energies.
  {
    PerturbativeSectorSpec base;
    base.particles = 3;
    base.basis0 = tri0;
    base.basis2 = tri2;
    base.force = force;
    base.twoS = 1;
    base.twoT = 1;
    base.h0Mev = 0.0;
    base.overlapTolerance = tol;
    base.physConst = pc;
    auto runMt = [&](std::optional<int> mt) {
      PerturbativeSectorSpec withMt = sectorSpecFromInventory(inv, base);
      withMt.twoMT = mt;
      return perturbSector(withMt);
    };
    const PerturbativeLevel legacy = runMt(std::nullopt);
    const PerturbativeLevel triton = runMt(-1);
    const PerturbativeLevel helion = runMt(1);
    CHECK(legacy.pointProtonRadius.has_value());
    CHECK(triton.pointProtonRadius.has_value());
    CHECK(helion.pointProtonRadius.has_value());
    if (legacy.pointProtonRadius && triton.pointProtonRadius &&
        helion.pointProtonRadius) {
      CHECK_CLOSE(triton.e0, legacy.e0, 1e-10);
      CHECK_CLOSE(triton.e1, legacy.e1, 1e-10);
      CHECK_CLOSE(triton.pointProtonRadius->r, legacy.pointProtonRadius->r,
                  1e-9);
      CHECK_CLOSE(triton.pointProtonRadius->delta,
                  legacy.pointProtonRadius->delta, 1e-9);
      CHECK_CLOSE(helion.e0, legacy.e0, 1e-9);
      CHECK_CLOSE(helion.e1, legacy.e1, 1e-9);
      CHECK_CLOSE(helion.matterRadius.r, legacy.matterRadius.r, 1e-9);
      const double rm = legacy.matterRadius.r;
      const double rpH = legacy.pointProtonRadius->r;
      const double rpHe = helion.pointProtonRadius->r;
      CHECK_CLOSE(rpHe * rpHe, 0.5 * (3.0 * rm * rm - rpH * rpH), 1e-7);
      CHECK(legacy.chargeRadius.has_value() && helion.chargeRadius.has_value());
      if (legacy.chargeRadius && helion.chargeRadius)
        CHECK(std::fabs(helion.chargeRadius->r - legacy.chargeRadius->r) >
              1e-3);
      std::printf("  M_T triton rpp %.9f helion rpp %.9f rm %.9f\n", rpH, rpHe,
                  rm);
    }
    bool threw = false;
    try {
      (void)runMt(0);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);

    PerturbativeSectorSpec alphaBase = base;
    alphaBase.particles = 4;
    alphaBase.basis0 = alp0;
    alphaBase.basis2 = alp2;
    alphaBase.twoS = 0;
    alphaBase.twoT = 0;
    PerturbativeSectorSpec alphaMt = sectorSpecFromInventory(inv, alphaBase);
    alphaMt.twoMT = 0;
    const PerturbativeLevel lvAlphaMt = perturbSector(alphaMt);
    const PerturbativeLevel lvAlpha =
        perturbSector(sectorSpecFromInventory(inv, alphaBase));
    CHECK_CLOSE(lvAlphaMt.e0, lvAlpha.e0, 1e-10);
    CHECK_CLOSE(lvAlphaMt.e1, lvAlpha.e1, 1e-10);
    CHECK(lvAlphaMt.pointProtonRadius.has_value());
    if (lvAlphaMt.pointProtonRadius)
      CHECK_CLOSE(lvAlphaMt.pointProtonRadius->r, lvAlphaMt.matterRadius.r,
                  1e-9);
    threw = false;
    try {
      PerturbativeSectorSpec badAlpha = sectorSpecFromInventory(inv, alphaBase);
      badAlpha.twoMT = 2;
      (void)perturbSector(badAlpha);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
  }

  return gausscode_test::finish("TestSet0A3A4");
}
