// O44 split 4: Set-0 A=2 channel-resolved path: separable SU(4)-common H0,
// S-wave W1 separable pair and 1S0/3S1 derivative contacts.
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
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Momentum.h"
#include "gausscode/Observables.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Solver.h"

using namespace gausscode;

namespace {

Basis radialBasis(const std::vector<double> &widths) {
  Basis b;
  b.particles = 2;
  b.dim = 1;
  b.shapes = (int)widths.size();
  b.widths = widths;
  b.directions.assign(widths.size(), 0.0);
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

OperatorInventory set0A2Inventory() {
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
  inv.parameterSet = "set0-a2";
  inv.noW1ThreeNf = true;
  inv.noW1FourNf = true;
  InventoryTerm nn;
  nn.label = "nn-h0";
  nn.kind = InventoryKind::NNCommon;
  nn.placement = InventoryPlacement::H0;
  nn.strength = -30.0;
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
  InventoryTerm c1;
  c1.label = "c1s0-w1";
  c1.kind = InventoryKind::DerivativeContact;
  c1.channel = "1S0";
  c1.placement = InventoryPlacement::W1;
  c1.strength = -0.5;
  c1.regulator = "gaussian2:Lambda=600MeV";
  c1.source = "analytic-contacts";
  c1.table = table;
  inv.terms.push_back(c1);
  InventoryTerm c3;
  c3.label = "c3s1-w1";
  c3.kind = InventoryKind::DerivativeContact;
  c3.channel = "3S1";
  c3.placement = InventoryPlacement::W1;
  c3.strength = -0.5;
  c3.regulator = "gaussian2:Lambda=600MeV";
  c3.source = "analytic-contacts";
  c3.table = table;
  inv.terms.push_back(c3);
  validateInventory(inv);
  return inv;
}

} // namespace

int main() {
  const PhysConst pc;
  const double tol = 1e-8;
  const double Rbase = 2.0;
  const double trap = 0.5;
  const Basis b = radialBasis({0.6, 1.0, 1.7, 3.0});
  OperatorInventory inv = set0A2Inventory();
  const Interaction force =
      makeInteraction("spin-local", Rbase, 0.0, 0.0, true, true, true);

  struct Case {
    const char *name;
    int twoS;
    int twoT;
    double singletStrength;
    double tripletStrength;
    const char *contactLabel;
    const char *otherContact;
    double pinE0, pinE1, pinE2, pinRm, pinDRm;
  };
  Case cases[2] = {
      {"1S0", 0, 2, -12.0, -6.0, "c1s0-w1", "c3s1-w1", -10.270601638,
       -7.689006584, -0.986586078, 1.413573366, -0.275101913},
      {"3S1", 2, 0, -12.0, -6.0, "c3s1-w1", "c1s0-w1", -10.270601638,
       -3.977210471, -0.291819679, 1.413573366, -0.145876778}};

  for (Case &c : cases) {
    PerturbativeSectorSpec base;
    base.particles = 2;
    base.basis0 = b;
    base.basis2 = b;
    base.force = force;
    base.twoS = c.twoS;
    base.twoT = c.twoT;
    base.h0Mev = trap;
    base.overlapTolerance = tol;
    base.physConst = pc;
    const PerturbativeSectorSpec spec = sectorSpecFromInventory(inv, base);
    CHECK(spec.separableH0.has_value());
    if (spec.separableH0) {
      CHECK_CLOSE(spec.separableH0->singletMev, -30.0, 1e-14);
      CHECK_CLOSE(spec.separableH0->tripletMev, -30.0, 1e-14);
      CHECK_CLOSE(spec.separableH0->singletRangeFm, 2.0, 1e-14);
      CHECK_CLOSE(spec.separableH0->tripletRangeFm, 2.0, 1e-14);
    }
    CHECK(spec.w1.size() == 3);
    const PerturbativeLevel lv = perturbSector(spec);
    CHECK(lv.sourceNames.size() == 3);
    CHECK(sourceIndex(lv, "pair-w1") >= 0);
    CHECK(lv.pointProtonRadius.has_value());
    CHECK(lv.chargeRadius.has_value());
    if (lv.pointProtonRadius) {
      CHECK_CLOSE(lv.pointProtonRadius->r, lv.matterRadius.r, 1e-12);
      CHECK_CLOSE(lv.pointProtonRadius->delta, lv.matterRadius.delta, 1e-12);
    }
    if (lv.chargeRadius && lv.pointProtonRadius) {
      const double want =
          oneBodyChargeRadius(lv.pointProtonRadius->r, 1, 1, pc);
      CHECK_CLOSE(lv.chargeRadius->r, want, 1e-12);
    }

    // H0 matches the independent SU(4) separable deuteron solver on the
    // equivalent physical-width basis and potential (Set-0 SU(4) common
    // strength in both channels).
    Basis phys = b;
    for (double &w : phys.widths)
      w /= (Rbase * Rbase);
    const Interaction su =
        makeInteraction("separable", 2.0, -30.0, 0.0, true, true, true);
    const SolveResult ref =
        solveNucleus(2, {trap}, su, phys, 1, tol, "0", 0.0, nullptr, nullptr,
                     nullptr, EigenOptions{}, nullptr, pc);
    CHECK(ref.levels.size() == 1);
    CHECK_CLOSE(lv.e0, ref.levels[0].energyMev,
                2e-7 * std::max(1.0, std::fabs(ref.levels[0].energyMev)));
    CHECK_CLOSE(lv.matterRadius.r, ref.levels[0].matterRadiusFm, 2e-6);

    // W1 pair-only expectation matches the explicit separable-pair kernel;
    // the channel-specific contact is nonzero and the other contact source
    // vanishes in this channel.
    PerturbativeSectorSpec onlyPair = spec;
    onlyPair.w1 = {spec.w1[0]};
    const PerturbativeLevel lvPair = perturbSector(onlyPair);
    const PerturbativeSystem sys = buildPerturbativeSystem(onlyPair);
    const int N = sys.referenceStates.map.inputShapes;
    const int rank = sys.referenceStates.rank;
    const auto &C = sys.referenceStates.map.C;
    const auto &z0 = sys.referenceStates.vectors[0];
    std::vector<double> prim = explicitSeparablePairPotential(
        2, b, Rbase, c.twoS, c.twoT, 0, *spec.w1[0].separablePair);
    CHECK((int)prim.size() == N * N);
    std::vector<double> coef((size_t)N, 0.0);
    for (int a = 0; a < N; ++a)
      for (int r = 0; r < rank; ++r)
        coef[(size_t)a] += C[(size_t)a * rank + r] * z0[(size_t)r];
    const double expect = quadForm(prim, N, coef, coef);
    CHECK_CLOSE(lvPair.e1, expect, 1e-7 * std::max(1.0, std::fabs(expect)));

    const int idxPair = sourceIndex(lv, "pair-w1");
    const int idxOwn = sourceIndex(lv, c.contactLabel);
    const int idxOther = sourceIndex(lv, c.otherContact);
    CHECK(idxPair >= 0 && idxOwn >= 0 && idxOther >= 0);
    CHECK_CLOSE(lv.pt.e1Split[(size_t)idxPair], expect,
                1e-7 * std::max(1.0, std::fabs(expect)));
    CHECK(std::fabs(lv.pt.e1Split[(size_t)idxOwn]) > 1e-8);
    CHECK(std::fabs(lv.pt.e1Split[(size_t)idxOther]) <
          1e-12 * std::max(1.0, std::fabs(lv.e1)));
    CHECK(std::isfinite(lv.e0) && std::isfinite(lv.e1) && std::isfinite(lv.e2));

    CHECK_CLOSE(lv.e0, c.pinE0, 2e-5 * std::max(1.0, std::fabs(c.pinE0)));
    CHECK_CLOSE(lv.e1, c.pinE1, 2e-5 * std::max(1.0, std::fabs(c.pinE1)));
    CHECK_CLOSE(lv.e2, c.pinE2, 2e-5 * std::max(1.0, std::fabs(c.pinE2)));
    CHECK_CLOSE(lv.matterRadius.r, c.pinRm,
                2e-5 * std::max(1.0, std::fabs(c.pinRm)));
    CHECK_CLOSE(lv.matterRadius.delta, c.pinDRm, 2e-5);
    std::printf("  Set0 A=2 %s: E0 %.9f E1 %.9f E2 %.9f r %.6f dr %.6f "
                "pairE1 %.9f\n",
                c.name, lv.e0, lv.e1, lv.e2, lv.matterRadius.r,
                lv.matterRadius.delta, expect);
  }

  // Trap optional at A=2 (h0=0 accepted and changes the level).
  {
    PerturbativeSectorSpec spec;
    spec.particles = 2;
    spec.basis0 = b;
    spec.basis2 = b;
    spec.force = force;
    spec.twoS = 0;
    spec.twoT = 2;
    spec.h0Mev = 0.0;
    spec.overlapTolerance = tol;
    spec.physConst = pc;
    const PerturbativeLevel freeLv =
        perturbSector(sectorSpecFromInventory(inv, spec));
    spec.h0Mev = trap;
    const PerturbativeLevel trapped =
        perturbSector(sectorSpecFromInventory(inv, spec));
    CHECK(std::fabs(freeLv.e0 - trapped.e0) > 1e-4);
    CHECK(freeLv.e0 < trapped.e0);
  }

  // First-cut A=2 capability rejections.
  {
    auto expectInvalid = [&](const std::function<void()> &fn,
                             const char *fragment) {
      bool caught = false;
      std::string msg;
      try {
        fn();
      } catch (const std::exception &e) {
        caught = true;
        msg = e.what();
      }
      CHECK(caught);
      if (caught && msg.find(fragment) == std::string::npos) {
        std::printf("  message mismatch: '%s' (wanted '%s')\n", msg.c_str(),
                    fragment);
        CHECK(false);
      }
    };
    const EftRegulator reg{600.0, 2, 197.3269804};
    const RadialGrid grid = glTailGrid(8, 4, reg.lambdaFm());
    const NNTable contact =
        eftContactTable(grid, EftContactCoefficients{1.0, 1.0, 1.0, 1.0}, reg);
    auto table = std::make_shared<NNTable>(contact);
    PerturbativeSectorSpec base;
    base.particles = 2;
    base.basis0 = b;
    base.basis2 = b;
    base.force = force;
    base.twoS = 0;
    base.twoT = 2;
    base.h0Mev = trap;
    base.overlapTolerance = tol;
    base.physConst = pc;

    OperatorInventory withSD = inv;
    InventoryTerm sd;
    sd.label = "csd-w1";
    sd.kind = InventoryKind::DerivativeContact;
    sd.channel = "SD";
    sd.placement = InventoryPlacement::W1;
    sd.strength = 0.2;
    sd.regulator = "gaussian2:Lambda=600MeV";
    sd.source = "analytic-contacts";
    sd.table = table;
    withSD.terms.push_back(sd);
    validateInventory(withSD);
    expectInvalid([&] { (void)sectorSpecFromInventory(withSD, base); },
                  "A=2 first-cut capability");
    OperatorInventory withP = inv;
    InventoryTerm p30 = sd;
    p30.label = "cp0-w1";
    p30.channel = "3P0";
    withP.terms.push_back(p30);
    validateInventory(withP);
    expectInvalid([&] { (void)sectorSpecFromInventory(withP, base); },
                  "A=2 first-cut capability");

    OperatorInventory missing = inv;
    missing.terms.erase(missing.terms.end() - 1); // drop c3s1-w1
    validateInventory(missing);
    expectInvalid([&] { (void)sectorSpecFromInventory(missing, base); },
                  "complete applicable contact set");

    OperatorInventory with3 = inv;
    with3.noW1ThreeNf = false;
    with3.noW1FourNf = false;
    InventoryTerm t3;
    t3.label = "3nf-w1";
    t3.kind = InventoryKind::Scalar3NF;
    t3.placement = InventoryPlacement::W1;
    t3.kappaFm2 = 2.0;
    t3.strength = -1.0;
    t3.regulator = "none";
    t3.source = "test";
    InventoryTerm t4;
    t4.label = "4nf-w1";
    t4.kind = InventoryKind::Model4NF;
    t4.placement = InventoryPlacement::W1;
    t4.kappaFm2 = 1.0;
    t4.strength = 0.5;
    t4.regulator = "none";
    t4.source = "test";
    with3.terms.push_back(t3);
    with3.terms.push_back(t4);
    validateInventory(with3);
    expectInvalid([&] { (void)sectorSpecFromInventory(with3, base); },
                  "no 3NF/4NF");

    // Direct API tensor/pair-wave groups rejected at A=2.
    PerturbativeSectorSpec bad = base;
    SectorOperatorGroup tensor;
    tensor.name = "sd";
    tensor.operatorId = "test|sd";
    tensor.tensorTerms = {{&contact.sd, 0, 2, 1, 1, 0, 0.2, &contact}};
    bad.w1 = {tensor};
    expectInvalid([&] { (void)buildPerturbativeSystem(bad); },
                  "A=2 first-cut capability");
    PerturbativeSectorSpec badP = base;
    SectorOperatorGroup wave;
    wave.name = "p30";
    wave.operatorId = "test|p30";
    wave.pairWaveTerms = {{&contact.p30, 1, 1, 1, 0, 1, 0.1, &contact}};
    badP.w1 = {wave};
    expectInvalid([&] { (void)buildPerturbativeSystem(badP); },
                  "A=2 first-cut capability");
    // A=2 supports L=0 only in the explicit channel kernel.
    expectInvalid(
        [&] {
          (void)explicitSeparablePairPotential(
              2, b, Rbase, 0, 2, 1,
              *sectorSpecFromInventory(inv, base).w1[0].separablePair);
        },
        "A=2 explicit channel path supports L=0 only");
  }

  return gausscode_test::finish("TestSet0A2");
}
