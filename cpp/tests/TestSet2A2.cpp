// O44 split 4: Set-2 A=2 channel-resolved path: separable central+spin-spin
// H0 and independent W1 pair with S-wave contacts.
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

OperatorInventory set2A2Inventory() {
  const EftRegulator reg{600.0, 2, 197.3269804};
  const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
  EftContactCoefficients cc;
  cc.c2sMevFm5 = 1.0;
  cc.c2tMevFm5 = 1.0;
  const NNTable contact = eftContactTable(grid, cc, reg);
  auto table = std::make_shared<NNTable>(contact);

  OperatorInventory inv;
  inv.forceSet = ForceSetId::Set2;
  inv.h0Model = H0Model::SeparableSingletTriplet;
  inv.parameterSet = "set2-a2";
  inv.noW1ThreeNf = true;
  inv.noW1FourNf = true;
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
  OperatorInventory inv = set2A2Inventory();
  const Interaction force =
      makeInteraction("spin-local", Rbase, 0.0, 0.0, true, true, true);

  struct Case {
    const char *name;
    int twoS;
    int twoT;
    double h0Singlet;
    double h0Triplet;
    double w1Singlet;
    double w1Triplet;
    const char *contactLabel;
    const char *otherContact;
    double pinE0, pinE1, pinE2, pinRm, pinDRm;
  };
  Case cases[2] = {
      {"1S0", 0, 2, -20.0, -11.0, -15.0, -7.0, "c1s0-w1", "c3s1-w1",
       -3.394389415, -7.023878590, -2.341529913, 1.786150670, -0.740502428},
      {"3S1", 2, 0, -20.0, -11.0, -15.0, -7.0, "c3s1-w1", "c1s0-w1",
       0.799635976, -1.698444332, -0.525633265, 2.441211867, -0.435566589}};

  double e0[2] = {0.0, 0.0};
  for (int ci = 0; ci < 2; ++ci) {
    Case &c = cases[ci];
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
      CHECK_CLOSE(spec.separableH0->singletMev, c.h0Singlet, 1e-14);
      CHECK_CLOSE(spec.separableH0->tripletMev, c.h0Triplet, 1e-14);
      CHECK_CLOSE(spec.separableH0->singletRangeFm, 2.0, 1e-14);
      CHECK_CLOSE(spec.separableH0->tripletRangeFm, 2.0, 1e-14);
    }
    CHECK(spec.w1.size() == 3);
    const PerturbativeLevel lv = perturbSector(spec);
    CHECK(lv.pointProtonRadius.has_value());
    CHECK(lv.chargeRadius.has_value());
    if (lv.pointProtonRadius) {
      CHECK_CLOSE(lv.pointProtonRadius->r, lv.matterRadius.r, 1e-12);
      CHECK_CLOSE(lv.pointProtonRadius->delta, lv.matterRadius.delta, 1e-12);
    }
    e0[ci] = lv.e0;

    // H0 matches the independent SU(4) separable deuteron solver with the
    // channel's central+spin-spin combination at the H0 range.
    const double h0Strength = (c.twoS == 0) ? c.h0Singlet : c.h0Triplet;
    Basis phys = b;
    for (double &w : phys.widths)
      w /= (Rbase * Rbase);
    const Interaction su =
        makeInteraction("separable", 2.0, h0Strength, 0.0, true, true, true);
    const SolveResult ref =
        solveNucleus(2, {trap}, su, phys, 1, tol, "0", 0.0, nullptr, nullptr,
                     nullptr, EigenOptions{}, nullptr, pc);
    CHECK(ref.levels.size() == 1);
    CHECK_CLOSE(lv.e0, ref.levels[0].energyMev,
                2e-7 * std::max(1.0, std::fabs(ref.levels[0].energyMev)));
    CHECK_CLOSE(lv.matterRadius.r, ref.levels[0].matterRadiusFm, 2e-6);

    // W1 pair expectation uses the W1 separable parameters independently.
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

    // W1 parameters are independent of H0: changing W1 pair strengths leaves
    // E0 fixed and scales the pair contribution.
    PerturbativeSectorSpec changed = spec;
    changed.w1[0].separablePair->singletMev *= 2.0;
    changed.w1[0].separablePair->tripletMev *= 2.0;
    const PerturbativeLevel lvChanged = perturbSector(changed);
    CHECK_CLOSE(lvChanged.e0, lv.e0, 1e-10 * std::max(1.0, std::fabs(lv.e0)));
    CHECK_CLOSE(lvChanged.pt.e1Split[(size_t)idxPair], 2.0 * expect,
                1e-7 * std::max(1.0, std::fabs(2.0 * expect)));

    CHECK_CLOSE(lv.e0, c.pinE0, 2e-5 * std::max(1.0, std::fabs(c.pinE0)));
    CHECK_CLOSE(lv.e1, c.pinE1, 2e-5 * std::max(1.0, std::fabs(c.pinE1)));
    CHECK_CLOSE(lv.e2, c.pinE2, 2e-5 * std::max(1.0, std::fabs(c.pinE2)));
    CHECK_CLOSE(lv.matterRadius.r, c.pinRm,
                2e-5 * std::max(1.0, std::fabs(c.pinRm)));
    CHECK_CLOSE(lv.matterRadius.delta, c.pinDRm, 2e-5);
    std::printf("  Set2 A=2 %s: E0 %.9f E1 %.9f E2 %.9f r %.6f dr %.6f "
                "pairE1 %.9f\n",
                c.name, lv.e0, lv.e1, lv.e2, lv.matterRadius.r,
                lv.matterRadius.delta, expect);
  }
  // Singlet/triplet H0 strengths differ, so the two channels split.
  CHECK(std::fabs(e0[0] - e0[1]) > 1e-5);

  // Capability rejections and separable-kernel L limits.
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
    PerturbativeSectorSpec spec = sectorSpecFromInventory(inv, base);
    CHECK(spec.w1[0].separablePair.has_value());
    expectInvalid(
        [&] {
          (void)explicitSeparablePairPotential(2, b, Rbase, 0, 2, 2,
                                               *spec.w1[0].separablePair);
        },
        "A=2 explicit channel path supports L=0 only");
    expectInvalid(
        [&] {
          (void)explicitSeparablePairPotential(2, b, Rbase, 0, 2, 1,
                                               *spec.w1[0].separablePair);
        },
        "A=2 explicit channel path supports L=0 only");

    // A=2 has no 4NF, even if an inventory carries one.
    OperatorInventory with4 = inv;
    with4.noW1ThreeNf = false;
    with4.noW1FourNf = false;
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
    with4.terms.push_back(t3);
    with4.terms.push_back(t4);
    validateInventory(with4);
    expectInvalid([&] { (void)sectorSpecFromInventory(with4, base); },
                  "no 3NF/4NF");
  }

  return gausscode_test::finish("TestSet2A2");
}
