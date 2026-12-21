// P6c-2a operator inventory gates: ordering defaults and validation, the
// canonical ordering record, the C0/projector conversions, and the
// SU(4)-study inventory reproducing the R39/R40 regression table through
// the explicit-sector driver (O33).
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <unistd.h>

#include "gausscode/Basis.h"
#include "gausscode/EftOperators.h"
#include "gausscode/Momentum.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/Perturbation.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"
#include "gausscode/TablePotential.h"

using namespace gausscode;

namespace {

int sourceIndex(const PerturbativeLevel &level, const std::string &name) {
  for (size_t i = 0; i < level.sourceNames.size(); ++i)
    if (level.sourceNames[i] == name)
      return (int)i;
  return -1;
}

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

InventoryTerm baseTerm(const std::string &label, InventoryKind kind,
                       const std::string &channel, int order, double strength) {
  InventoryTerm term;
  term.label = label;
  term.kind = kind;
  term.channel = channel;
  term.order = order;
  term.strength = strength;
  term.regulator = "none";
  term.source = "none";
  return term;
}

} // namespace

int main() {
  const double tol = 1e-8;
  const PhysConst pc;
  const EftRegulator reg{600.0, 2, 197.3269804};
  const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
  const std::string gaussReg = "gaussian2:Lambda=600MeV";

  // 1. C0 / projector / spin conversions (plan sec. 7).
  {
    // Spin decomposition in the paper's convention:
    // C_0^s = C_s - 3 C_t, C_0^t = C_s + C_t.
    const double cs = 2.0, ct = 0.5;
    const SingletTripletStrengths st = singletTripletFromSpin(cs, ct);
    CHECK_CLOSE(st.singlet, cs - 3.0 * ct, 1e-14);
    CHECK_CLOSE(st.triplet, cs + ct, 1e-14);
    // Sigma_1.sigma_2 eigenvalues: -3 (singlet) and +1 (triplet).
    CHECK_CLOSE(st.singlet, cs - 3.0 * ct, 1e-14);
    CHECK_CLOSE(st.triplet, cs + 1.0 * ct, 1e-14);
    double csBack = 0.0, ctBack = 0.0;
    spinFromSingletTriplet(st.singlet, st.triplet, csBack, ctBack);
    CHECK_CLOSE(csBack, cs, 1e-14);
    CHECK_CLOSE(ctBack, ct, 1e-14);
    // Equal-strength limit: C_0^s = C_0^t = g is the SU(4) common strength
    // (C_s = g, C_t = 0), and back.
    const double g = -16.95832788;
    const SingletTripletStrengths eq = singletTripletFromSpin(g, 0.0);
    CHECK_CLOSE(eq.singlet, g, 1e-15);
    CHECK_CLOSE(eq.triplet, g, 1e-15);
    spinFromSingletTriplet(g, g, csBack, ctBack);
    CHECK_CLOSE(csBack, g, 1e-15);
    CHECK_CLOSE(ctBack, 0.0, 1e-15);

    // Normalized projector <-> unnormalized contact: C_0 = sqrt(2/pi) R^3 g.
    const double R = 1.7;
    const double gp = 1.234;
    const double c0 = contactFromProjector(gp, R);
    CHECK_CLOSE(c0, std::sqrt(2.0 / 3.14159265358979323846) * gp * R * R * R,
                1e-13 * std::fabs(c0));
    CHECK_CLOSE(projectorFromContact(c0, R), gp, 1e-13 * std::fabs(gp));
    // Anchor the conversion to the existing NNTable kernels: the separable
    // table V = g u_0 u_0 must equal C_0 f(p') f(p) with f the power-2
    // Gaussian leg regulator at Lambda = 2/R.
    const double Rreg = 2.0 / reg.lambdaFm();
    const NNTable sep = separableTable(grid, gp, Rreg);
    const double c0Reg = contactFromProjector(gp, Rreg);
    const int np = (int)grid.p.size();
    std::vector<double> f((size_t)np);
    for (int i = 0; i < np; ++i)
      f[(size_t)i] = eftRegulatorFactor(grid.p[(size_t)i], reg);
    double maxSep = 0.0, maxDiff = 0.0;
    for (int i = 0; i < np; ++i)
      for (int j = 0; j < np; ++j) {
        const double want = c0Reg * f[(size_t)i] * f[(size_t)j];
        const double have = sep.s1s0[(size_t)i * np + j];
        maxSep = std::max(maxSep, std::fabs(want));
        maxDiff = std::max(maxDiff, std::fabs(have - want));
      }
    CHECK(maxSep > 0.0);
    CHECK(maxDiff < 1e-13 * maxSep);
    std::printf("  conversions: C0 = %.9f (R %.2f), separable vs contact "
                "max diff %.1e\n",
                c0, R, maxDiff / maxSep);
    bool threw = false;
    try {
      (void)contactFromProjector(gp, 0.0);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
  }

  // Tables for the SU(4)-study inventory: OPE parts and unit-coefficient
  // contact tables per channel (the inventory strength multiplies them).
  const NNTable opeCentral =
      eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Central, 12);
  const NNTable opeTensor =
      eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Tensor, 12);
  const NNTable unitS = eftContactTable(grid, {1.0, 0.0, 0.0, 0.0}, reg);
  const NNTable unitT = eftContactTable(grid, {0.0, 1.0, 0.0, 0.0}, reg);
  const NNTable unitSD = eftContactTable(grid, {0.0, 0.0, 0.0, 1.0}, reg);
  const NNTable unitP = eftContactTable(grid, {0.0, 0.0, 1.0, 0.0}, reg);
  const double c2s = -0.5, c2t = -0.5, c2sd = 0.3;

  // The SU(4)-study inventory of the R39/R40 regression table.
  auto su4Inventory = [&]() {
    OperatorInventory inv;
    inv.prescription = OrderingPrescription::SU4Study;
    InventoryTerm nnc =
        baseTerm("nn-common", InventoryKind::NNCommon, "", 0, -33.801424);
    nnc.fitted = true;
    nnc.rangeFm = 2.06472;
    nnc.source = "default-local";
    inv.terms.push_back(nnc);
    InventoryTerm opeC =
        baseTerm("ope-central", InventoryKind::OPE, "central", 0, 1.0);
    opeC.regulator = gaussReg;
    opeC.source = "analytic-ope";
    opeC.table = std::make_shared<NNTable>(opeCentral);
    inv.terms.push_back(opeC);
    InventoryTerm opeT =
        baseTerm("ope-tensor", InventoryKind::OPE, "tensor", 0, 1.0);
    opeT.regulator = gaussReg;
    opeT.source = "analytic-ope";
    opeT.table = std::make_shared<NNTable>(opeTensor);
    inv.terms.push_back(opeT);
    InventoryTerm s =
        baseTerm("c2s", InventoryKind::DerivativeContact, "1S0", 1, c2s);
    s.regulator = gaussReg;
    s.source = "analytic-contacts";
    s.table = std::make_shared<NNTable>(unitS);
    inv.terms.push_back(s);
    InventoryTerm t =
        baseTerm("c2t", InventoryKind::DerivativeContact, "3S1", 1, c2t);
    t.regulator = gaussReg;
    t.source = "analytic-contacts";
    t.table = std::make_shared<NNTable>(unitT);
    inv.terms.push_back(t);
    InventoryTerm sd =
        baseTerm("c2sd", InventoryKind::DerivativeContact, "SD", 1, c2sd);
    sd.regulator = gaussReg;
    sd.source = "analytic-contacts";
    sd.table = std::make_shared<NNTable>(unitSD);
    inv.terms.push_back(sd);
    return inv;
  };

  const Interaction su4 =
      makeInteraction("spin-local", 2.06472, -33.801424, 0.0, true, true, true);
  const std::vector<std::vector<double>> W3 = {{1.1, 0.4, 0.4, 0.9},
                                               {0.7, -0.25, -0.25, 1.3}};
  const Basis tri0 = makeBasis(3, W3, {0, 0, 0, 0});
  const Basis tri2 = makeBasis(3, W3, {1.0, 0.0, 0.6, 0.8});
  const std::vector<std::vector<double>> W4 = {
      {0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8},
      {0.6, -0.15, 0.05, -0.15, 1.3, 0.1, 0.05, 0.1, 1.0}};
  const Basis alp0 = makeBasis(4, W4, {0, 0, 0, 0, 0, 0});
  const Basis alp2 = makeBasis(4, W4, {1, 0, 0, 0, 1, 0});
  PerturbativeSectorSpec triSpec;
  triSpec.particles = 3;
  triSpec.basis0 = tri0;
  triSpec.basis2 = tri2;
  triSpec.force = su4;
  triSpec.twoS = 1;
  triSpec.twoT = 1;
  triSpec.overlapTolerance = tol;
  triSpec.physConst = pc;

  // 2. SU(4)-study ordering, record, and driver reproduction of the table.
  OperatorInventory inv = su4Inventory();
  applyOrdering(inv);
  validateInventory(inv);
  {
    OperatorInventory ordered = su4Inventory();
    applyOrdering(ordered);
    validateInventory(ordered);
    for (const InventoryTerm &term : ordered.terms)
      CHECK(term.placement.has_value());
    CHECK(isIterated(ordered.terms[0]));
    for (size_t i = 1; i < ordered.terms.size(); ++i)
      CHECK(!isIterated(ordered.terms[i]) &&
            *ordered.terms[i].placement == InventoryPlacement::W1);
    const std::string record = orderingRecord(ordered);
    const std::string want =
        "prescription=su4-study; iterated=nn-common(LO); "
        "w1=c2s(NLO),c2sd(NLO),c2t(NLO),ope-central(LO),ope-tensor(LO); "
        "w2=none; 4nf=none; iteration=W1-only";
    CHECK(record == want);
    const OrderingSummary summary = orderingSummary(ordered);
    CHECK(summary.prescription == "su4-study");
    CHECK(summary.iterated == "nn-common(LO)");
    CHECK(summary.w1 == "c2s(NLO),c2sd(NLO),c2t(NLO),ope-central(LO),"
                        "ope-tensor(LO)");
    CHECK(summary.w2 == "none" && summary.fourNf == "none");
    CHECK(summary.iteration == "W1-only" && summary.str() == want);
    CHECK(summary.compact() ==
          "prescription=su4-study;iterated=nn-common(LO);"
          "w1=c2s(NLO),c2sd(NLO),c2t(NLO),ope-central(LO),ope-tensor(LO);"
          "w2=none;4nf=none;iteration=W1-only");
    const std::string tableManifest = inventoryTableManifest(ordered);
    CHECK(tableManifest.find("c2s:") != std::string::npos);
    CHECK(tableManifest.find("ope-central:") != std::string::npos);
    CHECK(tableManifest.find("nn-common:") == std::string::npos);
    const std::string tableHash = inventoryTableHash(ordered);
    CHECK(tableHash.size() == 64);
    {
      OperatorInventory changed = ordered;
      NNTable modified = *ordered.terms[1].table;
      modified.s1s0[0] += 1.0;
      changed.terms[1].table = std::make_shared<NNTable>(modified);
      CHECK(inventoryTableHash(changed) != tableHash);
      CHECK(inventoryTableManifest(changed) != tableManifest);
    }
    CHECK(prescriptionName(OrderingPrescription::SU4Study) == "su4-study");
    CHECK(prescriptionName(OrderingPrescription::PPIInspired) ==
          "ppi-inspired");
    CHECK(placementName(InventoryPlacement::H0) == "H0");
    CHECK(placementName(InventoryPlacement::W1) == "W1");
    CHECK(placementName(InventoryPlacement::W2) == "W2");
    CHECK(orderName(0) == "LO" && orderName(1) == "NLO" &&
          orderName(2) == "N2LO");
    bool threw = false;
    try {
      (void)orderName(3);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    std::printf("  record: %s\n", record.c_str());
  }

  // Driver spec from the inventory: five groups (one per W1 term).
  const PerturbativeSectorSpec invSpec = sectorSpecFromInventory(inv, triSpec);
  {
    CHECK(invSpec.w1.size() == 5 && invSpec.w2.empty());
    CHECK(invSpec.w1[0].name == "ope-central" &&
          invSpec.w1[0].pairTerms.size() == 2);
    CHECK(invSpec.w1[1].name == "ope-tensor" &&
          invSpec.w1[1].tensorTerms.size() == 3);
    CHECK(invSpec.w1[2].name == "c2s" && invSpec.w1[2].pairTerms.size() == 1 &&
          invSpec.w1[2].pairTerms[0].strength == c2s);
    CHECK(invSpec.w1[3].name == "c2t" && invSpec.w1[3].pairTerms.size() == 1 &&
          invSpec.w1[3].pairTerms[0].strength == c2t);
    CHECK(invSpec.w1[4].name == "c2sd" &&
          invSpec.w1[4].tensorTerms.size() == 2);
    for (const SectorOperatorGroup &group : invSpec.w1)
      CHECK(!group.operatorId.empty());
    CHECK(invSpec.w1[0].operatorId != invSpec.w1[1].operatorId);

    const PerturbativeLevel lv = perturbSector(invSpec);
    CHECK(lv.sourceNames.size() == 5);
    for (const char *name : {"ope-central", "ope-tensor", "c2s", "c2t", "c2sd"})
      CHECK(sourceIndex(lv, name) >= 0);
    CHECK(lv.sourceSplit.size() == 25);
    double splitSum = 0.0;
    for (double v : lv.sourceSplit)
      splitSum += v;
    CHECK_CLOSE(splitSum, lv.e2Iter,
                1e-9 * std::max(1.0, std::fabs(lv.e2Iter)));
    // R39/R40 triton SU(4) regression numbers.
    CHECK_CLOSE(lv.e0, -5.137711, 2e-5 * 5.137711);
    CHECK_CLOSE(lv.e1, 3.577105, 2e-5 * 3.577105);
    CHECK_CLOSE(lv.e2, -0.970023, 2e-5 * 0.970023);
    CHECK_CLOSE(lv.matterRadius.r, 2.14446, 2e-5 * 2.14446);
    CHECK_CLOSE(lv.matterRadius.delta, 0.013336, 2e-5);
    CHECK_CLOSE(lv.pointProtonRadius->r, 2.14446, 2e-5 * 2.14446);
    CHECK_CLOSE(lv.pointProtonRadius->delta, 0.013336, 2e-5);
    CHECK_CLOSE(lv.chargeRadius->r, 2.26003, 2e-5 * 2.26003);
    CHECK_CLOSE(lv.chargeRadius->delta, 0.012654, 2e-5);

    // Direct two-group spec (OPE + contacts merged into the central and
    // tensor tables) must give the same level.
    EftContactCoefficients cc;
    cc.c2sMevFm5 = c2s;
    cc.c2tMevFm5 = c2t;
    cc.c2sdMevFm5 = c2sd;
    const NNTable contact = eftContactTable(grid, cc, reg);
    NNTable cent = opeCentral;
    for (size_t k = 0; k < cent.s1s0.size(); ++k) {
      cent.s1s0[k] += contact.s1s0[k];
      cent.s3s1[k] += contact.s3s1[k];
    }
    NNTable tens = opeTensor;
    for (size_t k = 0; k < tens.sd.size(); ++k) {
      tens.sd[k] += contact.sd[k];
      tens.ds[k] += contact.ds[k];
    }
    PerturbativeSectorSpec direct = triSpec;
    SectorOperatorGroup gC;
    gC.name = "central";
    gC.operatorId = "central|direct|test";
    gC.pairTerms = {{&cent.s1s0, 0, 0, 1, 1.0, &cent},
                    {&cent.s3s1, 0, 1, 0, 1.0, &cent}};
    SectorOperatorGroup gT;
    gT.name = "tensor";
    gT.operatorId = "tensor|direct|test";
    gT.tensorTerms = {{&tens.sd, 0, 2, 1, 1, 0, 1.0, &tens},
                      {&tens.ds, 2, 0, 1, 1, 0, 1.0, &tens},
                      {&tens.d3d1, 2, 2, 1, 1, 0, 1.0, &tens}};
    direct.w1 = {gC, gT};
    const PerturbativeLevel lvd = perturbSector(direct);
    CHECK_CLOSE(lv.e0, lvd.e0, 1e-10 * std::max(1.0, std::fabs(lv.e0)));
    CHECK_CLOSE(lv.e1, lvd.e1, 1e-9 * std::max(1.0, std::fabs(lv.e1)));
    CHECK_CLOSE(lv.e2, lvd.e2, 1e-8 * std::max(1.0, std::fabs(lv.e2)));
    CHECK_CLOSE(lv.matterRadius.r, lvd.matterRadius.r, 1e-8);
    CHECK_CLOSE(lv.matterRadius.delta, lvd.matterRadius.delta, 1e-8);
    CHECK_CLOSE(lv.chargeRadius->delta, lvd.chargeRadius->delta, 1e-8);
    std::printf("  SU4 inventory triton: E0 %.6f E1 %.6f E2 %.6f | dr_m "
                "%+.6f (vs direct %.6f)\n",
                lv.e0, lv.e1, lv.e2, lv.matterRadius.delta,
                lvd.matterRadius.delta);

    // Alpha SU(4) regression row through the same inventory.
    PerturbativeSectorSpec alpSpec;
    alpSpec.particles = 4;
    alpSpec.basis0 = alp0;
    alpSpec.basis2 = alp2;
    alpSpec.force = su4;
    alpSpec.twoS = 0;
    alpSpec.twoT = 0;
    alpSpec.overlapTolerance = tol;
    alpSpec.physConst = pc;
    const PerturbativeLevel lvA =
        perturbSector(sectorSpecFromInventory(inv, alpSpec));
    CHECK_CLOSE(lvA.e0, -16.611703, 2e-5 * 16.611703);
    CHECK_CLOSE(lvA.e1, 7.177907, 2e-5 * 7.177907);
    CHECK_CLOSE(lvA.e2, -2.150025, 2e-5 * 2.150025);
    CHECK_CLOSE(lvA.matterRadius.r, 2.26656, 2e-5 * 2.26656);
    CHECK_CLOSE(lvA.matterRadius.delta, 0.013855, 2e-5);
    CHECK_CLOSE(lvA.chargeRadius->r, 2.40038, 2e-5 * 2.40038);
    CHECK_CLOSE(lvA.chargeRadius->delta, 0.013083, 2e-5);
    std::printf("  SU4 inventory alpha : E0 %.6f E1 %.6f E2 %.6f | dr_m "
                "%+.6f\n",
                lvA.e0, lvA.e1, lvA.e2, lvA.matterRadius.delta);
  }

  // 3. Validation and driver rejection cases.
  {
    auto expectInvalid = [&](const std::function<void()> &fn,
                             const char *fragment) {
      bool caught = false;
      std::string message;
      try {
        fn();
      } catch (const std::invalid_argument &e) {
        caught = true;
        message = e.what();
      }
      CHECK(caught);
      if (caught && message.find(fragment) == std::string::npos) {
        std::printf("  message mismatch: '%s' (wanted '%s')\n", message.c_str(),
                    fragment);
        CHECK(false);
      }
    };

    // Missing / duplicated / misplaced common NN strength.
    {
      OperatorInventory bad = su4Inventory();
      bad.terms.erase(bad.terms.begin());
      applyOrdering(bad);
      expectInvalid([&] { validateInventory(bad); }, "NNCommon");
    }
    {
      OperatorInventory bad = su4Inventory();
      InventoryTerm extra = bad.terms.front();
      extra.label = "nn-common-2";
      bad.terms.push_back(extra);
      applyOrdering(bad);
      expectInvalid([&] { validateInventory(bad); }, "double counting");
    }
    {
      OperatorInventory bad = su4Inventory();
      bad.terms.front().placement = InventoryPlacement::W1;
      applyOrdering(bad);
      expectInvalid([&] { validateInventory(bad); }, "NNCommon");
    }
    {
      OperatorInventory bad = su4Inventory();
      expectInvalid([&] { validateInventory(bad); }, "no placement");
    }
    {
      OperatorInventory bad = su4Inventory();
      InventoryTerm dup = bad.terms[3]; // same c2s key, different placement
      dup.label = "c2s-w2";
      dup.placement = InventoryPlacement::W2;
      bad.terms.push_back(dup);
      applyOrdering(bad);
      expectInvalid([&] { validateInventory(bad); }, "double counting");
    }
    {
      OperatorInventory bad = su4Inventory();
      bad.terms[3].order = 0; // derivative contact at LO
      bad.terms[3].placement = InventoryPlacement::W1;
      applyOrdering(bad);
      expectInvalid([&] { validateInventory(bad); }, "order >= 1");
    }
    {
      OperatorInventory bad = su4Inventory();
      bad.terms[1].channel = "both";
      applyOrdering(bad);
      expectInvalid([&] { validateInventory(bad); }, "channel");
    }
    {
      OperatorInventory bad = su4Inventory();
      bad.terms[1].placement = InventoryPlacement::H0;
      applyOrdering(bad);
      expectInvalid([&] { validateInventory(bad); }, "W1 or W2");
    }
    {
      OperatorInventory bad = su4Inventory();
      bad.terms[3].regulator.clear();
      applyOrdering(bad);
      expectInvalid([&] { validateInventory(bad); }, "provenance");
    }
    {
      OperatorInventory bad = su4Inventory();
      bad.terms[0].label = "bad label";
      applyOrdering(bad);
      expectInvalid([&] { validateInventory(bad); }, "whitespace");
    }

    // Force consistency between the inventory and spec.force.
    {
      PerturbativeSectorSpec bad = triSpec;
      bad.force =
          makeInteraction("spin-local", 2.06472, -30.0, 0.0, true, true, true);
      expectInvalid([&] { (void)sectorSpecFromInventory(inv, bad); },
                    "does not match");
    }
    {
      PerturbativeSectorSpec bad = triSpec;
      bad.force = defaultInteraction("spin-local"); // spinMev != 0
      expectInvalid([&] { (void)sectorSpecFromInventory(inv, bad); },
                    "spinMev = 0");
    }
    {
      PerturbativeSectorSpec bad = triSpec;
      bad.force.terms.push_back({3, 2.0, -5.0, 1});
      expectInvalid([&] { (void)sectorSpecFromInventory(inv, bad); },
                    "does not match the H0 many-body terms");
    }

    // Scalar 3NF / model 4NF in H0: valid inventory and record, rejected by
    // the explicit-sector driver; 4NF placement configurable.
    {
      OperatorInventory with3 = su4Inventory();
      InventoryTerm t3 = baseTerm("3nf", InventoryKind::Scalar3NF, "", 0, -5.0);
      t3.fitted = true;
      t3.kappaFm2 = 2.0;
      with3.terms.push_back(t3);
      applyOrdering(with3);
      validateInventory(with3);
      const std::string record = orderingRecord(with3);
      CHECK(record.find("iterated=3nf(LO),nn-common(LO)") != std::string::npos);
      CHECK(record.find("4nf=none") != std::string::npos);
      CHECK(isIterated(with3.terms.back()));
      expectInvalid([&] { (void)sectorSpecFromInventory(with3, triSpec); },
                    "many-body");
    }
    {
      OperatorInventory with4 = su4Inventory();
      InventoryTerm t4 = baseTerm("4nf", InventoryKind::Model4NF, "", 1, 2.0);
      t4.kappaFm2 = 1.5;
      with4.terms.push_back(t4);
      applyOrdering(with4);
      validateInventory(with4);
      CHECK(with4.terms.back().placement == InventoryPlacement::H0);
      std::string record = orderingRecord(with4);
      CHECK(record.find("iterated=4nf(NLO),nn-common(LO)") !=
            std::string::npos);
      CHECK(record.find("4nf=H0") != std::string::npos);
      expectInvalid([&] { (void)sectorSpecFromInventory(with4, triSpec); },
                    "many-body");
      setFourBodyPlacement(with4, InventoryPlacement::W1);
      validateInventory(with4);
      record = orderingRecord(with4);
      CHECK(record.find("4nf=W1") != std::string::npos);
      CHECK(record.find("w1=4nf(NLO),c2s(NLO),") != std::string::npos);
      CHECK(record.find("iteration=W1-only") != std::string::npos);
      {
        const PerturbativeSectorSpec w1Spec =
            sectorSpecFromInventory(with4, triSpec);
        CHECK(w1Spec.w1.size() == 6);
        CHECK(w1Spec.w1.back().name == "4nf");
        CHECK(w1Spec.w1.back().manyBodyTerms.size() == 1);
        CHECK(w1Spec.w1.back().manyBodyTerms[0].bodyRank == 4);
        const PerturbativeLevel lvW1 = perturbSector(w1Spec);
        CHECK(lvW1.sourceNames.size() == 6);
        // A=3 has no 4-body matrix element, so the W1 source is zero.
        const PerturbativeLevel lvBase =
            perturbSector(sectorSpecFromInventory(inv, triSpec));
        CHECK_CLOSE(lvW1.e1, lvBase.e1,
                    1e-12 * std::max(1.0, std::fabs(lvBase.e1)));
        CHECK_CLOSE(lvW1.e2, lvBase.e2,
                    1e-12 * std::max(1.0, std::fabs(lvBase.e2)));
      }
      setFourBodyPlacement(with4, InventoryPlacement::W2);
      validateInventory(with4);
      record = orderingRecord(with4);
      CHECK(record.find("4nf=W2") != std::string::npos);
      CHECK(record.find("iteration=W1+W2") != std::string::npos);
      {
        const PerturbativeSectorSpec w2Spec =
            sectorSpecFromInventory(with4, triSpec);
        CHECK(w2Spec.w1.size() == 5 && w2Spec.w2.size() == 1);
        CHECK(w2Spec.w2[0].name == "4nf");
        const PerturbativeLevel lvW2 = perturbSector(w2Spec);
        CHECK(lvW2.hasW2 && lvW2.w2SourceNames.size() == 1);
        CHECK(lvW2.w2SourceNames[0] == "4nf");
        CHECK_CLOSE(lvW2.e2Direct, 0.0, 1e-12);
      }
      // Second 4NF is double counting.
      OperatorInventory two4 = with4;
      InventoryTerm extra =
          baseTerm("4nf-b", InventoryKind::Model4NF, "", 2, 1.0);
      extra.kappaFm2 = 1.0;
      two4.terms.push_back(extra);
      applyOrdering(two4);
      expectInvalid([&] { validateInventory(two4); }, "Model4NF");
      // Moving a 4NF that is not present throws.
      OperatorInventory noFour = su4Inventory();
      expectInvalid(
          [&] { setFourBodyPlacement(noFour, InventoryPlacement::W1); },
          "no Model4NF");
    }

    // FittedShift: order-specific shift of a lower-order fitted contact.
    {
      OperatorInventory withShift = su4Inventory();
      withShift.terms[3].fitted = true; // base c2s is fitted at NLO
      InventoryTerm shift =
          baseTerm("c2s-n2lo", InventoryKind::FittedShift, "1S0", 2, -0.02);
      shift.fitted = true;
      shift.shifts = "c2s";
      shift.regulator = gaussReg;
      shift.source = "analytic-contacts";
      shift.table = std::make_shared<NNTable>(unitS);
      withShift.terms.push_back(shift);
      applyOrdering(withShift);
      validateInventory(withShift);
      CHECK(withShift.terms.back().placement == InventoryPlacement::W2);
      const std::string record = orderingRecord(withShift);
      CHECK(record.find("w2=c2s-n2lo(N2LO)") != std::string::npos);
      CHECK(record.find("iteration=W1+W2") != std::string::npos);
      const PerturbativeSectorSpec shifted =
          sectorSpecFromInventory(withShift, triSpec);
      CHECK(shifted.w1.size() == 5 && shifted.w2.size() == 1);
      CHECK(shifted.w2[0].name == "c2s-n2lo");
      CHECK(shifted.w2[0].pairTerms.size() == 1);
      CHECK(shifted.w2[0].pairTerms[0].strength == -0.02);
      CHECK(shifted.w2[0].pairTerms[0].table ==
            withShift.terms.back().table.get());
      CHECK(shifted.w2[0].pairTerms[0].block ==
            &withShift.terms.back().table->s1s0);

      // Shift of an unfitted base, equal order, unknown base, wrong channel,
      // shift in H0 and double counting are rejected.
      OperatorInventory unfitted = su4Inventory();
      unfitted.terms.push_back(shift);
      applyOrdering(unfitted);
      expectInvalid([&] { validateInventory(unfitted); }, "not marked fitted");
      OperatorInventory low = su4Inventory();
      low.terms[3].fitted = true;
      InventoryTerm sameOrder = shift;
      sameOrder.order = 1;
      sameOrder.label = "c2s-shift-nlo";
      low.terms.push_back(sameOrder);
      applyOrdering(low);
      expectInvalid([&] { validateInventory(low); }, "higher order");
      OperatorInventory ghost = su4Inventory();
      ghost.terms[3].fitted = true;
      InventoryTerm unknown = shift;
      unknown.shifts = "ghost";
      ghost.terms.push_back(unknown);
      applyOrdering(ghost);
      expectInvalid([&] { validateInventory(ghost); }, "unknown term");
      OperatorInventory wrongChannel = su4Inventory();
      wrongChannel.terms[3].fitted = true;
      InventoryTerm ch = shift;
      ch.channel = "3S1";
      wrongChannel.terms.push_back(ch);
      applyOrdering(wrongChannel);
      expectInvalid([&] { validateInventory(wrongChannel); },
                    "channel differs");
      OperatorInventory inH0 = su4Inventory();
      inH0.terms[3].fitted = true;
      InventoryTerm h0 = shift;
      h0.placement = InventoryPlacement::H0;
      inH0.terms.push_back(h0);
      applyOrdering(inH0);
      expectInvalid([&] { validateInventory(inH0); }, "W1 or W2");
      OperatorInventory twice = su4Inventory();
      twice.terms[3].fitted = true;
      InventoryTerm second = shift;
      second.label = "c2s-n2lo-b";
      twice.terms.push_back(shift);
      twice.terms.push_back(second);
      applyOrdering(twice);
      expectInvalid([&] { validateInventory(twice); }, "double counting");
    }

    // 3P0 derivative contact: valid inventory and L=1 pair-wave source.
    {
      OperatorInventory withP = su4Inventory();
      InventoryTerm p =
          baseTerm("cp0", InventoryKind::DerivativeContact, "3P0", 1, 0.1);
      p.regulator = gaussReg;
      p.source = "analytic-contacts";
      p.table = std::make_shared<NNTable>(unitP);
      withP.terms.push_back(p);
      applyOrdering(withP);
      validateInventory(withP);
      const PerturbativeSectorSpec filled =
          sectorSpecFromInventory(withP, triSpec);
      const SectorOperatorGroup *cp0 = nullptr;
      for (const SectorOperatorGroup &g : filled.w1)
        if (g.name == "cp0")
          cp0 = &g;
      CHECK(cp0 != nullptr);
      if (cp0 != nullptr) {
        CHECK(cp0->pairTerms.empty() && cp0->tensorTerms.empty());
        CHECK(cp0->pairWaveTerms.size() == 1);
        const ExplicitTensorTerm &term = cp0->pairWaveTerms.front();
        CHECK(term.lp == 1 && term.l == 1 && term.s == 1 && term.j == 0 &&
              term.t == 1);
        CHECK(cp0->pairWaveTerms.front().block != nullptr &&
              cp0->pairWaveTerms.front().table != nullptr);
        CHECK(cp0->pairWaveTerms.front().table->p30.size() == unitP.p30.size());
      }
      const PerturbativeLevel lvCp0 = perturbSector(filled);
      CHECK(lvCp0.sourceNames.size() == filled.w1.size());
      bool sawCp0 = false;
      for (const std::string &nm : lvCp0.sourceNames)
        if (nm == "cp0")
          sawCp0 = true;
      CHECK(sawCp0);
      CHECK(std::isfinite(lvCp0.e0) && std::isfinite(lvCp0.e1) &&
            std::isfinite(lvCp0.e2));
    }

    // OPE 3P0 channel: L=1 pair-wave source on the table p30 block.
    {
      const auto opeP30 =
          eftOpeChannelBlocks(grid, EftOpeConstants{}, reg,
                              {PairChannel{1, 1, 0, 1}}, EftOpePart::Both, 8);
      CHECK(opeP30.size() == 1 && opeP30[0].lp == 1 && opeP30[0].l == 1);
      NNTable opePTable;
      opePTable.p = grid.p;
      opePTable.w = grid.w;
      opePTable.p30 = opeP30[0].values;
      OperatorInventory withOpeP = su4Inventory();
      InventoryTerm op = baseTerm("ope-3p0", InventoryKind::OPE, "3P0", 0, 1.0);
      op.regulator = gaussReg;
      op.source = "analytic-ope";
      op.table = std::make_shared<NNTable>(opePTable);
      withOpeP.terms.push_back(op);
      applyOrdering(withOpeP);
      validateInventory(withOpeP);
      const PerturbativeSectorSpec filled =
          sectorSpecFromInventory(withOpeP, triSpec);
      const SectorOperatorGroup *g = nullptr;
      for (const SectorOperatorGroup &candidate : filled.w1)
        if (candidate.name == "ope-3p0")
          g = &candidate;
      CHECK(g != nullptr);
      if (g != nullptr) {
        CHECK(g->pairTerms.empty() && g->tensorTerms.empty());
        CHECK(g->pairWaveTerms.size() == 1);
        const ExplicitTensorTerm &term = g->pairWaveTerms.front();
        CHECK(term.lp == 1 && term.l == 1 && term.s == 1 && term.j == 0 &&
              term.t == 1);
        CHECK(term.table != nullptr &&
              term.table->p30.size() == opePTable.p30.size());
      }
      const PerturbativeLevel lv = perturbSector(filled);
      bool saw = false;
      for (const std::string &nm : lv.sourceNames)
        if (nm == "ope-3p0")
          saw = true;
      CHECK(saw && std::isfinite(lv.e0) && std::isfinite(lv.e1) &&
            std::isfinite(lv.e2));
      // A malformed OPE channel is still rejected.
      OperatorInventory bad = su4Inventory();
      InventoryTerm opBad =
          baseTerm("ope-bad", InventoryKind::OPE, "3P1", 0, 1.0);
      opBad.regulator = gaussReg;
      opBad.source = "analytic-ope";
      opBad.table = std::make_shared<NNTable>(opePTable);
      bad.terms.push_back(opBad);
      applyOrdering(bad);
      expectInvalid([&] { validateInventory(bad); }, "OPE");
    }

    // Table-coupled term without an attached table.
    {
      OperatorInventory noTable = su4Inventory();
      noTable.terms[3].table.reset();
      applyOrdering(noTable);
      validateInventory(noTable);
      expectInvalid([&] { (void)sectorSpecFromInventory(noTable, triSpec); },
                    "no attached NNTable");
    }

    // Explicit W2 placement is kept by applyOrdering: e2Direct equals the
    // E1 expectation of that term and e2Iter is unchanged.
    {
      OperatorInventory explicitW2 = su4Inventory();
      explicitW2.terms[3].placement = InventoryPlacement::W2; // c2s in W2
      applyOrdering(explicitW2);
      validateInventory(explicitW2);
      CHECK(*explicitW2.terms[3].placement == InventoryPlacement::W2);
      const PerturbativeSectorSpec w2Spec =
          sectorSpecFromInventory(explicitW2, triSpec);
      CHECK(w2Spec.w1.size() == 4 && w2Spec.w2.size() == 1);
      CHECK(w2Spec.w2[0].name == "c2s");
      const PerturbativeLevel lvBase =
          perturbSector(sectorSpecFromInventory(inv, triSpec));
      const PerturbativeLevel lvW = perturbSector(w2Spec);
      CHECK(lvW.hasW2);
      // e2Direct is <0|c2s|0>, the E1 expectation of the c2s group (source
      // 2 of the full inventory); the iterated term loses the c2s source
      // contribution from the 5-group quadratic form.
      const int c2sIdx = sourceIndex(lvBase, "c2s");
      CHECK(c2sIdx >= 0);
      CHECK_CLOSE(lvW.e2Direct, lvBase.pt.e1Split[(size_t)c2sIdx],
                  1e-12 * std::max(1.0, std::fabs(lvW.e2Direct)));
      double c2sPart = lvBase.sourceSplit[(size_t)(c2sIdx * 5 + c2sIdx)];
      for (int j = 0; j < 5; ++j)
        if (j != c2sIdx)
          c2sPart += lvBase.sourceSplit[(size_t)(c2sIdx * 5 + j)] +
                     lvBase.sourceSplit[(size_t)(j * 5 + c2sIdx)];
      CHECK_CLOSE(lvW.e2Iter, lvBase.e2Iter - c2sPart,
                  1e-8 * std::max(1.0, std::fabs(lvW.e2Iter)));
      CHECK_CLOSE(lvW.e2, lvW.e2Direct + lvW.e2Iter,
                  1e-9 * std::max(1.0, std::fabs(lvW.e2)));
      const std::string record = orderingRecord(explicitW2);
      CHECK(record.find("w2=c2s(NLO)") != std::string::npos);
      CHECK(record.find("iteration=W1+W2") != std::string::npos);
    }
  }

  // 4. PPI-inspired inventory: independent singlet/triplet LO, scalar 3NF,
  // W1 operators/shifts/4NF, record, and driver rejection.
  {
    OperatorInventory ppi;
    ppi.prescription = OrderingPrescription::PPIInspired;
    InventoryTerm s =
        baseTerm("nn-lo-singlet", InventoryKind::NNSinglet, "", 0, -20.0);
    s.fitted = true;
    s.rangeFm = 1.77479439;
    s.regulator = "separable";
    s.source = "separable-table";
    ppi.terms.push_back(s);
    InventoryTerm t =
        baseTerm("nn-lo-triplet", InventoryKind::NNTriplet, "", 0, -12.0);
    t.fitted = true;
    t.rangeFm = 1.77479439;
    t.regulator = "separable";
    t.source = "separable-table";
    ppi.terms.push_back(t);
    InventoryTerm t3 = baseTerm("3nf", InventoryKind::Scalar3NF, "", 0, -4.5);
    t3.fitted = true;
    t3.kappaFm2 = 2.0;
    ppi.terms.push_back(t3);
    InventoryTerm opeC =
        baseTerm("ope-central", InventoryKind::OPE, "central", 0, 1.0);
    opeC.regulator = gaussReg;
    opeC.source = "analytic-ope";
    opeC.table = std::make_shared<NNTable>(opeCentral);
    ppi.terms.push_back(opeC);
    InventoryTerm opeT =
        baseTerm("ope-tensor", InventoryKind::OPE, "tensor", 0, 1.0);
    opeT.regulator = gaussReg;
    opeT.source = "analytic-ope";
    opeT.table = std::make_shared<NNTable>(opeTensor);
    ppi.terms.push_back(opeT);
    struct ContactDef {
      const char *label;
      const char *channel;
      double strength;
      const NNTable *table;
    };
    const ContactDef contacts[4] = {{"c2s", "1S0", -0.4, &unitS},
                                    {"c2t", "3S1", -0.4, &unitT},
                                    {"c2sd", "SD", 0.25, &unitSD},
                                    {"cp0", "3P0", 0.1, &unitP}};
    for (const ContactDef &c : contacts) {
      InventoryTerm ct = baseTerm(c.label, InventoryKind::DerivativeContact,
                                  c.channel, 1, c.strength);
      ct.fitted = true;
      ct.regulator = gaussReg;
      ct.source = "analytic-contacts";
      ct.table = std::make_shared<NNTable>(*c.table);
      ppi.terms.push_back(ct);
    }
    InventoryTerm shiftS =
        baseTerm("shift-singlet", InventoryKind::FittedShift, "", 1, -0.5);
    shiftS.fitted = true;
    shiftS.shifts = "nn-lo-singlet";
    shiftS.regulator = "separable";
    shiftS.source = "fit";
    ppi.terms.push_back(shiftS);
    InventoryTerm shift3 =
        baseTerm("shift-3nf", InventoryKind::FittedShift, "", 1, 0.3);
    shift3.fitted = true;
    shift3.shifts = "3nf";
    shift3.regulator = "none";
    shift3.source = "fit";
    ppi.terms.push_back(shift3);
    InventoryTerm t4 = baseTerm("4nf", InventoryKind::Model4NF, "", 1, 2.0);
    t4.kappaFm2 = 1.2;
    ppi.terms.push_back(t4);

    OperatorInventory ordered = ppi;
    applyOrdering(ordered);
    validateInventory(ordered);
    const std::string record = orderingRecord(ordered);
    const std::string want =
        "prescription=ppi-inspired; "
        "iterated=3nf(LO),nn-lo-singlet(LO),nn-lo-triplet(LO); "
        "w1=4nf(NLO),c2s(NLO),c2sd(NLO),c2t(NLO),cp0(NLO),ope-central(LO),"
        "ope-tensor(LO),shift-3nf(NLO),shift-singlet(NLO); w2=none; 4nf=W1; "
        "iteration=W1-only";
    CHECK(record == want);
    std::printf("  record: %s\n", record.c_str());
    // Driver requires the PPI-inspired many-body H0 terms (the inventory's
    // Scalar3NF) in spec.force.terms; triSpec has none.
    {
      bool caught = false;
      std::string message;
      try {
        (void)sectorSpecFromInventory(ordered, triSpec);
      } catch (const std::invalid_argument &e) {
        caught = true;
        message = e.what();
      }
      CHECK(caught);
      CHECK(message.find("many-body") != std::string::npos);
    }
    // Equal singlet and triplet strengths stay valid (SU(4) limit).
    {
      OperatorInventory eq = ppi;
      eq.terms[0].strength = -15.0;
      eq.terms[1].strength = -15.0;
      applyOrdering(eq);
      validateInventory(eq);
      const SingletTripletStrengths st = singletTripletFromSpin(-15.0, 0.0);
      CHECK_CLOSE(st.singlet, -15.0, 1e-14);
      CHECK_CLOSE(st.triplet, -15.0, 1e-14);
    }
    // PPI prescription rules.
    auto checkBad = [&](const std::function<void(OperatorInventory &)> &mutate,
                        const char *fragment) {
      OperatorInventory bad = ppi;
      mutate(bad);
      applyOrdering(bad);
      bool caught = false;
      try {
        validateInventory(bad);
      } catch (const std::invalid_argument &e) {
        caught = true;
        if (std::string(e.what()).find(fragment) == std::string::npos) {
          std::printf("  message mismatch: '%s' (wanted '%s')\n", e.what(),
                      fragment);
          CHECK(false);
        }
      }
      CHECK(caught);
    };
    checkBad(
        [](OperatorInventory &b) {
          b.prescription = OrderingPrescription::SU4Study;
        },
        "NNSinglet");
    checkBad(
        [](OperatorInventory &b) {
          b.terms.push_back(
              baseTerm("nn-common", InventoryKind::NNCommon, "", 0, -10.0));
          b.terms.back().rangeFm = 2.0;
        },
        "NNCommon");
    checkBad(
        [](OperatorInventory &b) {
          b.terms.erase(b.terms.begin() + 10); // shift-3nf
          b.terms.erase(b.terms.begin() + 2);  // 3nf
        },
        "Scalar3NF");
    checkBad([](OperatorInventory &b) { b.terms.erase(b.terms.begin() + 1); },
             "NNTriplet");
    checkBad(
        [](OperatorInventory &b) {
          b.terms[0].placement = InventoryPlacement::W1;
        },
        "NNSinglet");
    // 4NF placement remains configurable for PPI-inspired counting.
    {
      OperatorInventory moved = ppi;
      setFourBodyPlacement(moved, InventoryPlacement::H0);
      applyOrdering(moved);
      validateInventory(moved);
      const std::string r = orderingRecord(moved);
      CHECK(r.find("4nf=H0") != std::string::npos);
      CHECK(r.find("iterated=3nf(LO),4nf(NLO),nn-lo-singlet(LO),"
                   "nn-lo-triplet(LO)") != std::string::npos);
      setFourBodyPlacement(moved, InventoryPlacement::W2);
      validateInventory(moved);
      const std::string r2 = orderingRecord(moved);
      CHECK(r2.find("4nf=W2") != std::string::npos);
      CHECK(r2.find("iteration=W1+W2") != std::string::npos);
    }
  }

  // 5. P6d-1 / R57 table-driven inventory: designated LO/NLO/N2LO tables,
  // consistency validation, cumulative differences and coverage.
  {
    namespace tfs = std::filesystem;
    const tfs::path nnDir =
        tfs::path(GAUSSCODE_SOURCE_DIR) / "cpp/tests/fixtures/nn";
    auto loadTable = [&](const char *name) {
      return std::make_shared<NNTable>(readNNTable((nnDir / name).string()));
    };
    const std::string unique =
        "gausscode_test_tablepot_" + std::to_string((long long)getpid());
    const tfs::path tmpDir = tfs::temp_directory_path() / unique;
    tfs::create_directories(tmpDir);
    auto writeFile = [](const tfs::path &path, const std::string &text) {
      std::ofstream out(path);
      out << text;
    };
    auto tableInventory = [&](TablePieces pieces) {
      OperatorInventory tinv;
      tinv.prescription = OrderingPrescription::TableDriven;
      tinv.pieces = pieces;
      struct Slot {
        const char *label;
        int order;
        const char *file;
      };
      const Slot slots[3] = {{"nn-lo", 0, "mmwly_600_lo.txt"},
                             {"nn-nlo", 1, "mmwly_600_nlo.txt"},
                             {"nn-n2lo", 2, "mmwly_600_n2lo.txt"}};
      for (const Slot &s : slots) {
        InventoryTerm t = baseTerm(s.label, InventoryKind::NNTablePotential, "",
                                   s.order, 1.0);
        t.regulator = "gaussian";
        t.source = "fdv2";
        t.table = loadTable(s.file);
        tinv.terms.push_back(t);
      }
      applyOrdering(tinv);
      validateInventory(tinv);
      return tinv;
    };
    auto maxRelDiff = [](const std::vector<double> &a,
                         const std::vector<double> &b) {
      if (a.size() != b.size())
        return 1e300;
      double scale = 0.0, diff = 0.0;
      for (size_t k = 0; k < a.size(); ++k) {
        scale = std::max(scale, std::max(std::fabs(a[k]), std::fabs(b[k])));
        diff = std::max(diff, std::fabs(a[k] - b[k]));
      }
      return diff / std::max(scale, 1e-300);
    };
    auto diffVec = [](const std::vector<double> &a,
                      const std::vector<double> &b) {
      std::vector<double> out(a.size());
      for (size_t k = 0; k < a.size(); ++k)
        out[k] = a[k] - b[k];
      return out;
    };
    auto addTables = [](const NNTable &a, const NNTable &b) {
      NNTable out = a;
      auto addVec = [](std::vector<double> &x, const std::vector<double> &y) {
        for (size_t k = 0; k < x.size(); ++k)
          x[k] += y[k];
      };
      addVec(out.s1s0, b.s1s0);
      addVec(out.s3s1, b.s3s1);
      addVec(out.sd, b.sd);
      addVec(out.ds, b.ds);
      addVec(out.d3d1, b.d3d1);
      return out;
    };
    auto expectInvalid = [&](const std::function<void()> &fn,
                             const char *fragment) {
      bool caught = false;
      std::string message;
      try {
        fn();
      } catch (const std::invalid_argument &e) {
        caught = true;
        message = e.what();
      } catch (const std::runtime_error &e) {
        caught = true;
        message = e.what();
      }
      CHECK(caught);
      if (caught && message.find(fragment) == std::string::npos) {
        std::printf("  message mismatch: '%s' (wanted '%s')\n", message.c_str(),
                    fragment);
        CHECK(false);
      }
    };

    // Ordering defaults: LO -> H0, NLO -> W1, N2LO -> W2.
    OperatorInventory tinv = tableInventory(TablePieces::Incremental);
    for (size_t k = 0; k < 3; ++k) {
      const InventoryPlacement want =
          k == 0 ? InventoryPlacement::H0
                 : (k == 1 ? InventoryPlacement::W1 : InventoryPlacement::W2);
      CHECK(*tinv.terms[k].placement == want);
      CHECK(isIterated(tinv.terms[k]) == (k == 0));
    }
    const std::string rec = orderingRecord(tinv);
    CHECK(rec == "prescription=table-driven; iterated=nn-lo(LO); "
                 "w1=nn-nlo(NLO); w2=nn-n2lo(N2LO); 4nf=none; "
                 "iteration=W1+W2");
    CHECK(prescriptionName(OrderingPrescription::TableDriven) ==
          "table-driven");
    CHECK(tablePiecesName(TablePieces::Incremental) == "incremental");
    CHECK(tablePiecesName(TablePieces::Cumulative) == "cumulative");
    const std::string manifest = inventoryTableManifest(tinv);
    CHECK(manifest.find("nn-lo:") != std::string::npos);
    CHECK(manifest.find("nn-nlo:") != std::string::npos);
    CHECK(manifest.find("nn-n2lo:") != std::string::npos);

    // Incremental set: w1/w2 alias the NLO/N2LO tables.
    const TablePotentialSet inc = tablePotentialSetFromInventory(tinv);
    CHECK(inc.table[0] && inc.table[1] && inc.table[2]);
    CHECK(inc.label[0] == "nn-lo" && inc.label[1] == "nn-nlo" &&
          inc.label[2] == "nn-n2lo");
    CHECK(inc.w1 == inc.table[1] && inc.w2 == inc.table[2]);
    CHECK(inc.table[0]->order == 0 && inc.table[1]->order == 1 &&
          inc.table[2]->order == 2);
    CHECK(inc.pieces == TablePieces::Incremental);

    // Cumulative set: w1 = NLO - LO, w2 = N2LO - NLO element-wise.
    OperatorInventory cumInv = tableInventory(TablePieces::Cumulative);
    const TablePotentialSet cum = tablePotentialSetFromInventory(cumInv);
    CHECK(cum.w1 && cum.w2 && cum.w1 != cum.table[1] && cum.w2 != cum.table[2]);
    CHECK(cum.w1->order == 1 && cum.w2->order == 2);
    CHECK(cum.w1->producer.find("difference(") != std::string::npos);
    CHECK(cum.w1->sha256.empty() && cum.w1->manifestSha256.empty());
    CHECK(maxRelDiff(cum.w1->s1s0,
                     diffVec(inc.table[1]->s1s0, inc.table[0]->s1s0)) < 1e-13);
    CHECK(maxRelDiff(cum.w1->sd, diffVec(inc.table[1]->sd, inc.table[0]->sd)) <
          1e-13);
    CHECK(maxRelDiff(cum.w2->d3d1,
                     diffVec(inc.table[2]->d3d1, inc.table[1]->d3d1)) < 1e-13);
    const NNTable directDiff = tableDifference(*inc.table[1], *inc.table[0]);
    CHECK(maxRelDiff(directDiff.s3s1, cum.w1->s3s1) < 1e-15);
    CHECK(directDiff.producer == cum.w1->producer);
    CHECK(directDiff.job == "difference 0-1");
    // Cumulative on-disk equivalence: partial sums round-trip to the
    // committed incremental tables.
    writeNNTable((tmpDir / "cum_lo.txt").string(), *inc.table[0]);
    NNTable c1 = addTables(*inc.table[0], *inc.table[1]);
    c1.order = 1;
    c1.job = "cumulative test nlo";
    writeNNTable((tmpDir / "cum_nlo.txt").string(), c1);
    NNTable c2 = addTables(c1, *inc.table[2]);
    c2.order = 2;
    c2.job = "cumulative test n2lo";
    writeNNTable((tmpDir / "cum_n2lo.txt").string(), c2);
    writeFile(tmpDir / "cum.inventory",
              "gausscode operator inventory v1\n"
              "prescription = table-driven\n"
              "pieces = cumulative\n"
              "term label=nn-lo kind=NNTablePotential order=0 "
              "regulator=gaussian source=fdv2 table=cum_lo.txt\n"
              "term label=nn-nlo kind=NNTablePotential order=1 "
              "regulator=gaussian source=fdv2 table=cum_nlo.txt\n"
              "term label=nn-n2lo kind=NNTablePotential order=2 "
              "regulator=gaussian source=fdv2 table=cum_n2lo.txt\n");
    const OperatorInventory readCum =
        readOperatorInventory((tmpDir / "cum.inventory").string());
    CHECK(readCum.pieces == TablePieces::Cumulative);
    CHECK(readCum.prescription == OrderingPrescription::TableDriven);
    CHECK(readCum.terms.size() == 3);
    const TablePotentialSet readSet = tablePotentialSetFromInventory(readCum);
    CHECK(maxRelDiff(readSet.w1->s3s1, (*inc.table[1]).s3s1) < 1e-12);
    CHECK(maxRelDiff(readSet.w1->sd, (*inc.table[1]).sd) < 1e-12);
    CHECK(maxRelDiff(readSet.w2->d3d1, (*inc.table[2]).d3d1) < 1e-12);
    // On-disk incremental inventory with absolute paths; default pieces.
    writeFile(tmpDir / "inc.inventory",
              "gausscode operator inventory v1\n"
              "prescription = table-driven\n"
              "term label=nn-lo kind=NNTablePotential order=0 "
              "regulator=gaussian source=fdv2 table=" +
                  (nnDir / "mmwly_600_lo.txt").string() +
                  "\nterm label=nn-nlo kind=NNTablePotential order=1 "
                  "regulator=gaussian source=fdv2 table=" +
                  (nnDir / "mmwly_600_nlo.txt").string() +
                  "\nterm label=nn-n2lo kind=NNTablePotential order=2 "
                  "regulator=gaussian source=fdv2 table=" +
                  (nnDir / "mmwly_600_n2lo.txt").string() + "\n");
    const OperatorInventory readInc =
        readOperatorInventory((tmpDir / "inc.inventory").string());
    CHECK(readInc.pieces == TablePieces::Incremental);
    const TablePotentialSet readIncSet =
        tablePotentialSetFromInventory(readInc);
    CHECK(readIncSet.table[0]->sha256 == inc.table[0]->sha256);
    CHECK(readIncSet.w1 == readIncSet.table[1]);
    CHECK(inventoryTableManifest(readInc) == manifest);

    // Coverage: the committed tables' consumed and ignored blocks.
    const TableCoverage covLo = tableCoverage(*inc.table[0]);
    CHECK(covLo.consumedText() == "1S0,3S1,SD,DS,D3D1");
    CHECK(covLo.ignoredText() == "none");
    CHECK(covLo.blocks.size() == 5);
    for (const TableBlockInfo &b : covLo.blocks)
      CHECK(b.consumed && b.maxAbs > 0.0);
    const NNTable allOpe = readNNTable((nnDir / "ope_600_all.txt").string());
    const TableCoverage covAll = tableCoverage(allOpe);
    CHECK(covAll.consumed.size() == 18);
    CHECK(covAll.ignored.empty());
    CHECK(covAll.consumedText() ==
          "1S0,3S1,SD,DS,D3D1,3P0,pw:1,1,0,1,0,pw:1,1,1,1,1,"
          "pw:1,1,1,2,1,pw:1,3,1,2,1,pw:3,1,1,2,1,pw:3,3,1,2,1,"
          "pw:2,2,0,2,1,pw:2,2,1,2,0,pw:2,2,1,3,0,pw:2,4,1,3,0,"
          "pw:4,2,1,3,0,pw:4,4,1,3,0");
    CHECK(covAll.ignoredText() == "none");
    double consumedMax = 0.0;
    for (const TableBlockInfo &b : covAll.blocks)
      if (b.consumed)
        consumedMax = std::max(consumedMax, b.maxAbs);
    CHECK(consumedMax > 0.0);
    // R70: the separate L=1 reference H0 consumes only the LO S-wave blocks;
    // all P/D/F/scalar/pw blocks are reported as ignored.
    const TableCoverage covL1 = tableCoverage(allOpe, 1);
    CHECK(covL1.consumedText() == "1S0,3S1");
    CHECK(covL1.consumed.size() == 2);
    CHECK(covL1.ignored.size() == covAll.blocks.size() - 2);
    CHECK(covL1.ignoredText().find("SD,DS,D3D1,3P0,pw:1,1,0,1,0,") == 0);
    bool invalidCoverageThrew = false;
    try {
      (void)tableCoverage(allOpe, 2);
    } catch (const std::invalid_argument &) {
      invalidCoverageThrew = true;
    }
    CHECK(invalidCoverageThrew);
    std::printf("  table-driven: record '%s'; coverage consumed %zu blocks\n",
                rec.c_str(), covAll.consumed.size());

    // R58: scalar/pw differences, coverage with scalar blocks, incremental
    // N2LO without NLO, non-table-driven rejection.
    {
      const NNTable local = localGaussianTable(grid, -1.0, 1.5, 2);
      const TableCoverage covLocal = tableCoverage(local);
      CHECK(covLocal.consumedText() == "1S0,3S1,scalar:0,scalar:1,scalar:2");
      CHECK(covLocal.ignoredText() == "none");
      CHECK(covLocal.blocks.size() == 5);
      NNTable locB = local;
      locB.scalar[1][0] += 1.5;
      const NNTable locD = tableDifference(local, locB);
      CHECK_CLOSE(locD.scalar[1][0], -1.5, 1e-14);
      CHECK(locD.scalar[1][1] == 0.0);
      NNTable locShort = locB;
      locShort.scalar.pop_back();
      expectInvalid([&] { (void)tableDifference(local, locShort); },
                    "scalar blocks");
      NNTable a = allOpe;
      NNTable b = allOpe;
      b.pw[0].values[0] += 2.0;
      const NNTable pwD = tableDifference(a, b);
      CHECK_CLOSE(pwD.pw[0].values[0], -2.0, 1e-14);
      CHECK(pwD.pw.size() == a.pw.size());
      NNTable pwShort = b;
      pwShort.pw.pop_back();
      expectInvalid([&] { (void)tableDifference(a, pwShort); }, "pw block");
      const TablePotentialSet incNoNlo = makeTablePotentialSet(
          TablePieces::Incremental, inc.table[0], nullptr, inc.table[2]);
      CHECK(incNoNlo.w1 == nullptr && incNoNlo.w2 == incNoNlo.table[2]);
      OperatorInventory su4Ordered = su4Inventory();
      applyOrdering(su4Ordered);
      validateInventory(su4Ordered);
      expectInvalid([&] { (void)tablePotentialSetFromInventory(su4Ordered); },
                    "not table-driven");
    }

    // Validation rejections.
    {
      OperatorInventory bad = tinv;
      bad.terms[0].placement = InventoryPlacement::W1;
      expectInvalid([&] { validateInventory(bad); }, "must be placed");
      bad = tinv;
      bad.terms[0].table.reset();
      expectInvalid([&] { validateInventory(bad); }, "attached table");
      bad = tinv;
      bad.terms[1].strength = 2.0;
      expectInvalid([&] { validateInventory(bad); }, "strength");
      bad = tinv;
      bad.terms[1].channel = "central";
      expectInvalid([&] { validateInventory(bad); }, "channel");
      bad = tinv;
      bad.terms[1].table = loadTable("mmwly_600_lo.txt");
      expectInvalid([&] { validateInventory(bad); },
                    "does not match term order");
      bad = tinv;
      InventoryTerm extra = bad.terms[1];
      extra.label = "nn-nlo-2";
      bad.terms.push_back(extra);
      expectInvalid([&] { validateInventory(bad); }, "double counting");
      bad = tinv;
      bad.terms.erase(bad.terms.begin());
      expectInvalid([&] { validateInventory(bad); }, "exactly one LO");
      bad = tinv;
      InventoryTerm nnc =
          baseTerm("nn-common", InventoryKind::NNCommon, "", 0, -10.0);
      nnc.rangeFm = 2.0;
      bad.terms.push_back(nnc);
      applyOrdering(bad);
      expectInvalid([&] { validateInventory(bad); }, "NNCommon");
      bad = tinv;
      InventoryTerm m4 = baseTerm("4nf", InventoryKind::Model4NF, "", 1, 2.0);
      m4.kappaFm2 = 1.0;
      bad.terms.push_back(m4);
      applyOrdering(bad);
      expectInvalid([&] { validateInventory(bad); }, "Model4NF");
      // Prescription mix: NNTablePotential rejected in SU(4)-study/PPI.
      OperatorInventory su = su4Inventory();
      InventoryTerm tp =
          baseTerm("nn-lo", InventoryKind::NNTablePotential, "", 0, 1.0);
      tp.table = inc.table[0];
      su.terms.push_back(tp);
      applyOrdering(su);
      expectInvalid([&] { validateInventory(su); }, "NNTablePotential");
    }
    {
      auto mutated = [&](int slot) {
        return std::make_shared<NNTable>(*inc.table[slot]);
      };
      auto lo = mutated(0);
      lo->p[0] *= 0.99;
      expectInvalid(
          [&] {
            (void)makeTablePotentialSet(TablePieces::Incremental, lo,
                                        inc.table[1], inc.table[2]);
          },
          "grid");
      auto nlo = mutated(1);
      nlo->channels = "1S0 3S1-3D1 1P1";
      expectInvalid(
          [&] {
            (void)makeTablePotentialSet(TablePieces::Incremental, inc.table[0],
                                        nlo, inc.table[2]);
          },
          "channels");
      nlo = mutated(1);
      nlo->preset = "other";
      expectInvalid(
          [&] {
            (void)makeTablePotentialSet(TablePieces::Incremental, inc.table[0],
                                        nlo, inc.table[2]);
          },
          "preset");
      nlo = mutated(1);
      nlo->regulator = "gaussian2";
      expectInvalid(
          [&] {
            (void)makeTablePotentialSet(TablePieces::Incremental, inc.table[0],
                                        nlo, inc.table[2]);
          },
          "regulator");
      nlo = mutated(1);
      nlo->gaussianPower = 2;
      expectInvalid(
          [&] {
            (void)makeTablePotentialSet(TablePieces::Incremental, inc.table[0],
                                        nlo, inc.table[2]);
          },
          "gaussian_power");
      nlo = mutated(1);
      nlo->nz = 16;
      expectInvalid(
          [&] {
            (void)makeTablePotentialSet(TablePieces::Incremental, inc.table[0],
                                        nlo, inc.table[2]);
          },
          "nz");
      nlo = mutated(1);
      nlo->lambdaRegMev = 500.0;
      expectInvalid(
          [&] {
            (void)makeTablePotentialSet(TablePieces::Incremental, inc.table[0],
                                        nlo, inc.table[2]);
          },
          "lambda_reg");
      nlo = mutated(1);
      nlo->hbarC = 197.0;
      expectInvalid(
          [&] {
            (void)makeTablePotentialSet(TablePieces::Incremental, inc.table[0],
                                        nlo, inc.table[2]);
          },
          "physconst");
      auto emptyLo = mutated(0);
      emptyLo->s1s0.clear();
      emptyLo->s3s1.clear();
      expectInvalid(
          [&] {
            (void)makeTablePotentialSet(TablePieces::Incremental, emptyLo,
                                        inc.table[1], inc.table[2]);
          },
          "no 1S0 or 3S1");
      expectInvalid(
          [&] {
            (void)makeTablePotentialSet(TablePieces::Incremental,
                                        loadTable("mmwly_600_nlo.txt"),
                                        inc.table[1], inc.table[2]);
          },
          "order header");
      expectInvalid(
          [&] {
            (void)makeTablePotentialSet(TablePieces::Cumulative, inc.table[0],
                                        nullptr, inc.table[2]);
          },
          "NLO");
      auto trimmed = mutated(1);
      trimmed->sd.clear();
      expectInvalid([&] { (void)tableDifference(*trimmed, *inc.table[0]); },
                    "block SD");
      auto shifted = mutated(1);
      shifted->p[0] *= 0.99;
      expectInvalid([&] { (void)tableDifference(*shifted, *inc.table[0]); },
                    "grid");
      auto rech = mutated(1);
      rech->channels = "1S0";
      expectInvalid([&] { (void)tableDifference(*rech, *inc.table[0]); },
                    "channel lists");
      // R62a audit: direct assembled TablePotentialSet validation, block
      // presence, and incremental piece consistency.
      {
        TablePotentialSet bad = inc;
        NNTable loMiss = *inc.table[0];
        loMiss.sd.clear();
        bad.table[0] = std::make_shared<NNTable>(loMiss);
        bad.w1 = bad.table[1];
        bad.w2 = bad.table[2];
        expectInvalid([&] { validateTablePotentialSet(bad); }, "block SD");
        expectInvalid(
            [&] {
              (void)makeTablePotentialSet(TablePieces::Incremental,
                                          bad.table[0], inc.table[1],
                                          inc.table[2]);
            },
            "block SD");
        TablePotentialSet missW1 = inc;
        missW1.w1.reset();
        expectInvalid([&] { validateTablePotentialSet(missW1); }, "W1");
        TablePotentialSet wrongW1 = inc;
        NNTable changed = *inc.table[1];
        changed.s1s0[0] += 1.0;
        wrongW1.w1 = std::make_shared<NNTable>(changed);
        expectInvalid([&] { validateTablePotentialSet(wrongW1); }, "W1");
        TablePotentialSet wrongReg = inc;
        auto regPiece = std::make_shared<NNTable>(*inc.table[1]);
        regPiece->regulator = "local";
        regPiece->hbarC = 1.0;
        wrongReg.w1 = regPiece;
        expectInvalid([&] { validateTablePotentialSet(wrongReg); },
                      "piece regulator");
        TablePotentialSet wrongOrder = inc;
        auto ordPiece = std::make_shared<NNTable>(*inc.table[1]);
        ordPiece->order = 2;
        wrongOrder.w1 = ordPiece;
        expectInvalid([&] { validateTablePotentialSet(wrongOrder); },
                      "piece order header");
        TablePotentialSet grid = inc;
        auto nloBad = std::make_shared<NNTable>(*inc.table[1]);
        nloBad->p[0] *= 0.99;
        grid.table[1] = nloBad;
        grid.w1 = nloBad;
        expectInvalid([&] { validateTablePotentialSet(grid); }, "grid");
        TablePotentialSet wrongCum = inc;
        wrongCum.pieces = TablePieces::Cumulative;
        expectInvalid([&] { validateTablePotentialSet(wrongCum); }, "content");
      }
    }
    // Reader rejections: unknown pieces, pieces outside table-driven, table
    // order header mismatch on disk.
    {
      writeFile(tmpDir / "bad_pieces.inventory",
                "gausscode operator inventory v1\n"
                "prescription = table-driven\n"
                "pieces = bogus\n");
      expectInvalid(
          [&] {
            (void)readOperatorInventory(
                (tmpDir / "bad_pieces.inventory").string());
          },
          "incremental or cumulative");
      writeFile(tmpDir / "bad_pieces2.inventory",
                "gausscode operator inventory v1\n"
                "prescription = su4-study\n"
                "pieces = incremental\n"
                "term label=nn-common kind=NNCommon order=0 strength=-10 "
                "range_fm=2.0 regulator=none source=x\n");
      expectInvalid(
          [&] {
            (void)readOperatorInventory(
                (tmpDir / "bad_pieces2.inventory").string());
          },
          "pieces");
      writeFile(tmpDir / "bad_order.inventory",
                "gausscode operator inventory v1\n"
                "prescription = table-driven\n"
                "term label=nn-lo kind=NNTablePotential order=0 "
                "regulator=gaussian source=fdv2 table=" +
                    (nnDir / "mmwly_600_nlo.txt").string() + "\n");
      expectInvalid(
          [&] {
            (void)readOperatorInventory(
                (tmpDir / "bad_order.inventory").string());
          },
          "does not match term order");
    }
    tfs::remove_all(tmpDir);
  }

  return gausscode_test::finish("TestOperatorInventory");
}
