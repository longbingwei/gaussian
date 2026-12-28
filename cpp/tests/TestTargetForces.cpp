// Consolidated target-force regression matrix for docs/forces.md Set 1
// (SU(4)-invariant H0) and Set 2 (SU(4)-breaking H0) across A=3..6:
// direct dense H0 channels (S/P/D/SD), central+spin, derivative
// contacts, scalar 3NF/4NF, nn2b table blocks, table-driven Stage A/B
// zero-tensor parity, API/SVM/CLI parity anchors, and pinned energies,
// radii and source names.
#include "TestHarness.h"
#include "TestSections.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/ClusterSpin.h"
#include "gausscode/EftOperators.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Interaction.h"
#include "gausscode/Momentum.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"
#include "gausscode/PpiProduction.h"
#include "gausscode/Sector.h"
#include "gausscode/Solver.h"
#include "gausscode/Svm.h"
#include "gausscode/SvmSpec.h"
#include "gausscode/TablePotential.h"
#include "gausscode/extended/TableSolver.h"

#include "gausscode/extended/ExplicitSpinTable.h"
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

Basis clusterBasis(int A) {
  Basis b;
  b.particles = A;
  b.dim = A - 1;
  b.shapes = 1;
  const int d = b.dim;
  b.widths.assign((size_t)d * d, 0.0);
  b.directions.assign((size_t)d, 0.0);
  for (int a = 0; a < d; ++a) {
    b.widths[(size_t)a * d + a] = 1.0 + 0.13 * a;
    b.directions[(size_t)a] = 0.11 * (a + 1);
    for (int c = 0; c < d; ++c)
      if (a != c)
        b.widths[(size_t)a * d + c] = 0.015 * (a + c + 1);
  }
  return b;
}

Basis alphaBasis() {
  Basis b;
  b.particles = 4;
  b.dim = 3;
  b.shapes = 1;
  b.widths.assign(9, 0.0);
  b.directions.assign(3, 0.0);
  for (int a = 0; a < 3; ++a)
    b.widths[(size_t)a * 3 + a] = 1.0 + 0.1 * a;
  return b;
}

Basis scaleWidths(const Basis &b, double factor) {
  Basis out = b;
  for (double &w : out.widths)
    w *= factor;
  return out;
}

} // namespace

int main(int argc, char **argv) {
  const std::vector<std::string> sections = {
      "a3a4", "a5a6", "a5a6_d5", "a5a6_d6", "a5a6_sd6", "a5a6_sep", "stageab"};
  const gausscode_test::SectionSelection selection =
      gausscode_test::parseSectionSelection(argc, argv, sections);
  if (!selection.valid) {
    std::fprintf(stderr, "TestTargetForces: %s\n", selection.error.c_str());
    return 2;
  }
  if (selection.list) {
    gausscode_test::printSections(sections);
    return 0;
  }

  const PhysConst pc;
  const double tol = 1e-8;
  const EftRegulator reg{600.0, 2, pc.hbarC};
  const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());

  const double R = 1.77479439;
  const std::vector<std::vector<double>> W3 = {{1.1, 0.4, 0.4, 0.9},
                                               {0.7, -0.25, -0.25, 1.3}};
  const std::vector<std::vector<double>> W4 = {
      {0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8},
      {0.6, -0.15, 0.05, -0.15, 1.3, 0.1, 0.05, 0.1, 1.0}};
  const Basis tri0 = makeBasis(3, W3, {0, 0, 0, 0});
  const Basis tri2 = makeBasis(3, W3, {1.0, 0.0, 0.6, 0.8});
  const Basis alp0 = makeBasis(4, W4, {0, 0, 0, 0, 0, 0});
  const Basis alp2 = makeBasis(4, W4, {1, 0, 0, 0, 1, 0});
  const Basis tri0Phys = scaleWidths(tri0, 1.0 / (R * R));
  const Basis alp0Phys = scaleWidths(alp0, 1.0 / (R * R));
  const Interaction baseSpin =
      makeInteraction("spin-local", R, 0.0, 0.0, true, true, true);
  const std::vector<ForceTerm> terms34 = {{3, 2.0, -5.0}, {4, 0.3, -1.0}};

  // ---------------------------------------------------------------------
  // Set 1 A=3,4: SU(4) separable H0 + scalar 3NF/4NF, spin-local
  // central+spin direct sector, derivative contacts and table blocks.
  // ---------------------------------------------------------------------
  gausscode_test::runSelectedSection(selection, "a3a4", [&]() {
    Interaction su =
        makeInteraction("separable", R, -17.0, 0.0, true, true, true);
    su.terms = terms34;
    const SolveResult r3 =
        solveNucleus(3, {0.0}, su, tri0Phys, 1, tol, "0", 0.0, nullptr, nullptr,
                     nullptr, EigenOptions{}, nullptr, pc);
    const SolveResult r4 =
        solveNucleus(4, {0.0}, su, alp0Phys, 1, tol, "0", 0.0, nullptr, nullptr,
                     nullptr, EigenOptions{}, nullptr, pc);
    CHECK(r3.levels.size() == 1 && r4.levels.size() == 1);
    CHECK_CLOSE(r3.levels[0].energyMev, -7.130167537, 2e-6);
    CHECK_CLOSE(r4.levels[0].energyMev, -24.773633090, 2e-6);
    std::printf("  Set1 A=3/4 SU4 H0+3NF+4NF: %.9f %.9f\n",
                r3.levels[0].energyMev, r4.levels[0].energyMev);

    Interaction spin = makeInteraction("spin-local", R, -38.814608, -5.013184,
                                       true, true, true);
    spin.terms = terms34;
    const SolveResult s3 = solveExplicitSector(
        3, tri0, spin, {0.0}, 1, tol, Sector{3, 0, 1, 1, 1, 1}, nullptr, pc);
    const SolveResult s4 = solveExplicitSector(
        4, alp0, spin, {0.0}, 1, tol, Sector{4, 0, 0, 0, 0, 1}, nullptr, pc);
    CHECK(s3.levels.size() == 1 && s4.levels.size() == 1);
    CHECK(std::isfinite(s3.levels[0].matterRadiusFm) &&
          std::isfinite(s4.levels[0].matterRadiusFm));
    CHECK(s3.levels[0].pointProtonRadiusFm.has_value() &&
          s4.levels[0].pointProtonRadiusFm.has_value());
    Interaction spinOnly = spin;
    spinOnly.spinMev = 0.0;
    const double s3NoSpin =
        solveExplicitSector(3, tri0, spinOnly, {0.0}, 1, tol,
                            Sector{3, 0, 1, 1, 1, 1}, nullptr, pc)
            .levels[0]
            .energyMev;
    CHECK(std::fabs(s3NoSpin - s3.levels[0].energyMev) > 1e-4);
    CHECK_CLOSE(s3.levels[0].energyMev, -1.131565, 2e-6);
    CHECK_CLOSE(s4.levels[0].energyMev, -12.490340, 2e-6);
    CHECK_CLOSE(s3.levels[0].matterRadiusFm, 1.86071, 2e-5);
    CHECK_CLOSE(s4.levels[0].matterRadiusFm, 1.96193, 2e-5);
    CHECK_CLOSE(*s3.levels[0].pointProtonRadiusFm, 1.76127, 2e-5);
    CHECK_CLOSE(*s4.levels[0].pointProtonRadiusFm, 1.96193, 2e-5);
    std::printf("  Set1/2 A=3/4 spin-local central+spin+3NF+4NF: "
                "%.6f/%.6f r_m %.5f/%.5f r_pp %.5f/%.5f\n",
                s3.levels[0].energyMev, s4.levels[0].energyMev,
                s3.levels[0].matterRadiusFm, s4.levels[0].matterRadiusFm,
                *s3.levels[0].pointProtonRadiusFm,
                *s4.levels[0].pointProtonRadiusFm);

    EftContactCoefficients cc;
    cc.c2sMevFm5 = -0.5;
    cc.c2tMevFm5 = -0.5;
    cc.c2sdMevFm5 = 0.3;
    const NNTable contact = eftContactTable(grid, cc, reg);
    TablePotentialSet cset;
    cset.pieces = TablePieces::Incremental;
    cset.table[0] = std::make_shared<NNTable>(contact);
    cset.label[0] = "h0";
    const ExplicitSectorStates c3 =
        explicitSectorStates(3, tri0, baseSpin, cset, 1, 1, 0.0, tol, pc, 0);
    const ExplicitSectorStates c4 =
        explicitSectorStates(4, alp0, baseSpin, cset, 0, 0, 0.0, tol, pc, 0);
    const ExplicitSectorStates z3 =
        explicitSectorStates(3, tri0, baseSpin, 1, 1, 0.0, tol, pc, 0);
    const ExplicitSectorStates z4 =
        explicitSectorStates(4, alp0, baseSpin, 0, 0, 0.0, tol, pc, 0);
    CHECK(std::fabs(c3.values[0] - z3.values[0]) > 1e-4);
    CHECK(std::fabs(c4.values[0] - z4.values[0]) > 1e-4);
    CHECK_CLOSE(c3.values[0], 17.638667, 2e-6);
    CHECK_CLOSE(c4.values[0], 25.029349, 2e-6);
    std::printf("  Set1/2 A=3/4 derivative-contact H0: %.6f %.6f\n",
                c3.values[0], c4.values[0]);

    Interaction f4 = baseSpin;
    f4.terms = {{4, 0.3, -1.0}};
    const double e4only =
        explicitSectorStates(4, alp0, f4, 0, 0, 0.0, tol, pc, 0).values[0];
    CHECK(std::fabs(e4only - z4.values[0]) > 1e-4);
    const double e3four =
        explicitSectorStates(3, tri0, f4, 1, 1, 0.0, tol, pc, 0).values[0];
    CHECK_CLOSE(e3four, z3.values[0],
                1e-12 * std::max(1.0, std::fabs(z3.values[0])));
    CHECK_CLOSE(e4only, 24.439890, 2e-6);
    CHECK_CLOSE(z4.values[0], 25.390778, 2e-6);
    std::printf("  Set1/2 A=4 4NF H0 only: %.6f (base %.6f)\n", e4only,
                z4.values[0]);

    const NNTable mn = separableTable(grid, -8.0, 1.5);
    TablePotentialSet tset;
    tset.pieces = TablePieces::Incremental;
    tset.table[0] = std::make_shared<NNTable>(mn);
    tset.label[0] = "h0";
    const ExplicitSectorStates t3 =
        explicitSectorStates(3, tri0, baseSpin, tset, 1, 1, 0.0, tol, pc, 0);
    const ExplicitSectorStates t4 =
        explicitSectorStates(4, alp0, baseSpin, tset, 0, 0, 0.0, tol, pc, 0);
    CHECK(std::fabs(t3.values[0] - z3.values[0]) > 1e-4);
    CHECK(std::fabs(t4.values[0] - z4.values[0]) > 1e-4);
    CHECK_CLOSE(t3.values[0], 9.769235, 2e-6);
    CHECK_CLOSE(t4.values[0], 10.486896, 2e-6);
    std::printf("  Set1/2 A=3/4 nn2b-table H0: %.6f %.6f\n", t3.values[0],
                t4.values[0]);
  });

  // ---------------------------------------------------------------------
  // Set 2 A=3,4: direct separable singlet/triplet H0 + 3NF/4NF and
  // PPI-style W1 derivative-contact/OPE source names and parity.
  // ---------------------------------------------------------------------
  gausscode_test::runSelectedSection(selection, "a3a4", [&]() {
    SeparablePairForce sep;
    sep.singletMev = -17.0;
    sep.singletRangeFm = R;
    sep.tripletMev = -9.0;
    sep.tripletRangeFm = 1.25;
    Interaction fsep = baseSpin;
    fsep.separablePair = sep;
    fsep.terms = terms34;
    const ExplicitSectorStates e3 =
        explicitSectorStates(3, tri0, fsep, 1, 1, 0.0, tol, pc, 0);
    const ExplicitSectorStates e4 =
        explicitSectorStates(4, alp0, fsep, 0, 0, 0.0, tol, pc, 0);
    CHECK(std::isfinite(e3.values[0]) && std::isfinite(e4.values[0]));
    std::printf("  Set2 A=3/4 separable H0+3NF+4NF: %.6f %.6f\n", e3.values[0],
                e4.values[0]);

    PerturbativeSectorSpec sp;
    sp.particles = 3;
    sp.basis0 = tri0;
    sp.basis2 = tri2;
    sp.force = baseSpin;
    sp.force.terms = {{3, 2.0, -5.0}};
    sp.twoS = 1;
    sp.twoT = 1;
    sp.overlapTolerance = tol;
    sp.physConst = pc;
    sp.separableH0 = sep;
    SectorOperatorGroup gC;
    gC.name = "c2-w1";
    gC.operatorId = "c2-w1|target";
    const NNTable ctable = eftContactTable(
        grid, EftContactCoefficients{-0.5, -0.5, 0.0, 0.3}, reg);
    gC.pairTerms = {{&ctable.s1s0, 0, 0, 1, 1.0, &ctable},
                    {&ctable.s3s1, 0, 1, 0, 1.0, &ctable}};
    SectorOperatorGroup gSD;
    gSD.name = "c2sd-w1";
    gSD.operatorId = "c2sd-w1|target";
    gSD.tensorTerms = {{&ctable.sd, 0, 2, 1, 1, 0, 1.0, &ctable},
                       {&ctable.ds, 2, 0, 1, 1, 0, 1.0, &ctable}};
    sp.w1 = {gC, gSD};
    const PerturbativeLevel lv = perturbSector(sp);
    CHECK(lv.sourceNames.size() == 2);
    CHECK(std::isfinite(lv.e0) && std::isfinite(lv.e1) && std::isfinite(lv.e2));
    CHECK(lv.sourceNames[0] == "c2-w1" && lv.sourceNames[1] == "c2sd-w1");
    CHECK_CLOSE(lv.e0, 1.626482, 2e-6);
    CHECK_CLOSE(lv.e1, -0.274385, 2e-6);
    CHECK_CLOSE(lv.e2, -0.001100, 2e-6);
    CHECK_CLOSE(lv.matterRadius.r, 1.87358, 2e-5);
    CHECK_CLOSE(lv.matterRadius.delta, -0.00150, 2e-5);
    std::printf("  Set2 A=3 W1 contacts: E0 %.6f E1 %.6f E2 %.6f r_m %.5f "
                "dr %.5f sources %s,%s\n",
                lv.e0, lv.e1, lv.e2, lv.matterRadius.r, lv.matterRadius.delta,
                lv.sourceNames[0].c_str(), lv.sourceNames[1].c_str());
  });

  // ---------------------------------------------------------------------
  // Set 1/2 A=3,4 scalar 3NF shift in W1: SU(4)-study inventory with
  // Scalar3NF in H0 and its FittedShift in W1 (base kappa inherited).
  // ---------------------------------------------------------------------
  gausscode_test::runSelectedSection(selection, "a3a4", [&]() {
    Interaction nn =
        makeInteraction("spin-local", R, -17.0, 0.0, true, true, true);
    nn.terms = {{3, 2.0, -5.0}};
    OperatorInventory inv;
    inv.prescription = OrderingPrescription::SU4Study;
    InventoryTerm nnc;
    nnc.label = "nn-common";
    nnc.kind = InventoryKind::NNCommon;
    nnc.strength = -17.0;
    nnc.rangeFm = R;
    nnc.fitted = true;
    nnc.regulator = "gaussian";
    nnc.source = "target";
    inv.terms.push_back(nnc);
    InventoryTerm t3;
    t3.label = "3nf";
    t3.kind = InventoryKind::Scalar3NF;
    t3.strength = -5.0;
    t3.kappaFm2 = 2.0;
    t3.fitted = true;
    t3.regulator = "gaussian";
    t3.source = "target";
    inv.terms.push_back(t3);
    InventoryTerm sh3;
    sh3.label = "3nf-w1";
    sh3.kind = InventoryKind::FittedShift;
    sh3.strength = -0.8;
    sh3.fitted = true;
    sh3.shifts = "3nf";
    sh3.regulator = "gaussian";
    sh3.source = "target";
    inv.terms.push_back(sh3);
    applyOrdering(inv);
    validateInventory(inv);

    PerturbativeSectorSpec sp3;
    sp3.particles = 3;
    sp3.basis0 = tri0;
    sp3.basis2 = tri2;
    sp3.force = nn;
    sp3.twoS = 1;
    sp3.twoT = 1;
    sp3.overlapTolerance = tol;
    sp3.physConst = pc;
    const PerturbativeLevel l3 =
        perturbSector(sectorSpecFromInventory(inv, sp3));
    CHECK(l3.sourceNames.size() == 1 && l3.sourceNames[0] == "3nf-w1");
    CHECK_CLOSE(l3.e0, 8.392803, 2e-6);
    CHECK_CLOSE(l3.e1, -0.073517, 2e-6);
    CHECK_CLOSE(l3.e2, -0.000015, 2e-6);
    PerturbativeSectorSpec sp4;
    sp4.particles = 4;
    sp4.basis0 = alp0;
    sp4.basis2 = alp2;
    sp4.force = nn;
    sp4.twoS = 0;
    sp4.twoT = 0;
    sp4.overlapTolerance = tol;
    sp4.physConst = pc;
    const PerturbativeLevel l4 =
        perturbSector(sectorSpecFromInventory(inv, sp4));
    CHECK(l4.sourceNames.size() == 1 && l4.sourceNames[0] == "3nf-w1");
    CHECK_CLOSE(l4.e0, 7.014299, 2e-6);
    CHECK_CLOSE(l4.e1, -0.273550, 2e-6);
    CHECK_CLOSE(l4.e2, -0.000714, 2e-6);
    std::printf("  Set1/2 A=3/4 3NF W1: A3 E0 %.6f E1 %.6f E2 %.6f | "
                "A4 E0 %.6f E1 %.6f E2 %.6f\n",
                l3.e0, l3.e1, l3.e2, l4.e0, l4.e1, l4.e2);
  });

  // ---------------------------------------------------------------------
  // Set 1/2 A=5,6 direct dense target interactions: spin-local
  // central+spin + scalar 3NF/4NF + NN contact table in S/P/D/SD; direct
  // separable singlet/triplet H0 + 4NF in S/P/D/SD; alpha reference/SVM
  // parity anchors.
  // ---------------------------------------------------------------------
  gausscode_test::runSelectedSection(selection, "a5a6", [&]() {
    const Basis b5 = clusterBasis(5);
    const Basis b6 = clusterBasis(6);
    const Basis a4 = alphaBasis();
    Interaction su =
        makeInteraction("separable", 1.77479439, -17.0, 0.0, true, true, true);
    su.terms = terms34;
    const SolveResult su5 = solveNalpha({20.0}, su, b5, a4, 1, tol, "S");
    const SolveResult su5p = solveNalpha({20.0}, su, b5, a4, 1, tol, "P");
    const SolveResult su6 = solveA6({20.0}, su, b6, a4, 1, tol);
    CHECK(su5.levels.size() == 1 && su5p.levels.size() == 1 &&
          su6.levels.size() == 1);
    CHECK(std::isfinite(*su5.levels[0].relativeEnergyMev) &&
          std::isfinite(*su5p.levels[0].relativeEnergyMev) &&
          std::isfinite(*su6.levels[0].relativeEnergyMev));
    std::printf("  Set1 A=5/6 SU4 H0+3NF+4NF: S rel %.6f P rel %.6f a6 "
                "rel %.6f\n",
                *su5.levels[0].relativeEnergyMev,
                *su5p.levels[0].relativeEnergyMev,
                *su6.levels[0].relativeEnergyMev);
    Interaction spin = makeInteraction("spin-local", 2.0, -38.814608, -5.013184,
                                       true, true, true);
    spin.terms = terms34;
    const SolveResult s5 = solveNalpha({20.0}, spin, b5, a4, 1, tol, "S");
    const SolveResult s5p = solveNalpha({20.0}, spin, b5, a4, 1, tol, "P");
    const SolveResult s6 = solveA6({20.0}, spin, b6, a4, 1, tol);
    CHECK(s5.levels.size() == 1 && s5p.levels.size() == 1 &&
          s6.levels.size() == 1);
    CHECK(s5.levels[0].relativeEnergyMev && s5p.levels[0].relativeEnergyMev &&
          s6.levels[0].relativeEnergyMev);
    CHECK_CLOSE(*s5.levels[0].relativeEnergyMev, 38.964451424771738, 2e-6);
    CHECK_CLOSE(*s5p.levels[0].relativeEnergyMev, -1.2273292018573372, 2e-6);
    CHECK_CLOSE(*s6.levels[0].relativeEnergyMev, -25.640968911533669, 2e-6);
    CHECK(s5.levels[0].matterRadiusFm > 0.0 &&
          s5p.levels[0].matterRadiusFm > 0.0 &&
          s6.levels[0].matterRadiusFm > 0.0);
    std::printf("  Set1/2 A=5/6 spin-local+3NF+4NF: S rel %.6f P rel %.6f "
                "a6 rel %.6f\n",
                *s5.levels[0].relativeEnergyMev,
                *s5p.levels[0].relativeEnergyMev,
                *s6.levels[0].relativeEnergyMev);

    EftContactCoefficients cc;
    cc.c2sMevFm5 = 1.0;
    cc.c2tMevFm5 = -0.5;
    const NNTable contact = eftContactTable(glTailGrid(8, 4, 4.0), cc, reg);
    const Interaction spinT = spin;
    const std::vector<double> traps = {20.0};
    const std::vector<double> t5Extra =
        clusterTablePotential(5, b5, contact, 0);
    const std::vector<double> t5pExtra =
        clusterTablePotential(5, b5, contact, 1);
    const std::vector<double> alpha5 =
        tableAlphaGrounds(traps, spinT, a4, contact, tol, pc, 0.0, false);
    SolveExtras t5Sx;
    t5Sx.extraPotentials[0] = &t5Extra;
    t5Sx.alphaGroundsOverride = &alpha5;
    SolveExtras t5Px;
    t5Px.extraPotentials[1] = &t5pExtra;
    t5Px.alphaGroundsOverride = &alpha5;
    const SolveResult t5 =
        solveNalpha(traps, spinT, b5, a4, 1, tol, "S", nullptr, nullptr,
                    EigenOptions{}, nullptr, pc, nullptr, 0.0, t5Sx);
    const SolveResult t5p =
        solveNalpha(traps, spinT, b5, a4, 1, tol, "P", nullptr, nullptr,
                    EigenOptions{}, nullptr, pc, nullptr, 0.0, t5Px);
    const std::vector<double> t6Extra =
        clusterTablePotential(6, b6, contact, 0);
    const std::vector<double> alpha6 =
        tableAlphaGrounds(traps, spinT, a4, contact, tol, pc, 0.0, true);
    SolveExtras t6x;
    t6x.extraPotentials[0] = &t6Extra;
    t6x.alphaGroundsOverride = &alpha6;
    const SolveResult t6 =
        solveA6(traps, spinT, b6, a4, 1, tol, nullptr, nullptr, EigenOptions{},
                nullptr, pc, nullptr, 0.0, t6x);
    CHECK(std::fabs(*t5.levels[0].relativeEnergyMev -
                    *s5.levels[0].relativeEnergyMev) > 1e-5);
    CHECK(std::fabs(*t5p.levels[0].relativeEnergyMev -
                    *s5p.levels[0].relativeEnergyMev) > 1e-5);
    CHECK(std::fabs(*t6.levels[0].relativeEnergyMev -
                    *s6.levels[0].relativeEnergyMev) > 1e-5);
    CHECK_CLOSE(*t5.levels[0].relativeEnergyMev, 42.981135460098272, 2e-6);
    // R269 corrects the A=5 cluster linear table kernel's Gaussian-moment
    // mean-product factor 2 (contact-table P target updated accordingly).
    CHECK_CLOSE(*t5p.levels[0].relativeEnergyMev, 1.7600180008967783, 2e-6);
    CHECK_CLOSE(*t6.levels[0].relativeEnergyMev, -23.162407790340733, 2e-6);
    std::printf("  Set1/2 A=5/6 contact-table S/P/A6: S rel %.6f P rel %.6f "
                "a6 rel %.6f\n",
                *t5.levels[0].relativeEnergyMev,
                *t5p.levels[0].relativeEnergyMev,
                *t6.levels[0].relativeEnergyMev);
  });

  // A=5 contact-table D/SD orbital dense rows.
  gausscode_test::runSelectedSection(selection, "a5a6_d5", [&]() {
    const Basis b5 = clusterBasis(5);
    const Basis a4 = alphaBasis();
    Interaction spin = makeInteraction("spin-local", 2.0, -38.814608, -5.013184,
                                       true, true, true);
    spin.terms = terms34;
    EftContactCoefficients cc;
    cc.c2sMevFm5 = 1.0;
    cc.c2tMevFm5 = -0.5;
    const NNTable contact = eftContactTable(glTailGrid(8, 4, 4.0), cc, reg);
    const Interaction spinT = spin;
    const std::vector<double> traps = {20.0};
    const std::vector<double> alpha5 =
        tableAlphaGrounds(traps, spinT, a4, contact, tol, pc, 0.0, false);
    const std::vector<double> d5Extra =
        clusterOrbitalTablePotential(5, b5, b5, contact, false);
    SolveExtras d5x;
    d5x.clusterOrbitalPotential = &d5Extra;
    d5x.alphaGroundsOverride = &alpha5;
    const SolveResult d5 =
        solveClusterOrbital(5, traps, spinT, b5, b5, a4, 1, tol, "D", nullptr,
                            nullptr, EigenOptions{}, nullptr, pc, 0.0, d5x);
    const std::vector<double> sd5Extra =
        clusterOrbitalTablePotential(5, b5, b5, contact, true);
    SolveExtras sd5x;
    sd5x.clusterOrbitalPotential = &sd5Extra;
    sd5x.alphaGroundsOverride = &alpha5;
    const SolveResult sd5 =
        solveClusterOrbital(5, traps, spinT, b5, b5, a4, 1, tol, "SD", nullptr,
                            nullptr, EigenOptions{}, nullptr, pc, 0.0, sd5x);
    CHECK(std::isfinite(d5.levels[0].energyMev) &&
          std::isfinite(sd5.levels[0].energyMev));
    CHECK_CLOSE(d5.levels[0].energyMev, 65.826478108133031, 2e-4);
    CHECK_CLOSE(sd5.levels[0].energyMev, 37.739378511464857, 2e-4);
    std::printf("  Set1/2 A=5 contact-table D/SD: %.4f/%.4f\n",
                d5.levels[0].energyMev, sd5.levels[0].energyMev);
  });

  // A=6 contact-table D orbital dense row.
  gausscode_test::runSelectedSection(selection, "a5a6_d6", [&]() {
    const Basis b6 = clusterBasis(6);
    const Basis a4 = alphaBasis();
    Interaction spin = makeInteraction("spin-local", 2.0, -38.814608, -5.013184,
                                       true, true, true);
    spin.terms = terms34;
    EftContactCoefficients cc;
    cc.c2sMevFm5 = 1.0;
    cc.c2tMevFm5 = -0.5;
    const NNTable contact = eftContactTable(glTailGrid(8, 4, 4.0), cc, reg);
    const Interaction spinT = spin;
    const std::vector<double> traps = {20.0};
    const std::vector<double> d6Extra =
        clusterOrbitalTablePotential(6, b6, b6, contact, false);
    const std::vector<double> alpha6 =
        tableAlphaGrounds(traps, spinT, a4, contact, tol, pc, 0.0, true);
    SolveExtras d6x;
    d6x.clusterOrbitalPotential = &d6Extra;
    d6x.alphaGroundsOverride = &alpha6;
    const SolveResult d6 =
        solveClusterOrbital(6, traps, spinT, b6, b6, a4, 1, tol, "D", nullptr,
                            nullptr, EigenOptions{}, nullptr, pc, 0.0, d6x);
    CHECK(std::isfinite(d6.levels[0].energyMev));
    CHECK_CLOSE(d6.levels[0].energyMev, 4.8228589189837718, 2e-4);
    std::printf("  Set1/2 A=6 contact-table D: %.4f\n", d6.levels[0].energyMev);
  });

  // A=6 contact-table SD orbital dense row.
  gausscode_test::runSelectedSection(selection, "a5a6_sd6", [&]() {
    const Basis b6 = clusterBasis(6);
    const Basis a4 = alphaBasis();
    Interaction spin = makeInteraction("spin-local", 2.0, -38.814608, -5.013184,
                                       true, true, true);
    spin.terms = terms34;
    EftContactCoefficients cc;
    cc.c2sMevFm5 = 1.0;
    cc.c2tMevFm5 = -0.5;
    const NNTable contact = eftContactTable(glTailGrid(8, 4, 4.0), cc, reg);
    const Interaction spinT = spin;
    const std::vector<double> traps = {20.0};
    const std::vector<double> sd6Extra =
        clusterOrbitalTablePotential(6, b6, b6, contact, true);
    const std::vector<double> alpha6 =
        tableAlphaGrounds(traps, spinT, a4, contact, tol, pc, 0.0, true);
    SolveExtras sd6x;
    sd6x.clusterOrbitalPotential = &sd6Extra;
    sd6x.alphaGroundsOverride = &alpha6;
    const SolveResult sd6 =
        solveClusterOrbital(6, traps, spinT, b6, b6, a4, 1, tol, "SD", nullptr,
                            nullptr, EigenOptions{}, nullptr, pc, 0.0, sd6x);
    CHECK(std::isfinite(sd6.levels[0].energyMev));
    CHECK_CLOSE(sd6.levels[0].energyMev, -30.549240689401454, 2e-4);
    std::printf("  Set1/2 A=6 contact-table SD: %.4f\n",
                sd6.levels[0].energyMev);
  });

  // Set 2 direct separable singlet/triplet H0 + 3NF/4NF in S/P/D/SD and
  // SVM initial-energy parity with the direct dense references.
  gausscode_test::runSelectedSection(selection, "a5a6_sep", [&]() {
    const Basis b5 = clusterBasis(5);
    const Basis b6 = clusterBasis(6);
    const Basis a4 = alphaBasis();
    SeparablePairForce sep;
    sep.singletMev = -17.0;
    sep.singletRangeFm = 1.8;
    sep.tripletMev = -9.0;
    sep.tripletRangeFm = 1.25;
    Interaction fsep =
        makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
    fsep.separablePair = sep;
    fsep.terms = terms34;
    const double floor6 = 1e-8;
    const SolveResult e5 = solveNalpha({20.0}, fsep, b5, a4, 1, tol, "S");
    const SolveResult e5p = solveNalpha({20.0}, fsep, b5, a4, 1, tol, "P");
    const SolveResult e6 = solveA6({20.0}, fsep, b6, a4, 1, tol);
    CHECK(e5.levels.size() == 1 && e5p.levels.size() == 1 &&
          e6.levels.size() == 1);
    const ExplicitSectorStates ref5 =
        clusterSpinReferenceStates(5, b5, fsep, 0, 20.0, tol, 0.0, pc);
    const ExplicitSectorStates ref6 =
        clusterSpinReferenceStates(6, b6, fsep, 0, 20.0, tol, floor6, pc);
    CHECK_CLOSE(e5.levels[0].energyMev, ref5.values[0],
                1e-8 * std::max(1.0, std::fabs(ref5.values[0])));
    CHECK_CLOSE(e6.levels[0].energyMev, ref6.values[0],
                1e-8 * std::max(1.0, std::fabs(ref6.values[0])));
    const SolveResult ed5 =
        solveClusterOrbital(5, {20.0}, fsep, b5, b5, a4, 1, tol, "D");
    const SolveResult esd5 =
        solveClusterOrbital(5, {20.0}, fsep, b5, b5, a4, 1, tol, "SD");
    const SolveResult ed6 =
        solveClusterOrbital(6, {20.0}, fsep, b6, b6, a4, 1, tol, "D");
    const SolveResult esd6 =
        solveClusterOrbital(6, {20.0}, fsep, b6, b6, a4, 1, tol, "SD");
    const ExplicitSectorStates refSd5 =
        clusterOrbitalReferenceStates(5, b5, b5, fsep, true, 20.0, tol, pc);
    const ExplicitSectorStates refSd6 =
        clusterOrbitalReferenceStates(6, b6, b6, fsep, true, 20.0, tol, pc);
    CHECK_CLOSE(esd5.levels[0].energyMev, refSd5.values[0],
                1e-8 * std::max(1.0, std::fabs(refSd5.values[0])));
    CHECK_CLOSE(esd6.levels[0].energyMev, refSd6.values[0],
                1e-8 * std::max(1.0, std::fabs(refSd6.values[0])));
    CHECK(std::fabs(ed5.levels[0].energyMev - esd5.levels[0].energyMev) > 1e-6);
    CHECK(std::fabs(ed6.levels[0].energyMev - esd6.levels[0].energyMev) > 1e-6);
    CHECK_CLOSE(*e5.levels[0].relativeEnergyMev, 102.8899581113284, 2e-5);
    CHECK_CLOSE(*e5p.levels[0].relativeEnergyMev, 59.835698997329359, 2e-5);
    CHECK_CLOSE(*e6.levels[0].relativeEnergyMev, 118.14330361965321, 2e-5);
    CHECK_CLOSE(ed5.levels[0].energyMev, 170.25726529262846, 2e-4);
    CHECK_CLOSE(esd5.levels[0].energyMev, 137.97416644421889, 2e-4);
    CHECK_CLOSE(ed6.levels[0].energyMev, 179.99180288558588, 2e-4);
    CHECK_CLOSE(esd6.levels[0].energyMev, 144.5212096302584, 2e-4);
    // SVM initial-energy parity with the direct dense references.
    SvmBasisGenerator emptyGen = [](int, uint64_t) { return Basis{}; };
    SvmOptions svmOpt;
    svmOpt.maxShapes = b5.shapes;
    svmOpt.trapMev = 20.0;
    svmOpt.overlapTolerance = tol;
    svmOpt.physConst = pc;
    const SvmResult svm5 =
        explicitReferenceSvm(5, fsep, b5, emptyGen, 0, 0, svmOpt);
    CHECK_CLOSE(svm5.initialEnergy, ref5.values[0],
                1e-9 * std::max(1.0, std::fabs(ref5.values[0])));
    SvmOptions svmSd = svmOpt;
    svmSd.clusterChannel = "SD";
    svmSd.l2Basis = b5;
    const SvmResult svmSd5 =
        explicitReferenceSvm(5, fsep, b5, emptyGen, 0, 0, svmSd);
    CHECK_CLOSE(svmSd5.initialEnergy, refSd5.values[0],
                1e-9 * std::max(1.0, std::fabs(refSd5.values[0])));
    std::printf("  Set2 A=5/6 separable+3NF+4NF: S rel %.6f P rel %.6f a6 "
                "rel %.6f D/SD5 %.4f/%.4f D/SD6 %.4f/%.4f\n",
                *e5.levels[0].relativeEnergyMev,
                *e5p.levels[0].relativeEnergyMev,
                *e6.levels[0].relativeEnergyMev, ed5.levels[0].energyMev,
                esd5.levels[0].energyMev, ed6.levels[0].energyMev,
                esd6.levels[0].energyMev);
  });

  // Table-driven Stage A vs Stage B zero-tensor parity with a small
  // production-style PPI fit inventory source name check.
  gausscode_test::runSelectedSection(selection, "stageab", [&]() {
    const PpiProductionFit fit = ppiProductionFit();
    const RadialGrid pgrid =
        glTailGrid(16, 8, static_cast<double>(fit.cutoffMev) / fit.hbarC);
    const OperatorInventory prodInv = ppiProductionInventory(pgrid, 4);
    const std::string rec = orderingRecord(prodInv);
    CHECK(rec.find("prescription=ppi-inspired") == 0);
    CHECK(rec.find("iterated=3nf-h0,nn-singlet-h0,"
                   "nn-triplet-h0") != std::string::npos);
    CHECK(rec.find("w1=3nf-w1,") != std::string::npos);
    CHECK(rec.find("ope-3p0") != std::string::npos);
    CHECK(rec.find("c-w2-1s0") != std::string::npos);

    // Table-driven Stage A vs Stage B zero-tensor parity (A=3 small basis).
    NNTable h0 = separableTable(grid, -8.0, 1.5);
    h0.preset = "manufactured";
    h0.regulator = "gaussian";
    h0.gaussianPower = 2;
    h0.lambdaRegMev = 600.0;
    h0.hbarC = pc.hbarC;
    h0.massN = pc.massN;
    const TablePotentialSet set =
        makeTablePotentialSet(TablePieces::Incremental,
                              std::make_shared<NNTable>(h0), nullptr, nullptr);
    PerturbativeSectorSpec ts;
    ts.particles = 3;
    ts.basis0 = tri0;
    ts.basis2 = tri2;
    ts.force = baseSpin;
    ts.tables = std::make_shared<TablePotentialSet>(set);
    ts.twoS = 1;
    ts.twoT = 1;
    ts.overlapTolerance = tol;
    ts.physConst = pc;
    const NNTable wtab = eftContactTable(
        grid, EftContactCoefficients{-0.5, -0.5, 0.0, 0.3}, reg);
    SectorOperatorGroup wg;
    wg.name = "contact-w1";
    wg.operatorId = "contact-w1|target";
    wg.pairTerms = {{&wtab.s1s0, 0, 0, 1, 1.0, &wtab},
                    {&wtab.s3s1, 0, 1, 0, 1.0, &wtab}};
    ts.w1 = {wg};
    const PerturbativeLevel a = perturbSector(ts);
    ts.iterateTensor = true;
    const PerturbativeLevel b = perturbSector(ts);
    CHECK(std::fabs(a.e1) > 1e-6 && std::fabs(a.e2) > 1e-6);
    CHECK_CLOSE(a.e0, b.e0, 1e-8 * std::max(1.0, std::fabs(a.e0)));
    CHECK_CLOSE(a.e1, b.e1, 1e-8 * std::max(1.0, std::fabs(a.e1)));
    CHECK_CLOSE(a.e2, b.e2, 1e-8 * std::max(1.0, std::fabs(a.e2)));
    CHECK_CLOSE(a.matterRadius.r, b.matterRadius.r,
                1e-8 * std::max(1.0, a.matterRadius.r));
    bool sawContact = false;
    for (const std::string &nm : a.sourceNames)
      if (nm.find("contact-w1") != std::string::npos)
        sawContact = true;
    CHECK(sawContact);
    CHECK_CLOSE(a.e0, 9.769235, 2e-6);
    CHECK_CLOSE(a.e1, -0.256333, 2e-6);
    CHECK_CLOSE(a.e2, -0.000944, 2e-6);
    CHECK_CLOSE(a.matterRadius.r, 1.87546, 2e-5);
    std::printf("  Table-driven Stage A/B zero-tensor parity: E0 %.6f E1 "
                "%.6f E2 %.6f r_m %.5f\n",
                a.e0, a.e1, a.e2, a.matterRadius.r);
  });

  return gausscode_test::finish("TestTargetForces");
}
