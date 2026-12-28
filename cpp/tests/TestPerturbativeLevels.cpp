// P6c-1 explicit-sector perturbation driver gates: SU(4) symmetry of the
// reference H0, first-order radii (matter, point-proton, charge) with their
// corrections, the general insertion path, Taylor-expansion and +-lambda
// checks, the basis-variation report and the illustrative triton/alpha
// table (W1 = OPE + two-derivative contacts, illustrative couplings, trap 0).
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "gausscode/Basis.h"
#include "gausscode/BasisGen.h"
#include "gausscode/Blocks.h"
#include "gausscode/EftOperators.h"
#include "gausscode/ExplicitMomentum.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/ExplicitTensor.h"
#include "gausscode/Fixture.h"
#include "gausscode/Memory.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Momentum.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/Perturbation.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"
#include "gausscode/ResponseSvm.h"
#include "gausscode/ResponseSvmSpec.h"
#include "gausscode/Sector.h"
#include "gausscode/Solver.h"
#include "gausscode/TablePotential.h"
#include "gausscode/Taylor.h"
#include "gausscode/extended/TableSolver.h"

#include "gausscode/extended/ExplicitSpinTable.h"
using namespace gausscode;

namespace {

using Complex = std::complex<double>;

double dotv(const std::vector<double> &a, const std::vector<double> &b) {
  double s = 0.0;
  for (size_t i = 0; i < a.size(); ++i)
    s += a[i] * b[i];
  return s;
}

double quadFormLocal(const std::vector<double> &m, int n,
                     const std::vector<double> &a,
                     const std::vector<double> &b) {
  double s = 0.0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      s += a[(size_t)i] * m[(size_t)i * n + j] * b[(size_t)j];
  return s;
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

void scaleGroup(SectorOperatorGroup &group, double factor) {
  for (ExplicitPairTerm &term : group.pairTerms)
    term.strength *= factor;
  for (ExplicitTensorTerm &term : group.tensorTerms)
    term.strength *= factor;
  for (ExplicitTensorTerm &term : group.pairWaveTerms)
    term.strength *= factor;
}

void scaleGroups(std::vector<SectorOperatorGroup> &groups, double factor) {
  for (SectorOperatorGroup &group : groups)
    scaleGroup(group, factor);
}

// Bilinear form v^T M w on a rank x rank retained matrix.
Complex bilinear(const std::vector<double> &m, int n,
                 const std::vector<Complex> &a, const std::vector<Complex> &b) {
  Complex s(0.0, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      s += m[(size_t)i * n + (size_t)j] * a[(size_t)i] * b[(size_t)j];
  return s;
}

} // namespace

int main() {
  const double tol = 1e-8;
  const PhysConst pc;
  const EftRegulator reg{600.0, 2, 197.3269804};
  const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
  // Illustrative (unfitted) two-derivative contact couplings, MeV fm^5.
  EftContactCoefficients cc;
  cc.c2sMevFm5 = -0.5;
  cc.c2tMevFm5 = -0.5;
  cc.c2sdMevFm5 = 0.3;
  const NNTable contact = eftContactTable(grid, cc, reg);
  const NNTable opeCentral =
      eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Central, 12);
  const NNTable opeTensor =
      eftOpeTable(grid, EftOpeConstants{}, reg, EftOpePart::Tensor, 12);
  // W1 = OPE (central + tensor) + two-derivative contacts (1S0, 3S1, S-D).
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
  auto makeSpec = [&](int A, const Basis &b0, const Basis &b2,
                      const Interaction &force, double trap, int twoS,
                      int twoT) {
    PerturbativeSectorSpec spec;
    spec.particles = A;
    spec.basis0 = b0;
    spec.basis2 = b2;
    spec.force = force;
    spec.h0Mev = trap;
    spec.twoS = twoS;
    spec.twoT = twoT;
    spec.overlapTolerance = tol;
    spec.physConst = pc;
    SectorOperatorGroup central;
    central.name = "central";
    central.operatorId = "central|ope600+contacts|illustrative";
    central.pairTerms = {{&cent.s1s0, 0, 0, 1, 1.0, &cent},
                         {&cent.s3s1, 0, 1, 0, 1.0, &cent}};
    SectorOperatorGroup tensor;
    tensor.name = "tensor";
    tensor.operatorId = "tensor|ope600+contacts|illustrative";
    tensor.tensorTerms = {{&tens.sd, 0, 2, 1, 1, 0, 1.0, &tens},
                          {&tens.ds, 2, 0, 1, 1, 0, 1.0, &tens},
                          {&tens.d3d1, 2, 2, 1, 1, 0, 1.0, &tens}};
    spec.w1 = {central, tensor};
    return spec;
  };

  const std::vector<std::vector<double>> W3 = {{1.1, 0.4, 0.4, 0.9},
                                               {0.7, -0.25, -0.25, 1.3}};
  const Basis tri0 = makeBasis(3, W3, {0, 0, 0, 0});
  const Basis tri2 = makeBasis(3, W3, {1.0, 0.0, 0.6, 0.8});
  const Basis tri1 = makeBasis(3, W3, {0.8, -0.3, 0.4, 0.5});
  const std::vector<std::vector<double>> W4 = {
      {0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8},
      {0.6, -0.15, 0.05, -0.15, 1.3, 0.1, 0.05, 0.1, 1.0}};
  const Basis alp0 = makeBasis(4, W4, {0, 0, 0, 0, 0, 0});
  const Basis alp2 = makeBasis(4, W4, {1, 0, 0, 0, 1, 0});
  const Interaction su4 =
      makeInteraction("spin-local", 2.06472, -33.801424, 0.0, true, true, true);
  const Interaction spinLocal = defaultInteraction("spin-local");
  {
    const MemoryEstimate base =
        estimateMemory(3, tri0,
                       makeInteraction("spin-local", spinLocal.rangeFm, 0.0,
                                       0.0, true, true, true));
    const MemoryEstimate e0 =
        estimatePerturbativeMemory(3, tri0, tri2, spinLocal, 1, 1);
    Interaction withTerm = spinLocal;
    withTerm.terms.push_back({3, 2.0, -5.0});
    const MemoryEstimate e1 =
        estimatePerturbativeMemory(3, tri0, tri2, withTerm, 1, 1);
    CHECK(e0.total() > base.total());
    CHECK(e1.total() > e0.total());
  }

  // 1. SU(4) symmetry of the spin-off reference H0: the [21] spectra of the
  // triton and the [31]/[211] spectra of the alpha are degenerate across
  // (S,T) partners; the SU(4) triton matches the native SU(4) path.
  {
    const ExplicitSectorStates t11 =
        explicitSectorStates(3, tri0, su4, 1, 1, 0.0, tol, pc, 0);
    const ExplicitSectorStates t31 =
        explicitSectorStates(3, tri0, su4, 3, 1, 0.0, tol, pc, 0);
    const ExplicitSectorStates t13 =
        explicitSectorStates(3, tri0, su4, 1, 3, 0.0, tol, pc, 0);
    CHECK(t31.values.size() == t13.values.size());
    double worstT = 0.0;
    for (size_t k = 0; k < std::min(t31.values.size(), t13.values.size()); ++k)
      worstT = std::max(worstT, std::fabs(t31.values[k] - t13.values[k]));
    CHECK(worstT < 1e-7);
    // The [21] eigenvalue appears in the (1,1) spectrum too.
    double bestMatch = 1e9;
    for (double e : t11.values)
      bestMatch = std::min(bestMatch, std::fabs(e - t31.values[0]));
    CHECK(bestMatch < 1e-7);
    const ExplicitSectorStates a20 =
        explicitSectorStates(4, alp0, su4, 2, 0, 0.0, tol, pc, 0);
    const ExplicitSectorStates a02 =
        explicitSectorStates(4, alp0, su4, 0, 2, 0.0, tol, pc, 0);
    CHECK(a20.values.size() == a02.values.size());
    double worstA = 0.0;
    for (size_t k = 0; k < std::min(a20.values.size(), a02.values.size()); ++k)
      worstA = std::max(worstA, std::fabs(a20.values[k] - a02.values[k]));
    CHECK(worstA < 1e-7);
    // Cross-check the SU(4) triton binding against the native SU(4) path on
    // the same physical basis (widths B/R^2).
    const double R = su4.rangeFm;
    std::vector<std::vector<double>> W3phys = W3;
    for (auto &w : W3phys)
      for (double &v : w)
        v /= (R * R);
    const Basis tri0Phys = makeBasis(3, W3phys, {0, 0, 0, 0});
    const SolveResult legacy =
        solveNucleus(3, {0.0}, defaultInteraction("local"), tri0Phys, 1, tol);
    std::printf("  SU(4): triton (1/2,1/2) %.9f vs SU(4) path %.9f MeV; "
                "[21] (3/2,1/2)/(1/2,3/2) %.9f; alpha (2,0)/(0,2) max diff "
                "%.1e\n",
                t11.values[0], legacy.levels[0].energyMev, t31.values[0],
                worstA);
    CHECK_CLOSE(t11.values[0], legacy.levels[0].energyMev, 1e-7);
  }

  // 2. Illustrative table: triton and alpha, SU(4) and spin-local H0,
  // trap 0.
  struct Row {
    PerturbativeSectorSpec spec;
    PerturbativeLevel level;
  };
  // Pinned illustrative values (E0, E1, E2 in MeV; radii in fm).
  const double pinE0[4] = {-5.137711, -5.557705, -16.611703, -17.138828};
  const double pinE1[4] = {3.577105, 3.594767, 7.177907, 7.182577};
  const double pinE2[4] = {-0.970023, -1.196266, -2.150025, -2.726461};
  const double pinRm[4] = {2.14446, 2.16265, 2.26656, 2.27867};
  const double pinDRm[4] = {0.013336, 0.011188, 0.013855, 0.012288};
  const double pinRpp[4] = {2.14446, 2.01965, 2.26656, 2.27867};
  const double pinDRpp[4] = {0.013336, 0.012110, 0.013855, 0.012288};
  const double pinRch[4] = {2.26003, 2.14196, 2.40038, 2.41182};
  const double pinDRch[4] = {0.012654, 0.011418, 0.013083, 0.011609};
  Row rows[4];
  {
    const Basis *b0[4] = {&tri0, &tri0, &alp0, &alp0};
    const Basis *b2[4] = {&tri2, &tri2, &alp2, &alp2};
    const Interaction *f[4] = {&su4, &spinLocal, &su4, &spinLocal};
    const int A[4] = {3, 3, 4, 4};
    const int s2[4] = {1, 1, 0, 0};
    const int t2[4] = {1, 1, 0, 0};
    for (int r = 0; r < 4; ++r) {
      rows[r].spec = makeSpec(A[r], *b0[r], *b2[r], *f[r], 0.0, s2[r], t2[r]);
      rows[r].level = perturbSector(rows[r].spec);
      const PerturbativeLevel &lv = rows[r].level;
      CHECK(!lv.hasW2 && lv.e2 == lv.e2Iter);
      CHECK_CLOSE(lv.cumulative, lv.e0 + lv.e1 + lv.e2, 1e-9);
      CHECK(std::fabs(lv.e1) > 1e-4);
      CHECK(lv.matterRadius.r > 0.0 && std::isfinite(lv.matterRadius.delta));
      CHECK(lv.pointProtonRadius && lv.chargeRadius);
      CHECK(lv.sourceNames.size() == 2 && lv.sourceNames[0] == "central" &&
            lv.sourceNames[1] == "tensor");
      CHECK(lv.sourceSplit.size() == 4);
      CHECK(std::fabs(lv.sourceSplit[1]) <
            1e-10 * std::max(1.0, std::fabs(lv.e2Iter)));
      CHECK_CLOSE(lv.sourceSplit[1], lv.sourceSplit[2], 1e-12);
      const double splitSum = lv.sourceSplit[0] + lv.sourceSplit[1] +
                              lv.sourceSplit[2] + lv.sourceSplit[3];
      CHECK_CLOSE(splitSum, lv.e2Iter,
                  1e-9 * std::max(1.0, std::fabs(lv.e2Iter)));
      CHECK_CLOSE(lv.e0, pinE0[r], 2e-5 * std::max(1.0, std::fabs(pinE0[r])));
      CHECK_CLOSE(lv.e1, pinE1[r], 2e-5 * std::max(1.0, std::fabs(pinE1[r])));
      CHECK_CLOSE(lv.e2, pinE2[r], 2e-5 * std::max(1.0, std::fabs(pinE2[r])));
      CHECK_CLOSE(lv.matterRadius.r, pinRm[r], 2e-5 * pinRm[r]);
      CHECK_CLOSE(lv.matterRadius.delta, pinDRm[r], 2e-5);
      CHECK_CLOSE(lv.pointProtonRadius->r, pinRpp[r], 2e-5 * pinRpp[r]);
      CHECK_CLOSE(lv.pointProtonRadius->delta, pinDRpp[r], 2e-5);
      CHECK_CLOSE(lv.chargeRadius->r, pinRch[r], 2e-5 * pinRch[r]);
      CHECK_CLOSE(lv.chargeRadius->delta, pinDRch[r], 2e-5);
    }
    for (int r = 0; r < 4; ++r) {
      const PerturbativeLevel &lv = rows[r].level;
      std::printf("  %s %s: E0 %.6f E1 %.6f E2 %.6f MeV | r_m %.5f (%+.6f) "
                  "r_pp %.5f (%+.6f) r_ch %.5f (%+.6f) fm\n",
                  r < 2 ? "triton" : "alpha",
                  (r % 2 == 0) ? "SU4" : "spin-local", lv.e0, lv.e1, lv.e2,
                  lv.matterRadius.r, lv.matterRadius.delta,
                  lv.pointProtonRadius->r, lv.pointProtonRadius->delta,
                  lv.chargeRadius->r, lv.chargeRadius->delta);
    }
    // Alpha point-proton radius equals the matter radius (T = 0).
    CHECK_CLOSE(rows[2].level.pointProtonRadius->r,
                rows[2].level.matterRadius.r, 1e-12);
    CHECK_CLOSE(rows[2].level.pointProtonRadius->delta,
                rows[2].level.matterRadius.delta, 1e-12);
  }

  // 2b. Weak-W1 rows (every term strength scaled by 0.1): E1 scales by 0.1,
  // E2 by 0.01 (no W2), the radius corrections by 0.1, and the model iterate
  // at x = 1 tracks the second-order sum to within 0.002 MeV.
  PerturbativeSectorSpec weakSpec[4];
  PerturbativeLevel weak[4];
  for (int r = 0; r < 4; ++r) {
    weakSpec[r] = rows[r].spec;
    scaleGroups(weakSpec[r].w1, 0.1);
    weak[r] = perturbSector(weakSpec[r]);
    const PerturbativeLevel &lv = weak[r];
    const PerturbativeLevel &strong = rows[r].level;
    CHECK(!lv.hasW2 && lv.w2DeferredTerms == 0);
    CHECK_CLOSE(lv.e0, strong.e0, 1e-10 * std::max(1.0, std::fabs(lv.e0)));
    CHECK_CLOSE(lv.e1, 0.1 * strong.e1, 1e-9 * std::max(1.0, std::fabs(lv.e1)));
    CHECK_CLOSE(lv.e2, 0.01 * strong.e2,
                1e-9 * std::max(1.0, std::fabs(lv.e2)));
    CHECK(lv.matterRadius.r > 0.0 && lv.pointProtonRadius && lv.chargeRadius);
    CHECK(std::fabs(lv.matterRadius.r - strong.matterRadius.r) < 0.02);
    CHECK(std::fabs(lv.matterRadius.delta / (0.1 * strong.matterRadius.delta) -
                    1.0) < 0.02);
    CHECK(
        std::fabs(lv.chargeRadius->delta / (0.1 * strong.chargeRadius->delta) -
                  1.0) < 0.02);
    const PerturbativeSystem sysW = buildPerturbativeSystem(weakSpec[r]);
    const RetainedSample rs =
        retainedModelSample(sysW.space.h0, sysW.space.dim, sysW.reference,
                            sysW.w1.sources, sysW.w2Direct, 1.0);
    CHECK(std::fabs(rs.energy.imag()) < 1e-9);
    CHECK_CLOSE(rs.energy.real(), lv.cumulative, 0.002);
    std::printf("  weak %s %s: E0 %.6f E1 %.6f E2 %.6f sum %.6f MeV | "
                "model E(1) %.6f (diff %+.2e) | dr_m %+.6f fm\n",
                r < 2 ? "triton" : "alpha", (r % 2 == 0) ? "SU4" : "spin-local",
                lv.e0, lv.e1, lv.e2, lv.cumulative, rs.energy.real(),
                rs.energy.real() - lv.cumulative, lv.matterRadius.delta);
  }

  // 2c. Shared L=2 channel blocks: splitting the tensor group into two
  // half-strength groups must reproduce the single-group E2 (the cross
  // group interference lives in the off-diagonal source-split entries), and
  // W2 tensor terms are deferred to third order without adding blocks.
  {
    const PerturbativeSectorSpec &base = rows[0].spec;
    const PerturbativeLevel &lvBase = rows[0].level;
    PerturbativeSectorSpec split = base;
    SectorOperatorGroup a = base.w1[1];
    SectorOperatorGroup b = base.w1[1];
    a.name = "tensorA";
    a.operatorId = "tensorA|ope600+contacts|illustrative";
    b.name = "tensorB";
    b.operatorId = "tensorB|ope600+contacts|illustrative";
    scaleGroup(a, 0.5);
    scaleGroup(b, 0.5);
    split.w1 = {base.w1[0], a, b};
    const PerturbativeSystem sysSplit = buildPerturbativeSystem(split);
    CHECK(sysSplit.space.blockCount == 21 && sysSplit.space.dim == 88);
    CHECK(sysSplit.w2DeferredTerms == 0);
    const PerturbativeLevel lvSplit = solvePerturbativeSystem(sysSplit);
    CHECK_CLOSE(lvSplit.e2, lvBase.e2,
                1e-9 * std::max(1.0, std::fabs(lvBase.e2)));
    CHECK(lvSplit.sourceSplit.size() == 9);
    double splitSum9 = 0.0;
    for (double v : lvSplit.sourceSplit)
      splitSum9 += v;
    CHECK_CLOSE(splitSum9, lvSplit.e2,
                1e-9 * std::max(1.0, std::fabs(lvSplit.e2)));
    const double crossAB = lvSplit.sourceSplit[5];
    const double crossBA = lvSplit.sourceSplit[7];
    CHECK_CLOSE(crossAB, crossBA, 1e-10 * std::max(1.0, std::fabs(crossAB)));
    CHECK(std::fabs(crossAB) > 0.1);
    std::printf("  split tensor groups: E2 %.6f (base %.6f, cross %.6f each, "
                "blocks %d dim %d)\n",
                lvSplit.e2, lvBase.e2, crossAB, sysSplit.space.blockCount,
                sysSplit.space.dim);

    PerturbativeSectorSpec w2t = base;
    w2t.w2 = {base.w1[1]};
    const PerturbativeSystem sysW2 = buildPerturbativeSystem(w2t);
    CHECK(sysW2.space.blockCount == 21 && sysW2.space.dim == 88);
    CHECK(sysW2.w2DeferredTerms == 3);
    const PerturbativeLevel lvW2 = solvePerturbativeSystem(sysW2);
    CHECK(lvW2.hasW2 && lvW2.w2DeferredTerms == 3);
    CHECK_CLOSE(lvW2.e2Direct, 0.0, 1e-12);
    CHECK_CLOSE(lvW2.e2Iter, lvBase.e2Iter,
                1e-9 * std::max(1.0, std::fabs(lvBase.e2Iter)));
    CHECK(lvW2.responseDimension == lvBase.responseDimension);
    std::printf("  W2 tensor group: deferred %d, blocks %d dim %d, e2Direct "
                "%.1e, e2Iter %.6f\n",
                lvW2.w2DeferredTerms, sysW2.space.blockCount, sysW2.space.dim,
                lvW2.e2Direct, lvW2.e2Iter);

    PerturbativeSectorSpec w2c = base;
    w2c.w2 = {base.w1[0]};
    const PerturbativeSystem sysW2c = buildPerturbativeSystem(w2c);
    CHECK(sysW2c.w2DeferredTerms == 0 && sysW2c.space.dim == 88);
    CHECK(sysW2c.w2Direct.has_value());
    const PerturbativeLevel lvW2c = solvePerturbativeSystem(sysW2c);
    CHECK(lvW2c.hasW2 && lvW2c.w2DeferredTerms == 0);
    CHECK_CLOSE(lvW2c.e2Direct, lvW2c.e1,
                1e-9 * std::max(1.0, std::fabs(lvW2c.e1)));
    CHECK_CLOSE(lvW2c.e2, lvW2c.e2Direct + lvW2c.e2Iter,
                1e-9 * std::max(1.0, std::fabs(lvW2c.e2)));
    CHECK_CLOSE(*sysW2c.w2Direct, lvW2c.e2Direct,
                1e-9 * std::max(1.0, std::fabs(lvW2c.e2Direct)));
  }

  // 3. Taylor-expansion gates for the triton and alpha SU(4) rows:
  // E1/E2, psi1, rho and proton insertion coefficients.
  for (int r : {0, 2}) {
    const PerturbativeSectorSpec &spec = rows[r].spec;
    const PerturbativeLevel &lv = rows[r].level;
    const PerturbativeSystem sys = buildPerturbativeSystem(spec);
    const int dim = sys.space.dim;
    const int rank0 = sys.referenceStates.rank;
    const double R = sys.rangeFm;
    const double A = (double)sys.particles;
    const std::vector<double> &rhoRet = sys.rhoRetained;
    const std::vector<double> &protRet = sys.protonRetained;
    const bool haveProton = !protRet.empty();
    auto sampler = [&](Complex x) {
      const RetainedSample rs = retainedModelSample(
          sys.space.h0, dim, sys.reference, sys.w1.sources, sys.w2Direct, x);
      Complex norm2(0.0, 0.0);
      for (int i = 0; i < dim; ++i)
        norm2 += rs.psi[(size_t)i] * rs.psi[(size_t)i];
      std::vector<Complex> psi0(rs.psi.begin(), rs.psi.begin() + rank0);
      std::vector<Complex> out;
      out.reserve((size_t)((haveProton ? 3 : 2) + dim));
      out.push_back(rs.energy);
      out.push_back(bilinear(rhoRet, rank0, psi0, psi0) / norm2);
      if (haveProton)
        out.push_back(bilinear(protRet, rank0, psi0, psi0) / norm2);
      out.insert(out.end(), rs.psi.begin(), rs.psi.end());
      return out;
    };
    TaylorScanOptions scan;
    scan.order = 2;
    scan.radii = {0.125, 0.0625};
    const TaylorProjection p = taylorScan(sampler, scan);
    CHECK(p.settled);
    const int obsCount = haveProton ? 3 : 2;
    CHECK(p.components == obsCount + dim);
    std::printf("  Taylor %s: radius %.3g M %d max error %.2e\n",
                r == 0 ? "triton" : "alpha", p.radius, p.samples, p.maxError());
    CHECK(p.maxError() < 1e-6);
    CHECK_CLOSE(p.coefficients[0][0].real(), lv.e0,
                1e-6 * std::max(1.0, std::fabs(lv.e0)));
    CHECK_CLOSE(p.coefficients[1][0].real(), lv.e1,
                1e-6 * std::max(1.0, std::fabs(lv.e1)));
    CHECK_CLOSE(p.coefficients[2][0].real(), lv.e2Iter,
                1e-5 * std::max(1.0, std::fabs(lv.e2Iter)));
    double maxPsiDiff = 0.0, maxPsi = 0.0;
    for (int i = 0; i < dim; ++i) {
      const Complex c1 = p.coefficients[1][(size_t)(obsCount + i)];
      maxPsiDiff = std::max(maxPsiDiff,
                            std::abs(c1 - Complex(lv.pt.psi1[(size_t)i], 0.0)));
      maxPsi = std::max(maxPsi, std::fabs(lv.pt.psi1[(size_t)i]));
    }
    CHECK(maxPsiDiff < 1e-6 * maxPsi);
    // Taylor observable coefficient vs the first-order radius correction:
    // delta <rho^2> = R^2 * rho1 = 2 r delta r.
    const double deltaR2m = 2.0 * lv.matterRadius.r * lv.matterRadius.delta;
    const double rho1Expected = A * deltaR2m / (R * R);
    CHECK_CLOSE(p.coefficients[1][1].real(), rho1Expected,
                1e-6 * std::max(1.0, std::fabs(rho1Expected)));
    if (haveProton) {
      const double deltaR2p =
          2.0 * lv.pointProtonRadius->r * lv.pointProtonRadius->delta;
      const double prot1Expected = deltaR2p / (R * R);
      CHECK_CLOSE(p.coefficients[1][2].real(), prot1Expected,
                  1e-6 * std::max(1.0, std::fabs(prot1Expected)));
    }
  }

  // 3b. Weak-W1 Taylor scans: with the coupling reduced by 0.1 the
  // convergence radius grows, so the scan accepts radii >= 1.5 (the
  // full-strength rows settle only below ~0.3) and still matches E0/E1/E2.
  for (int r : {0, 2}) {
    const PerturbativeSystem sys = buildPerturbativeSystem(weakSpec[r]);
    const int dim = sys.space.dim;
    auto energyOnly = [&](Complex x) {
      const RetainedSample rs = retainedModelSample(
          sys.space.h0, dim, sys.reference, sys.w1.sources, sys.w2Direct, x);
      return std::vector<Complex>{rs.energy};
    };
    TaylorScanOptions scan;
    scan.order = 2;
    scan.radii = {1.5, 1.0};
    const TaylorProjection p = taylorScan(energyOnly, scan);
    CHECK(p.settled && p.radius >= 1.5);
    const PerturbativeLevel &lv = weak[r];
    CHECK_CLOSE(p.coefficients[0][0].real(), lv.e0,
                1e-6 * std::max(1.0, std::fabs(lv.e0)));
    CHECK_CLOSE(p.coefficients[1][0].real(), lv.e1,
                1e-6 * std::max(1.0, std::fabs(lv.e1)));
    CHECK_CLOSE(p.coefficients[2][0].real(), lv.e2Iter,
                1e-5 * std::max(1.0, std::fabs(lv.e2Iter)));
    std::printf("  Taylor weak %s: radius %.3g M %d max error %.2e\n",
                r == 0 ? "triton" : "alpha", p.radius, p.samples, p.maxError());
  }

  // 4. +-lambda diagonalization check of the triton radii (coarse) and the
  // general insertion path with a pair-density insertion.
  {
    const PerturbativeSectorSpec &spec = rows[0].spec;
    const PerturbativeLevel &lv = rows[0].level;
    const PerturbativeSystem sys = buildPerturbativeSystem(spec);
    const int dim = sys.space.dim;
    const int rank0 = sys.referenceStates.rank;
    auto rhoExpectation = [&](const std::vector<double> &psi) {
      double s = 0.0;
      for (int i = 0; i < rank0; ++i)
        for (int j = 0; j < rank0; ++j)
          s += psi[(size_t)i] * sys.rhoRetained[(size_t)i * rank0 + j] *
               psi[(size_t)j];
      return s;
    };
    auto protoExpectation = [&](const std::vector<double> &psi) {
      double s = 0.0;
      for (int i = 0; i < rank0; ++i)
        for (int j = 0; j < rank0; ++j)
          s += psi[(size_t)i] * sys.protonRetained[(size_t)i * rank0 + j] *
               psi[(size_t)j];
      return s;
    };
    const double h = 0.01;
    std::vector<double> psip, psim;
    (void)lowestPerturbedEnergy(sys.space.h0, dim, sys.reference,
                                sys.w1.sources, sys.w2Direct, h,
                                PerturbationOptions{}, &psip);
    (void)lowestPerturbedEnergy(sys.space.h0, dim, sys.reference,
                                sys.w1.sources, sys.w2Direct, -h,
                                PerturbationOptions{}, &psim);
    const double rhoDeriv =
        (rhoExpectation(psip) - rhoExpectation(psim)) / (2.0 * h);
    const double protDeriv =
        (protoExpectation(psip) - protoExpectation(psim)) / (2.0 * h);
    const double rho1Direct =
        2.0 * dotv(std::vector<double>(sys.reference.begin(),
                                       sys.reference.begin() + rank0),
                   [&] {
                     std::vector<double> v((size_t)rank0, 0.0);
                     for (int i = 0; i < rank0; ++i)
                       for (int j = 0; j < rank0; ++j)
                         v[(size_t)i] +=
                             sys.rhoRetained[(size_t)i * rank0 + j] *
                             lv.pt.psi1[(size_t)j];
                     return v;
                   }());
    const double prot1Direct =
        2.0 * dotv(std::vector<double>(sys.reference.begin(),
                                       sys.reference.begin() + rank0),
                   [&] {
                     std::vector<double> v((size_t)rank0, 0.0);
                     for (int i = 0; i < rank0; ++i)
                       for (int j = 0; j < rank0; ++j)
                         v[(size_t)i] +=
                             sys.protonRetained[(size_t)i * rank0 + j] *
                             lv.pt.psi1[(size_t)j];
                     return v;
                   }());
    std::printf("  triton +-lambda h=%.3g: rho derivative %.6f (direct "
                "%.6f), proton derivative %.6f (direct %.6f)\n",
                h, rhoDeriv, rho1Direct, protDeriv, prot1Direct);
    CHECK_CLOSE(rhoDeriv, rho1Direct,
                1e-2 * std::max(1.0, std::fabs(rho1Direct)));
    CHECK_CLOSE(protDeriv, prot1Direct,
                1e-2 * std::max(1.0, std::fabs(prot1Direct)));
    // General insertion path: pair-density observable via the source builder.
    const ExplicitSectorMatrices m0 =
        buildExplicitSectorMatrices(3, spec.basis0, spec.twoS, spec.twoT, 0);
    const std::vector<double> centralMat = m0.central;
    const std::uint64_t hTri0 = sys.space.maps[0].basisHash;
    const PrimitiveApply pairDensity =
        [centralMat](const std::vector<double> &c) {
          const int n = (int)c.size();
          std::vector<double> out((size_t)n, 0.0);
          for (int i = 0; i < n; ++i) {
            double s = 0.0;
            for (int j = 0; j < n; ++j)
              s += centralMat[(size_t)i * n + j] * c[(size_t)j];
            out[(size_t)i] = s;
          }
          return out;
        };
    const SourceSet o0 = buildSources(sys.space, sys.reference,
                                      {{"pair_density", 0, 0, pairDensity,
                                        "pair_density|central", hTri0, hTri0}});
    const double deltaPair =
        firstOrderObservable(sys.space, sys.reference, lv.pt.psi1, o0.sources);
    const CanonicalResult canCentral =
        canonicalize(m0.overlap, {centralMat}, tol, 0.0);
    const std::vector<double> zref = sys.referenceStates.vectors[0];
    double directPair = 0.0;
    for (int i = 0; i < rank0; ++i)
      for (int j = 0; j < rank0; ++j)
        directPair += 2.0 * zref[(size_t)i] *
                      canCentral.operators[0][(size_t)i * rank0 + j] *
                      lv.pt.psi1[(size_t)j];
    CHECK_CLOSE(deltaPair, directPair,
                1e-9 * std::max(1.0, std::fabs(directPair)));
    const double deltaPairO1 = firstOrderObservable(
        sys.space, sys.reference, lv.pt.psi1, o0.sources, 0.25);
    CHECK_CLOSE(deltaPairO1, deltaPair + 0.25, 1e-12);
    std::printf("  pair-density insertion: delta O %.6f (direct %.6f)\n",
                deltaPair, directPair);
    CHECK(std::fabs(deltaPair) > 1e-6);
    // radiusCorrection validation and elementary values.
    const RadiusValue rr = radiusCorrection(4.0, 0.4);
    CHECK_CLOSE(rr.r, 2.0, 1e-14);
    CHECK_CLOSE(rr.delta, 0.1, 1e-14);
    bool threw = false;
    try {
      (void)radiusCorrection(0.0, 0.1);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
  }

  // 5. Basis-variation report (O34): nested shape basis 2 -> 5 shapes,
  // response dimension and overlap tolerance. The trap-0 rows are a
  // regression table, not basis-converged numbers.
  {
    const PerturbativeLevel base = rows[0].level;
    std::printf("  shape trend (triton SU4, trap 0): shapes 2 E0 %.6f E1 "
                "%.6f E2 %.6f dr_m %+.6f\n",
                base.e0, base.e1, base.e2, base.matterRadius.delta);
    std::vector<std::vector<double>> Wt = W3;
    std::vector<double> dirs = {1.0, 0.0, 0.6, 0.8};
    double e0Last = base.e0;
    for (int shapes = 3; shapes <= 5; ++shapes) {
      const int seed = shapes - 1;
      Wt.push_back(
          {0.45 + 0.1 * seed, 0.03 * seed, 0.03 * seed, 0.5 + 0.05 * seed});
      dirs.insert(dirs.end(), {0.3 + 0.1 * seed, 0.2 + 0.1 * seed});
      const PerturbativeSectorSpec st = makeSpec(
          3, makeBasis(3, Wt, std::vector<double>((size_t)shapes * 2, 0.0)),
          makeBasis(3, Wt, dirs), su4, 0.0, 1, 1);
      const PerturbativeLevel lv = perturbSector(st);
      std::printf("  shape trend: shapes %d E0 %.6f E1 %.6f E2 %.6f dr_m "
                  "%+.6f (resp %d)\n",
                  shapes, lv.e0, lv.e1, lv.e2, lv.matterRadius.delta,
                  lv.responseDimension);
      CHECK(std::isfinite(lv.e1) && std::isfinite(lv.e2));
      e0Last = lv.e0;
    }
    // Loose regression pin on the 5-shape point of the nested sequence.
    CHECK_CLOSE(e0Last, -6.492309, 1e-4 * 6.492309);
    PerturbativeSectorSpec specT = rows[0].spec;
    specT.overlapTolerance = 1e-10;
    const PerturbativeLevel lvT = perturbSector(specT);
    std::printf("    tolerance 1e-10: E1 %.6f E2 %.6f dr_m %+.6f\n", lvT.e1,
                lvT.e2, lvT.matterRadius.delta);
    // Cutoff variation must be tiny compared with the basis change.
    CHECK(std::fabs(lvT.e1 - base.e1) < 1e-6);
    CHECK(std::fabs(lvT.e2 - base.e2) <
          1e-3 * std::max(1.0, std::fabs(base.e2)));
    CHECK(std::fabs(lvT.matterRadius.delta - base.matterRadius.delta) < 1e-5);
    // Truncated response: use the lowest k retained response states.
    const PerturbativeSystem sys = buildPerturbativeSystem(rows[0].spec);
    const int m = sys.responseKets;
    const int dim = sys.space.dim;
    double prev = 0.0;
    bool first = true;
    for (int k : {m / 4, m / 2, m}) {
      PerturbativeSystem cut = sys;
      std::vector<double> resp((size_t)dim * (size_t)k, 0.0);
      for (int i = 0; i < dim; ++i)
        for (int j = 0; j < k; ++j)
          resp[(size_t)i * (size_t)k + (size_t)j] =
              sys.response[(size_t)i * m + (size_t)j];
      cut.response = resp;
      cut.responseKets = k;
      const PerturbativeLevel lv = solvePerturbativeSystem(cut);
      std::printf("    response keep %d/%d: E2 %.6f MeV (delta %.6f), dr_m "
                  "%+.6f fm\n",
                  k, m, lv.e2, lv.e2 - base.e2, lv.matterRadius.delta);
      if (!first)
        CHECK(lv.e2 <= prev + 1e-8 * std::max(1.0, std::fabs(prev)));
      first = false;
      prev = lv.e2;
    }
    CHECK_CLOSE(prev, base.e2, 1e-9 * std::max(1.0, std::fabs(base.e2)));
  }

  // 6. P6d-2 (R58): table-driven H0, table W1/W2 groups and the fdv2 H0
  // benchmark anchor.
  {
    const RadialGrid tgrid = glTailGrid(6, 2, 6.0);
    const EftRegulator treg{600.0, 2, pc.hbarC};
    auto withProvenance = [&](NNTable t) {
      t.preset = "manuf_table";
      t.regulator = "gaussian";
      t.gaussianPower = 2;
      t.nz = 16;
      t.lambdaRegMev = 600.0;
      t.channels = "";
      t.hbarC = pc.hbarC;
      t.massN = pc.massN;
      return t;
    };
    // Manufactured H0/W1/W2 tables on one grid: H0 arbitrary separable
    // with unequal S-wave strengths; W1/W2 derivative contacts including
    // S-D tensor blocks.
    NNTable h0T = separableTable(tgrid, -8.0, 1.5);
    // separableTable's scalar[0] mirrors the named S-wave blocks; clear it
    // here so this fixture tests the named table-driven blocks only.
    h0T.scalar.clear();
    for (double &v : h0T.s3s1)
      v *= 0.8;
    // Match the contact tables' present-block schema so the incremental
    // block-presence validation sees the same blocks in H0 too.
    {
      const size_t tnp = tgrid.p.size();
      const size_t nn = tnp * tnp;
      h0T.p30.assign(nn, 0.0);
      h0T.sd.assign(nn, 0.0);
      h0T.ds.assign(nn, 0.0);
      h0T.d3d1.assign(nn, 0.0);
    }
    h0T = withProvenance(h0T);
    const NNTable w1T = withProvenance(eftContactTable(
        tgrid, EftContactCoefficients{-0.5, -0.4, 0.0, 0.3}, treg));
    const NNTable w2T = withProvenance(eftContactTable(
        tgrid, EftContactCoefficients{-0.2, -0.1, 0.0, 0.15}, treg));
    const std::shared_ptr<const NNTable> h0P = std::make_shared<NNTable>(h0T);
    const std::shared_ptr<const NNTable> w1P = std::make_shared<NNTable>(w1T);
    const std::shared_ptr<const NNTable> w2P = std::make_shared<NNTable>(w2T);
    const TablePotentialSet tset =
        makeTablePotentialSet(TablePieces::Incremental, h0P, w1P, w2P);
    const double R = 2.06472;
    const Interaction f0 =
        makeInteraction("spin-local", R, 0.0, 0.0, true, true, true);

    // T1: explicit-sector table H0 parity with the spin-local --nn-table
    // path (unequal S waves), the SU(4) path (symmetric table), for A=3
    // (1/2,1/2) and A=4 (0,0).
    {
      const TablePotentialSet h0Only = makeTablePotentialSet(
          TablePieces::Incremental, h0P, nullptr, nullptr);
      ExplicitSectorStates e3 =
          explicitSectorStates(3, tri0, f0, h0Only, 1, 1, 0.0, tol, pc, 0);
      const Interaction fs = f0;
      const std::vector<double> fs3Extra =
          spinLocalTablePotential(3, tri0, *h0Only.table[0], R);
      SolveExtras fs3x;
      fs3x.extraPotentials[0] = &fs3Extra;
      const SolveResult sr3 =
          solveNucleus(3, {0.0}, fs, tri0, 1, tol, "0", 0.0, nullptr, nullptr,
                       nullptr, EigenOptions{}, nullptr, pc, fs3x);
      CHECK_CLOSE(e3.values[0], sr3.levels[0].energyMev,
                  1e-7 * std::max(1.0, std::fabs(e3.values[0])));
      ExplicitSectorStates e4 =
          explicitSectorStates(4, alp0, f0, h0Only, 0, 0, 0.0, tol, pc, 0);
      const std::vector<double> fs4Extra =
          spinLocalTablePotential(4, alp0, *h0Only.table[0], R);
      SolveExtras fs4x;
      fs4x.extraPotentials[0] = &fs4Extra;
      const SolveResult sr4 =
          solveNucleus(4, {0.0}, fs, alp0, 1, tol, "0", 0.0, nullptr, nullptr,
                       nullptr, EigenOptions{}, nullptr, pc, fs4x);
      CHECK_CLOSE(e4.values[0], sr4.levels[0].energyMev,
                  1e-7 * std::max(1.0, std::fabs(e4.values[0])));
      // SU(4)-symmetric table: explicit (1/2,1/2) also equals the SU(4)
      // path on the physical basis widths B/R^2.
      NNTable sym = separableTable(tgrid, -8.0, 1.5);
      sym = withProvenance(sym);
      const TablePotentialSet symSet = makeTablePotentialSet(
          TablePieces::Incremental, std::make_shared<NNTable>(sym), nullptr,
          nullptr);
      const ExplicitSectorStates e3s =
          explicitSectorStates(3, tri0, f0, symSet, 1, 1, 0.0, tol, pc, 0);
      std::vector<std::vector<double>> W3phys = W3;
      for (auto &w : W3phys)
        for (double &v : w)
          v /= (R * R);
      const Basis tri0Phys = makeBasis(3, W3phys, {0, 0, 0, 0});
      const Interaction fsu4 =
          makeInteraction("local", R, 0.0, 0.0, true, true, true);
      const std::vector<double> fsu4Extra =
          su4TablePotential(3, tri0Phys, *symSet.table[0]);
      SolveExtras fsu4x;
      fsu4x.extraPotentials[0] = &fsu4Extra;
      const SolveResult ssu4 =
          solveNucleus(3, {0.0}, fsu4, tri0Phys, 1, tol, "0", 0.0, nullptr,
                       nullptr, nullptr, EigenOptions{}, nullptr, pc, fsu4x);
      CHECK_CLOSE(e3s.values[0], ssu4.levels[0].energyMev,
                  1e-7 * std::max(1.0, std::fabs(e3s.values[0])));
      std::printf("  table H0 parity: 3H %.9f vs spin-local %.9f (SU4 "
                  "%.9f); 4He %.9f vs %.9f MeV\n",
                  e3.values[0], sr3.levels[0].energyMev,
                  ssu4.levels[0].energyMev, e4.values[0],
                  sr4.levels[0].energyMev);
    }

    // T2: L=2 diagonal parity: explicitSectorStates(orbitalL=2) with tables
    // equals T + the quadratic l=0 pair operator in the same canonical
    // retained coordinates.
    {
      const TablePotentialSet h0Only = makeTablePotentialSet(
          TablePieces::Incremental, h0P, nullptr, nullptr);
      const ExplicitSectorStates l2 =
          explicitSectorStates(3, tri2, f0, h0Only, 1, 1, 0.0, tol, pc, 2);
      const ExplicitSectorMatrices m =
          buildExplicitSectorMatrices(3, tri2, 1, 1, 2);
      Basis phys = tri2;
      for (double &v : phys.widths)
        v /= (R * R);
      std::vector<ExplicitPairTerm> terms = {{&h0T.s1s0, 0, 0, 1, 1.0, &h0T},
                                             {&h0T.s3s1, 0, 1, 0, 1.0, &h0T}};
      const std::vector<double> v = momentumExplicitQuadraticPairOperator(
          3, phys, spinIsospinSpace(3, 1, 1), h0T, terms);
      std::vector<double> h = m.kinetic;
      for (double &x : h)
        x *= pc.K() / (R * R);
      for (size_t k = 0; k < h.size(); ++k)
        h[k] += v[k];
      const CanonicalResult can = canonicalize(m.overlap, {h}, tol, 0.0);
      CHECK((int)l2.h0.size() == can.map.rank * can.map.rank);
      double maxDiff = 0.0, maxScale = 0.0;
      for (size_t k = 0; k < l2.h0.size() && k < can.operators[0].size(); ++k) {
        maxDiff = std::max(maxDiff, std::fabs(l2.h0[k] - can.operators[0][k]));
        maxScale = std::max(maxScale, std::fabs(l2.h0[k]));
      }
      CHECK(maxDiff <= 1e-9 * std::max(1.0, maxScale));
      std::printf("  table H0 L=2 diagonal parity: max H0 diff %.2e\n",
                  maxDiff);
    }

    // T2b: L=1 diagonal parity: explicitSectorStates(orbitalL=1) with
    // tables equals T + the linear l=0 pair operator in the retained
    // coordinates.
    {
      const TablePotentialSet h0Only = makeTablePotentialSet(
          TablePieces::Incremental, h0P, nullptr, nullptr);
      const ExplicitSectorStates l1 =
          explicitSectorStates(3, tri1, f0, h0Only, 1, 1, 0.0, tol, pc, 1);
      const ExplicitSectorMatrices m =
          buildExplicitSectorMatrices(3, tri1, 1, 1, 1);
      Basis phys = tri1;
      for (double &v : phys.widths)
        v /= (R * R);
      std::vector<ExplicitPairTerm> terms = {{&h0T.s1s0, 0, 0, 1, 1.0, &h0T},
                                             {&h0T.s3s1, 0, 1, 0, 1.0, &h0T}};
      const std::vector<double> v = momentumExplicitLinearPairOperator(
          3, phys, spinIsospinSpace(3, 1, 1), h0T, terms);
      std::vector<double> h = m.kinetic;
      for (double &x : h)
        x *= pc.K() / (R * R);
      for (size_t k = 0; k < h.size(); ++k)
        h[k] += v[k];
      const CanonicalResult can = canonicalize(m.overlap, {h}, tol, 0.0);
      CHECK((int)l1.h0.size() == can.map.rank * can.map.rank);
      double maxDiff = 0.0, maxScale = 0.0;
      for (size_t k = 0; k < l1.h0.size() && k < can.operators[0].size(); ++k) {
        maxDiff = std::max(maxDiff, std::fabs(l1.h0[k] - can.operators[0][k]));
        maxScale = std::max(maxScale, std::fabs(l1.h0[k]));
      }
      CHECK(maxDiff <= 1e-9 * std::max(1.0, maxScale));
      std::printf("  table H0 L=1 diagonal parity: max H0 diff %.2e\n",
                  maxDiff);

      // R271 end-to-end table-driven A=3 L=1 anchor: the retained linear
      // table H0 on a fine separable grid matches the analytic separable-pair
      // H0 on the same physical range; the coarse T2 fixture values and the
      // table-driven L=1 perturbative run (H0 plus separable W1 table) are
      // pinned as end-to-end regression anchors.
      const SeparablePairForce sepH0{-8.0, 1.5, -6.4, 1.5};
      const ExplicitSectorStates l1Sep =
          explicitSectorStates(3, tri1, f0, sepH0, 1, 1, 0.0, tol, pc, 1);
      const RadialGrid fineGrid = glTailGrid(32, 16, 8.0);
      const NNTable unitFine = separableTable(fineGrid, 1.0, 1.5);
      NNTable h0Fine;
      h0Fine.p = fineGrid.p;
      h0Fine.w = fineGrid.w;
      h0Fine.s1s0.resize(unitFine.s1s0.size());
      h0Fine.s3s1.resize(unitFine.s3s1.size());
      for (size_t z = 0; z < unitFine.s1s0.size(); ++z) {
        h0Fine.s1s0[z] = -8.0 * unitFine.s1s0[z];
        h0Fine.s3s1[z] = -6.4 * unitFine.s3s1[z];
      }
      TablePotentialSet fineSet;
      fineSet.table[0] = std::make_shared<NNTable>(h0Fine);
      const ExplicitSectorStates l1Fine =
          explicitSectorStates(3, tri1, f0, fineSet, 1, 1, 0.0, tol, pc, 1);
      CHECK(l1Sep.values.size() == l1Fine.values.size());
      double maxValDiff = 0.0, maxValScale = 0.0;
      for (size_t k = 0;
           k < std::min(l1Fine.values.size(), l1Sep.values.size()); ++k) {
        maxValDiff =
            std::max(maxValDiff, std::fabs(l1Fine.values[k] - l1Sep.values[k]));
        maxValScale = std::max(maxValScale, std::fabs(l1Sep.values[k]));
      }
      std::printf("  table H0 L=1 analytic parity: E0 fine %.12f analytic "
                  "%.12f diff %.2e\n",
                  l1Fine.values[0], l1Sep.values[0], maxValDiff);
      CHECK(maxValDiff <= 1e-6 * std::max(1.0, maxValScale));
      CHECK_CLOSE(l1.values[0], 14.882728564425,
                  1e-9 * std::max(1.0, std::fabs(l1.values[0])));

      NNTable w1L1 = separableTable(tgrid, -3.0, 1.5);
      w1L1.scalar.clear();
      w1L1 = withProvenance(w1L1);
      const TablePotentialSet l1Set =
          makeTablePotentialSet(TablePieces::Incremental, h0P,
                                std::make_shared<NNTable>(w1L1), nullptr);
      PerturbativeSectorSpec l1spec;
      l1spec.particles = 3;
      l1spec.basis0 = tri1;
      l1spec.basis2 = tri1;
      l1spec.orbitalL = 1;
      l1spec.force = f0;
      l1spec.h0Mev = 0.0;
      l1spec.twoS = 1;
      l1spec.twoT = 1;
      l1spec.overlapTolerance = tol;
      l1spec.physConst = pc;
      l1spec.tables = std::make_shared<TablePotentialSet>(l1Set);
      const PerturbativeSystem l1sys = buildPerturbativeSystem(l1spec);
      const PerturbativeLevel l1lv = solvePerturbativeSystem(l1sys);
      std::printf("  table L=1 perturbative anchor: E0 %.12f E1 %.12f\n",
                  l1lv.e0, l1lv.e1);
      CHECK_CLOSE(l1lv.e0, 14.882728564425,
                  1e-9 * std::max(1.0, std::fabs(l1lv.e0)));
      CHECK_CLOSE(l1lv.e1, -0.640975939074,
                  1e-8 * std::max(1.0, std::fabs(l1lv.e1)));
    }

    // T3: driver table groups (per-block sources), W2 direct split, and
    // parity with the manual operator-group mapping.
    PerturbativeSectorSpec tspec;
    tspec.particles = 3;
    tspec.basis0 = tri0;
    tspec.basis2 = tri2;
    tspec.force = f0;
    tspec.tables = std::make_shared<TablePotentialSet>(tset);
    tspec.twoS = 1;
    tspec.twoT = 1;
    tspec.overlapTolerance = tol;
    tspec.physConst = pc;
    tspec.ptOptions.overlapTolerance = tol;
    const PerturbativeSystem tsys = buildPerturbativeSystem(tspec);
    const PerturbativeLevel tlv = solvePerturbativeSystem(tsys);
    {
      CHECK(tsys.tensorMode == "perturbative");
      CHECK(tsys.dWaveProbability == 0.0 && tsys.referenceBlocks == 1);
      CHECK(tsys.w2DeferredTerms == 2); // W2 SD and DS tensor blocks
      const std::vector<std::string> want = {"nn-w1:1S0", "nn-w1:3S1",
                                             "nn-w1:SD", "nn-w1:DS"};
      CHECK(tlv.sourceNames.size() == want.size());
      for (size_t k = 0; k < want.size() && k < tlv.sourceNames.size(); ++k)
        CHECK(tlv.sourceNames[k] == want[k]);
      double splitSum = 0.0, e1Sum = 0.0;
      for (double v : tlv.sourceSplit)
        splitSum += v;
      for (double v : tlv.pt.e1Split)
        e1Sum += v;
      CHECK_CLOSE(splitSum, tlv.e2Iter,
                  1e-9 * std::max(1.0, std::fabs(tlv.e2Iter)));
      CHECK_CLOSE(e1Sum, tlv.e1, 1e-9 * std::max(1.0, std::fabs(tlv.e1)));
      CHECK(tlv.w2SourceNames.size() == 2 &&
            tlv.w2SourceNames[0] == "nn-w2:1S0" &&
            tlv.w2SourceNames[1] == "nn-w2:3S1");
      double w2Sum = 0.0;
      for (double v : tlv.w2DirectSplit)
        w2Sum += v;
      CHECK_CLOSE(w2Sum, tlv.e2Direct,
                  1e-9 * std::max(1.0, std::fabs(tlv.e2Direct)));
      CHECK(tlv.hasW2);
      CHECK(tlv.dWaveProbability == 0.0 && tlv.referenceBlocks == 1);

      // Manual groups: same W1/W2 blocks split into one central group
      // and per-block tensor groups.
      TablePotentialSet manualSet = *tspec.tables;
      manualSet.table[1].reset();
      manualSet.table[2].reset();
      manualSet.w1 = nullptr;
      manualSet.w2 = nullptr;
      PerturbativeSectorSpec mspec = tspec;
      mspec.tables = std::make_shared<TablePotentialSet>(manualSet);
      const NNTable &w1Ref = *tset.table[1];
      const NNTable &w2Ref = *tset.table[2];
      SectorOperatorGroup mc;
      mc.name = "manual-w1-central";
      mc.operatorId = "manual|w1-central";
      mc.pairTerms = {{&w1Ref.s1s0, 0, 0, 1, 1.0, &w1Ref},
                      {&w1Ref.s3s1, 0, 1, 0, 1.0, &w1Ref}};
      SectorOperatorGroup msd;
      msd.name = "manual-w1-SD";
      msd.operatorId = "manual|w1-SD";
      msd.tensorTerms = {{&w1Ref.sd, 0, 2, 1, 1, 0, 1.0, &w1Ref}};
      SectorOperatorGroup mds;
      mds.name = "manual-w1-DS";
      mds.operatorId = "manual|w1-DS";
      mds.tensorTerms = {{&w1Ref.ds, 2, 0, 1, 1, 0, 1.0, &w1Ref}};
      SectorOperatorGroup m2;
      m2.name = "manual-w2";
      m2.operatorId = "manual|w2";
      m2.pairTerms = {{&w2Ref.s1s0, 0, 0, 1, 1.0, &w2Ref},
                      {&w2Ref.s3s1, 0, 1, 0, 1.0, &w2Ref}};
      mspec.w1 = {mc, msd, mds};
      mspec.w2 = {m2};
      const PerturbativeLevel mlv = perturbSector(mspec);
      CHECK_CLOSE(tlv.e0, mlv.e0, 1e-10 * std::max(1.0, std::fabs(tlv.e0)));
      CHECK_CLOSE(tlv.e1, mlv.e1, 1e-9 * std::max(1.0, std::fabs(tlv.e1)));
      CHECK_CLOSE(tlv.e2Direct, mlv.e2Direct,
                  1e-9 * std::max(1.0, std::fabs(tlv.e2Direct)));
      CHECK_CLOSE(tlv.e2Iter, mlv.e2Iter,
                  1e-8 * std::max(1.0, std::fabs(tlv.e2Iter)));
      std::printf("  table driver: E0 %.6f E1 %.6f E2 %.6f (direct %.6f, "
                  "iter %.6f); manual parity ok\n",
                  tlv.e0, tlv.e1, tlv.e2, tlv.e2Direct, tlv.e2Iter);
    }

    // T3b: sectorSpecFromInventory table-driven branch: table set, optional
    // coexisting derivative contact, Scalar3NF validation, rejections.
    {
      OperatorInventory inv;
      inv.prescription = OrderingPrescription::TableDriven;
      inv.pieces = TablePieces::Incremental;
      const char *labels[3] = {"nn-h0", "nn-w1", "nn-w2"};
      const std::shared_ptr<const NNTable> tabs[3] = {h0P, w1P, w2P};
      for (int k = 0; k < 3; ++k) {
        InventoryTerm t;
        t.label = labels[k];
        t.kind = InventoryKind::NNTablePotential;
        t.placement =
            k == 0 ? InventoryPlacement::H0
                   : (k == 1 ? InventoryPlacement::W1 : InventoryPlacement::W2);
        t.strength = 1.0;
        t.regulator = "gaussian";
        t.source = "fdv2";
        t.table = tabs[k];
        inv.terms.push_back(t);
      }
      applyOrdering(inv);
      validateInventory(inv);
      PerturbativeSectorSpec base;
      base.particles = 3;
      base.basis0 = tri0;
      base.basis2 = tri2;
      base.force = f0;
      base.twoS = 1;
      base.twoT = 1;
      base.overlapTolerance = tol;
      base.physConst = pc;
      base.ptOptions.overlapTolerance = tol;
      const PerturbativeSectorSpec got = sectorSpecFromInventory(inv, base);
      CHECK(got.tables != nullptr && got.w1.empty() && got.w2.empty());
      CHECK(got.tables->label[0] == "nn-h0" &&
            got.tables->label[1] == "nn-w1" && got.tables->label[2] == "nn-w2");
      const PerturbativeLevel glv = perturbSector(got);
      CHECK_CLOSE(glv.e0, tlv.e0, 1e-10 * std::max(1.0, std::fabs(tlv.e0)));
      CHECK_CLOSE(glv.e1, tlv.e1, 1e-9 * std::max(1.0, std::fabs(tlv.e1)));
      CHECK_CLOSE(glv.e2, tlv.e2, 1e-8 * std::max(1.0, std::fabs(tlv.e2)));
      // Coexisting derivative contact term in W1.
      OperatorInventory inv2 = inv;
      const NNTable unitS = withProvenance(eftContactTable(
          tgrid, EftContactCoefficients{1.0, 0.0, 0.0, 0.0}, treg));
      InventoryTerm c2s;
      c2s.label = "c2s";
      c2s.kind = InventoryKind::DerivativeContact;
      c2s.channel = "1S0";
      c2s.strength = -0.2;
      c2s.regulator = "gaussian2";
      c2s.source = "analytic-contacts";
      c2s.table = std::make_shared<NNTable>(unitS);
      inv2.terms.push_back(c2s);
      applyOrdering(inv2);
      validateInventory(inv2);
      const PerturbativeSectorSpec got2 = sectorSpecFromInventory(inv2, base);
      CHECK(got2.tables != nullptr && got2.w1.size() == 1 &&
            got2.w1[0].name == "c2s" && got2.w1[0].pairTerms.size() == 1);
      const PerturbativeLevel lv2 = perturbSector(got2);
      bool sawC2s = false, sawTable = false;
      for (const std::string &n : lv2.sourceNames) {
        if (n == "c2s")
          sawC2s = true;
        if (n == "nn-w1:1S0")
          sawTable = true;
      }
      CHECK(sawC2s && sawTable);
      // Scalar3NF is accepted by validation in table-driven inventories.
      OperatorInventory inv3 = inv;
      InventoryTerm t3;
      t3.label = "3nf";
      t3.kind = InventoryKind::Scalar3NF;
      t3.strength = -4.0;
      t3.kappaFm2 = 2.0;
      t3.regulator = "none";
      t3.source = "model";
      inv3.terms.push_back(t3);
      applyOrdering(inv3);
      validateInventory(inv3);
      auto expectThrow = [&](const std::function<void()> &fn,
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
      PerturbativeSectorSpec bad = base;
      bad.separableH0 = SeparablePairForce{-10.0, 1.5, 0.0, 0.0};
      expectThrow([&] { (void)sectorSpecFromInventory(inv, bad); },
                  "separableH0");
      bad = base;
      Interaction nonzero = f0;
      nonzero.strengthMev = -1.0;
      bad.force = nonzero;
      expectThrow([&] { (void)sectorSpecFromInventory(inv, bad); },
                  "zero-strength");
      // Driver constants check: a single-table set with a different hbarC.
      NNTable badLo = h0T;
      badLo.hbarC += 1.0;
      const TablePotentialSet badSet = makeTablePotentialSet(
          TablePieces::Incremental, std::make_shared<NNTable>(badLo), nullptr,
          nullptr);
      PerturbativeSectorSpec badSpec = tspec;
      badSpec.tables = std::make_shared<TablePotentialSet>(badSet);
      expectThrow([&] { (void)buildPerturbativeSystem(badSpec); }, "physconst");
      badSpec = tspec;
      badSpec.force = nonzero;
      expectThrow([&] { (void)buildPerturbativeSystem(badSpec); },
                  "zero-strength");
      badSpec = tspec;
      badSpec.separableH0 = SeparablePairForce{-10.0, 1.5, 0.0, 0.0};
      expectThrow([&] { (void)buildPerturbativeSystem(badSpec); },
                  "separableH0");
      // Directly constructed TablePotentialSet is validated by the driver.
      TablePotentialSet directBad = *tspec.tables;
      NNTable badH0Grid = h0T;
      badH0Grid.p[0] *= 0.99;
      directBad.table[0] = std::make_shared<NNTable>(badH0Grid);
      directBad.w1 = directBad.table[1];
      directBad.w2 = directBad.table[2];
      badSpec = tspec;
      badSpec.tables = std::make_shared<TablePotentialSet>(directBad);
      expectThrow([&] { (void)buildPerturbativeSystem(badSpec); }, "grid");
    }

    // T4: fdv2 H0 benchmark anchor (light gate): pionlessG_600 48-node H0
    // table on the 169-shape systematic spin-local basis; explicit table H0
    // equals the spin-local --nn-table path and lies within 0.1 MeV of
    // fdv2's bound3N value -28.585001 MeV.
    {
      const std::string nnDir =
          std::string(GAUSSCODE_SOURCE_DIR) + "/cpp/tests/fixtures/nn";
      const NNTable h0_48 = readNNTable(nnDir + "/pionlessG_600_h0_48.txt");
      const TablePotentialSet set48 = makeTablePotentialSet(
          TablePieces::Incremental, std::make_shared<NNTable>(h0_48), nullptr,
          nullptr);
      Basis b169;
      b169.particles = 3;
      b169.dim = 2;
      auto addShape = [&](double a, double c, double d) {
        if (!(a > 0.0 && a * d - c * c > 1e-12))
          return;
        b169.widths.push_back(a);
        b169.widths.push_back(c);
        b169.widths.push_back(c);
        b169.widths.push_back(d);
        b169.shapes++;
      };
      const double iso[] = {0.01, 0.02, 0.04, 0.07, 0.12, 0.2, 0.35,
                            0.6,  1.0,  1.7,  2.8,  4.5,  7.5, 12.0,
                            20.0, 32.0, 50.0, 80.0, 128.0};
      for (double x : iso)
        addShape(x, 0.0, x);
      for (int ang : {0, 60, 120}) {
        const double th = ang * 3.14159265358979323846 / 180.0;
        const double co = std::cos(th), si = std::sin(th);
        for (double b0 : {0.05, 0.2, 0.8, 3.5, 15.0, 60.0})
          for (double c : {-0.5, -0.25, 0.5, 1.0, 2.0}) {
            const double s = b0 * (1.0 + c);
            addShape(s * co * co + b0 * si * si, (s - b0) * co * si,
                     s * si * si + b0 * co * co);
          }
      }
      for (int ang : {30, 90, 150}) {
        const double th = ang * 3.14159265358979323846 / 180.0;
        const double co = std::cos(th), si = std::sin(th);
        for (double b0 : {0.1, 0.5, 2.5, 12.0, 50.0})
          for (double ratio : {0.2, 0.5, 2.0, 5.0}) {
            const double w11 = b0 * ratio * co * co + b0 * si * si;
            const double w22 = b0 * ratio * si * si + b0 * co * co;
            const double w12 = (b0 * ratio - b0) * co * si;
            addShape(w11, w12, w22);
          }
      }
      CHECK(b169.shapes == 169);
      const Interaction f1 =
          makeInteraction("spin-local", 1.0, 0.0, 0.0, true, true, true);
      const double tolB = 1e-8;
      const ExplicitSectorStates e169 =
          explicitSectorStates(3, b169, f1, set48, 1, 1, 0.0, tolB, pc, 0);
      const Interaction fs = f1;
      const std::vector<double> fs169Extra =
          spinLocalTablePotential(3, b169, *set48.table[0], 1.0);
      SolveExtras fs169x;
      fs169x.extraPotentials[0] = &fs169Extra;
      const SolveResult s169 =
          solveNucleus(3, {0.0}, fs, b169, 1, tolB, "0", 0.0, nullptr, nullptr,
                       nullptr, EigenOptions{}, nullptr, pc, fs169x);
      const double eFdv2 = -28.585001;
      const double eSpin = s169.levels[0].energyMev;
      CHECK_CLOSE(e169.values[0], eSpin,
                  1e-6 * std::max(1.0, std::fabs(eSpin)));
      CHECK(std::fabs(e169.values[0] - eFdv2) < 0.1);
      std::printf("  table H0 benchmark (pionlessG_600 H0, 169 shapes, "
                  "48-node): explicit %.6f vs spin-local %.6f vs fdv2 "
                  "%.6f MeV (diff %.1f keV)\n",
                  e169.values[0], eSpin, eFdv2, 1e3 * (e169.values[0] - eFdv2));
    }
  }

  // T5: P6d-3 (R61b): Stage B iterated-tensor coupled reference driver.
  {
    const RadialGrid tgrid = glTailGrid(6, 2, 6.0);
    const EftRegulator treg{600.0, 2, pc.hbarC};
    auto withProvenance = [&](NNTable t) {
      t.preset = "manuf_table";
      t.regulator = "gaussian";
      t.gaussianPower = 2;
      t.nz = 16;
      t.lambdaRegMev = 600.0;
      t.channels = "";
      t.hbarC = pc.hbarC;
      t.massN = pc.massN;
      return t;
    };
    NNTable h0Zero = separableTable(tgrid, -8.0, 1.5);
    h0Zero.scalar.clear();
    for (double &v : h0Zero.s3s1)
      v *= 0.8;
    {
      const size_t tnp = tgrid.p.size();
      const size_t nn = tnp * tnp;
      h0Zero.p30.assign(nn, 0.0);
      h0Zero.sd.assign(nn, 0.0);
      h0Zero.ds.assign(nn, 0.0);
      h0Zero.d3d1.assign(nn, 0.0);
    }
    h0Zero = withProvenance(h0Zero);
    const NNTable w1Base = withProvenance(eftContactTable(
        tgrid, EftContactCoefficients{-0.5, -0.4, 0.0, 0.3}, treg));
    const NNTable w2Base = withProvenance(eftContactTable(
        tgrid, EftContactCoefficients{-0.2, -0.1, 0.0, 0.15}, treg));
    const NNTable local = localGaussianTable(tgrid, -1.0, 1.5, 2);
    auto makeSet = [&](const NNTable &h0, const NNTable &w1,
                       const NNTable &w2) {
      return makeTablePotentialSet(
          TablePieces::Incremental, std::make_shared<NNTable>(h0),
          std::make_shared<NNTable>(w1), std::make_shared<NNTable>(w2));
    };
    const TablePotentialSet zeroSet = makeSet(h0Zero, w1Base, w2Base);
    const double R = 2.06472;
    const Interaction f0 =
        makeInteraction("spin-local", R, 0.0, 0.0, true, true, true);
    CHECK(estimatePerturbativeMemory(3, tri0, tri2, f0, 1, 1, true).total() >
          estimatePerturbativeMemory(3, tri0, tri2, f0, 1, 1, false).total());
    auto makeSpec = [&](int A, const Basis &b0, const Basis &b2, int twoS,
                        int twoT, const TablePotentialSet &set) {
      PerturbativeSectorSpec sp;
      sp.particles = A;
      sp.basis0 = b0;
      sp.basis2 = b2;
      sp.force = f0;
      sp.tables = std::make_shared<TablePotentialSet>(set);
      sp.twoS = twoS;
      sp.twoT = twoT;
      sp.overlapTolerance = tol;
      sp.physConst = pc;
      sp.ptOptions.overlapTolerance = tol;
      return sp;
    };

    // T5a: zero-tensor reduction of Stage B to Stage A (E0/E1/E2, radii,
    // d-wave weight 0, referenceBlocks = 1 + number of J' L=2 sectors).
    {
      for (int row = 0; row < 2; ++row) {
        const int A = row == 0 ? 3 : 4;
        const Basis &b0 = row == 0 ? tri0 : alp0;
        const Basis &b2 = row == 0 ? tri2 : alp2;
        const int twoS = row == 0 ? 1 : 0;
        const int twoT = row == 0 ? 1 : 0;
        PerturbativeSectorSpec sa = makeSpec(A, b0, b2, twoS, twoT, zeroSet);
        PerturbativeSystem sysA = buildPerturbativeSystem(sa);
        PerturbativeLevel lvA = solvePerturbativeSystem(sysA);
        PerturbativeSectorSpec sb = sa;
        sb.iterateTensor = true;
        PerturbativeSystem sysB = buildPerturbativeSystem(sb);
        PerturbativeLevel lvB = solvePerturbativeSystem(sysB);
        const int wantBlocks = A == 3 ? 5 : 6;
        CHECK(sysA.referenceBlock == 0 && sysB.referenceBlock == -1);
        CHECK(sysB.tensorMode == "iterated");
        CHECK(sysB.referenceBlocks == wantBlocks &&
              lvB.referenceBlocks == wantBlocks);
        CHECK(sysB.w2DeferredTerms == 0 && lvB.w2DeferredTerms == 0);
        CHECK(sysB.dWaveProbability == 0.0 && lvB.dWaveProbability == 0.0);
        CHECK_CLOSE(lvB.e0, lvA.e0, 1e-9 * std::max(1.0, std::fabs(lvA.e0)));
        CHECK_CLOSE(lvB.e1, lvA.e1, 1e-9 * std::max(1.0, std::fabs(lvA.e1)));
        CHECK_CLOSE(lvB.e2, lvA.e2, 1e-9 * std::max(1.0, std::fabs(lvA.e2)));
        CHECK_CLOSE(lvB.matterRadius.r, lvA.matterRadius.r,
                    1e-9 * std::max(1.0, lvA.matterRadius.r));
        CHECK_CLOSE(lvB.matterRadius.delta, lvA.matterRadius.delta,
                    1e-8 * std::max(1.0, std::fabs(lvA.matterRadius.delta)));
        if (A == 3) {
          CHECK(lvB.pointProtonRadius && lvA.pointProtonRadius);
          CHECK_CLOSE(lvB.pointProtonRadius->r, lvA.pointProtonRadius->r,
                      1e-9 * lvA.pointProtonRadius->r);
          CHECK_CLOSE(
              lvB.pointProtonRadius->delta, lvA.pointProtonRadius->delta,
              1e-8 * std::max(1.0, std::fabs(lvA.pointProtonRadius->delta)));
        }
        std::printf("  Stage B zero-tensor A=%d: E0 %.9f E1 %.9f E2 %.9f "
                    "(A diff %.2e/%.2e/%.2e), blocks %d\n",
                    A, lvB.e0, lvB.e1, lvB.e2, std::fabs(lvB.e0 - lvA.e0),
                    std::fabs(lvB.e1 - lvA.e1), std::fabs(lvB.e2 - lvA.e2),
                    sysB.referenceBlocks);
      }
      // Stage B requires tables (non-table-driven rejected).
      PerturbativeSectorSpec bad = makeSpec(3, tri0, tri2, 1, 1, zeroSet);
      bad.iterateTensor = true;
      bad.tables = nullptr;
      bad.separableH0 = SeparablePairForce{-10.0, 1.5, 0.0, 0.0};
      bool threw = false;
      try {
        (void)buildPerturbativeSystem(bad);
      } catch (const std::invalid_argument &) {
        threw = true;
      }
      CHECK(threw);

      // O33 Stage B scalar many-body W1/W2: with zero H0 tensor the Stage A
      // and Stage B levels agree (scalar operators preserve L and spin).
      {
        PerturbativeSectorSpec sa = makeSpec(4, alp0, alp2, 0, 0, zeroSet);
        SectorOperatorGroup g3;
        g3.name = "3nf-shift";
        g3.operatorId = "test|3nf-shift";
        g3.manyBodyTerms = {{3, 2.0, -0.5}};
        SectorOperatorGroup g4;
        g4.name = "4nf-w2";
        g4.operatorId = "test|4nf-w2";
        g4.manyBodyTerms = {{4, 1.2, 2.0}};
        sa.w1.push_back(g3);
        sa.w2.push_back(g4);
        PerturbativeSectorSpec sb = sa;
        sb.iterateTensor = true;
        const PerturbativeLevel lvA =
            solvePerturbativeSystem(buildPerturbativeSystem(sa));
        const PerturbativeSystem sysB = buildPerturbativeSystem(sb);
        const PerturbativeLevel lvB = solvePerturbativeSystem(sysB);
        CHECK(sysB.w2Direct.has_value() && std::fabs(*sysB.w2Direct) > 1e-6);
        CHECK_CLOSE(lvB.e0, lvA.e0, 1e-9 * std::max(1.0, std::fabs(lvA.e0)));
        CHECK_CLOSE(lvB.e1, lvA.e1, 1e-9 * std::max(1.0, std::fabs(lvA.e1)));
        CHECK_CLOSE(lvB.e2, lvA.e2, 1e-8 * std::max(1.0, std::fabs(lvA.e2)));
        bool foundW1 = false, foundW2 = false;
        for (const std::string &n : lvB.sourceNames)
          if (n == "3nf-shift")
            foundW1 = true;
        for (const std::string &n : lvB.w2SourceNames)
          if (n == "4nf-w2")
            foundW2 = true;
        CHECK(foundW1 && foundW2);
        std::printf("  Stage B many-body A=4: E2 %.9f (Stage A %.9f), W2 "
                    "direct %.9f\n",
                    lvB.e2, lvA.e2, *sysB.w2Direct);
      }
    }

    // T5b: triton coupled reference ground state with nonzero H0 tensor
    // (SD/DS/D3D1), W1/W2 on all reference-block pairs (including D3D1),
    // dense certificate, radii, source reciprocity, lambda scan and
    // response-SVM convergence.
    NNTable h0Tensor = h0Zero;
    h0Tensor.sd = w1Base.sd;
    h0Tensor.ds = w1Base.ds;
    h0Tensor.d3d1 = local.scalar[2];
    for (double &v : h0Tensor.sd)
      v *= 5.0;
    for (double &v : h0Tensor.ds)
      v *= 5.0;
    for (double &v : h0Tensor.d3d1)
      v *= 2.0;
    NNTable w1D3 = w1Base;
    w1D3.d3d1 = local.scalar[2];
    NNTable w2D3 = w2Base;
    w2D3.d3d1 = local.scalar[2];
    for (double &v : w2D3.d3d1)
      v *= -0.5;
    const TablePotentialSet tensorSetFull = makeSet(h0Tensor, w1D3, w2D3);
    const TablePotentialSet tensorSetLite = makeSet(h0Tensor, w1Base, w2Base);
    const PerturbativeSectorSpec specT =
        makeSpec(3, tri0, tri2, 1, 1, tensorSetFull);
    {
      PerturbativeSectorSpec sb = specT;
      sb.iterateTensor = true;
      PerturbativeSystem sysT = buildPerturbativeSystem(sb);
      CHECK(sysT.tensorMode == "iterated");
      CHECK(sysT.referenceBlocks == 5 && sysT.dWaveProbability > 1e-6);
      CHECK(sysT.space.blockCount == 5 && sysT.w2DeferredTerms == 0);
      PerturbativeSectorSpec sbH0 = sb;
      sbH0.stop = PerturbationStop::H0;
      const PerturbativeSystem sysTH = buildPerturbativeSystem(sbH0);
      CHECK(sysTH.w1.sources.empty());
      CHECK(sysTH.w2SourceNames.empty() && sysTH.w2DirectSplit.empty());
      CHECK(sysTH.space.blockCount == 5 && sysTH.referenceBlocks == 5);
      const PerturbativeLevel lvTH = solvePerturbativeSystem(sysTH);
      CHECK(lvTH.e1 == 0.0 && lvTH.e2 == 0.0 && lvTH.responseDimension == 0);
      const double e0T = quadFormLocal(sysT.space.h0, sysT.space.dim,
                                       sysT.reference, sysT.reference);
      CHECK_CLOSE(lvTH.e0, e0T, 1e-10 * std::max(1.0, std::fabs(e0T)));
      CHECK(lvTH.matterRadius.r > 0.0 && std::isfinite(lvTH.matterRadius.r));
      const ReferenceGroup rg = buildReferenceGroup(sb);
      CHECK(rg.particles == 3 && rg.referenceBlocks == 5);
      CHECK(rg.space.dim == sysT.space.dim);
      CHECK_CLOSE(rg.dWaveProbability, sysT.dWaveProbability, 1e-12);
      CHECK_CLOSE(rg.groundEnergy,
                  quadFormLocal(sysT.space.h0, sysT.space.dim, sysT.reference,
                                sysT.reference),
                  1e-12 * std::max(1.0, std::fabs(rg.groundEnergy)));
      const RetainedEigenSystem eigT =
          retainedEigenSystem(sysT.space.h0, sysT.space.dim);
      const double gapT = eigT.values[1] - eigT.values[0];
      CHECK(rg.gap > 0.0);
      CHECK_CLOSE(rg.gap, gapT, 1e-9 * std::max(1.0, gapT));
      const PerturbativeLevel lvT = solvePerturbativeSystem(sysT);
      CHECK(lvT.hasW2 && lvT.w2DeferredTerms == 0);
      CHECK(lvT.referenceResidual < 1e-8);
      CHECK(lvT.certifiedGap > 0.0);
      CHECK_CLOSE(lvT.certifiedGap, gapT, 1e-9 * std::max(1.0, gapT));
      CHECK(lvT.dWaveProbability > 1e-6 && lvT.referenceBlocks == 5);
      const std::vector<std::string> wantNames = {
          "nn-w1:1S0", "nn-w1:3S1", "nn-w1:SD", "nn-w1:DS", "nn-w1:D3D1"};
      CHECK(lvT.sourceNames == wantNames);
      const std::vector<std::string> wantW2 = {
          "nn-w2:1S0", "nn-w2:3S1", "nn-w2:SD", "nn-w2:DS", "nn-w2:D3D1"};
      CHECK(lvT.w2SourceNames == wantW2);
      double e1Sum = 0.0, splitSum = 0.0;
      for (double v : lvT.pt.e1Split)
        e1Sum += v;
      for (double v : lvT.sourceSplit)
        splitSum += v;
      CHECK_CLOSE(e1Sum, lvT.e1, 1e-9 * std::max(1.0, std::fabs(lvT.e1)));
      CHECK_CLOSE(splitSum, lvT.e2Iter,
                  1e-8 * std::max(1.0, std::fabs(lvT.e2Iter)));
      double w2Sum = 0.0, w2Max = 0.0;
      for (double v : lvT.w2DirectSplit) {
        w2Sum += v;
        w2Max = std::max(w2Max, std::fabs(v));
      }
      CHECK(w2Max > 1e-8);
      CHECK_CLOSE(w2Sum, lvT.e2Direct,
                  1e-9 * std::max(1.0, std::fabs(lvT.e2Direct)));
      const int ns = (int)lvT.sourceNames.size();
      double splitAsym = 0.0, splitScale = 0.0;
      for (int a = 0; a < ns; ++a)
        for (int b = 0; b < ns; ++b) {
          splitAsym = std::max(splitAsym,
                               std::fabs(lvT.sourceSplit[(size_t)a * ns + b] -
                                         lvT.sourceSplit[(size_t)b * ns + a]));
          splitScale = std::max(splitScale,
                                std::fabs(lvT.sourceSplit[(size_t)a * ns + b]));
        }
      CHECK(splitAsym < 1e-8 * std::max(1.0, splitScale));
      // Stage B radii from all reference-block insertions.
      double rho0 = 0.0;
      for (int b = 0; b < sysT.space.blockCount; ++b) {
        const int begin = sysT.space.offsets[(size_t)b];
        const int rank = sysT.space.offsets[(size_t)b + 1] - begin;
        std::vector<double> z((size_t)rank);
        for (int i = 0; i < rank; ++i)
          z[(size_t)i] = sysT.reference[(size_t)(begin + i)];
        rho0 += quadFormLocal(sysT.rhoBlocks[(size_t)b], rank, z, z);
      }
      const double rMFromRho =
          std::sqrt((R * R) * rho0 / (double)sysT.particles);
      CHECK_CLOSE(lvT.matterRadius.r, rMFromRho, 1e-10 * rMFromRho);
      CHECK(lvT.matterRadius.r > 0.0 && std::isfinite(lvT.matterRadius.delta));
      CHECK(lvT.pointProtonRadius && lvT.chargeRadius);
      // Model lambda finite differences and Taylor scan.
      const double h = 0.01;
      auto energyModel = [&](double lam) {
        return lowestPerturbedEnergy(sysT.space.h0, sysT.space.dim,
                                     sysT.reference, sysT.w1.sources,
                                     sysT.w2Direct, lam);
      };
      const double e0m = energyModel(0.0);
      const double ep = energyModel(h), em = energyModel(-h);
      const double e1fd = (ep - em) / (2.0 * h);
      const double e2fd = (ep + em - 2.0 * e0m) / (2.0 * h * h);
      CHECK_CLOSE(e0m, lvT.e0, 1e-9 * std::max(1.0, std::fabs(lvT.e0)));
      CHECK_CLOSE(e1fd, lvT.e1, 1e-4 * std::max(1.0, std::fabs(lvT.e1)));
      CHECK_CLOSE(e2fd, lvT.e2, 1e-2 * std::max(1.0, std::fabs(lvT.e2)));
      auto sampler = [&](Complex x) {
        const RetainedSample rs =
            retainedModelSample(sysT.space.h0, sysT.space.dim, sysT.reference,
                                sysT.w1.sources, sysT.w2Direct, x);
        return std::vector<Complex>{rs.energy};
      };
      TaylorScanOptions scan;
      scan.order = 2;
      scan.radii = {0.125, 0.0625};
      const TaylorProjection tp = taylorScan(sampler, scan);
      CHECK(tp.settled);
      CHECK_CLOSE(tp.coefficients[0][0].real(), lvT.e0,
                  1e-6 * std::max(1.0, std::fabs(lvT.e0)));
      CHECK_CLOSE(tp.coefficients[1][0].real(), lvT.e1,
                  1e-5 * std::max(1.0, std::fabs(lvT.e1)));
      CHECK_CLOSE(tp.coefficients[2][0].real(), lvT.e2,
                  1e-4 * std::max(1.0, std::fabs(lvT.e2)));
      // Response SVM converges to the full driver E2Iter.
      const std::vector<std::vector<double>> cands =
          responseCandidatesFromBlocks(sysT, true);
      CHECK(!cands.empty());
      for (const auto &c : cands)
        CHECK(std::fabs(dotv(c, sysT.reference)) < 1e-10);
      ResponseSvmOptions ropt;
      ropt.compareWithFull = true;
      const ResponseSvmResult rsel = selectResponseSvm(sysT, ropt, &cands);
      CHECK(rsel.status == SvmStatus::Converged && rsel.accepted > 0);
      CHECK_CLOSE(rsel.finalE2Iter, lvT.e2Iter,
                  1e-9 * std::max(1.0, std::fabs(lvT.e2Iter)));
      CHECK_CLOSE(rsel.fullE2Iter, lvT.e2Iter,
                  1e-10 * std::max(1.0, std::fabs(lvT.e2Iter)));
      const PerturbativeLevel selLv = solvePerturbativeSystemWithResponse(
          sysT, rsel.response, rsel.responseKets);
      CHECK_CLOSE(selLv.e2Iter, lvT.e2Iter,
                  1e-9 * std::max(1.0, std::fabs(lvT.e2Iter)));
      CHECK_CLOSE(selLv.matterRadius.r, lvT.matterRadius.r, 1e-9);
      CHECK_CLOSE(selLv.matterRadius.delta, lvT.matterRadius.delta, 1e-9);
      // Response-shape SVM rebuilds through the Stage B driver.
      {
        Basis cand;
        cand.particles = 3;
        cand.dim = 2;
        cand.shapes = 1;
        cand.widths = {0.8, -0.28, -0.28, 1.45};
        cand.directions = {0.6, 0.8};
        ResponseShapeSvmOptions shapeOpt;
        shapeOpt.maxShapes = 1;
        const ResponseShapeSvmResult sres =
            selectResponseShapes(sb, cand, shapeOpt);
        CHECK(sres.system.tensorMode == "iterated");
        CHECK(sres.system.referenceBlocks == 5);
        CHECK(sres.basis2.shapes ==
              sb.basis2.shapes + (int)sres.selected.size());
        CHECK_CLOSE(sres.finalE2Iter,
                    solvePerturbativeSystem(sres.system).e2Iter,
                    1e-8 * std::max(1.0, std::fabs(sres.finalE2Iter)));
        CHECK_CLOSE(sres.level.e2Iter, sres.ketSelection.finalE2Iter, 1e-10);
        CHECK(sres.finalE2Iter <= sres.initialE2Iter + 1e-9);
        std::printf("  Stage B response shapes: base %.9f -> %.9f (%zu "
                    "selected)\n",
                    sres.initialE2Iter, sres.finalE2Iter, sres.selected.size());
      }
      std::printf("  Stage B triton tensor: E0 %.9f E1 %.9f E2 %.9f "
                  "(direct %.9f iter %.9f) dw %.3e gap %.6f | FD %.3e/%.3e "
                  "| SVM %d/%zu E2 %.9f dr_m %+.6f\n",
                  lvT.e0, lvT.e1, lvT.e2, lvT.e2Direct, lvT.e2Iter,
                  lvT.dWaveProbability, lvT.certifiedGap, e1fd - lvT.e1,
                  e2fd - lvT.e2, rsel.accepted, cands.size(), rsel.finalE2Iter,
                  lvT.matterRadius.delta);
    }

    // T5c: alpha coupled reference ground state (J' = 0,1,2,3,4, T=0
    // point-proton radius equals matter radius).
    {
      PerturbativeSectorSpec sb = makeSpec(4, alp0, alp2, 0, 0, tensorSetLite);
      sb.iterateTensor = true;
      const ReferenceGroup rg = buildReferenceGroup(sb);
      const PerturbativeSystem sysA = buildPerturbativeSystem(sb);
      const PerturbativeLevel lvA = solvePerturbativeSystem(sysA);
      CHECK(sysA.tensorMode == "iterated" && sysA.referenceBlocks == 6);
      CHECK(sysA.referenceBlock == -1);
      CHECK(sysA.dWaveProbability > 1e-8);
      CHECK(rg.referenceBlocks == 6 && rg.gap > 0.0);
      const RetainedEigenSystem eigA =
          retainedEigenSystem(sysA.space.h0, sysA.space.dim);
      CHECK_CLOSE(rg.gap, eigA.values[1] - eigA.values[0],
                  1e-9 * std::max(1.0, eigA.values[1] - eigA.values[0]));
      CHECK_CLOSE(lvA.certifiedGap, rg.gap, 1e-9 * std::max(1.0, rg.gap));
      CHECK(lvA.pointProtonRadius && lvA.chargeRadius);
      CHECK_CLOSE(lvA.pointProtonRadius->r, lvA.matterRadius.r, 1e-12);
      CHECK_CLOSE(lvA.pointProtonRadius->delta, lvA.matterRadius.delta, 1e-12);
      CHECK(lvA.w2DeferredTerms == 0 && lvA.hasW2);
      const int ns = (int)lvA.sourceNames.size();
      double splitSum = 0.0;
      for (double v : lvA.sourceSplit)
        splitSum += v;
      CHECK_CLOSE(splitSum, lvA.e2Iter,
                  1e-8 * std::max(1.0, std::fabs(lvA.e2Iter)));
      double w2Sum = 0.0;
      for (double v : lvA.w2DirectSplit)
        w2Sum += v;
      CHECK_CLOSE(w2Sum, lvA.e2Direct,
                  1e-9 * std::max(1.0, std::fabs(lvA.e2Direct)));
      CHECK(ns > 0);
      std::printf("  Stage B alpha tensor: E0 %.9f E1 %.9f E2 %.9f dw %.3e "
                  "gap %.6f r_m %.5f dr_m %+.6f\n",
                  lvA.e0, lvA.e1, lvA.e2, lvA.dWaveProbability,
                  lvA.certifiedGap, lvA.matterRadius.r, lvA.matterRadius.delta);
    }

    // T6: Stage A Stage C D-wave diagonal pw block (3D2, l=lp=2, s=1,
    // j=2, t=0). The block is present at H0 (zero) and nonzero at W1; it
    // must be consumed and produce a nonzero W1 response source.
    {
      const int np = (int)tgrid.p.size();
      std::vector<double> zeroVals((size_t)np * np, 0.0);
      std::vector<double> vals((size_t)np * np, 0.0);
      for (int a = 0; a < np; ++a)
        for (int b = 0; b < np; ++b) {
          const double pp = tgrid.p[a], p = tgrid.p[b];
          vals[(size_t)a * np + b] =
              -0.8 * std::exp(-0.25 * (pp * pp + p * p)) * (1.0 + 0.1 * pp * p);
        }
      NNTable h0DW = h0Zero;
      NNTable w1DW = w1Base;
      h0DW.pw.push_back(PWBlock{2, 2, 1, 2, 0, zeroVals});
      w1DW.pw.push_back(PWBlock{2, 2, 1, 2, 0, vals});
      const TablePotentialSet dwSet = makeSet(h0DW, w1DW, w2Base);
      const TableCoverage cov = tableCoverage(*dwSet.w1);
      bool consumed = false;
      for (const TableBlockInfo &b : cov.blocks)
        if (b.name == "pw:2,2,1,2,0")
          consumed = b.consumed;
      CHECK(consumed);
      const PerturbativeSectorSpec specBase =
          makeSpec(3, tri0, tri2, 1, 1, zeroSet);
      const PerturbativeSectorSpec specDW =
          makeSpec(3, tri0, tri2, 1, 1, dwSet);
      const PerturbativeSystem sysBase = buildPerturbativeSystem(specBase);
      const PerturbativeSystem sysDW = buildPerturbativeSystem(specDW);
      const PerturbativeLevel lvBase = solvePerturbativeSystem(sysBase);
      const PerturbativeLevel lvDW = solvePerturbativeSystem(sysDW);
      bool sawDW = false;
      for (const std::string &name : lvDW.sourceNames)
        if (name == "nn-w1:pw:2,2,1,2,0")
          sawDW = true;
      CHECK(sawDW);
      CHECK(std::fabs(lvDW.e2Iter - lvBase.e2Iter) > 1e-8);
      CHECK(std::isfinite(lvDW.e2Iter) && std::isfinite(lvDW.e2));
      std::printf("  Stage C D-wave 3D2: E2Iter base %.9f -> %.9f MeV\n",
                  lvBase.e2Iter, lvDW.e2Iter);
    }

    // T6b: Stage C P/F/G named/generic and scalar:<l> blocks are consumed
    // and produce W1 response sources.
    {
      const int np = (int)tgrid.p.size();
      const size_t nn = (size_t)np * np;
      std::vector<double> zeroVals(nn, 0.0), p30Vals(nn, 0.0), p11Vals(nn, 0.0),
          f2Vals(nn, 0.0), s0Vals(nn, 0.0);
      for (int a = 0; a < np; ++a)
        for (int b = 0; b < np; ++b) {
          const double pp = tgrid.p[a], p = tgrid.p[b];
          const double env =
              std::exp(-0.25 * (pp * pp + p * p)) * (1.0 + 0.1 * pp * p);
          p30Vals[(size_t)a * np + b] = -0.35 * env;
          p11Vals[(size_t)a * np + b] = -0.25 * env;
          f2Vals[(size_t)a * np + b] = -0.20 * env;
          s0Vals[(size_t)a * np + b] = -0.15 * env;
        }
      NNTable h0Extra = h0Zero;
      NNTable w1Extra = w1Base;
      h0Extra.p30 = zeroVals;
      w1Extra.p30 = p30Vals;
      h0Extra.pw.push_back(PWBlock{1, 1, 0, 1, 0, zeroVals});
      w1Extra.pw.push_back(PWBlock{1, 1, 0, 1, 0, p11Vals});
      h0Extra.pw.push_back(PWBlock{2, 4, 1, 3, 0, zeroVals});
      w1Extra.pw.push_back(PWBlock{2, 4, 1, 3, 0, f2Vals});
      h0Extra.scalar.assign(1, zeroVals);
      w1Extra.scalar.assign(1, s0Vals);
      const TablePotentialSet extraSet = makeSet(h0Extra, w1Extra, w2Base);
      const TableCoverage cov = tableCoverage(*extraSet.w1);
      for (const char *want :
           {"3P0", "pw:1,1,0,1,0", "pw:2,4,1,3,0", "scalar:0"}) {
        bool consumed = false;
        for (const TableBlockInfo &b : cov.blocks)
          if (b.name == want && b.consumed)
            consumed = true;
        CHECK(consumed);
      }
      const PerturbativeSectorSpec specBase =
          makeSpec(3, tri0, tri2, 1, 1, zeroSet);
      const PerturbativeSectorSpec specExtra =
          makeSpec(3, tri0, tri2, 1, 1, extraSet);
      const PerturbativeSystem sysBase = buildPerturbativeSystem(specBase);
      const PerturbativeSystem sysExtra = buildPerturbativeSystem(specExtra);
      const PerturbativeLevel lvBase = solvePerturbativeSystem(sysBase);
      const PerturbativeLevel lvExtra = solvePerturbativeSystem(sysExtra);
      for (const char *want : {"nn-w1:3P0", "nn-w1:pw:1,1,0,1,0",
                               "nn-w1:pw:2,4,1,3,0", "nn-w1:scalar:0"}) {
        bool saw = false;
        for (const std::string &name : lvExtra.sourceNames)
          if (name == want)
            saw = true;
        CHECK(saw);
      }
      CHECK(std::fabs(lvExtra.e2Iter - lvBase.e2Iter) > 1e-8);
      CHECK(std::isfinite(lvExtra.e2Iter) && std::isfinite(lvExtra.e2));
      std::printf("  Stage C P/F/scalar sources: E2Iter base %.9f -> %.9f "
                  "MeV\n",
                  lvBase.e2Iter, lvExtra.e2Iter);

      // T6c: Stage B accepts the same pair-wave groups as dense W1/W2
      // cross sources instead of rejecting them.
      PerturbativeSectorSpec sbExtra = specExtra;
      sbExtra.iterateTensor = true;
      const PerturbativeSystem sysSB = buildPerturbativeSystem(sbExtra);
      CHECK(sysSB.tensorMode == "iterated" && sysSB.w2DeferredTerms == 0);
      CHECK(sysSB.referenceBlocks == 5);
      const PerturbativeLevel lvSB = solvePerturbativeSystem(sysSB);
      bool sawSB = false;
      for (const std::string &name : lvSB.sourceNames)
        if (name == "nn-w1:pw:2,4,1,3,0")
          sawSB = true;
      CHECK(sawSB);
      CHECK(std::isfinite(lvSB.e2Iter) && std::isfinite(lvSB.e2));
      // With zero H0 tensor the J-coupled Stage B transform must reproduce
      // the Stage A E1/E2 exactly (the pair-wave kernel is complete).
      CHECK_CLOSE(lvSB.e0, lvExtra.e0,
                  1e-9 * std::max(1.0, std::fabs(lvExtra.e0)));
      CHECK_CLOSE(lvSB.e1, lvExtra.e1,
                  1e-9 * std::max(1.0, std::fabs(lvExtra.e1)));
      CHECK_CLOSE(lvSB.e2Iter, lvExtra.e2Iter,
                  1e-9 * std::max(1.0, std::fabs(lvExtra.e2Iter)));
      CHECK_CLOSE(lvSB.e2, lvExtra.e2,
                  1e-9 * std::max(1.0, std::fabs(lvExtra.e2)));
      std::printf("  Stage C Stage B pair-wave sources: E2Iter %.9f MeV (A "
                  "diff %.2e)\n",
                  lvSB.e2Iter, std::fabs(lvSB.e2Iter - lvExtra.e2Iter));
    }

    // T6d: nonzero H0 generic Stage C blocks are consumed as W1 sources in
    // both Stage A and Stage B (coverage/consumption truthfulness, R66).
    {
      const int np = (int)tgrid.p.size();
      const size_t nn = (size_t)np * np;
      std::vector<double> h0P30(nn, 0.0), h0P11(nn, 0.0), h0S0(nn, 0.0);
      for (int a = 0; a < np; ++a)
        for (int b = 0; b < np; ++b) {
          const double pp = tgrid.p[a], p = tgrid.p[b];
          const double env =
              std::exp(-0.25 * (pp * pp + p * p)) * (1.0 + 0.07 * pp * p);
          h0P30[(size_t)a * np + b] = -0.22 * env;
          h0P11[(size_t)a * np + b] = -0.18 * env;
          h0S0[(size_t)a * np + b] = -0.12 * env;
        }
      NNTable h0L = h0Zero;
      h0L.p30 = h0P30;
      h0L.pw.push_back(PWBlock{1, 1, 0, 1, 0, h0P11});
      h0L.scalar.assign(1, h0S0);
      const TablePotentialSet h0SetL = makeSet(h0L, w1Base, w2Base);
      const PerturbativeSectorSpec specL =
          makeSpec(3, tri0, tri2, 1, 1, h0SetL);
      const PerturbativeSectorSpec specB =
          makeSpec(3, tri0, tri2, 1, 1, zeroSet);
      const PerturbativeLevel lvL =
          solvePerturbativeSystem(buildPerturbativeSystem(specL));
      const PerturbativeLevel lvB =
          solvePerturbativeSystem(buildPerturbativeSystem(specB));
      for (const char *want :
           {"nn-h0:3P0", "nn-h0:pw:1,1,0,1,0", "nn-h0:scalar:0"}) {
        bool saw = false;
        for (const std::string &name : lvL.sourceNames)
          if (name == want)
            saw = true;
        CHECK(saw);
      }
      CHECK(std::fabs(lvL.e2Iter - lvB.e2Iter) > 1e-8);
      PerturbativeSectorSpec sbL = specL;
      sbL.iterateTensor = true;
      const PerturbativeSystem sysL = buildPerturbativeSystem(sbL);
      const PerturbativeLevel lvSBL = solvePerturbativeSystem(sysL);
      for (const char *want :
           {"nn-h0:3P0", "nn-h0:pw:1,1,0,1,0", "nn-h0:scalar:0"}) {
        bool saw = false;
        for (const std::string &name : lvSBL.sourceNames)
          if (name == want)
            saw = true;
        CHECK(saw);
      }
      CHECK(std::isfinite(lvSBL.e2Iter) && std::isfinite(lvSBL.e2));
      CHECK_CLOSE(lvSBL.e0, lvL.e0, 1e-9 * std::max(1.0, std::fabs(lvL.e0)));
      CHECK_CLOSE(lvSBL.e1, lvL.e1, 1e-9 * std::max(1.0, std::fabs(lvL.e1)));
      CHECK_CLOSE(lvSBL.e2Iter, lvL.e2Iter,
                  1e-9 * std::max(1.0, std::fabs(lvL.e2Iter)));
      CHECK_CLOSE(lvSBL.e2, lvL.e2, 1e-9 * std::max(1.0, std::fabs(lvL.e2)));
      std::printf("  Stage C H0 generic sources: StageA E2Iter %.9f -> "
                  "%.9f, StageB E2Iter %.9f MeV (diff %.2e)\n",
                  lvB.e2Iter, lvL.e2Iter, lvSBL.e2Iter,
                  std::fabs(lvSBL.e2Iter - lvL.e2Iter));
    }

    // T6e (O43): the quadratic-quadratic pair-wave kernel contributes to
    // the Stage B W2 diagonal on an L=2-admixed reference. scalar:0's
    // s=1,j=1,t=0 term has zero L0-L2 cross kernel but nonzero L2-L2.
    {
      const int np = (int)tgrid.p.size();
      const size_t nn = (size_t)np * np;
      std::vector<double> zeroVals(nn, 0.0), s0Vals(nn, 0.0);
      for (int a = 0; a < np; ++a)
        for (int b = 0; b < np; ++b) {
          const double pp = tgrid.p[a], p = tgrid.p[b];
          s0Vals[(size_t)a * np + b] = -0.17 *
                                       std::exp(-0.25 * (pp * pp + p * p)) *
                                       (1.0 + 0.06 * pp * p);
        }
      NNTable h0P = h0Tensor;
      NNTable w1P = w1Base;
      NNTable w2P = w2Base;
      h0P.scalar.assign(1, zeroVals);
      w1P.scalar.assign(1, zeroVals);
      w2P.scalar.assign(1, s0Vals);
      const TablePotentialSet pairSet = makeSet(h0P, w1P, w2P);
      PerturbativeSectorSpec specP = makeSpec(3, tri0, tri2, 1, 1, pairSet);
      specP.iterateTensor = true;
      const PerturbativeSystem sysP = buildPerturbativeSystem(specP);
      const PerturbativeLevel lvP = solvePerturbativeSystem(sysP);
      double scalarW2 = 0.0;
      bool sawScalar = false;
      for (size_t i = 0; i < lvP.w2SourceNames.size(); ++i)
        if (lvP.w2SourceNames[i] == "nn-w2:scalar:0") {
          scalarW2 = lvP.w2DirectSplit[i];
          sawScalar = true;
        }
      CHECK(sawScalar);
      CHECK(std::fabs(scalarW2) > 1e-10);
      // Pure L=0 reference: the diagonal L2-L2 term has no expectation.
      NNTable h0Z = h0Zero;
      h0Z.scalar.assign(1, zeroVals);
      NNTable w1Z = w1Base;
      w1Z.scalar.assign(1, zeroVals);
      const TablePotentialSet zeroPairSet = makeSet(h0Z, w1Z, w2P);
      PerturbativeSectorSpec specZ = makeSpec(3, tri0, tri2, 1, 1, zeroPairSet);
      specZ.iterateTensor = true;
      const PerturbativeLevel lvZ =
          solvePerturbativeSystem(buildPerturbativeSystem(specZ));
      double zeroW2 = 0.0;
      bool sawZero = false;
      for (size_t i = 0; i < lvZ.w2SourceNames.size(); ++i)
        if (lvZ.w2SourceNames[i] == "nn-w2:scalar:0") {
          zeroW2 = lvZ.w2DirectSplit[i];
          sawZero = true;
        }
      CHECK(sawZero);
      CHECK(std::fabs(zeroW2) < 1e-12 * std::max(1.0, std::fabs(scalarW2)));
      std::printf("  O43 Stage B W2 pair-wave diagonal: scalar split %.6e "
                  "(pure-L0 %.2e, dw %.3e)\n",
                  scalarW2, zeroW2, lvP.dWaveProbability);
    }
  }

  // 7. A=3/4 explicit L=1/2 references with central S-wave force-set W1
  // sources (separable spin-spin, 1S0/3S1 contacts, scalar many-body).
  {
    SeparablePairForce sepW1;
    sepW1.singletMev = -12.0;
    sepW1.tripletMev = -6.0;
    sepW1.singletRangeFm = 1.7;
    sepW1.tripletRangeFm = 1.7;
    auto makeLSpec = [&](int A, const Basis &basis, int L, int twoS, int twoT) {
      PerturbativeSectorSpec spec;
      spec.particles = A;
      spec.basis0 = basis;
      spec.basis2 = basis; // central L>0 path has no L=2 response block
      spec.orbitalL = L;
      spec.force =
          makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
      spec.force.terms.push_back({3, 2.0, -4.0});
      spec.separableH0 = sepW1;
      spec.twoS = twoS;
      spec.twoT = twoT;
      spec.h0Mev = 0.0;
      spec.overlapTolerance = tol;
      spec.physConst = pc;
      SectorOperatorGroup contacts;
      contacts.name = "contacts";
      contacts.operatorId = "contacts|l>0";
      contacts.pairTerms = {{&cent.s1s0, 0, 0, 1, 1.0, &cent},
                            {&cent.s3s1, 0, 1, 0, 1.0, &cent}};
      SectorOperatorGroup sepGroup;
      sepGroup.name = "pair-w1";
      sepGroup.operatorId = "pair-w1|l>0";
      sepGroup.separablePair = sepW1;
      SectorOperatorGroup many;
      many.name = "many-w1";
      many.operatorId = "many-w1|l>0";
      many.manyBodyTerms = {{3, 2.0, -4.0}};
      spec.w1 = {contacts, sepGroup, many};
      return spec;
    };
    struct LCase {
      int A;
      const Basis *basis;
      int L;
      int twoS;
      int twoT;
    };
    const std::vector<LCase> cases = {{3, &tri1, 1, 1, 1},
                                      {3, &tri2, 2, 1, 1},
                                      {4, &alp2, 1, 0, 0},
                                      {4, &alp2, 2, 0, 0}};
    for (const LCase &tc : cases) {
      PerturbativeSectorSpec spec =
          makeLSpec(tc.A, *tc.basis, tc.L, tc.twoS, tc.twoT);
      const PerturbativeSystem sys = buildPerturbativeSystem(spec);
      const PerturbativeLevel lv = solvePerturbativeSystem(sys);
      const ExplicitSectorStates ref = buildReferenceSpace(spec, tc.L);
      CHECK(sys.space.blockCount == 1);
      CHECK(sys.referenceStates.rank == ref.rank);
      CHECK(lv.responseDimension == ref.rank - 1);
      CHECK_CLOSE(lv.e0, ref.values[0],
                  1e-10 * std::max(1.0, std::fabs(ref.values[0])));
      CHECK_CLOSE(lv.dWaveProbability, tc.L == 2 ? 1.0 : 0.0, 1e-14);
      double e1sum = 0.0;
      for (const PerturbationSource &src : sys.w1.sources)
        e1sum += dotv(sys.reference, src.values);
      CHECK_CLOSE(lv.e1, e1sum, 1e-10 * std::max(1.0, std::fabs(lv.e1)));
      CHECK(std::fabs(lv.e1) > 1e-10);
      CHECK(std::isfinite(lv.e2));
      CHECK(!lv.sourceNames.empty());
      const double h = 1e-4;
      const double ep =
          lowestPerturbedEnergy(sys.space.h0, sys.space.dim, sys.reference,
                                sys.w1.sources, sys.w2Direct, h);
      const double em =
          lowestPerturbedEnergy(sys.space.h0, sys.space.dim, sys.reference,
                                sys.w1.sources, sys.w2Direct, -h);
      const double e1fd = (ep - em) / (2.0 * h);
      const double e2fd = (ep + em - 2.0 * lv.e0) / (2.0 * h * h);
      CHECK_CLOSE(e1fd, lv.e1, 1e-5 * std::max(1.0, std::fabs(lv.e1)));
      CHECK_CLOSE(e2fd, lv.e2, 1e-3 * std::max(1.0, std::fabs(lv.e2)));

      // The separable spin-spin W1 source equals its direct retained
      // matrix element in the L>0 reference.
      PerturbativeSectorSpec sepSpec = spec;
      sepSpec.w1.clear();
      sepSpec.w1.push_back({"pair-w1", "pair-w1|l>0", {}, {}, {}, {}, sepW1});
      const PerturbativeSystem sepSys = buildPerturbativeSystem(sepSpec);
      const PerturbativeLevel sepLv = solvePerturbativeSystem(sepSys);
      const std::vector<double> Msep = explicitSeparablePairPotential(
          tc.A, sepSpec.basis0, sepSpec.force.rangeFm, tc.twoS, tc.twoT, tc.L,
          sepW1);
      const int rank = sepSys.referenceStates.rank;
      const int nprim = sepSys.referenceStates.map.inputShapes;
      const std::vector<double> &z = sepSys.referenceStates.vectors[0];
      std::vector<double> c((size_t)nprim, 0.0);
      for (int a = 0; a < nprim; ++a)
        for (int r = 0; r < rank; ++r)
          c[(size_t)a] +=
              sepSys.referenceStates.map.C[(size_t)a * rank + r] * z[(size_t)r];
      double direct = 0.0;
      for (int a = 0; a < nprim; ++a)
        for (int b = 0; b < nprim; ++b)
          direct += c[(size_t)a] * Msep[(size_t)a * nprim + b] * c[(size_t)b];
      CHECK_CLOSE(sepLv.e1, direct, 1e-9 * std::max(1.0, std::fabs(direct)));

      // Stop levels: H0 builds the validated reference block only and
      // skips W1 source/response construction.
      PerturbativeSectorSpec stopSpec = spec;
      stopSpec.stop = PerturbationStop::H0;
      const PerturbativeSystem sysH = buildPerturbativeSystem(stopSpec);
      CHECK(sysH.w1.sources.empty());
      CHECK(sysH.space.blockCount == 1);
      CHECK(sysH.responseKets == 0 && sysH.response.empty());
      const PerturbativeLevel lvH = solvePerturbativeSystem(sysH);
      CHECK(lvH.e1 == 0.0 && lvH.e2 == 0.0);
      CHECK(lvH.responseDimension == 0);
      CHECK_CLOSE(lvH.e0, lv.e0, 1e-12 * std::max(1.0, std::fabs(lv.e0)));
      CHECK_CLOSE(lvH.matterRadius.r, lv.matterRadius.r,
                  1e-12 * std::max(1.0, lv.matterRadius.r));
      stopSpec.stop = PerturbationStop::W1;
      const PerturbativeLevel lvW =
          solvePerturbativeSystem(buildPerturbativeSystem(stopSpec));
      CHECK(lvW.e1 == lv.e1 && lvW.e2 == 0.0);

      std::printf("  A=%d L=%d: E0 %.9f E1 %.9f E2 %.9f MeV\n", tc.A, tc.L,
                  lv.e0, lv.e1, lv.e2);
    }

    // A=3 twoMT proton insertion at L=1.
    {
      PerturbativeSectorSpec spec = makeLSpec(3, tri1, 1, 1, 1);
      spec.twoMT = -1;
      const PerturbativeLevel lv =
          solvePerturbativeSystem(buildPerturbativeSystem(spec));
      CHECK(lv.pointProtonRadius.has_value());
      CHECK(lv.chargeRadius.has_value());
      CHECK(std::isfinite(lv.pointProtonRadius->r));
    }

    // L>0 rejects tensor/pair-wave and non-S-wave pair terms.
    {
      PerturbativeSectorSpec bad = makeLSpec(3, tri1, 1, 1, 1);
      SectorOperatorGroup tensor;
      tensor.name = "bad-tensor";
      tensor.operatorId = "bad-tensor";
      tensor.tensorTerms = {{&cent.s1s0, 0, 2, 1, 1, 0, 1.0, &cent}};
      bad.w1.push_back(tensor);
      bool threw = false;
      try {
        (void)buildPerturbativeSystem(bad);
      } catch (const std::invalid_argument &e) {
        threw =
            std::string(e.what()).find("tensor/pair-wave") != std::string::npos;
      }
      CHECK(threw);
      bad = makeLSpec(3, tri1, 1, 1, 1);
      SectorOperatorGroup pw;
      pw.name = "bad-pw";
      pw.operatorId = "bad-pw";
      pw.pairWaveTerms = {{&cent.s1s0, 1, 1, 1, 0, 1, 1.0, &cent}};
      bad.w1.push_back(pw);
      threw = false;
      try {
        (void)buildPerturbativeSystem(bad);
      } catch (const std::invalid_argument &e) {
        threw =
            std::string(e.what()).find("tensor/pair-wave") != std::string::npos;
      }
      CHECK(threw);
      bad = makeLSpec(3, tri1, 1, 1, 1);
      SectorOperatorGroup pairL;
      pairL.name = "bad-pair-l";
      pairL.operatorId = "bad-pair-l";
      pairL.pairTerms = {{&cent.s1s0, 1, 0, 1, 1.0, &cent}};
      bad.w1.push_back(pairL);
      threw = false;
      try {
        (void)buildPerturbativeSystem(bad);
      } catch (const std::invalid_argument &e) {
        threw =
            std::string(e.what()).find("only l=0 S-wave") != std::string::npos;
      }
      CHECK(threw);
    }
  }

  // 8. R224 systematic explicit-sector S/T/L matrix: compare dense and
  // perturbative H0 references, serial vs parallel OpenMP, and clear
  // Pauli-forbidden/zero-norm rejection.
  {
    SeparablePairForce sep;
    sep.singletMev = -12.0;
    sep.tripletMev = -6.0;
    sep.singletRangeFm = 1.7;
    sep.tripletRangeFm = 1.7;
    Interaction denseForce =
        makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
    denseForce.separablePair = sep;
    auto makeSpec = [&](int A, const Basis &basis, int L, int twoS, int twoT,
                        int twoMT) {
      PerturbativeSectorSpec spec;
      spec.particles = A;
      spec.basis0 = basis;
      spec.basis2 = basis;
      spec.orbitalL = L;
      spec.force =
          makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
      spec.separableH0 = sep;
      spec.twoS = twoS;
      spec.twoT = twoT;
      spec.twoMT = twoMT;
      spec.h0Mev = 3.3177;
      spec.overlapTolerance = tol;
      spec.physConst = pc;
      spec.stop = PerturbationStop::H0;
      return spec;
    };
#ifdef _OPENMP
    const int originalThreads = omp_get_max_threads();
#endif
    int checked = 0;
    for (int L = 0; L <= 2; ++L) {
      const Basis &basis = L == 0 ? tri0 : (L == 1 ? tri1 : tri2);
      const int parity = (L % 2 == 0) ? 1 : -1;
      for (int twoS : {1, 3}) {
        for (int twoT : {1, 3}) {
          const int minJ = std::abs(2 * L - twoS);
          const int maxJ = 2 * L + twoS;
          for (int twoJ = minJ; twoJ <= maxJ; twoJ += 2) {
            if (((twoJ - 2 * L - twoS) % 2) != 0)
              continue;
            for (int twoMT : (twoT == 1 ? std::vector<int>{-1, 1}
                                        : std::vector<int>{-3, -1, 1, 3})) {
              const PerturbativeSectorSpec spec =
                  makeSpec(3, basis, L, twoS, twoT, twoMT);
              const Sector sector{3, L, twoS, twoJ, twoT, parity};
              const std::string tag =
                  "A=3 sector " + std::to_string(L) + "," +
                  std::to_string(twoS) + "," + std::to_string(twoJ) + "," +
                  std::to_string(twoT) + "," + std::to_string(parity) +
                  " mt=" + std::to_string(twoMT);
              bool denseOk = true, cgv2Ok = true;
              std::string denseErr, cgv2Err;
              LevelRow denseRow;
              try {
                const SolveResult dense =
                    solveExplicitSector(3, basis, denseForce, {3.3177}, 1, tol,
                                        sector, nullptr, pc);
                denseRow = dense.levels.at(0);
              } catch (const std::invalid_argument &e) {
                denseOk = false;
                denseErr = e.what();
              }
              PerturbativeLevel lvSerial, lvParallel;
              try {
#ifdef _OPENMP
                omp_set_num_threads(1);
#endif
                lvSerial =
                    solvePerturbativeSystem(buildPerturbativeSystem(spec));
#ifdef _OPENMP
                omp_set_num_threads(4);
#endif
                lvParallel =
                    solvePerturbativeSystem(buildPerturbativeSystem(spec));
#ifdef _OPENMP
                omp_set_num_threads(1);
#endif
              } catch (const std::invalid_argument &e) {
                cgv2Ok = false;
                cgv2Err = e.what();
              }
              CHECK(denseOk);
              CHECK(cgv2Ok);
              if (!denseOk || !cgv2Ok) {
                std::printf("  R224 sector failure %s: dense '%s' cgv2 '%s'\n",
                            tag.c_str(), denseErr.c_str(), cgv2Err.c_str());
                continue;
              }
              CHECK_CLOSE(lvSerial.e0, denseRow.energyMev,
                          1e-8 * std::max(1.0, std::fabs(denseRow.energyMev)));
              CHECK_CLOSE(lvSerial.matterRadius.r, denseRow.matterRadiusFm,
                          1e-8 * std::max(1.0, denseRow.matterRadiusFm));
              CHECK_CLOSE(lvParallel.e0, lvSerial.e0,
                          1e-9 * std::max(1.0, std::fabs(lvSerial.e0)));
              CHECK_CLOSE(lvParallel.matterRadius.r, lvSerial.matterRadius.r,
                          1e-9 * std::max(1.0, lvSerial.matterRadius.r));
              ++checked;
            }
          }
        }
      }
    }
    // A=4 representative S=2,T=2,L=0 parity+ sector agrees too.
    {
      const PerturbativeSectorSpec a4 = makeSpec(4, alp0, 0, 4, 4, 0);
      const SolveResult dense =
          solveExplicitSector(4, alp0, denseForce, {3.3177}, 1, tol,
                              Sector{4, 0, 4, 4, 4, 1}, nullptr, pc);
      const PerturbativeLevel lv =
          solvePerturbativeSystem(buildPerturbativeSystem(a4));
      CHECK_CLOSE(lv.e0, dense.levels.at(0).energyMev,
                  1e-8 *
                      std::max(1.0, std::fabs(dense.levels.at(0).energyMev)));
      CHECK_CLOSE(lv.matterRadius.r, dense.levels.at(0).matterRadiusFm,
                  1e-8 * std::max(1.0, dense.levels.at(0).matterRadiusFm));
    }
    // Zero-norm guard: a sector whose spatial antisymmetrization is
    // numerically zero must fail clearly instead of returning r_m = 0.
    {
      // Isotropic 2-shape basis makes 0,3,3,3,1 projected overlap empty.
      Basis iso;
      iso.particles = 3;
      iso.dim = 2;
      iso.shapes = 2;
      iso.widths = {1.0, 0.0, 0.0, 1.0, 0.7, 0.0, 0.0, 0.7};
      iso.directions = {0.0, 0.0, 0.0, 0.0};
      bool denseThrew = false, cgv2Threw = false;
      try {
        (void)solveExplicitSector(3, iso, denseForce, {3.3177}, 1, tol,
                                  Sector{3, 0, 3, 3, 3, 1}, nullptr, pc);
      } catch (const std::invalid_argument &) {
        denseThrew = true;
      } catch (const std::runtime_error &) {
        denseThrew = true;
      }
      try {
        (void)solvePerturbativeSystem(
            buildPerturbativeSystem(makeSpec(3, iso, 0, 3, 3, -3)));
      } catch (const std::invalid_argument &) {
        cgv2Threw = true;
      } catch (const std::runtime_error &) {
        cgv2Threw = true;
      }
      CHECK(denseThrew && cgv2Threw);

      // Committed 320-shape isotropic-dominant basis hits the dense
      // non-positive matter-radius guard explicitly.
      const Fixture fx = readFixture(std::string(GAUSSCODE_SOURCE_DIR) +
                                     "/examples/force-sets/bases/triton.txt");
      bool denseGuard = false;
      std::string denseGuardMsg;
      try {
        (void)solveExplicitSector(3, fx.basis, denseForce, {3.3177}, 1, tol,
                                  Sector{3, 0, 3, 3, 3, 1}, nullptr, pc);
      } catch (const std::invalid_argument &e) {
        denseGuardMsg = e.what();
        denseGuard = true;
      }
      CHECK(denseGuard);
      CHECK(denseGuardMsg.find("Pauli-forbidden") != std::string::npos);

      // cgv2's reference-radius guard: inject a zero matter-radius operator.
      PerturbativeSystem zeroRho =
          buildPerturbativeSystem(makeSpec(3, tri0, 0, 1, 1, -1));
      zeroRho.rhoRetained.assign(zeroRho.rhoRetained.size(), 0.0);
      bool cgv2Guard = false;
      std::string cgv2GuardMsg;
      try {
        (void)solvePerturbativeSystem(zeroRho);
      } catch (const std::invalid_argument &e) {
        cgv2GuardMsg = e.what();
        cgv2Guard = true;
      }
      CHECK(cgv2Guard);
      CHECK(cgv2GuardMsg.find("Pauli-forbidden") != std::string::npos);
    }
#ifdef _OPENMP
    omp_set_num_threads(originalThreads);
#endif
    std::printf("  R224 sector matrix: %d checked, guards passed\n", checked);
    CHECK(checked > 0);
  }

  // R247: universal OpenMP shape threshold (16) and serial-vs-parallel
  // parity for the H0 separable-pair and many-body assembly loops.
  {
#ifdef _OPENMP
    const int originalThreads = omp_get_max_threads();
    const PhysConst pc;
    const Interaction spin =
        makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
    const Basis alphaBasis = trialShapes(4, spin, 24, 817, pc, 0);
    const Basis tritonBasis = trialShapes(3, spin, 24, 513, pc, 0);
    SeparablePairForce sep;
    sep.singletMev = -12.0;
    sep.tripletMev = -6.0;
    sep.singletRangeFm = 1.7;
    sep.tripletRangeFm = 1.7;
    const std::vector<ForceTerm> terms = {ForceTerm{3, 1.0, 12.1012896718457},
                                          ForceTerm{4, 1.2, 1.5}};
    struct ThresholdCase {
      const char *name;
      int A;
      const Basis *basis;
      int twoS;
      int twoT;
    };
    const ThresholdCase cases[] = {{"alpha", 4, &alphaBasis, 0, 0},
                                   {"triton", 3, &tritonBasis, 1, 1}};
    for (const ThresholdCase &tc : cases) {
      omp_set_num_threads(1);
      const std::vector<double> pairSerial = explicitSeparablePairPotential(
          tc.A, *tc.basis, 2.0, tc.twoS, tc.twoT, 0, sep);
      const std::vector<double> manySerial = explicitSectorManyBodyOperator(
          tc.A, *tc.basis, terms, 2.0, tc.twoS, tc.twoT, 0);
      omp_set_num_threads(4);
      const std::vector<double> pairParallel = explicitSeparablePairPotential(
          tc.A, *tc.basis, 2.0, tc.twoS, tc.twoT, 0, sep);
      const std::vector<double> manyParallel = explicitSectorManyBodyOperator(
          tc.A, *tc.basis, terms, 2.0, tc.twoS, tc.twoT, 0);
      CHECK(pairSerial.size() == pairParallel.size());
      CHECK(manySerial.size() == manyParallel.size());
      if (pairSerial.size() == pairParallel.size())
        for (size_t k = 0; k < pairSerial.size(); ++k)
          CHECK_CLOSE(pairParallel[k], pairSerial[k], 1e-12);
      if (manySerial.size() == manyParallel.size())
        for (size_t k = 0; k < manySerial.size(); ++k)
          CHECK_CLOSE(manyParallel[k], manySerial[k], 1e-12);
      std::printf("  R247 %s 24-shape pair/3NF serial-parallel parity ok\n",
                  tc.name);
    }
    omp_set_num_threads(originalThreads);
#endif
  }

  return gausscode_test::finish("TestPerturbativeLevels");
}
