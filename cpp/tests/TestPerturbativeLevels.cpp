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
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/Blocks.h"
#include "gausscode/EftOperators.h"
#include "gausscode/ExplicitMomentum.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/ExplicitTensor.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Momentum.h"
#include "gausscode/Perturbation.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"
#include "gausscode/Sector.h"
#include "gausscode/Solver.h"
#include "gausscode/Taylor.h"

using namespace gausscode;

namespace {

using Complex = std::complex<double>;

double dotv(const std::vector<double> &a, const std::vector<double> &b) {
  double s = 0.0;
  for (size_t i = 0; i < a.size(); ++i)
    s += a[i] * b[i];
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
  const std::vector<std::vector<double>> W3b = {
      {1.1, 0.4, 0.4, 0.9}, {0.7, -0.25, -0.25, 1.3}, {1.5, 0.1, 0.1, 0.6}};
  const Basis tri0b = makeBasis(3, W3b, {0, 0, 0, 0, 0, 0});
  const Basis tri2b = makeBasis(3, W3b, {1.0, 0.0, 0.6, 0.8, 0.2, 1.0});
  const std::vector<std::vector<double>> W4 = {
      {0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8},
      {0.6, -0.15, 0.05, -0.15, 1.3, 0.1, 0.05, 0.1, 1.0}};
  const Basis alp0 = makeBasis(4, W4, {0, 0, 0, 0, 0, 0});
  const Basis alp2 = makeBasis(4, W4, {1, 0, 0, 0, 1, 0});
  const Interaction su4 =
      makeInteraction("spin-local", 2.06472, -33.801424, 0.0, true, true, true);
  const Interaction spinLocal = defaultInteraction("spin-local");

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
  const double pinE2[4] = {-54.735776, -66.002121, -94.336840, -122.478984};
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
    const std::uint64_t hTri0 = basisFingerprint(spec.basis0);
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

  // 5. Basis-variation report (O34): reference basis 2 -> 3 shapes,
  // response dimension and overlap tolerance.
  {
    const PerturbativeLevel base = rows[0].level;
    const PerturbativeSectorSpec spec3 =
        makeSpec(3, tri0b, tri2b, su4, 0.0, 1, 1);
    const PerturbativeLevel lv3 = perturbSector(spec3);
    PerturbativeSectorSpec specT = rows[0].spec;
    specT.overlapTolerance = 1e-10;
    const PerturbativeLevel lvT = perturbSector(specT);
    std::printf("  variation (triton SU4): 2 shapes E0 %.6f E1 %.6f E2 %.6f "
                "dr_m %+.6f | 3 shapes E0 %.6f E1 %.6f E2 %.6f dr_m %+.6f\n",
                base.e0, base.e1, base.e2, base.matterRadius.delta, lv3.e0,
                lv3.e1, lv3.e2, lv3.matterRadius.delta);
    std::printf("    tolerance 1e-10: E1 %.6f E2 %.6f dr_m %+.6f\n", lvT.e1,
                lvT.e2, lvT.matterRadius.delta);
    CHECK(std::isfinite(lv3.e1) && std::isfinite(lv3.e2));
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
  return gausscode_test::finish("TestPerturbativeLevels");
}
