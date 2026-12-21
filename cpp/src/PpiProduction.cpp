#include "gausscode/PpiProduction.h"

#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>

#include "gausscode/EftOperators.h"

namespace gausscode {

namespace {

constexpr double kPi = 3.14159265358979323846264338327950288;

double sigmaPPIG400(double x) {
  // Common Gaussian power-2 form factor at the fit cutoff.
  return std::exp(-x * x);
}

NNTable contact1S0Table(const RadialGrid &grid, const PpiProductionFit &fit,
                        double c0, double cQ, double cPP,
                        const std::string &preset, int order) {
  const int np = (int)grid.p.size();
  const size_t nn = (size_t)np * np;
  const double lam = fit.cutoffMev / fit.hbarC;
  const double hc2 = fit.hbarC * fit.hbarC;
  const double hc4 = hc2 * hc2;
  NNTable t;
  t.p = grid.p;
  t.w = grid.w;
  t.s1s0.assign(nn, 0.0);
  t.s3s1.assign(nn, 0.0);
  t.sd.assign(nn, 0.0);
  t.ds.assign(nn, 0.0);
  t.d3d1.assign(nn, 0.0);
  t.p30.assign(nn, 0.0);
  for (int i = 0; i < np; ++i) {
    const double pp = grid.p[(size_t)i];
    const double fp = sigmaPPIG400(pp / lam);
    for (int j = 0; j < np; ++j) {
      const double p = grid.p[(size_t)j];
      const double f = fp * sigmaPPIG400(p / lam);
      const double pp2 = pp * pp, p2 = p * p;
      t.s1s0[(size_t)i * np + j] =
          fit.hbarC * fit.hbarC * fit.hbarC / fit.massN *
          (c0 + cQ * hc2 * (pp2 + p2) + cPP * hc4 * pp2 * p2) * f;
    }
  }
  t.preset = preset;
  t.order = order;
  t.producer = "gausscode-ppi-production";
  t.regulator = "gaussian2";
  t.gaussianPower = 2;
  t.lambdaRegMev = fit.cutoffMev;
  t.hbarC = fit.hbarC;
  t.massN = fit.massN;
  return t;
}

NNTable contact3S1Table(const RadialGrid &grid, const PpiProductionFit &fit,
                        double c0, double cQ, double cPP,
                        const std::string &preset, int order) {
  const int np = (int)grid.p.size();
  const size_t nn = (size_t)np * np;
  const double lam = fit.cutoffMev / fit.hbarC;
  const double hc2 = fit.hbarC * fit.hbarC;
  const double hc4 = hc2 * hc2;
  NNTable t;
  t.p = grid.p;
  t.w = grid.w;
  t.s1s0.assign(nn, 0.0);
  t.s3s1.assign(nn, 0.0);
  t.sd.assign(nn, 0.0);
  t.ds.assign(nn, 0.0);
  t.d3d1.assign(nn, 0.0);
  t.p30.assign(nn, 0.0);
  for (int i = 0; i < np; ++i) {
    const double pp = grid.p[(size_t)i];
    const double fp = sigmaPPIG400(pp / lam);
    for (int j = 0; j < np; ++j) {
      const double p = grid.p[(size_t)j];
      const double f = fp * sigmaPPIG400(p / lam);
      const double pp2 = pp * pp, p2 = p * p;
      t.s3s1[(size_t)i * np + j] =
          fit.hbarC * fit.hbarC * fit.hbarC / fit.massN *
          (c0 + cQ * hc2 * (pp2 + p2) + cPP * hc4 * pp2 * p2) * f;
    }
  }
  t.preset = preset;
  t.order = order;
  t.producer = "gausscode-ppi-production";
  t.regulator = "gaussian2";
  t.gaussianPower = 2;
  t.lambdaRegMev = fit.cutoffMev;
  t.hbarC = fit.hbarC;
  t.massN = fit.massN;
  return t;
}

NNTable contact3P0Table(const RadialGrid &grid, const PpiProductionFit &fit,
                        double c0, double cQ, const std::string &preset,
                        int order) {
  const int np = (int)grid.p.size();
  const size_t nn = (size_t)np * np;
  const double lam = fit.cutoffMev / fit.hbarC;
  const double hc2 = fit.hbarC * fit.hbarC;
  NNTable t;
  t.p = grid.p;
  t.w = grid.w;
  t.s1s0.assign(nn, 0.0);
  t.s3s1.assign(nn, 0.0);
  t.sd.assign(nn, 0.0);
  t.ds.assign(nn, 0.0);
  t.d3d1.assign(nn, 0.0);
  t.p30.assign(nn, 0.0);
  for (int i = 0; i < np; ++i) {
    const double pp = grid.p[(size_t)i];
    const double fp = sigmaPPIG400(pp / lam);
    for (int j = 0; j < np; ++j) {
      const double p = grid.p[(size_t)j];
      const double f = fp * sigmaPPIG400(p / lam);
      const double pp2 = pp * pp, p2 = p * p;
      t.p30[(size_t)i * np + j] = fit.hbarC * fit.hbarC * fit.hbarC /
                                  fit.massN * hc2 * pp * p *
                                  (c0 + cQ * hc2 * (pp2 + p2)) * f;
    }
  }
  t.preset = preset;
  t.order = order;
  t.producer = "gausscode-ppi-production";
  t.regulator = "gaussian2";
  t.gaussianPower = 2;
  t.lambdaRegMev = fit.cutoffMev;
  t.hbarC = fit.hbarC;
  t.massN = fit.massN;
  return t;
}

NNTable contactSDTable(const RadialGrid &grid, const PpiProductionFit &fit,
                       double c0, double cQ, const std::string &preset,
                       int order) {
  const int np = (int)grid.p.size();
  const size_t nn = (size_t)np * np;
  const double lam = fit.cutoffMev / fit.hbarC;
  const double hc2 = fit.hbarC * fit.hbarC;
  NNTable t;
  t.p = grid.p;
  t.w = grid.w;
  t.s1s0.assign(nn, 0.0);
  t.s3s1.assign(nn, 0.0);
  t.sd.assign(nn, 0.0);
  t.ds.assign(nn, 0.0);
  t.d3d1.assign(nn, 0.0);
  t.p30.assign(nn, 0.0);
  for (int i = 0; i < np; ++i) {
    const double pp = grid.p[(size_t)i];
    const double fp = sigmaPPIG400(pp / lam);
    for (int j = 0; j < np; ++j) {
      const double p = grid.p[(size_t)j];
      const double f = fp * sigmaPPIG400(p / lam);
      const double pp2 = pp * pp, p2 = p * p;
      const double coeff = fit.hbarC * fit.hbarC * fit.hbarC / fit.massN * hc2 *
                           (c0 + cQ * hc2 * (pp2 + p2)) * f;
      // Lyu et al. signs: 3S1 <- 3D1 carries -C p^2, 3D1 <- 3S1 -C p'^2.
      t.sd[(size_t)i * np + j] = -coeff * p2;
      t.ds[(size_t)i * np + j] = -coeff * pp2;
    }
  }
  t.preset = preset;
  t.order = order;
  t.producer = "gausscode-ppi-production";
  t.regulator = "gaussian2";
  t.gaussianPower = 2;
  t.lambdaRegMev = fit.cutoffMev;
  t.hbarC = fit.hbarC;
  t.massN = fit.massN;
  return t;
}

} // namespace

PpiProductionFit ppiProductionFit() {
  PpiProductionFit f;
  f.cutoffMev = 400;
  f.hbarC = 197.3269804;
  f.massN = 939.0;
  f.rangeFm = 2.0 * f.hbarC / f.cutoffMev;
  f.singletCs = {-0.37919091306598475e-2, -0.21298423821991342e-2,
                 0.88370349786299919e-8,  -0.81499976304815136e-4,
                 0.34574936844695787e-8,  -0.64476555343873031e-14};
  f.tripletCs = {-0.52552172673039459e-2, -0.29444187846101744e-2,
                 0.12577873686655399e-7,  -0.24043748035872341e-8,
                 0.25468988959566666e-2,  -0.12495782145869585e-7,
                 0.67754814442756229e-13, 0.11674996570559443e-7,
                 -0.15458919950597677e-13};
  f.p30Cs = {0.15285098449305284e-7, 0.12513033976860562e-7,
             -0.86613054102532924e-13};
  const double conv = f.hbarC * f.hbarC * f.hbarC / f.massN;
  f.singletContactMevFm3 = conv * f.singletCs[0];
  f.tripletContactMevFm3 = conv * f.tripletCs[0];
  const double pref =
      4.0 * kPi * std::pow(2.0 / (kPi * std::pow(2.0 / f.rangeFm, 2)), 1.5);
  f.lo.singletMev = f.singletContactMevFm3 / pref;
  f.lo.singletRangeFm = f.rangeFm;
  f.lo.tripletMev = f.tripletContactMevFm3 / pref;
  f.lo.tripletRangeFm = f.rangeFm;
  f.threeBodyKappaFm2 = std::pow(f.cutoffMev / f.hbarC, 2);
  // Fit to B(3H) = 8.4818 MeV on trialShapes(3, spin range R, 80, 38603).
  f.threeBodyStrengthMev = 36.506591799;
  // NLO W1 FittedShift of the scalar 3NF: fit on the same N=80 basis so
  // that E0 + E1 = -8.4818 MeV with all production W1 two-body terms and
  // this many-body shift (E0 = LO pair + LO 3NF; E1 = W1 expectation).
  f.threeBodyNloShiftMev = -8.976018381;
  f.source = "fdv2-chengdu-ppi400-gaussian2-pwa";
  return f;
}

OperatorInventory ppiProductionInventory(const RadialGrid &grid,
                                         int angularOrder) {
  if (angularOrder < 4)
    throw std::invalid_argument(
        "ppiProductionInventory: angularOrder must be at least 4");
  const PpiProductionFit fit = ppiProductionFit();
  const double hc2 = fit.hbarC * fit.hbarC;
  const double conv = fit.hbarC * fit.hbarC * fit.hbarC / fit.massN;
  const EftRegulator reg{static_cast<double>(fit.cutoffMev), 2, fit.hbarC};
  const EftOpeConstants opeConst{1.29, 92.4, 138.0};
  const std::string regName =
      "gaussian2:Lambda=" + std::to_string(fit.cutoffMev) + "MeV";
  const std::string src = fit.source;

  auto base = [&](const std::string &label, InventoryKind kind,
                  const std::string &channel, int order, double strength) {
    InventoryTerm t;
    t.label = label;
    t.kind = kind;
    t.channel = channel;
    t.order = order;
    t.strength = strength;
    t.fitted = true;
    t.regulator = regName;
    t.source = src;
    return t;
  };

  OperatorInventory inv;
  inv.prescription = OrderingPrescription::PPIInspired;

  InventoryTerm s =
      base("nn-lo-singlet", InventoryKind::NNSinglet, "", 0, fit.lo.singletMev);
  s.rangeFm = fit.rangeFm;
  s.regulator = "separable";
  inv.terms.push_back(s);
  InventoryTerm t =
      base("nn-lo-triplet", InventoryKind::NNTriplet, "", 0, fit.lo.tripletMev);
  t.rangeFm = fit.rangeFm;
  t.regulator = "separable";
  inv.terms.push_back(t);
  InventoryTerm t3 =
      base("3nf-lo", InventoryKind::Scalar3NF, "", 0, fit.threeBodyStrengthMev);
  t3.kappaFm2 = fit.threeBodyKappaFm2;
  t3.source = "gausscode-triton-binding-fit-B3-8.4818MeV";
  inv.terms.push_back(t3);

  // NLO W1: FittedShift of the scalar 3NF at the same kappa, fitted on
  // the declared N=80 production basis to hold B(3H) at NLO.
  InventoryTerm sh3 = base("3nf-lo-nlo", InventoryKind::FittedShift, "", 1,
                           fit.threeBodyNloShiftMev);
  sh3.shifts = "3nf-lo";
  sh3.source = "gausscode-triton-binding-nlo-fit-B3-8.4818MeV";
  inv.terms.push_back(sh3);

  // NLO W1: OPE (central/tensor/3P0) with the Gaussian power-2 cutoff.
  const NNTable opeCentral =
      eftOpeTable(grid, opeConst, reg, EftOpePart::Central, angularOrder);
  const NNTable opeTensor =
      eftOpeTable(grid, opeConst, reg, EftOpePart::Tensor, angularOrder);
  NNTable opeP30;
  {
    const auto blocks =
        eftOpeChannelBlocks(grid, opeConst, reg, {PairChannel{1, 1, 0, 1}},
                            EftOpePart::Both, angularOrder);
    if (blocks.size() != 1 || blocks[0].lp != 1 || blocks[0].l != 1)
      throw std::logic_error("ppiProductionInventory: bad OPE 3P0 block");
    opeP30.p = grid.p;
    opeP30.w = grid.w;
    opeP30.p30 = blocks[0].values;
    opeP30.preset = "analytic-ope-3P0";
    opeP30.order = 1;
    opeP30.producer = "gausscode-analytic";
    opeP30.regulator = "gaussian2";
    opeP30.gaussianPower = 2;
    opeP30.lambdaRegMev = fit.cutoffMev;
    opeP30.hbarC = fit.hbarC;
    opeP30.massN = fit.massN;
  }
  InventoryTerm opeC =
      base("ope-central", InventoryKind::OPE, "central", 1, 1.0);
  opeC.table = std::make_shared<NNTable>(opeCentral);
  inv.terms.push_back(opeC);
  InventoryTerm opeT = base("ope-tensor", InventoryKind::OPE, "tensor", 1, 1.0);
  opeT.table = std::make_shared<NNTable>(opeTensor);
  inv.terms.push_back(opeT);
  InventoryTerm opeP = base("ope-3p0", InventoryKind::OPE, "3P0", 1, 1.0);
  opeP.table = std::make_shared<NNTable>(opeP30);
  inv.terms.push_back(opeP);

  // NLO constant shifts of the separable LO pair strengths (Cs2).
  const double deltaS =
      conv * fit.singletCs[1] /
      (4.0 * kPi * std::pow(2.0 / (kPi * std::pow(2.0 / fit.rangeFm, 2)), 1.5));
  const double deltaT =
      conv * fit.tripletCs[1] /
      (4.0 * kPi * std::pow(2.0 / (kPi * std::pow(2.0 / fit.rangeFm, 2)), 1.5));
  const NNTable unitSep = separableTable(grid, 1.0, fit.rangeFm);
  InventoryTerm shS =
      base("nn-lo-singlet-nlo", InventoryKind::FittedShift, "", 1, deltaS);
  shS.shifts = "nn-lo-singlet";
  shS.regulator = "separable";
  shS.table = std::make_shared<NNTable>(unitSep);
  inv.terms.push_back(shS);
  InventoryTerm shT =
      base("nn-lo-triplet-nlo", InventoryKind::FittedShift, "", 1, deltaT);
  shT.shifts = "nn-lo-triplet";
  shT.regulator = "separable";
  shT.table = std::make_shared<NNTable>(unitSep);
  inv.terms.push_back(shT);

  // NLO derivative contacts (Q^2 terms Cs3, SD/3P0 Cs4/Cs1).
  const double c2s = conv * hc2 * fit.singletCs[2];
  const double c2t = conv * hc2 * fit.tripletCs[2];
  const double c2sd = conv * hc2 * fit.tripletCs[3];
  const double cp0 = conv * hc2 * fit.p30Cs[0];
  InventoryTerm cS =
      base("c2s-nlo", InventoryKind::DerivativeContact, "1S0", 1, c2s);
  cS.table = std::make_shared<NNTable>(
      eftContactTable(grid, EftContactCoefficients{1.0, 0.0, 0.0, 0.0}, reg));
  inv.terms.push_back(cS);
  InventoryTerm cT =
      base("c2t-nlo", InventoryKind::DerivativeContact, "3S1", 1, c2t);
  cT.table = std::make_shared<NNTable>(
      eftContactTable(grid, EftContactCoefficients{0.0, 1.0, 0.0, 0.0}, reg));
  inv.terms.push_back(cT);
  InventoryTerm cSD =
      base("c2sd-nlo", InventoryKind::DerivativeContact, "SD", 1, c2sd);
  cSD.table = std::make_shared<NNTable>(
      eftContactTable(grid, EftContactCoefficients{0.0, 0.0, 0.0, 1.0}, reg));
  inv.terms.push_back(cSD);
  InventoryTerm cP =
      base("cp0-nlo", InventoryKind::DerivativeContact, "3P0", 1, cp0);
  cP.table = std::make_shared<NNTable>(
      eftContactTable(grid, EftContactCoefficients{0.0, 0.0, 1.0, 0.0}, reg));
  inv.terms.push_back(cP);

  // N2LO W2 full contact kernels (strength 1 tables in MeV fm^3 units).
  InventoryTerm n2S =
      base("c-n2lo-1s0", InventoryKind::DerivativeContact, "1S0", 2, 1.0);
  n2S.table = std::make_shared<NNTable>(
      contact1S0Table(grid, fit, fit.singletCs[3], fit.singletCs[4],
                      fit.singletCs[5], "ppi400-n2lo-1s0", 2));
  inv.terms.push_back(n2S);
  InventoryTerm n2T =
      base("c-n2lo-3s1", InventoryKind::DerivativeContact, "3S1", 2, 1.0);
  n2T.table = std::make_shared<NNTable>(
      contact3S1Table(grid, fit, fit.tripletCs[4], fit.tripletCs[5],
                      fit.tripletCs[6], "ppi400-n2lo-3s1", 2));
  inv.terms.push_back(n2T);
  InventoryTerm n2SD =
      base("c-n2lo-sd", InventoryKind::DerivativeContact, "SD", 2, 1.0);
  n2SD.table = std::make_shared<NNTable>(contactSDTable(
      grid, fit, fit.tripletCs[7], fit.tripletCs[8], "ppi400-n2lo-sd", 2));
  inv.terms.push_back(n2SD);
  InventoryTerm n2P =
      base("c-n2lo-3p0", InventoryKind::DerivativeContact, "3P0", 2, 1.0);
  n2P.table = std::make_shared<NNTable>(contact3P0Table(
      grid, fit, fit.p30Cs[1], fit.p30Cs[2], "ppi400-n2lo-3p0", 2));
  inv.terms.push_back(n2P);

  applyOrdering(inv);
  validateInventory(inv);
  return inv;
}

} // namespace gausscode
