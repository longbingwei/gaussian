// P5-1 pair-level EFT operators: derivative contacts and static OPE in the
// NNTable convention with the standard Gaussian leg regulator, closed-form
// and angular-quadrature checks, the committed producer OPE-only table,
// A=2 contact/mixing checks and the signed PT2 interference test
// (audit finding 1).
#include "TestHarness.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include <unistd.h>

#include "gausscode/DWave.h"
#include "gausscode/EftOperators.h"
#include "gausscode/Momentum.h"

using namespace gausscode;

namespace {

constexpr double kPi = 3.14159265358979323846264338327950288;

double maxAbs(const std::vector<double> &a) {
  double m = 0.0;
  for (double v : a)
    m = std::max(m, std::fabs(v));
  return m;
}

double relDiff(const std::vector<double> &a, const std::vector<double> &b) {
  CHECK(a.size() == b.size());
  double diff = 0.0;
  for (size_t i = 0; i < std::min(a.size(), b.size()); ++i)
    diff = std::max(diff, std::fabs(a[i] - b[i]));
  const double scale = std::max(maxAbs(a), maxAbs(b));
  return scale > 0.0 ? diff / scale : diff;
}

// Closed-form 1S0 (and 3S1 central) OPE block:
//   +(hbar c)^3/(2 pi)^3 gA^2/(4 fpi^2) f(p') f(p)
//     * 2 pi [2 - mu^2/(2 p' p) ln(((p'+p)^2 + mu^2)/((p'-p)^2 + mu^2))].
double opeS0ClosedForm(double pp, double p, const EftOpeConstants &c,
                       const EftRegulator &reg) {
  const double hbarC = reg.hbarC;
  const double mu = c.mpiMev / hbarC;
  const double mu2 = mu * mu;
  const double logRatio =
      std::log(((pp + p) * (pp + p) + mu2) / ((pp - p) * (pp - p) + mu2));
  const double bracket = 2.0 - mu2 / (2.0 * pp * p) * logRatio;
  const double pref = std::pow(hbarC, 3) / std::pow(2.0 * kPi, 3) * c.gA *
                      c.gA / (4.0 * c.fpiMev * c.fpiMev);
  return pref * (2.0 * kPi) * bracket * eftRegulatorFactor(pp, reg) *
         eftRegulatorFactor(p, reg);
}

// Lowest eigenvalue shift of the 2x2 model [[0, lambda W],[lambda W, gap]]
// in the cancellation-free form.
double twoStateShift(double lambda, double w, double gap) {
  const double disc = std::sqrt(gap * gap + 4.0 * lambda * lambda * w * w);
  return -2.0 * lambda * lambda * w * w / (gap + disc);
}

// Second-order energy from direct diagonalization at lambda = scale.
double secondOrderFromDiagonalization(double w, double gap) {
  const double scale = 2e-4;
  return twoStateShift(scale, w, gap) / (scale * scale);
}

} // namespace

int main() {
  const RadialGrid grid = glTailGrid(8, 4, 10.0);
  const int np = (int)grid.p.size();
  const EftRegulator reg2{600.0, 2, 197.3269804};
  const EftRegulator reg4{600.0, 4, 197.3269804};
  const EftOpeConstants opeConstants;
  const EftContactCoefficients contacts{0.7, -0.4, 0.25, 0.3};

  // 1. Regulator factor and exact contact blocks.
  {
    for (int power : {2, 4}) {
      const EftRegulator reg{600.0, power, 197.3269804};
      const double p = 1.3;
      const double ratio = p / reg.lambdaFm();
      CHECK_CLOSE(eftRegulatorFactor(p, reg), std::exp(-std::pow(ratio, power)),
                  1e-15);
    }
    NNTable t = eftContactTable(grid, contacts, reg2);
    CHECK(t.size() == np);
    CHECK(t.preset == "analytic-contacts" && t.order == 1);
    CHECK(t.producer == "gausscode-analytic");
    CHECK(t.regulator == "gaussian2" && t.lambdaRegMev == 600.0);
    CHECK(t.s1s0.size() == (size_t)np * np);
    CHECK(t.p30.size() == (size_t)np * np);
    double maxErr = 0.0;
    for (int i = 0; i < np; ++i)
      for (int j = 0; j < np; ++j) {
        const double pp = grid.p[i], p = grid.p[j];
        const double ff =
            eftRegulatorFactor(pp, reg2) * eftRegulatorFactor(p, reg2);
        const double s1 = contacts.c2sMevFm5 * (pp * pp + p * p) * ff;
        const double s3 = contacts.c2tMevFm5 * (pp * pp + p * p) * ff;
        const double p3 = contacts.cp0MevFm4 * pp * p * ff;
        const double sd = -contacts.c2sdMevFm5 * p * p * ff;
        const double ds = -contacts.c2sdMevFm5 * pp * pp * ff;
        const size_t ij = (size_t)i * np + j;
        maxErr = std::max(maxErr, std::fabs(t.s1s0[ij] - s1));
        maxErr = std::max(maxErr, std::fabs(t.s3s1[ij] - s3));
        maxErr = std::max(maxErr, std::fabs(t.p30[ij] - p3));
        maxErr = std::max(maxErr, std::fabs(t.sd[ij] - sd));
        maxErr = std::max(maxErr, std::fabs(t.ds[ij] - ds));
        CHECK(t.d3d1[ij] == 0.0);
      }
    CHECK(maxErr < 1e-14);
    // SD/DS are asymmetric at unequal momenta and mutual transposes.
    const int i1 = 2, j1 = 6, i2 = 3, j2 = 5;
    CHECK(std::fabs(t.sd[(size_t)i1 * np + j1] - t.ds[(size_t)j1 * np + i1]) <
          1e-18);
    CHECK(std::fabs(t.sd[(size_t)i1 * np + j1] - t.sd[(size_t)j1 * np + i1]) >
          1e-8);
    // Lyu signs: with C2SD > 0 the SD and DS entries are negative.
    CHECK(t.sd[(size_t)i2 * np + j2] < 0.0);
    CHECK(t.ds[(size_t)i2 * np + j2] < 0.0);
    CHECK(t.p30[(size_t)i2 * np + j2] > 0.0);
    std::printf("  contact blocks exact (max err %.3e)\n", maxErr);
  }

  // 2. OPE: closed-form 1S0, central/tensor split and symmetry.
  {
    const NNTable both = eftOpeTable(grid, opeConstants, reg2);
    const NNTable central =
        eftOpeTable(grid, opeConstants, reg2, EftOpePart::Central);
    const NNTable tensor =
        eftOpeTable(grid, opeConstants, reg2, EftOpePart::Tensor);
    CHECK(both.preset == "analytic-ope" && both.order == 0);
    CHECK(both.p30.empty());
    CHECK(relDiff(both.s1s0, central.s1s0) < 1e-14);
    CHECK(maxAbs(tensor.s1s0) < 1e-14 * maxAbs(both.s1s0));
    CHECK(relDiff(both.s3s1, central.s3s1) < 1e-7);
    CHECK(maxAbs(tensor.s3s1) < 1e-7 * maxAbs(both.s3s1));
    CHECK(maxAbs(tensor.sd) > 1e-8 * maxAbs(both.s3s1));
    CHECK(maxAbs(tensor.d3d1) > 1e-8 * maxAbs(both.s3s1));
    CHECK(relDiff(central.s3s1, central.s1s0) < 1e-12);
    double maxClosed = 0.0;
    for (int i = 0; i < np; ++i)
      for (int j = 0; j < np; ++j) {
        const double want =
            opeS0ClosedForm(grid.p[i], grid.p[j], opeConstants, reg2);
        const double scale = std::max(1e-30, std::fabs(want));
        maxClosed = std::max(
            maxClosed, std::fabs(both.s1s0[(size_t)i * np + j] - want) / scale);
      }
    CHECK(maxClosed < 1e-9);
    // Central 3S1-3D1 blocks vanish; tensor has no diagonal 3S1-3S1 part.
    CHECK(maxAbs(central.sd) < 1e-13 * maxAbs(both.s1s0));
    CHECK(maxAbs(central.ds) < 1e-13 * maxAbs(both.s1s0));
    CHECK(maxAbs(central.d3d1) < 1e-13 * maxAbs(both.s1s0));
    // Hermiticity and p' <-> p symmetry of the blocks.
    double asymSD = 0.0, asymSym = 0.0;
    for (int i = 0; i < np; ++i)
      for (int j = 0; j < np; ++j) {
        asymSD = std::max(asymSD, std::fabs(both.sd[(size_t)i * np + j] -
                                            both.ds[(size_t)j * np + i]));
        asymSym = std::max(asymSym, std::fabs(both.d3d1[(size_t)i * np + j] -
                                              both.d3d1[(size_t)j * np + i]));
        asymSym = std::max(asymSym, std::fabs(both.s3s1[(size_t)i * np + j] -
                                              both.s3s1[(size_t)j * np + i]));
      }
    CHECK(asymSD < 1e-12 * maxAbs(both.sd));
    CHECK(asymSym < 1e-12 * maxAbs(both.d3d1));
    // 1S0 OPE is repulsive (positive) in momentum space.
    CHECK(both.s1s0[(size_t)np / 2 * np + np / 2] > 0.0);
    std::printf("  OPE 1S0 closed form rel %.3e, tensor SD/S-D nonzero: "
                "|s1s0| %.3e |sd| %.3e |d3d1| %.3e\n",
                maxClosed, maxAbs(both.s1s0), maxAbs(both.sd),
                maxAbs(both.d3d1));
  }

  // 3. Angular quadrature convergence (8 vs 16 vs 20 nodes on a small grid).
  {
    const RadialGrid small = glTailGrid(4, 2, 8.0);
    const NNTable q8 =
        eftOpeTable(small, opeConstants, reg2, EftOpePart::Both, 8);
    const NNTable q16 =
        eftOpeTable(small, opeConstants, reg2, EftOpePart::Both, 16);
    const NNTable q20 =
        eftOpeTable(small, opeConstants, reg2, EftOpePart::Both, 20);
    const double d8 =
        std::max({relDiff(q8.sd, q16.sd), relDiff(q8.d3d1, q16.d3d1),
                  relDiff(q8.s3s1, q16.s3s1)});
    const double d16 =
        std::max({relDiff(q16.sd, q20.sd), relDiff(q16.d3d1, q20.d3d1),
                  relDiff(q16.s3s1, q20.s3s1)});
    std::printf("  OPE angular convergence: order 8 vs 16 %.3e, 16 vs 20 "
                "%.3e\n",
                d8, d16);
    CHECK(d16 < 1e-8);
    CHECK(d8 < 1e-4);
  }

  // 4. Committed producer OPE-only table (fdv2 gaussian4, Lambda 600 MeV)
  //    against the analytic power-4 OPE on the same 24-node mesh.
  {
    const std::filesystem::path path =
        std::filesystem::path(GAUSSCODE_SOURCE_DIR) /
        "cpp/tests/fixtures/nn/mmwly_600_ope_lo.txt";
    const NNTable producer = readNNTable(path.string());
    RadialGrid pgrid;
    pgrid.p = producer.p;
    pgrid.w = producer.w;
    const NNTable analytic =
        eftOpeTable(pgrid, opeConstants, reg4, EftOpePart::Both, 16);
    const double e1 = relDiff(analytic.s1s0, producer.s1s0);
    const double e3 = relDiff(analytic.s3s1, producer.s3s1);
    const double esd = relDiff(analytic.sd, producer.sd);
    const double eds = relDiff(analytic.ds, producer.ds);
    const double ed3 = relDiff(analytic.d3d1, producer.d3d1);
    std::printf("  committed OPE-only table (power 4, n=24): rel 1S0 %.3e "
                "3S1 %.3e SD %.3e DS %.3e D3D1 %.3e\n",
                e1, e3, esd, eds, ed3);
    CHECK(e1 < 1e-4);
    CHECK(e3 < 1e-4);
    CHECK(esd < 1e-4);
    CHECK(eds < 1e-4);
    CHECK(ed3 < 1e-4);
  }

  // 4b. Physical normalization anchor: the committed MMWLY LO table
  //     (converted with (hbar c)^3/m_N) binds the deuteron near -2.225 MeV
  //     in a Gaussian 3S1-3D1 basis.
  {
    const std::filesystem::path path =
        std::filesystem::path(GAUSSCODE_SOURCE_DIR) /
        "cpp/tests/fixtures/nn/mmwly_600_lo.txt";
    const NNTable lo = readNNTable(path.string());
    std::vector<PairOrbitalState> states;
    for (double b :
         {0.01, 0.02, 0.04, 0.08, 0.16, 0.32, 0.64, 1.28, 2.56, 5.12}) {
      states.push_back({b, 0});
      states.push_back({b, 2});
    }
    const auto lv = solvePairOrbital(states, lo, 2, 2, 0, 0.0, 1, 1e-8);
    CHECK(lv.size() == 1);
    if (!lv.empty()) {
      std::printf("  mmwly_600 LO deuteron 3S1-3D1 binding %.6f MeV "
                  "(Gaussian basis)\n",
                  lv[0].energyMev);
      CHECK(lv[0].energyMev < -2.0 && lv[0].energyMev > -2.5);
    }
  }

  // 5. A=2 contact kinematics: 1S0 and 3P0 contacts shift the radial levels.
  {
    const RadialGrid g = glTailGrid(24, 16, 12.0);
    const EftContactCoefficients c1{1.5, 0.0, 0.0, 0.0};
    const NNTable t1 = eftContactTable(g, c1, reg2);
    const std::vector<PairOrbitalState> sStates = {{0.5, 0}, {1.0, 0}};
    const auto sBound = solvePairOrbital(sStates, t1, 0, 0, 2, 0.0, 1, 1e-8);
    const EftContactCoefficients c3{0.0, 0.0, 1.0, 0.0};
    const NNTable t3 = eftContactTable(g, c3, reg2);
    const std::vector<PairOrbitalState> pStates = {{0.5, 1}, {1.0, 1}};
    const auto pLevels = solvePairOrbital(pStates, t3, 2, 0, 2, 0.0, 1, 1e-8);
    CHECK(sBound.size() == 1 && std::isfinite(sBound[0].energyMev));
    CHECK(pLevels.size() == 1 && std::isfinite(pLevels[0].energyMev));
    std::printf("  A=2 contact levels: 1S0 %.9f MeV, 3P0 %.9f MeV\n",
                sBound[0].energyMev, pLevels[0].energyMev);
  }

  // 6. A=2 deuteron 3S1-3D1 mixing with the OPE tensor and the S-D contact:
  //    mixing angle from the 2x2 S/D eigenvector, tan(theta) = c_D/c_S.
  {
    const RadialGrid g = glTailGrid(24, 16, 12.0);
    const NNTable opeTensor =
        eftOpeTable(g, opeConstants, reg2, EftOpePart::Tensor);
    struct Mixing {
      double theta, b, a, d;
    };
    auto mix = [&](double c2sd) -> Mixing {
      EftContactCoefficients cc{0.0, 0.0, 0.0, c2sd};
      NNTable contact = eftContactTable(g, cc, reg2);
      NNTable table = opeTensor;
      // Table sum on the same grid.
      for (size_t k = 0; k < table.s3s1.size(); ++k) {
        table.s3s1[k] += contact.s3s1[k];
        table.sd[k] += contact.sd[k];
        table.ds[k] += contact.ds[k];
        table.d3d1[k] += contact.d3d1[k];
      }
      const std::vector<PairOrbitalState> states = {{0.8, 0}, {1.6, 2}};
      const PairOrbitalOperators ops =
          pairOrbitalOperators(states, table, 2, 2, 0);
      CHECK(std::fabs(ops.norm[1] - 0.0) < 1e-14 &&
            std::fabs(ops.norm[2] - 0.0) < 1e-14);
      const double a = ops.kinetic[0] + ops.potential[0];
      const double d = ops.kinetic[3] + ops.potential[3];
      const double b = ops.potential[1];
      CHECK(std::fabs(ops.potential[2] - b) <
            1e-12 * std::max(1.0, std::fabs(b)));
      const double theta = 0.5 * std::atan2(2.0 * b, a - d);
      const double eLow =
          0.5 * (a + d - std::sqrt((a - d) * (a - d) + 4.0 * b * b));
      const auto levels =
          solvePairOrbital(states, table, 2, 2, 0, 0.0, 1, 1e-8);
      CHECK_CLOSE(levels[0].energyMev, eLow,
                  1e-9 * std::max(1.0, std::fabs(eLow)));
      return {theta, b, a, d};
    };
    const Mixing plus = mix(0.3);
    const Mixing minus = mix(-0.3);
    const Mixing zero = mix(0.0);
    std::printf("  deuteron mixing: theta(OPE tensor) %.6f rad, "
                "theta with +C2SD %.6f, -C2SD %.6f (tan(theta)=c_D/c_S)\n",
                zero.theta, plus.theta, minus.theta);
    CHECK(std::fabs(zero.theta) > 1e-6);
    CHECK(std::fabs(plus.theta - minus.theta) > 1e-6);
    // Small-coefficient mixing-angle slope: dtheta/db = (a-d)/((a-d)^2+4b^2).
    const Mixing sp = mix(0.005);
    const Mixing sm = mix(-0.005);
    const double slope = (sp.theta - sm.theta) / (sp.b - sm.b);
    const double analyticSlope =
        (zero.a - zero.d) /
        ((zero.a - zero.d) * (zero.a - zero.d) + 4.0 * zero.b * zero.b);
    CHECK_CLOSE(slope, analyticSlope, 2e-2 * std::fabs(analyticSlope));
  }

  // 7. Audit finding 1: signed two-state PT2 interference built from the
  //    analytic blocks (gap 2 MeV; tensor 1 MeV; contact +-0.5 MeV gives
  //    -1.125 or -0.125 MeV). The contact SD sign is -C2SD p^2 f(p')f(p).
  {
    const int i = 3, j = 6; // unequal momenta on the 12-node grid
    const NNTable ope =
        eftOpeTable(grid, opeConstants, reg2, EftOpePart::Tensor);
    const NNTable cp = eftContactTable(grid, {0, 0, 0, 0.3}, reg2);
    const NNTable cm = eftContactTable(grid, {0, 0, 0, -0.3}, reg2);
    const size_t ij = (size_t)i * np + j;
    const double T = ope.sd[ij];
    const double Cp = cp.sd[ij];
    const double Cm = cm.sd[ij];
    CHECK(std::fabs(T) > 1e-12);
    CHECK(Cp < 0.0 && Cm > 0.0);
    CHECK(std::fabs(Cp + Cm) < 1e-18);
    const double gap = 2.0;
    const double e2p = secondOrderFromDiagonalization(T + Cp, gap);
    const double e2m = secondOrderFromDiagonalization(T + Cm, gap);
    const double wantP = -(T + Cp) * (T + Cp) / gap;
    const double wantM = -(T + Cm) * (T + Cm) / gap;
    CHECK_CLOSE(e2p, wantP, 1e-8 * std::fabs(wantP));
    CHECK_CLOSE(e2m, wantM, 1e-8 * std::fabs(wantM));
    // Interference term 2 T C / gap: the sign follows the signed blocks.
    const double interference = e2p - e2m;
    const double wantInter = -4.0 * T * Cp / gap;
    CHECK_CLOSE(interference, wantInter, 1e-8 * std::fabs(wantInter));
    // Normalized audit example: T -> 1 MeV, C -> +-0.5 MeV (signs kept).
    const double tn = T > 0.0 ? 1.0 : -1.0;
    const double cn = Cp < 0.0 ? -0.5 : 0.5;
    const double eA = secondOrderFromDiagonalization(tn + cn, gap);
    const double eB = secondOrderFromDiagonalization(tn - cn, gap);
    const double lo = std::min(eA, eB), hi = std::max(eA, eB);
    CHECK_CLOSE(lo, -1.125, 1e-6);
    CHECK_CLOSE(hi, -0.125, 1e-6);
    std::printf("  PT2 interference: T %.3e, C(+C2SD) %.3e -> normalized "
                "E2 %.3f / %.3f MeV\n",
                T, Cp, lo, hi);
  }

  // 8. Table I/O round trip: blocks, 3P0 and the lambda_reg manifest field.
  {
    const std::filesystem::path tmp =
        std::filesystem::temp_directory_path() /
        ("gausscode_test_eft_" + std::to_string((long long)getpid()) + ".txt");
    const NNTable t = eftContactTable(grid, contacts, reg2);
    writeNNTable(tmp.string(), t);
    const NNTable back = readNNTable(tmp.string());
    CHECK(back.preset == t.preset && back.order == t.order);
    CHECK(back.regulator == t.regulator && back.lambdaRegMev == 600.0);
    CHECK(relDiff(back.s1s0, t.s1s0) == 0.0);
    CHECK(relDiff(back.sd, t.sd) == 0.0);
    CHECK(relDiff(back.p30, t.p30) == 0.0);
    std::filesystem::remove(tmp);
  }
  return gausscode_test::finish("TestEftOperators");
}
