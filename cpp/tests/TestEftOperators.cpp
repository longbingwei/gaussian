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
#include <tuple>
#include <utility>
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

// Gauss-Legendre nodes and weights on [-1, 1] (Newton iteration) for the
// independent 1D central-block quadrature checks.
void gaussLegendre1D(int n, std::vector<double> &nodes,
                     std::vector<double> &weights) {
  nodes.assign((size_t)n, 0.0);
  weights.assign((size_t)n, 0.0);
  for (int i = 0; i < n; ++i) {
    double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
    for (int iter = 0; iter < 100; ++iter) {
      double p1 = 1.0, p2 = 0.0;
      for (int j = 1; j <= n; ++j) {
        const double p3 = p2;
        p2 = p1;
        p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
      }
      const double dp = n * (z * p1 - p2) / (z * z - 1.0);
      const double zn = z - p1 / dp;
      if (std::fabs(zn - z) < 1e-15) {
        z = zn;
        break;
      }
      z = zn;
    }
    double p1 = 1.0, p2 = 0.0;
    for (int j = 1; j <= n; ++j) {
      const double p3 = p2;
      p2 = p1;
      p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
    }
    const double dp = n * (z * p1 - p2) / (z * z - 1.0);
    nodes[(size_t)i] = z;
    weights[(size_t)i] = 2.0 / ((1.0 - z * z) * dp * dp);
  }
}

// c_l(p', p) = 2 pi int_{-1}^{1} q^2/(q^2 + mu^2) P_l(x) dx, q^2 =
// p'^2 + p^2 - 2 p' p x: the l-th central angular projection
// (l = 0, 1, 2) used as an independent quadrature reference.
double centralProjection(int l, double pp, double p, double mu2) {
  std::vector<double> x, w;
  gaussLegendre1D(200, x, w);
  double sum = 0.0;
  for (int n = 0; n < (int)x.size(); ++n) {
    const double q2 = pp * pp + p * p - 2.0 * pp * p * x[(size_t)n];
    const double f = q2 / (q2 + mu2);
    double pl = 1.0;
    if (l == 1)
      pl = x[(size_t)n];
    else if (l == 2)
      pl = 0.5 * (3.0 * x[(size_t)n] * x[(size_t)n] - 1.0);
    sum += w[(size_t)n] * f * pl;
  }
  return 2.0 * kPi * sum;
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
        const double p3 = contacts.cp0MevFm5 * pp * p * ff;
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
    // Central part: diagonal in l (zero SD/DS); the l=0 diagonal equals the
    // closed form, and the l=2 diagonal (D3D1) is its c_2 projection (fixed
    // in R30: the earlier table left central.d3d1 zero and subtracted the
    // l=0 singlet from the tensor D3D1 block).
    CHECK(maxAbs(central.sd) < 1e-13 * maxAbs(both.s1s0));
    CHECK(maxAbs(central.ds) < 1e-13 * maxAbs(both.s1s0));
    CHECK(maxAbs(central.d3d1) > 1e-3 * maxAbs(both.d3d1));
    {
      auto sum = [&](const std::vector<double> &a,
                     const std::vector<double> &b) {
        std::vector<double> out(a.size());
        for (size_t k = 0; k < a.size(); ++k)
          out[k] = a[k] + b[k];
        return out;
      };
      const double split =
          std::max({relDiff(sum(central.s1s0, tensor.s1s0), both.s1s0),
                    relDiff(sum(central.s3s1, tensor.s3s1), both.s3s1),
                    relDiff(sum(central.sd, tensor.sd), both.sd),
                    relDiff(sum(central.ds, tensor.ds), both.ds),
                    relDiff(sum(central.d3d1, tensor.d3d1), both.d3d1)});
      // Independent 1D quadrature: central_d3d1 / singlet = c_2 / c_0.
      const double mu2 = std::pow(opeConstants.mpiMev / reg2.hbarC, 2);
      double maxRatio = 0.0;
      for (const auto &ij :
           std::vector<std::pair<int, int>>{{2, 5}, {6, 9}, {10, 4}}) {
        const size_t k = (size_t)ij.first * np + ij.second;
        const double want =
            centralProjection(2, grid.p[ij.first], grid.p[ij.second], mu2) /
            centralProjection(0, grid.p[ij.first], grid.p[ij.second], mu2);
        maxRatio = std::max(maxRatio,
                            std::fabs(central.d3d1[k] / both.s1s0[k] - want) /
                                std::fabs(want));
      }
      std::printf("  OPE part split (central + tensor == both): rel %.3e, "
                  "central D3D1/singlet vs 1D quadrature rel %.3e\n",
                  split, maxRatio);
      CHECK(split < 1e-12);
      CHECK(maxRatio < 1e-9);
    }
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

  // 2b. General channel projection eftOpeChannelBlocks (P4a-4): the
  //     standard channels reproduce eftOpeTable; the extra partial waves
  //     (1P1, 3P1, 3P2-3F2, 1D2, 3D2, 3D3-3G3) obey Hermiticity, l-diagonal
  //     central parts, spin selection rules and the 1D central ratios.
  {
    auto pick = [](const std::vector<EftOpeChannelBlock> &blocks, int lp, int l,
                   int s, int j, int t) -> const std::vector<double> * {
      for (const EftOpeChannelBlock &b : blocks)
        if (b.lp == lp && b.l == l && b.s == s && b.j == j && b.t == t)
          return &b.values;
      return nullptr;
    };
    const std::vector<PairChannel> stdCh = {{0, 0, 0, 1}, {0, 1, 1, 0}};
    const auto stdBoth = eftOpeChannelBlocks(grid, opeConstants, reg2, stdCh,
                                             EftOpePart::Both, 16);
    const auto stdCentral = eftOpeChannelBlocks(grid, opeConstants, reg2, stdCh,
                                                EftOpePart::Central, 16);
    const NNTable both =
        eftOpeTable(grid, opeConstants, reg2, EftOpePart::Both, 16);
    CHECK(stdBoth.size() == 5);
    CHECK(relDiff(*pick(stdBoth, 0, 0, 0, 0, 1), both.s1s0) < 1e-14);
    CHECK(relDiff(*pick(stdBoth, 0, 0, 1, 1, 0), both.s3s1) < 1e-14);
    CHECK(relDiff(*pick(stdBoth, 0, 2, 1, 1, 0), both.sd) < 1e-14);
    CHECK(relDiff(*pick(stdBoth, 2, 0, 1, 1, 0), both.ds) < 1e-14);
    CHECK(relDiff(*pick(stdBoth, 2, 2, 1, 1, 0), both.d3d1) < 1e-14);

    const std::vector<PairChannel> extra = {
        {1, 0, 1, 0}, // 1P1
        {1, 1, 0, 1}, // 3P0
        {1, 1, 1, 1}, // 3P1
        {1, 1, 2, 1}, // 3P2-3F2
        {2, 0, 2, 1}, // 1D2
        {2, 1, 2, 0}, // 3D2
        {2, 1, 3, 0}, // 3D3-3G3
    };
    const auto eBoth = eftOpeChannelBlocks(grid, opeConstants, reg2, extra,
                                           EftOpePart::Both, 16);
    const auto eCentral = eftOpeChannelBlocks(grid, opeConstants, reg2, extra,
                                              EftOpePart::Central, 16);
    const auto eTensor = eftOpeChannelBlocks(grid, opeConstants, reg2, extra,
                                             EftOpePart::Tensor, 16);
    CHECK(eBoth.size() == 13); // 1+1+1+4+1+1+4
    double herm = 0.0, diagSym = 0.0;
    auto checkHermitianPair = [&](int lp, int l, int s, int j, int t) {
      const std::vector<double> *b = pick(eBoth, lp, l, s, j, t);
      const std::vector<double> *a = pick(eBoth, l, lp, s, j, t);
      CHECK(b != nullptr && a != nullptr);
      if (!a || !b)
        return;
      const double scale = std::max(maxAbs(*a), 1e-30);
      double d = 0.0;
      for (int i = 0; i < np; ++i)
        for (int k = 0; k < np; ++k)
          d = std::max(d, std::fabs((*b)[(size_t)i * np + k] -
                                    (*a)[(size_t)k * np + i]));
      herm = std::max(herm, d / scale);
    };
    auto checkSymmetric = [&](int lp, int l, int s, int j, int t) {
      const std::vector<double> *b = pick(eBoth, lp, l, s, j, t);
      CHECK(b != nullptr);
      if (!b)
        return;
      const double scale = std::max(maxAbs(*b), 1e-30);
      double d = 0.0;
      for (int i = 0; i < np; ++i)
        for (int k = 0; k < np; ++k)
          d = std::max(d, std::fabs((*b)[(size_t)i * np + k] -
                                    (*b)[(size_t)k * np + i]));
      diagSym = std::max(diagSym, d / scale);
    };
    // Coupled channels (Hermiticity across components) and diagonals.
    checkHermitianPair(1, 3, 1, 2, 1);
    checkHermitianPair(2, 4, 1, 3, 0);
    checkSymmetric(1, 1, 1, 2, 1);
    checkSymmetric(3, 3, 1, 2, 1);
    checkSymmetric(2, 2, 1, 3, 0);
    checkSymmetric(4, 4, 1, 3, 0);
    checkSymmetric(2, 2, 1, 2, 0);
    checkSymmetric(1, 1, 1, 1, 1);
    checkSymmetric(1, 1, 1, 0, 1);
    checkSymmetric(1, 1, 0, 1, 0);
    checkSymmetric(2, 2, 0, 2, 1);
    // Both == Central + Tensor block by block.
    double split = 0.0;
    for (size_t k = 0; k < eBoth.size(); ++k) {
      const auto &b = eBoth[k];
      const auto *c = pick(eCentral, b.lp, b.l, b.s, b.j, b.t);
      const auto *t = pick(eTensor, b.lp, b.l, b.s, b.j, b.t);
      CHECK(c != nullptr && t != nullptr);
      if (!c || !t)
        continue;
      std::vector<double> sum(c->size());
      for (size_t z = 0; z < sum.size(); ++z)
        sum[z] = (*c)[z] + (*t)[z];
      split = std::max(split, relDiff(sum, b.values));
    }
    // Selection rules: the spin tensor vanishes in s=0 channels, and the
    // tensor part has no l=0 diagonal; 3P0 is uncoupled with a nonzero
    // tensor diagonal (the {1 1 0; 1 1 2} 6j is +1/3).
    for (const auto &key : std::vector<std::tuple<int, int, int, int, int>>{
             {1, 1, 0, 1, 0}, {2, 2, 0, 2, 1}}) {
      const auto *t =
          pick(eTensor, std::get<0>(key), std::get<1>(key), std::get<2>(key),
               std::get<3>(key), std::get<4>(key));
      CHECK(t != nullptr && maxAbs(*t) == 0.0);
    }
    const double tensorP0 = pick(eTensor, 1, 1, 1, 0, 1)
                                ? maxAbs(*pick(eTensor, 1, 1, 1, 0, 1))
                                : 1.0;
    const double bothP0 =
        pick(eBoth, 1, 1, 1, 0, 1) ? maxAbs(*pick(eBoth, 1, 1, 1, 0, 1)) : 0.0;
    // Central l diagonals are j-independent: D3D1 central == 3D2 central,
    // and 3P0 == 3P1 == 3P2 (l=1) central.
    auto relTo = [&](const std::vector<EftOpeChannelBlock> &blocks, int lp,
                     int l, int s, int j, int t,
                     const std::vector<double> &ref) {
      const std::vector<double> *b = pick(blocks, lp, l, s, j, t);
      CHECK(b != nullptr);
      return b ? relDiff(*b, ref) : 1.0;
    };
    const std::vector<double> *cenD3D1Ptr = pick(stdCentral, 2, 2, 1, 1, 0);
    CHECK(cenD3D1Ptr != nullptr);
    const std::vector<double> cenD3D1 =
        cenD3D1Ptr ? *cenD3D1Ptr : std::vector<double>();
    const std::vector<double> &cenP0 = *pick(eCentral, 1, 1, 1, 0, 1);
    const double cenMatch = std::max({relTo(eCentral, 2, 2, 1, 2, 0, cenD3D1),
                                      relTo(eCentral, 1, 1, 1, 1, 1, cenP0),
                                      relTo(eCentral, 1, 1, 1, 2, 1, cenP0)});
    // The single-channel tensor diagonals are nonzero (3D2, 3D3, 3P1) and
    // the coupled off-diagonal blocks are nonzero (3P2-3F2, 3D3-3G3).
    const double tD2 = maxAbs(*pick(eTensor, 2, 2, 1, 2, 0));
    const double tD3 = maxAbs(*pick(eTensor, 2, 2, 1, 3, 0));
    const double tP1 = maxAbs(*pick(eTensor, 1, 1, 1, 1, 1));
    const double bP2F2 = maxAbs(*pick(eBoth, 1, 3, 1, 2, 1));
    const double bD3G3 = maxAbs(*pick(eBoth, 2, 4, 1, 3, 0));
    // 1P1 central ratio: central_1P1 / singlet = -3 c_1 / c_0.
    const double mu2 = std::pow(opeConstants.mpiMev / reg2.hbarC, 2);
    const std::vector<double> *c1P1 = pick(eCentral, 1, 1, 0, 1, 0);
    CHECK(c1P1 != nullptr);
    double maxP1Ratio = 0.0;
    if (c1P1) {
      for (const auto &ij :
           std::vector<std::pair<int, int>>{{2, 5}, {6, 9}, {10, 4}}) {
        const size_t k = (size_t)ij.first * np + ij.second;
        const double want =
            -3.0 *
            centralProjection(1, grid.p[ij.first], grid.p[ij.second], mu2) /
            centralProjection(0, grid.p[ij.first], grid.p[ij.second], mu2);
        maxP1Ratio =
            std::max(maxP1Ratio, std::fabs((*c1P1)[k] / both.s1s0[k] - want) /
                                     std::fabs(want));
      }
    }
    std::printf("  extra channels: 13 blocks, Hermiticity %.2e, symmetry "
                "%.2e, split %.2e, central j-match %.2e, 1P1 ratio %.2e; "
                "|T 3D2| %.3e |T 3D3| %.3e |T 3P1| %.3e |3P2-3F2| %.3e "
                "|3D3-3G3| %.3e, |T 3P0|/|3P0| %.2e\n",
                herm, diagSym, split, cenMatch, maxP1Ratio, tD2, tD3, tP1,
                bP2F2, bD3G3, tensorP0 / std::max(bothP0, 1e-30));
    CHECK(herm < 1e-12);
    CHECK(diagSym < 1e-12);
    CHECK(split < 1e-12);
    CHECK(cenMatch < 1e-12);
    CHECK(maxP1Ratio < 1e-9);
    CHECK(tD2 > 1e-4 * maxAbs(both.s3s1));
    CHECK(tD3 > 1e-6 * maxAbs(both.s3s1));
    CHECK(tP1 > 1e-4 * maxAbs(both.s3s1));
    CHECK(bP2F2 > 1e-4 * maxAbs(both.s3s1));
    CHECK(bD3G3 > 1e-4 * maxAbs(both.s3s1));
    CHECK(tensorP0 > 1e-3 * bothP0);
    // Angular convergence of a high-l coupled channel on a small grid.
    const RadialGrid small = glTailGrid(4, 2, 8.0);
    const std::vector<PairChannel> convCh = {{2, 1, 2, 0}, {2, 1, 3, 0}};
    const auto c8 = eftOpeChannelBlocks(small, opeConstants, reg2, convCh,
                                        EftOpePart::Both, 8);
    const auto c16 = eftOpeChannelBlocks(small, opeConstants, reg2, convCh,
                                         EftOpePart::Both, 16);
    const auto c20 = eftOpeChannelBlocks(small, opeConstants, reg2, convCh,
                                         EftOpePart::Both, 20);
    double d8 = 0.0, d16 = 0.0;
    for (size_t k = 0; k < c8.size(); ++k) {
      d8 = std::max(d8, relDiff(c8[k].values, c16[k].values));
      d16 = std::max(d16, relDiff(c16[k].values, c20[k].values));
    }
    std::printf("  extra-channel angular convergence: order 8 vs 16 %.3e, "
                "16 vs 20 %.3e\n",
                d8, d16);
    CHECK(d16 < 1e-7);
    CHECK(d8 < 1e-3);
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

  // 4c. Committed channel-complete OPE table (fdv2 ppi family order 1
  //     with zero contacts, gaussian4, Lambda 600 MeV, 9 channels): the
  //     analytic projection matches every block; manifest and findBlock.
  {
    const std::filesystem::path path =
        std::filesystem::path(GAUSSCODE_SOURCE_DIR) /
        "cpp/tests/fixtures/nn/ope_600_all.txt";
    const NNTable producer = readNNTable(path.string());
    CHECK(producer.channels ==
          "1S0 3S1-3D1 1P1 3P0 3P1 3P2-3F2 1D2 3D2 3D3-3G3");
    CHECK(producer.pw.size() == 12);
    CHECK(producer.findBlock(0, 0, 0, 0, 1) == &producer.s1s0);
    CHECK(producer.findBlock(0, 0, 1, 1, 0) == &producer.s3s1);
    CHECK(producer.findBlock(2, 2, 1, 1, 0) == &producer.d3d1);
    CHECK(producer.findBlock(1, 1, 1, 0, 1) == &producer.p30);
    CHECK(producer.findBlock(3, 3, 1, 3, 1) == nullptr);
    RadialGrid pgrid;
    pgrid.p = producer.p;
    pgrid.w = producer.w;
    const std::vector<PairChannel> chs = {
        {0, 0, 0, 1}, {0, 1, 1, 0}, {1, 0, 1, 0}, {1, 1, 0, 1}, {1, 1, 1, 1},
        {1, 1, 2, 1}, {2, 0, 2, 1}, {2, 1, 2, 0}, {2, 1, 3, 0}};
    const auto blocks = eftOpeChannelBlocks(pgrid, opeConstants, reg4, chs,
                                            EftOpePart::Both, 16);
    CHECK(blocks.size() == 18);
    double worst = 0.0;
    int missing = 0;
    for (const EftOpeChannelBlock &b : blocks) {
      const std::vector<double> *p =
          producer.findBlock(b.lp, b.l, b.s, b.j, b.t);
      if (!p) {
        ++missing;
        continue;
      }
      worst = std::max(worst, relDiff(*p, b.values));
    }
    std::printf("  committed channel-complete OPE table: 18 blocks, worst "
                "rel %.3e (order 16, producer projection)\n",
                worst);
    CHECK(missing == 0);
    CHECK(worst < 1e-6);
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
    // The Central OPE table must be writable without clearing blocks: its
    // SD/DS blocks are analytically zero and D3D1 remains the central
    // diagonal l=2 block.
    const NNTable opeCentral =
        eftOpeTable(grid, EftOpeConstants{}, reg2, EftOpePart::Central, 12);
    double centralOff = 0.0;
    for (double v : opeCentral.sd)
      centralOff = std::max(centralOff, std::fabs(v));
    for (double v : opeCentral.ds)
      centralOff = std::max(centralOff, std::fabs(v));
    CHECK(centralOff == 0.0);
    writeNNTable(tmp.string(), opeCentral);
    const NNTable centralBack = readNNTable(tmp.string());
    CHECK(relDiff(centralBack.s1s0, opeCentral.s1s0) == 0.0);
    CHECK(relDiff(centralBack.d3d1, opeCentral.d3d1) == 0.0);
    CHECK(relDiff(centralBack.sd, opeCentral.sd) == 0.0);
    std::filesystem::remove(tmp);
  }
  return gausscode_test::finish("TestEftOperators");
}
