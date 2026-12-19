// P5-1 pair-level EFT operators for the Y-projected NNTable convention:
// the four derivative contacts ([eq:derivative-contacts]) and static OPE
// ([eq:ope-momentum]) with the separable Gaussian leg regulator
// ([eq:gaussian-leg-regulator]). The OPE partial-wave blocks are projected
// directly by angular quadrature onto coupled spin-angular harmonics
// (CG_FewBody [eq:nn2b-adapter]); the general channel projection of
// eftOpeChannelBlocks is CG_FewBody [eq:ope-partial-waves].
#include "gausscode/EftOperators.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

#include "gausscode/Angular.h"

namespace gausscode {

namespace {

constexpr double kPi = 3.14159265358979323846264338327950288;
using Complex = std::complex<double>;
using SpinVector = std::array<Complex, 4>;

void validateGrid(const RadialGrid &grid) {
  const int np = (int)grid.p.size();
  if (np < 1 || (int)grid.w.size() != np)
    throw std::invalid_argument("EFT table: inconsistent radial grid");
  for (int i = 0; i < np; ++i)
    if (!(std::isfinite(grid.p[i]) && std::isfinite(grid.w[i]) &&
          grid.p[i] > 0.0 && grid.w[i] > 0.0))
      throw std::invalid_argument("EFT table: invalid radial grid");
}

void validateRegulator(const EftRegulator &regulator) {
  if (!(std::isfinite(regulator.lambdaMev) && regulator.lambdaMev > 0.0) ||
      !(std::isfinite(regulator.hbarC) && regulator.hbarC > 0.0) ||
      regulator.power < 1)
    throw std::invalid_argument(
        "EFT regulator: invalid Lambda, hbarC or power");
}

// Gauss-Legendre nodes and weights on [-1, 1] (Newton iteration).
void gaussLegendre(int n, std::vector<double> &nodes,
                   std::vector<double> &weights) {
  if (n < 1)
    throw std::invalid_argument("gaussLegendre: order must be positive");
  nodes.resize(n);
  weights.resize(n);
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
      const double zNew = z - p1 / dp;
      if (std::fabs(zNew - z) < 1e-15) {
        z = zNew;
        break;
      }
      z = zNew;
    }
    // P_n and P_n' at the converged root give the weight.
    double p1 = 1.0, p2 = 0.0;
    for (int j = 1; j <= n; ++j) {
      const double p3 = p2;
      p2 = p1;
      p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
    }
    const double dp = n * (z * p1 - p2) / (z * z - 1.0);
    nodes[i] = z;
    weights[i] = 2.0 / ((1.0 - z * z) * dp * dp);
  }
}

// Complex spherical harmonic Y_{lm}(u) evaluated from a unit vector u
// (Cartesian components) as a polynomial, l <= 2, Condon-Shortley phase.
Complex sphericalHarmonic(int l, int m, const double *u) {
  if (l == 0) {
    if (m != 0)
      throw std::invalid_argument("sphericalHarmonic: bad m");
    return Complex(1.0 / std::sqrt(4.0 * kPi), 0.0);
  }
  const Complex up(u[0], u[1]);
  const Complex um(u[0], -u[1]);
  if (l == 1) {
    if (m == 0)
      return Complex(std::sqrt(3.0 / (4.0 * kPi)) * u[2], 0.0);
    if (m == 1)
      return -std::sqrt(3.0 / (8.0 * kPi)) * up;
    if (m == -1)
      return std::sqrt(3.0 / (8.0 * kPi)) * um;
  }
  if (l == 2) {
    if (m == 0)
      return Complex(std::sqrt(5.0 / (16.0 * kPi)) * (3.0 * u[2] * u[2] - 1.0),
                     0.0);
    if (m == 1)
      return -std::sqrt(15.0 / (8.0 * kPi)) * u[2] * up;
    if (m == -1)
      return std::sqrt(15.0 / (8.0 * kPi)) * u[2] * um;
    if (m == 2)
      return std::sqrt(15.0 / (32.0 * kPi)) * up * up;
    if (m == -2)
      return std::sqrt(15.0 / (32.0 * kPi)) * um * um;
  }
  if (l >= 3 && l <= 8) {
    if (std::abs(m) > l)
      throw std::invalid_argument("sphericalHarmonic: bad m");
    // Associated Legendre P_l^m(cos theta) with the Condon-Shortley phase;
    // spherical coordinates of the unit vector u.
    const double z = std::max(-1.0, std::min(1.0, u[2]));
    const double sinTheta = std::sqrt(std::max(0.0, 1.0 - z * z));
    const int am = std::abs(m);
    double pmm = 1.0;
    for (int k = 1; k <= am; ++k)
      pmm *= -(2.0 * k - 1.0) * sinTheta;
    double plm = 0.0;
    if (l == am) {
      plm = pmm;
    } else {
      double prev = pmm;
      double cur = z * (2.0 * am + 1.0) * pmm;
      for (int ll = am + 2; ll <= l; ++ll) {
        const double next =
            ((2.0 * ll - 1.0) * z * cur - (ll + am - 1.0) * prev) /
            (double)(ll - am);
        prev = cur;
        cur = next;
      }
      plm = cur;
    }
    double fact = 1.0; // (l - am)! / (l + am)!
    for (int k = l - am + 1; k <= l + am; ++k)
      fact /= (double)k;
    const double norm = std::sqrt((2.0 * l + 1.0) / (4.0 * kPi) * fact);
    const double amp = norm * plm;
    const double phi = std::atan2(u[1], u[0]);
    const Complex val = Complex(amp * std::cos((double)m * phi),
                                amp * std::sin((double)m * phi));
    return m < 0 ? (am % 2 ? -std::conj(val) : std::conj(val)) : val;
  }
  throw std::invalid_argument("sphericalHarmonic: unsupported l or m");
}

// Spin state of two spin-1/2 particles coupled to s and m_s in the product
// basis {up up, up down, down up, down down} (CG_FewBody [eq:internal-basis]
// two-nucleon coupling).
SpinVector spinVector(int s, int twoMs) {
  const double r2 = 1.0 / std::sqrt(2.0);
  SpinVector v{};
  if (s == 0 && twoMs == 0) {
    v[1] = r2;
    v[2] = -r2;
    return v;
  }
  if (s == 1) {
    if (twoMs == 2)
      v[0] = 1.0;
    else if (twoMs == 0) {
      v[1] = r2;
      v[2] = r2;
    } else if (twoMs == -2)
      v[3] = 1.0;
    else
      throw std::invalid_argument("spinVector: invalid twoMs");
    return v;
  }
  throw std::invalid_argument("spinVector: invalid two-nucleon spin");
}

// Coupled spin-angular state Y^{jm}_{ls} at the highest weight m = j:
// sum_{m_l m_s} <l m_l s m_s | j j> Y_{l m_l} chi_{s m_s}.
struct CoupledState {
  int l{0};
  std::vector<int> m;
  std::vector<double> cg;
  std::vector<SpinVector> spin;
};

CoupledState buildCoupledState(int l, int s, int j) {
  if (l < 0 || l > 8 || (s != 0 && s != 1) || j < 0)
    throw std::invalid_argument("coupledState: unsupported quantum numbers");
  if (j < std::abs(l - s) || j > l + s)
    throw std::invalid_argument("coupledState: triangle violation");
  CoupledState out;
  out.l = l;
  const int twoM = 2 * j;
  for (int twoMs = -2 * s; twoMs <= 2 * s; twoMs += 2) {
    const int twoMl = twoM - twoMs;
    if (std::abs(twoMl) > 2 * l)
      continue;
    const double cg = clebschGordan(2 * l, 2 * s, twoMl, twoMs, 2 * j, twoM);
    if (cg == 0.0)
      continue;
    out.m.push_back(twoMl / 2);
    out.cg.push_back(cg);
    out.spin.push_back(spinVector(s, twoMs));
  }
  return out;
}

SpinVector evalCoupled(const CoupledState &state, const double *u) {
  SpinVector out{};
  for (size_t t = 0; t < state.cg.size(); ++t) {
    const Complex y = sphericalHarmonic(state.l, state.m[t], u);
    const Complex f = state.cg[t] * y;
    for (int b = 0; b < 4; ++b)
      out[b] += f * state.spin[t][b];
  }
  return out;
}

// Product-basis matrix elements of the OPE spin operator
// (sigma_1.q)(sigma_2.q) and its central q^2 sigma_1.sigma_2/3 part.
void opeSpinMatrices(const double *q, double q2, EftOpePart part,
                     Complex out[4][4]) {
  // sigma . q in the single-particle basis {up, down}.
  Complex s[2][2];
  s[0][0] = Complex(q[2], 0.0);
  s[0][1] = Complex(q[0], -q[1]);
  s[1][0] = Complex(q[0], q[1]);
  s[1][1] = Complex(-q[2], 0.0);
  const double centralWeight = q2 / 3.0;
  for (int i1 = 0; i1 < 2; ++i1)
    for (int i2 = 0; i2 < 2; ++i2) {
      const int a = 2 * i1 + i2;
      for (int j1 = 0; j1 < 2; ++j1)
        for (int j2 = 0; j2 < 2; ++j2) {
          const int b = 2 * j1 + j2;
          const Complex full = s[i1][j1] * s[i2][j2];
          // sigma_1.sigma_2 = 2 P_12 - I in the product basis.
          const int swapped = 2 * i2 + i1;
          const Complex sigmaDot =
              Complex((b == swapped ? 2.0 : 0.0) - (a == b ? 1.0 : 0.0), 0.0);
          const Complex central = centralWeight * sigmaDot;
          if (part == EftOpePart::Both)
            out[a][b] = full;
          else if (part == EftOpePart::Central)
            out[a][b] = central;
          else
            out[a][b] = full - central;
        }
    }
}

Complex contract(const SpinVector &bra, const Complex m[4][4],
                 const SpinVector &ket) {
  Complex sum(0.0, 0.0);
  for (int a = 0; a < 4; ++a) {
    Complex row(0.0, 0.0);
    for (int b = 0; b < 4; ++b)
      row += m[a][b] * ket[b];
    sum += std::conj(bra[a]) * row;
  }
  return sum;
}

struct AngularNode {
  double dirBra[3]{}, dirKet[3]{};
  double weight{0.0};
};

// Quadrature nodes of the two angular integrals in the variables
//   x = cos(theta) of the ket direction p_hat,
//   y = cos(gamma) with gamma the angle between p_hat' and p_hat,
//   phi_r the azimuth of p_hat' around p_hat.
// The scalar kernel 1/(q^2 + mu^2) depends only on y, so the Gauss-Legendre
// mesh in y resolves its peak even at large p' p; the common azimuth of
// both directions is integrated analytically (factor 2 pi). The x and
// phi_r integrals are smooth polynomials in the unit-vector components.
std::vector<AngularNode> buildAngularNodes(int order) {
  if (order < 4)
    throw std::invalid_argument("eftOpeTable: angularOrder must be >= 4");
  // x: order nodes; gamma: 3*order nodes; phi_r: order trapezoid nodes.
  std::vector<double> xn, xw, yn, yw;
  gaussLegendre(order, xn, xw);
  gaussLegendre(3 * order, yn, yw);
  const int nphi = order;
  std::vector<AngularNode> nodes;
  nodes.reserve((size_t)order * 3 * order * nphi);
  for (int ix = 0; ix < order; ++ix)
    for (int iy = 0; iy < 3 * order; ++iy)
      for (int ip = 0; ip < nphi; ++ip) {
        const double x = xn[ix]; // cos(theta)
        const double y = yn[iy]; // cos(gamma)
        const double phi = 2.0 * kPi * ip / nphi;
        const double sinTheta = std::sqrt(std::max(0.0, 1.0 - x * x));
        const double sinGamma = std::sqrt(std::max(0.0, 1.0 - y * y));
        // Ket direction p_hat in the xz plane; e_theta and e_phi frames.
        AngularNode node;
        node.dirKet[0] = sinTheta;
        node.dirKet[1] = 0.0;
        node.dirKet[2] = x;
        const double cg = std::cos(phi), sg = std::sin(phi);
        // p_hat' = y p_hat + sin(gamma)(cos(phi) e_theta + sin(phi) e_phi)
        // with e_theta = (cos(theta), 0, -sin(theta)), e_phi = (0, 1, 0).
        node.dirBra[0] = y * sinTheta + sinGamma * cg * x;
        node.dirBra[1] = sinGamma * sg;
        node.dirBra[2] = y * x - sinGamma * cg * sinTheta;
        // w_x w_y (2 pi / nphi) times the 2 pi common-azimuth integral.
        node.weight = xw[ix] * yw[iy] * (2.0 * kPi / nphi) * 2.0 * kPi;
        nodes.push_back(node);
      }
  return nodes;
}

// Closed-form 1S0 (singlet) OPE projection:
//   |pref| 2 pi f(p') f(p) [2 - mu^2/(2 p' p)
//   ln(((p'+p)^2+mu^2)/((p'-p)^2+mu^2))].
double opeSingletBlock(double pp, double p, const EftOpeConstants &constants,
                       const EftRegulator &regulator, double fBra,
                       double fKet) {
  const double hbarC = regulator.hbarC;
  const double mu = constants.mpiMev / hbarC;
  const double mu2 = mu * mu;
  const double logRatio =
      std::log(((pp + p) * (pp + p) + mu2) / ((pp - p) * (pp - p) + mu2));
  const double bracket = 2.0 - mu2 / (2.0 * pp * p) * logRatio;
  const double prefAbs = std::pow(hbarC, 3) / std::pow(2.0 * kPi, 3) *
                         constants.gA * constants.gA /
                         (4.0 * constants.fpiMev * constants.fpiMev);
  return prefAbs * 2.0 * kPi * bracket * fBra * fKet;
}

} // namespace

double eftRegulatorFactor(double pFm, const EftRegulator &regulator) {
  validateRegulator(regulator);
  if (!std::isfinite(pFm) || pFm < 0.0)
    throw std::invalid_argument("eftRegulatorFactor: invalid momentum");
  const double ratio = pFm / regulator.lambdaFm();
  return std::exp(-std::pow(ratio, regulator.power));
}

NNTable eftContactTable(const RadialGrid &grid,
                        const EftContactCoefficients &coeff,
                        const EftRegulator &regulator) {
  validateGrid(grid);
  validateRegulator(regulator);
  for (double c :
       {coeff.c2sMevFm5, coeff.c2tMevFm5, coeff.cp0MevFm5, coeff.c2sdMevFm5})
    if (!std::isfinite(c))
      throw std::invalid_argument("EFT contacts: non-finite coefficient");
  const int np = (int)grid.p.size();
  const size_t nn = (size_t)np * np;
  std::vector<double> f(np);
  for (int i = 0; i < np; ++i)
    f[i] = eftRegulatorFactor(grid.p[i], regulator);
  NNTable table;
  table.p = grid.p;
  table.w = grid.w;
  table.s1s0.assign(nn, 0.0);
  table.s3s1.assign(nn, 0.0);
  table.p30.assign(nn, 0.0);
  table.sd.assign(nn, 0.0);
  table.ds.assign(nn, 0.0);
  table.d3d1.assign(nn, 0.0);
  for (int i = 0; i < np; ++i) {
    const double pp = grid.p[i];
    for (int j = 0; j < np; ++j) {
      const double p = grid.p[j];
      const double ff = f[i] * f[j];
      const size_t ij = (size_t)i * np + j;
      table.s1s0[ij] = coeff.c2sMevFm5 * (pp * pp + p * p) * ff;
      table.s3s1[ij] = coeff.c2tMevFm5 * (pp * pp + p * p) * ff;
      table.p30[ij] = coeff.cp0MevFm5 * pp * p * ff;
      // Lyu et al. signs: 3S1 <- 3D1 carries -C2SD p^2 (ket momentum),
      // 3D1 <- 3S1 carries -C2SD p'^2 (bra momentum).
      table.sd[ij] = -coeff.c2sdMevFm5 * p * p * ff;
      table.ds[ij] = -coeff.c2sdMevFm5 * pp * pp * ff;
    }
  }
  table.preset = "analytic-contacts";
  table.order = 1;
  table.producer = "gausscode-analytic";
  table.regulator = "gaussian" + std::to_string(regulator.power);
  table.lambdaRegMev = regulator.lambdaMev;
  table.hbarC = regulator.hbarC;
  return table;
}

std::vector<EftOpeChannelBlock>
eftOpeChannelBlocks(const RadialGrid &grid, const EftOpeConstants &constants,
                    const EftRegulator &regulator,
                    const std::vector<PairChannel> &channels, EftOpePart part,
                    int angularOrder) {
  validateGrid(grid);
  validateRegulator(regulator);
  if (!(std::isfinite(constants.gA) && std::isfinite(constants.fpiMev) &&
        constants.fpiMev > 0.0 && std::isfinite(constants.mpiMev) &&
        constants.mpiMev > 0.0))
    throw std::invalid_argument("EFT OPE: invalid constants");
  if (channels.empty())
    throw std::invalid_argument("EFT OPE: empty channel list");

  // Canonical pair components (smaller l first) of each requested channel.
  struct ChanSpec {
    int s{0}, j{0}, t{0};
    std::vector<int> ls;
  };
  std::vector<ChanSpec> specs;
  for (const PairChannel &ch : channels) {
    validatePairChannel(ch);
    if (ch.l > 8)
      throw std::invalid_argument("EFT OPE: pair orbital l above 8");
    int partner = -1;
    if (ch.l >= 2) {
      const int lp = ch.l - 2;
      if (std::abs(lp - ch.s) <= ch.j && ch.j <= lp + ch.s)
        partner = lp;
    }
    if (partner < 0) {
      const int lp = ch.l + 2;
      if (std::abs(lp - ch.s) <= ch.j && ch.j <= lp + ch.s)
        partner = lp;
    }
    ChanSpec spec;
    spec.s = ch.s;
    spec.j = ch.j;
    spec.t = ch.t;
    if (partner >= 0 && partner < ch.l)
      spec.ls = {partner, ch.l};
    else if (partner >= 0)
      spec.ls = {ch.l, partner};
    else
      spec.ls = {ch.l};
    specs.push_back(spec);
  }

  // Distinct coupled spin-angular states Y^{jm}_{ls} at m = j.
  struct StateRef {
    int l{0}, s{0}, j{0};
  };
  std::vector<StateRef> stateRefs;
  auto stateOf = [&](int l, int s, int j) {
    for (size_t k = 0; k < stateRefs.size(); ++k)
      if (stateRefs[k].l == l && stateRefs[k].s == s && stateRefs[k].j == j)
        return (int)k;
    stateRefs.push_back({l, s, j});
    return (int)stateRefs.size() - 1;
  };
  for (const ChanSpec &spec : specs)
    for (int l : spec.ls)
      (void)stateOf(l, spec.s, spec.j);

  const int np = (int)grid.p.size();
  const size_t nn = (size_t)np * np;
  const double hbarC = regulator.hbarC;
  const double mu = constants.mpiMev / hbarC;
  const double mu2 = mu * mu;
  // -(hbar c)^3/(2 pi)^3 * gA^2/(4 fpi^2) in MeV fm^3.
  const double pref = -std::pow(hbarC, 3) / std::pow(2.0 * kPi, 3) *
                      constants.gA * constants.gA /
                      (4.0 * constants.fpiMev * constants.fpiMev);
  std::vector<double> f((size_t)np);
  for (int i = 0; i < np; ++i)
    f[(size_t)i] = eftRegulatorFactor(grid.p[i], regulator);

  // Output blocks and their accumulation mode.
  struct QuadBlock {
    size_t outIndex{0};
    int braState{0}, ketState{0};
    double tauTau{0.0};
  };
  std::vector<EftOpeChannelBlock> out;
  std::vector<QuadBlock> quadBlocks;
  bool needQuadrature = false;
  for (const ChanSpec &spec : specs) {
    const int nc = (int)spec.ls.size();
    const double tauTau = spec.t == 1 ? 1.0 : -3.0;
    for (int a = 0; a < nc; ++a)
      for (int b = 0; b < nc; ++b) {
        const int lp = spec.ls[(size_t)a], l = spec.ls[(size_t)b];
        EftOpeChannelBlock blk;
        blk.lp = lp;
        blk.l = l;
        blk.s = spec.s;
        blk.j = spec.j;
        blk.t = spec.t;
        blk.values.assign(nn, 0.0);
        const size_t index = out.size();
        out.push_back(std::move(blk));
        if (part == EftOpePart::Tensor &&
            (spec.s == 0 || (lp == 0 && l == 0))) {
          // The tensor operator is pure rank two in the pair spin: zero in
          // s=0, and the l=0 diagonal equals its central (closed-form)
          // value.
          continue;
        }
        if (part == EftOpePart::Central && lp != l) {
          // (q^2/3) sigma.sigma is diagonal in the pair orbital momentum;
          // skipping the off-diagonal channels avoids quadrature noise in
          // the analytically zero SD/DS blocks.
          continue;
        }
        if (part != EftOpePart::Tensor && lp == 0 && l == 0) {
          for (int i = 0; i < np; ++i)
            for (int j = 0; j < np; ++j)
              out[index].values[(size_t)i * np + j] =
                  opeSingletBlock(grid.p[i], grid.p[j], constants, regulator,
                                  f[(size_t)i], f[(size_t)j]);
          continue;
        }
        needQuadrature = true;
        quadBlocks.push_back({index, stateOf(lp, spec.s, spec.j),
                              stateOf(l, spec.s, spec.j), tauTau});
      }
  }

  if (needQuadrature) {
    const std::vector<AngularNode> nodes = buildAngularNodes(angularOrder);
    const int nNodes = (int)nodes.size();
    std::vector<CoupledState> states;
    states.reserve(stateRefs.size());
    for (const StateRef &r : stateRefs)
      states.push_back(buildCoupledState(r.l, r.s, r.j));
    std::vector<std::vector<SpinVector>> braVals(
        stateRefs.size(), std::vector<SpinVector>(nodes.size()));
    std::vector<std::vector<SpinVector>> ketVals(
        stateRefs.size(), std::vector<SpinVector>(nodes.size()));
    for (size_t k = 0; k < stateRefs.size(); ++k)
      for (int n = 0; n < nNodes; ++n) {
        braVals[k][(size_t)n] = evalCoupled(states[k], nodes[(size_t)n].dirBra);
        ketVals[k][(size_t)n] = evalCoupled(states[k], nodes[(size_t)n].dirKet);
      }
    const size_t nBlocks = quadBlocks.size();
    // Per grid pair: the spin matrix and q are shared by all blocks.
#pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < np; ++i) {
      const double pp = grid.p[i];
      std::vector<double> acc(nBlocks);
      for (int j = 0; j < np; ++j) {
        const double p = grid.p[j];
        const double ff = f[(size_t)i] * f[(size_t)j];
        std::fill(acc.begin(), acc.end(), 0.0);
        for (int n = 0; n < nNodes; ++n) {
          const AngularNode &node = nodes[(size_t)n];
          double q[3];
          for (int c = 0; c < 3; ++c)
            q[c] = pp * node.dirBra[c] - p * node.dirKet[c];
          const double q2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
          const double scale = pref * ff / (q2 + mu2) * node.weight;
          Complex m[4][4];
          opeSpinMatrices(q, q2, part, m);
          for (size_t b = 0; b < nBlocks; ++b) {
            const QuadBlock &qb = quadBlocks[b];
            acc[b] += scale * qb.tauTau *
                      contract(braVals[(size_t)qb.braState][(size_t)n], m,
                               ketVals[(size_t)qb.ketState][(size_t)n])
                          .real();
          }
        }
        const size_t ij = (size_t)i * np + j;
        for (size_t b = 0; b < nBlocks; ++b)
          out[quadBlocks[b].outIndex].values[ij] = acc[b];
      }
    }
  }
  return out;
}

NNTable eftOpeTable(const RadialGrid &grid, const EftOpeConstants &constants,
                    const EftRegulator &regulator, EftOpePart part,
                    int angularOrder) {
  // The two standard channels of the P4a/P5 tables: 1S0 and 3S1-3D1.
  const std::vector<PairChannel> channels = {{0, 0, 0, 1}, {0, 1, 1, 0}};
  const std::vector<EftOpeChannelBlock> blocks = eftOpeChannelBlocks(
      grid, constants, regulator, channels, part, angularOrder);
  const int np = (int)grid.p.size();
  const size_t nn = (size_t)np * np;
  NNTable table;
  table.p = grid.p;
  table.w = grid.w;
  table.s1s0.assign(nn, 0.0);
  table.s3s1.assign(nn, 0.0);
  table.sd.assign(nn, 0.0);
  table.ds.assign(nn, 0.0);
  table.d3d1.assign(nn, 0.0);
  for (const EftOpeChannelBlock &b : blocks) {
    if (b.s == 0 && b.j == 0 && b.t == 1 && b.lp == 0 && b.l == 0)
      table.s1s0 = b.values;
    else if (b.s == 1 && b.j == 1 && b.t == 0) {
      if (b.lp == 0 && b.l == 0)
        table.s3s1 = b.values;
      else if (b.lp == 0 && b.l == 2)
        table.sd = b.values;
      else if (b.lp == 2 && b.l == 0)
        table.ds = b.values;
      else if (b.lp == 2 && b.l == 2)
        table.d3d1 = b.values;
    }
  }
  table.preset = "analytic-ope";
  table.order = 0;
  table.producer = "gausscode-analytic";
  table.regulator = "gaussian" + std::to_string(regulator.power);
  table.lambdaRegMev = regulator.lambdaMev;
  table.hbarC = regulator.hbarC;
  return table;
}

} // namespace gausscode
