// P5-1 pair-level EFT operators for the Y-projected NNTable convention:
// the four derivative contacts ([eq:derivative-contacts]) and static OPE
// ([eq:ope-momentum]) with the separable Gaussian leg regulator
// ([eq:gaussian-leg-regulator]). The OPE partial-wave blocks are projected
// directly by angular quadrature onto coupled spin-angular harmonics
// (CG_FewBody [eq:nn2b-adapter]).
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
  if (l < 0 || l > 2 || (s != 0 && s != 1) || j < 0)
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

struct AngularQuadrature {
  std::vector<AngularNode> nodes;
  std::vector<SpinVector> braT0, braT2, ketT0, ketT2;
};

// Quadrature of the two angular integrals in the variables
//   x = cos(theta) of the ket direction p_hat,
//   y = cos(gamma) with gamma the angle between p_hat' and p_hat,
//   phi_r the azimuth of p_hat' around p_hat.
// The scalar kernel 1/(q^2 + mu^2) depends only on y, so the Gauss-Legendre
// mesh in y resolves its peak even at large p' p; the common azimuth of
// both directions is integrated analytically (factor 2 pi). The x and
// phi_r integrals are smooth polynomials in the unit-vector components.
AngularQuadrature buildQuadrature(int order) {
  if (order < 4)
    throw std::invalid_argument("eftOpeTable: angularOrder must be >= 4");
  // x: order nodes; gamma: 3*order nodes; phi_r: order trapezoid nodes.
  std::vector<double> xn, xw, yn, yw;
  gaussLegendre(order, xn, xw);
  gaussLegendre(3 * order, yn, yw);
  const int nphi = order;
  AngularQuadrature quad;
  const CoupledState t0State = buildCoupledState(0, 1, 1);
  const CoupledState t2State = buildCoupledState(2, 1, 1);
  const int total = order * 3 * order * nphi;
  quad.nodes.reserve(total);
  quad.braT0.reserve(total);
  quad.braT2.reserve(total);
  quad.ketT0.reserve(total);
  quad.ketT2.reserve(total);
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
        quad.nodes.push_back(node);
        quad.braT0.push_back(evalCoupled(t0State, node.dirBra));
        quad.braT2.push_back(evalCoupled(t2State, node.dirBra));
        quad.ketT0.push_back(evalCoupled(t0State, node.dirKet));
        quad.ketT2.push_back(evalCoupled(t2State, node.dirKet));
      }
  return quad;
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
       {coeff.c2sMevFm5, coeff.c2tMevFm5, coeff.cp0MevFm4, coeff.c2sdMevFm5})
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
      table.p30[ij] = coeff.cp0MevFm4 * pp * p * ff;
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

NNTable eftOpeTable(const RadialGrid &grid, const EftOpeConstants &constants,
                    const EftRegulator &regulator, EftOpePart part,
                    int angularOrder) {
  validateGrid(grid);
  validateRegulator(regulator);
  if (!(std::isfinite(constants.gA) && std::isfinite(constants.fpiMev) &&
        constants.fpiMev > 0.0 && std::isfinite(constants.mpiMev) &&
        constants.mpiMev > 0.0))
    throw std::invalid_argument("EFT OPE: invalid constants");
  const AngularQuadrature quad = buildQuadrature(angularOrder);
  const int np = (int)grid.p.size();
  const size_t nn = (size_t)np * np;
  const double hbarC = regulator.hbarC;
  const double mu = constants.mpiMev / hbarC;
  const double mu2 = mu * mu;
  // -(hbar c)^3/(2 pi)^3 * gA^2/(4 fpi^2) in MeV fm^3.
  const double pref = -std::pow(hbarC, 3) / std::pow(2.0 * kPi, 3) *
                      constants.gA * constants.gA /
                      (4.0 * constants.fpiMev * constants.fpiMev);
  std::vector<double> f(np);
  for (int i = 0; i < np; ++i)
    f[i] = eftRegulatorFactor(grid.p[i], regulator);
  NNTable table;
  table.p = grid.p;
  table.w = grid.w;
  table.s1s0.assign(nn, 0.0);
  table.s3s1.assign(nn, 0.0);
  table.sd.assign(nn, 0.0);
  table.ds.assign(nn, 0.0);
  table.d3d1.assign(nn, 0.0);
  const int nNodes = (int)quad.nodes.size();
  for (int i = 0; i < np; ++i) {
    const double pp = grid.p[i];
    for (int j = 0; j < np; ++j) {
      const double p = grid.p[j];
      // The singlet 1S0 block has no tensor part (spin zero); the triplet
      // central part equals it, and the tensor part is the full 3S1-3D1
      // quadrature minus the central block.
      const double singlet =
          opeSingletBlock(pp, p, constants, regulator, f[i], f[j]);
      double vT0T0 = 0.0, vT0T2 = 0.0, vT2T0 = 0.0, vT2T2 = 0.0;
      if (part != EftOpePart::Central) {
        const double ff = f[i] * f[j];
        for (int n = 0; n < nNodes; ++n) {
          const AngularNode &node = quad.nodes[n];
          double q[3];
          for (int c = 0; c < 3; ++c)
            q[c] = pp * node.dirBra[c] - p * node.dirKet[c];
          const double q2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
          const double scale = pref * ff / (q2 + mu2) * node.weight;
          Complex m[4][4];
          opeSpinMatrices(q, q2, EftOpePart::Both, m);
          // tau_1.tau_2 = -3 in T=0 (3S1-3D1).
          vT0T0 +=
              scale * (-3.0) * contract(quad.braT0[n], m, quad.ketT0[n]).real();
          vT0T2 +=
              scale * (-3.0) * contract(quad.braT0[n], m, quad.ketT2[n]).real();
          vT2T0 +=
              scale * (-3.0) * contract(quad.braT2[n], m, quad.ketT0[n]).real();
          vT2T2 +=
              scale * (-3.0) * contract(quad.braT2[n], m, quad.ketT2[n]).real();
        }
      }
      const size_t ij = (size_t)i * np + j;
      if (part == EftOpePart::Central) {
        table.s1s0[ij] = singlet;
        table.s3s1[ij] = singlet;
      } else if (part == EftOpePart::Tensor) {
        table.s3s1[ij] = vT0T0 - singlet;
        table.sd[ij] = vT0T2;
        table.ds[ij] = vT2T0;
        table.d3d1[ij] = vT2T2 - singlet;
      } else {
        table.s1s0[ij] = singlet;
        table.s3s1[ij] = vT0T0;
        table.sd[ij] = vT0T2;
        table.ds[ij] = vT2T0;
        table.d3d1[ij] = vT2T2;
      }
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
