// P4b-2: A=2 radial orbital Gaussian basis and D/P-wave NN contraction.
// Radial states are normalized in the momentum measure p^2 dp (the same
// basis used by the P4a pair contraction; CG_FewBody [eq:radial-orbital]);
// overlap, kinetic and rho^2 are analytic Gaussian moments, while the NN
// potential uses the table blocks on the table's radial grid
// ([eq:radial-block], [eq:partial-fourier], [eq:momentum-contraction],
// [eq:nn2b-adapter]).
#include "gausscode/DWave.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include <lapacke.h>

#include "gausscode/MetricMap.h"

namespace gausscode {

namespace {

double radialIntegral(int m, double alpha) {
  // int_0^inf p^m exp(-alpha p^2) dp.
  return 0.5 * std::pow(alpha, -0.5 * (m + 1)) * std::tgamma(0.5 * (m + 1));
}

double widthInverse(double width) {
  if (!(std::isfinite(width) && width > 0.0))
    throw std::invalid_argument("pair orbital width must be positive finite");
  return 1.0 / width;
}

const std::vector<double> &selectBlock(const NNTable &table, int lBra, int lKet,
                                       int twoS, int twoJ, int twoT) {
  if (twoS == 0 && twoJ == 0 && twoT == 2) {
    if (lBra == 0 && lKet == 0)
      return table.s1s0;
  } else if (twoS == 2 && twoJ == 2 && twoT == 0) {
    if (lBra == 0 && lKet == 0)
      return table.s3s1;
    if (lBra == 0 && lKet == 2)
      return table.sd;
    if (lBra == 2 && lKet == 0)
      return table.ds;
    if (lBra == 2 && lKet == 2)
      return table.d3d1;
  } else if (twoS == 2 && twoJ == 0 && twoT == 2) {
    if (lBra == 1 && lKet == 1)
      return table.p30;
  }
  throw std::invalid_argument(
      "pairOrbitalOperators: unsupported A=2 channel or orbital l pair");
}

} // namespace

double radialOrbitalNorm(double width, int l) {
  if (l < 0)
    throw std::invalid_argument("orbital l must be nonnegative");
  (void)widthInverse(width);
  const double norm2 =
      0.5 * std::pow(width * 0.5, 0.5 * (2 * l + 3)) * std::tgamma(l + 1.5);
  if (!(norm2 > 0.0) || !std::isfinite(norm2))
    throw std::runtime_error("invalid radial orbital normalization");
  return 1.0 / std::sqrt(norm2);
}

double radialOrbitalValue(double width, int l, double p) {
  const double N = radialOrbitalNorm(width, l);
  if (p < 0.0)
    throw std::invalid_argument("momentum must be nonnegative");
  if (l == 0)
    return N * std::exp(-p * p / width);
  return N * std::pow(p, l) * std::exp(-p * p / width);
}

double radialOverlap(double widthA, int lA, double widthB, int lB) {
  if (lA < 0 || lB < 0)
    throw std::invalid_argument("orbital l must be nonnegative");
  if (lA != lB)
    return 0.0;
  const double alpha = widthInverse(widthA) + widthInverse(widthB);
  return radialOrbitalNorm(widthA, lA) * radialOrbitalNorm(widthB, lB) *
         radialIntegral(2 * lA + 2, alpha);
}

double radialKinetic(double widthA, int lA, double widthB, int lB, double K) {
  if (lA < 0 || lB < 0)
    throw std::invalid_argument("orbital l must be nonnegative");
  if (lA != lB)
    return 0.0;
  const double alpha = widthInverse(widthA) + widthInverse(widthB);
  return K * radialOrbitalNorm(widthA, lA) * radialOrbitalNorm(widthB, lB) *
         radialIntegral(2 * lA + 4, alpha);
}

double radialTrap(double widthA, int lA, double widthB, int lB) {
  if (lA < 0 || lB < 0)
    throw std::invalid_argument("orbital l must be nonnegative");
  if (lA != lB)
    return 0.0;
  const double alpha = widthInverse(widthA) + widthInverse(widthB);
  const double beta = widthInverse(widthB); // operator -nabla_p^2 on ket
  const double N =
      radialOrbitalNorm(widthA, lA) * radialOrbitalNorm(widthB, lB);
  // -nabla^2 [p^l exp(-p^2/B) Y_l] =
  //   [2(1/B)(2l+3) p^l - 4(1/B)^2 p^{l+2}] exp(-p^2/B) Y_l.
  const double first =
      2.0 * beta * (2 * lA + 3) * radialIntegral(2 * lA + 2, alpha);
  const double second = 4.0 * beta * beta * radialIntegral(2 * lA + 4, alpha);
  return N * (first - second);
}

PairOrbitalOperators
pairOrbitalOperators(const std::vector<PairOrbitalState> &states,
                     const NNTable &table, int twoS, int twoJ, int twoT,
                     const PhysConst &pc) {
  if (states.empty())
    throw std::invalid_argument("pairOrbitalOperators: empty basis");
  const int n = (int)states.size();
  const int np = table.size();
  if (np < 1 || (int)table.w.size() != np)
    throw std::invalid_argument("pairOrbitalOperators: inconsistent grid");
  for (int a = 0; a < np; ++a)
    if (!(std::isfinite(table.p[a]) && std::isfinite(table.w[a]) &&
          table.p[a] > 0.0 && table.w[a] > 0.0))
      throw std::invalid_argument("pairOrbitalOperators: invalid table grid");
  for (const PairOrbitalState &s : states) {
    if (s.l < 0 || s.l > 2)
      throw std::invalid_argument("pairOrbitalOperators: l must be 0..2");
    (void)widthInverse(s.width);
  }
  const int allowedKind =
      (twoS == 0 && twoJ == 0 && twoT == 2)
          ? 0
          : ((twoS == 2 && twoJ == 2 && twoT == 0)
                 ? 1
                 : ((twoS == 2 && twoJ == 0 && twoT == 2) ? 2 : -1));
  if (allowedKind < 0)
    throw std::invalid_argument("pairOrbitalOperators: unsupported channel");
  for (const PairOrbitalState &s : states) {
    if (allowedKind == 0 && s.l != 0)
      throw std::invalid_argument("1S0 requires l=0 orbital states");
    if (allowedKind == 1 && s.l != 0 && s.l != 2)
      throw std::invalid_argument("3S1-3D1 requires l=0 or l=2 states");
    if (allowedKind == 2 && s.l != 1)
      throw std::invalid_argument("3P0 requires l=1 orbital states");
  }

  PairOrbitalOperators out;
  out.shapes = n;
  const size_t nn = (size_t)n * n;
  out.norm.assign(nn, 0.0);
  out.kinetic.assign(nn, 0.0);
  out.potential.assign(nn, 0.0);
  out.rho.assign(nn, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      const PairOrbitalState &a = states[i];
      const PairOrbitalState &b = states[j];
      out.norm[(size_t)i * n + j] = radialOverlap(a.width, a.l, b.width, b.l);
      out.kinetic[(size_t)i * n + j] =
          radialKinetic(a.width, a.l, b.width, b.l, pc.K());
      out.rho[(size_t)i * n + j] = radialTrap(a.width, a.l, b.width, b.l);
      const std::vector<double> &block =
          selectBlock(table, a.l, b.l, twoS, twoJ, twoT);
      if ((int)block.size() != np * np)
        throw std::invalid_argument(
            "pairOrbitalOperators: missing NN table block");
      for (double val : block)
        if (!std::isfinite(val))
          throw std::invalid_argument(
              "pairOrbitalOperators: non-finite NN table block");
      double sum = 0.0;
      for (int ia = 0; ia < np; ++ia) {
        const double da = table.w[ia] * table.p[ia] * table.p[ia];
        const double ua = radialOrbitalValue(a.width, a.l, table.p[ia]) * da;
        for (int ib = 0; ib < np; ++ib) {
          const double db = table.w[ib] * table.p[ib] * table.p[ib];
          const double ub = radialOrbitalValue(b.width, b.l, table.p[ib]) * db;
          sum += ua * ub * block[(size_t)ia * np + ib];
        }
      }
      out.potential[(size_t)i * n + j] = sum;
    }
  return out;
}

std::vector<PairOrbitalLevel>
solvePairOrbital(const std::vector<PairOrbitalState> &states,
                 const NNTable &table, int twoS, int twoJ, int twoT,
                 double h0Mev, int levels, double overlapTolerance,
                 const PhysConst &pc) {
  if (!(std::isfinite(h0Mev) && h0Mev >= 0.0))
    throw std::invalid_argument("solvePairOrbital: invalid trap energy");
  if (levels < 1 || !(overlapTolerance > 0.0 && overlapTolerance < 1.0))
    throw std::invalid_argument("solvePairOrbital: invalid solver options");
  const PairOrbitalOperators ops =
      pairOrbitalOperators(states, table, twoS, twoJ, twoT, pc);
  const int n = ops.shapes;
  const double cTrap = h0Mev * h0Mev / (2.0 * pc.K());
  std::vector<double> h((size_t)n * n);
  for (size_t k = 0; k < h.size(); ++k)
    h[k] = ops.kinetic[k] + ops.potential[k] + cTrap * ops.rho[k];
  const std::vector<std::vector<double>> operands = {h, ops.rho};
  const CanonicalResult can =
      canonicalize(ops.norm, operands, overlapTolerance, 0.0);
  const int rank = can.map.rank;
  if (levels > rank)
    throw std::invalid_argument(
        "solvePairOrbital: requested levels exceed retained rank");
  std::vector<double> A((size_t)rank * rank);
  for (int c = 0; c < rank; ++c)
    for (int r = 0; r < rank; ++r)
      A[(size_t)c * rank + r] = can.operators[0][(size_t)r * rank + c];
  std::vector<double> values(rank);
  if (LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'V', 'L', rank, A.data(), rank,
                     values.data()) != 0)
    throw std::runtime_error("LAPACKE_dsyevd failed in solvePairOrbital");
  const auto &rho = can.operators[1];
  std::vector<PairOrbitalLevel> out;
  out.reserve(levels);
  for (int k = 0; k < levels; ++k) {
    const double *z = &A[(size_t)k * rank];
    double r2 = 0.0;
    for (int i = 0; i < rank; ++i) {
      double s = 0.0;
      for (int j = 0; j < rank; ++j)
        s += rho[(size_t)i * rank + j] * z[j];
      r2 += z[i] * s;
    }
    out.push_back({values[k], std::sqrt(std::max(0.0, r2 / 2.0))});
  }
  return out;
}

} // namespace gausscode
