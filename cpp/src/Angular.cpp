// Angular-momentum algebra for P4b: pair-channel validation and
// Clebsch-Gordan/recoupling coefficients with doubled angular momenta.
// Only small angular momenta occur for A=2..4 (l <= 2, spin/isospin <= 2),
// so direct factorial formulas are accurate and allocation-free.
#include "gausscode/Angular.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace gausscode {

namespace {

double factorial(int n) {
  if (n < 0 || n > 170)
    throw std::invalid_argument("angular factorial out of range");
  double f = 1.0;
  for (int k = 2; k <= n; ++k)
    f *= (double)k;
  return f;
}

// All triangle/parity combinations below are integral after the parity
// checks in clebschGordan; divide explicitly to keep the integer intent.
int halfDifference(int a, int b, int c) { return (a + b - c) / 2; }

bool sameParity(int twoJ, int twoM) { return ((twoJ - twoM) % 2) == 0; }

} // namespace

bool pairAntisymmetry(const PairChannel &channel) {
  return ((channel.l + channel.s + channel.t) % 2) == 1;
}

bool validPairChannel(const PairChannel &channel) {
  if (channel.l < 0 || channel.j < 0)
    return false;
  if (channel.s < 0 || channel.s > 1 || channel.t < 0 || channel.t > 1)
    return false;
  if (channel.j < std::abs(channel.l - channel.s) ||
      channel.j > channel.l + channel.s)
    return false;
  return pairAntisymmetry(channel);
}

void validatePairChannel(const PairChannel &channel) {
  if (channel.l < 0 || channel.j < 0 || channel.s < 0 || channel.s > 1 ||
      channel.t < 0 || channel.t > 1)
    throw std::invalid_argument("pair channel has invalid quantum numbers");
  if (channel.j < std::abs(channel.l - channel.s) ||
      channel.j > channel.l + channel.s)
    throw std::invalid_argument("pair channel violates the j triangle rule");
  if (!pairAntisymmetry(channel))
    throw std::invalid_argument(
        "pair channel violates (-1)^(l+s+t) = -1 antisymmetry");
}

std::string pairChannelLabel(const PairChannel &channel) {
  validatePairChannel(channel);
  static const char kLetters[] = "SPDFGHIKLMNOQRTUVWXYZ";
  if (channel.l >= (int)sizeof(kLetters) - 1)
    throw std::invalid_argument("pair channel orbital l too large to label");
  return std::to_string(2 * channel.s + 1) + kLetters[channel.l] +
         std::to_string(channel.j);
}

int orbitalParity(int l) {
  if (l < 0)
    throw std::invalid_argument("orbital l must be nonnegative");
  return (l % 2) ? -1 : 1;
}

double clebschGordan(int twoJ1, int twoJ2, int twoM1, int twoM2, int twoJ,
                     int twoM) {
  if (twoJ1 < 0 || twoJ2 < 0 || twoJ < 0)
    return 0.0;
  if (std::abs(twoM1) > twoJ1 || std::abs(twoM2) > twoJ2 ||
      std::abs(twoM) > twoJ)
    return 0.0;
  if (!sameParity(twoJ1, twoM1) || !sameParity(twoJ2, twoM2) ||
      !sameParity(twoJ, twoM))
    return 0.0;
  if (twoM1 + twoM2 != twoM)
    return 0.0;
  if (((twoJ1 + twoJ2 + twoJ) % 2) != 0)
    return 0.0;
  if (twoJ < std::abs(twoJ1 - twoJ2) || twoJ > twoJ1 + twoJ2)
    return 0.0;

  const int a = halfDifference(twoJ, twoJ1, twoJ2);
  const int b = halfDifference(twoJ, twoJ2, twoJ1);
  const int c = halfDifference(twoJ1, twoJ2, twoJ);
  const int d = (twoJ1 + twoJ2 + twoJ) / 2 + 1;
  const int f1 = (twoJ + twoM) / 2;
  const int f2 = (twoJ - twoM) / 2;
  const int f3 = (twoJ1 - twoM1) / 2;
  const int f4 = (twoJ1 + twoM1) / 2;
  const int f5 = (twoJ2 - twoM2) / 2;
  const int f6 = (twoJ2 + twoM2) / 2;
  if (a < 0 || b < 0 || c < 0 || f1 < 0 || f2 < 0 || f3 < 0 || f4 < 0 ||
      f5 < 0 || f6 < 0)
    return 0.0;

  const double pref = std::sqrt(((double)twoJ + 1.0) * factorial(a) *
                                factorial(b) * factorial(c) / factorial(d)) *
                      std::sqrt(factorial(f1) * factorial(f2) * factorial(f3) *
                                factorial(f4) * factorial(f5) * factorial(f6));

  const int kMin = std::max(
      {0, -((twoJ - twoJ2 + twoM1) / 2), -((twoJ - twoJ1 - twoM2) / 2)});
  const int kMax = std::min({c, f3, f6});
  double sum = 0.0;
  for (int k = kMin; k <= kMax; ++k) {
    const int g = (twoJ - twoJ2 + twoM1) / 2 + k;
    const int h = (twoJ - twoJ1 - twoM2) / 2 + k;
    const double term =
        1.0 / (factorial(k) * factorial(c - k) * factorial(f3 - k) *
               factorial(f6 - k) * factorial(g) * factorial(h));
    sum += (k % 2 ? -term : term);
  }
  return pref * sum;
}

double recouplingCoefficient(int twoJ1, int twoJ2, int twoJ3, int twoJ12,
                             int twoJ23, int twoJ) {
  if (twoJ1 < 0 || twoJ2 < 0 || twoJ3 < 0 || twoJ12 < 0 || twoJ23 < 0 ||
      twoJ < 0)
    return 0.0;
  if (((twoJ1 + twoJ2 + twoJ12) % 2) != 0 ||
      ((twoJ12 + twoJ3 + twoJ) % 2) != 0 ||
      ((twoJ2 + twoJ3 + twoJ23) % 2) != 0 || ((twoJ1 + twoJ23 + twoJ) % 2) != 0)
    return 0.0;
  if (twoJ12 < std::abs(twoJ1 - twoJ2) || twoJ12 > twoJ1 + twoJ2 ||
      twoJ23 < std::abs(twoJ2 - twoJ3) || twoJ23 > twoJ2 + twoJ3 ||
      twoJ < std::abs(twoJ12 - twoJ3) || twoJ > twoJ12 + twoJ3 ||
      twoJ < std::abs(twoJ1 - twoJ23) || twoJ > twoJ1 + twoJ23)
    return 0.0;

  // Use M=J (the highest weight); the recoupling coefficient is independent
  // of M by rotational invariance.
  const int twoM = twoJ;
  double sum = 0.0;
  for (int twoM1 = -twoJ1; twoM1 <= twoJ1; twoM1 += 2)
    for (int twoM2 = -twoJ2; twoM2 <= twoJ2; twoM2 += 2) {
      const int twoM12 = twoM1 + twoM2;
      if (std::abs(twoM12) > twoJ12)
        continue;
      for (int twoM3 = -twoJ3; twoM3 <= twoJ3; twoM3 += 2) {
        const int twoM23 = twoM2 + twoM3;
        if (std::abs(twoM23) > twoJ23)
          continue;
        if (twoM12 + twoM3 != twoM || twoM1 + twoM23 != twoM)
          continue;
        const double c1 =
            clebschGordan(twoJ1, twoJ2, twoM1, twoM2, twoJ12, twoM12);
        if (c1 == 0.0)
          continue;
        const double c2 =
            clebschGordan(twoJ12, twoJ3, twoM12, twoM3, twoJ, twoM);
        if (c2 == 0.0)
          continue;
        const double c3 =
            clebschGordan(twoJ2, twoJ3, twoM2, twoM3, twoJ23, twoM23);
        if (c3 == 0.0)
          continue;
        const double c4 =
            clebschGordan(twoJ1, twoJ23, twoM1, twoM23, twoJ, twoM);
        if (c4 == 0.0)
          continue;
        sum += c1 * c2 * c3 * c4;
      }
    }
  return sum;
}

} // namespace gausscode
