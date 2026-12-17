#include "gausscode/Internal.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace gausscode {

namespace {

std::array<double, 4> permutationAction(const InternalAlgebra &alg,
                                        const std::vector<int> &p) {
  const int A = alg.particles;
  std::array<double, 4> U{0.0, 0.0, 0.0, 0.0};
  for (size_t n = 0; n < alg.words.size(); ++n) {
    int code = 0;
    for (int i = 0; i < A; ++i)
      code = (code << 1) | alg.words[n][p[i]];
    const auto &a = alg.coupled[n];
    const auto &b = alg.coupled[code];
    U[0] += a[0] * b[0];
    U[1] += a[0] * b[1];
    U[2] += a[1] * b[0];
    U[3] += a[1] * b[1];
  }
  return U;
}

} // namespace

InternalAlgebra internalAlgebra(int particles) {
  if (particles != 3 && particles != 4)
    throw std::invalid_argument(
        "The spin-local internal algebra supports A=3,4");
  InternalAlgebra out;
  out.particles = particles;
  out.pairs = particles * (particles - 1) / 2;
  const double s2 = std::sqrt(2.0);
  const double r[4][4] = {
      {0, 0, 1, 1}, {1, 1, 0, 0}, {-1, 1, 0, 0}, {0, 0, -1, 1}};
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j)
      out.internal[i * 4 + j] = r[i][j] / s2;
  const double s6 = std::sqrt(6.0), s3 = std::sqrt(3.0);
  const int states = 1 << particles;
  for (int code = 0; code < states; ++code) {
    std::vector<int> word(particles);
    int sum = 0;
    for (int i = 0; i < particles; ++i) {
      word[i] = (code >> (particles - 1 - i)) & 1;
      sum += word[i];
    }
    out.words.push_back(word);
    const int i = word[0], j = word[1], k = word[2];
    std::array<double, 2> b{0.0, 0.0};
    if (particles == 3) {
      b[0] = (i - j) * k / s2;
      if (sum == 2)
        b[1] = (i == j ? 2.0 : -1.0) / s6;
    } else {
      const int l = word[3];
      b[0] = (i - j) * (k - l) / 2.0;
      if (sum == 2)
        b[1] = (i == j ? 1.0 : -0.5) / s3;
    }
    out.coupled.push_back(b);
  }
  // sigma_i . sigma_j = 2 P_ij - I for each lexicographic pair.
  for (int i = 0; i < particles; ++i)
    for (int j = i + 1; j < particles; ++j) {
      std::vector<int> swap(particles);
      std::iota(swap.begin(), swap.end(), 0);
      std::swap(swap[i], swap[j]);
      const auto U = permutationAction(out, swap);
      out.sigmaPairs.push_back(
          {2.0 * U[0] - 1.0, 2.0 * U[1], 2.0 * U[2], 2.0 * U[3] - 1.0});
    }
  std::vector<int> perm(particles);
  std::iota(perm.begin(), perm.end(), 0);
  do {
    out.labels.push_back(perm);
    int inversions = 0;
    for (int a = 0; a < particles; ++a)
      for (int b = a + 1; b < particles; ++b)
        if (perm[a] > perm[b])
          ++inversions;
    const double sign = (inversions % 2) ? -1.0 : 1.0;
    const auto U = permutationAction(out, perm);
    std::array<double, 16> kron{};
    for (int a = 0; a < 2; ++a)
      for (int c = 0; c < 2; ++c)
        for (int b = 0; b < 2; ++b)
          for (int d = 0; d < 2; ++d)
            kron[(2 * a + c) * 4 + (2 * b + d)] = U[a * 2 + b] * U[c * 2 + d];
    for (double &v : kron)
      v *= sign;
    out.permutationActions.push_back(U);
    out.signedActions.push_back(kron);
    out.signs.push_back(sign);
  } while (std::next_permutation(perm.begin(), perm.end()));
  return out;
}

} // namespace gausscode
