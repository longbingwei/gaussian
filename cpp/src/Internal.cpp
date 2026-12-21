// Coupled spin/isospin algebra for the spin-local A=3,4 path
// (CG_FewBody [eq:internal-basis], [eq:antisymmetrizer]).
#include "gausscode/Internal.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace gausscode {

namespace {

// Matrix elements of a particle permutation p in the two-column coupled
// internal basis: U_ab = sum_w coupled_w[a] * coupled_{p(w)}[b], where w runs
// over the 2^A binary spin words. Index convention is row-major 2x2.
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
  if (particles != 2 && particles != 3 && particles != 4)
    throw std::invalid_argument(
        "The spin-local internal algebra supports A=2..4");
  InternalAlgebra out;
  out.particles = particles;
  out.pairs = particles * (particles - 1) / 2;
  if (particles == 2) {
    // O44 A=2 channel path: the explicit-sector matrices use only the
    // permutation labels and pair count; the pair spin-isospin projectors
    // come from SpinIsospinSpace. Keep the remaining fields well-formed.
    out.internal.fill(0.0);
    for (int i = 0; i < 4; ++i)
      out.internal[(size_t)i * 4 + (size_t)i] = 1.0;
    for (int code = 0; code < 4; ++code) {
      std::vector<int> word(2);
      for (int i = 0; i < 2; ++i)
        word[(size_t)i] = (code >> (2 - 1 - i)) & 1;
      out.words.push_back(word);
      out.coupled.push_back({0.0, 0.0});
    }
    out.sigmaPairs.push_back({0.0, 0.0, 0.0, 0.0});
    out.labels = {{0, 1}, {1, 0}};
    out.permutationActions = {{1.0, 0.0, 0.0, 1.0}, {1.0, 0.0, 0.0, 1.0}};
    std::array<double, 16> ident{};
    for (int i = 0; i < 4; ++i)
      ident[(size_t)i * 4 + (size_t)i] = 1.0;
    out.signedActions = {ident, ident};
    out.signs = {1.0, -1.0};
    return out;
  }
  // Columns of INTERNAL (legacy spin_local.INTERNAL): pair-12 singlet and
  // triplet basis states coupled to the total spin, normalized by sqrt(2).
  const double s2 = std::sqrt(2.0);
  const double r[4][4] = {
      {0, 0, 1, 1}, {1, 1, 0, 0}, {-1, 1, 0, 0}, {0, 0, -1, 1}};
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j)
      out.internal[i * 4 + j] = r[i][j] / s2;
  // Enumerate all 2^A bit words; word[0] is particle 1's spin. Column 0 is
  // the pair-12 singlet (i-j)*k (A=3) or (i-j)*(k-l)/2 (A=4); column 1 is the
  // pair-12 triplet coupled to total S=1/2 (A=3) or S=0 (A=4), only for
  // words with sum==2 (two spin-up particles). Normalizations follow the
  // legacy coupling table.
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
  // CG_FewBody [eq:spin-units]: sigma_i . sigma_j = 2 P_ij - I for each
  // lexicographic pair; P_ij is the action of the pair transposition.
  for (int i = 0; i < particles; ++i)
    for (int j = i + 1; j < particles; ++j) {
      std::vector<int> swap(particles);
      std::iota(swap.begin(), swap.end(), 0);
      std::swap(swap[i], swap[j]);
      const auto U = permutationAction(out, swap);
      out.sigmaPairs.push_back(
          {2.0 * U[0] - 1.0, 2.0 * U[1], 2.0 * U[2], 2.0 * U[3] - 1.0});
    }
  // All permutations in lexicographic order: store labels, inversion parity,
  // the spin/isospin action U, and its parity-signed spin x isospin Kronecker
  // product (CG_FewBody [eq:antisymmetrizer]).
  std::vector<int> perm(particles);
  std::iota(perm.begin(), perm.end(), 0);
  do {
    out.labels.push_back(perm);
    int inversions = 0;
    for (int a = 0; a < particles; ++a)
      for (int b = a + 1; b < particles; ++b)
        if (perm[a] > perm[b])
          ++inversions;
    // Permutation parity from the inversion count.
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
