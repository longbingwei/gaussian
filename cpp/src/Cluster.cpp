// Explicit cluster spin-isospin states and antisymmetrizer weights for
// P4b-4: SU(4)-singlet alpha core on particles 0..3 times the valence
// nucleon (A=5) or antisymmetric valence pair (A=6), their permutation
// overlaps and the (S,T,J) partner resolution
// (CG_FewBody [eq:cluster-internal], [eq:cluster-weights]).
#include "gausscode/Cluster.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <tuple>

#include "gausscode/Angular.h"
#include "gausscode/Symmetry.h"

namespace gausscode {

namespace {

// Single-nucleon state q = 2*spinBit + isoBit: 0 = up proton, 1 = up
// neutron, 2 = down proton, 3 = down neutron (bit 0 = +1/2).
int spinBitOf(int q) { return q / 2; }
int isoBitOf(int q) { return q % 2; }

int permutationSign(const std::vector<int> &p) {
  int inversions = 0;
  for (int a = 0; a < (int)p.size(); ++a)
    for (int b = a + 1; b < (int)p.size(); ++b)
      if (p[a] > p[b])
        ++inversions;
  return (inversions % 2) ? -1 : 1;
}

int permuteWord(int word, const std::vector<int> &p) {
  int out = 0;
  for (int i = 0; i < (int)p.size(); ++i)
    out |= ((word >> i) & 1) << p[i];
  return out;
}

// Product word index of a per-particle assignment states[0..particles-1]
// (q values) in the spin word x isospin word layout.
size_t wordIndex(const std::vector<int> &states, int particles) {
  int sw = 0, iw = 0;
  for (int i = 0; i < particles; ++i) {
    sw |= spinBitOf(states[i]) << i;
    iw |= isoBitOf(states[i]) << i;
  }
  const int wordCount = 1 << particles;
  return (size_t)sw * wordCount + iw;
}

// Add the antisymmetrized alpha core on particles 0..3 to amplitudes
// (CG_FewBody [eq:cluster-internal]): 1/sqrt(24) sum_sigma
// sgn(sigma) |sigma(0)...sigma(3)> with the four distinct single-nucleon
// states 0..3. valence holds the fixed assignment of particles 4..A-1.
void addCoreState(std::vector<double> &amplitudes, int particles,
                  const std::vector<int> &valence) {
  std::array<int, 4> perm = {0, 1, 2, 3};
  do {
    std::vector<int> states(particles, 0);
    for (int i = 0; i < 4; ++i)
      states[i] = perm[i];
    for (int i = 4; i < particles; ++i)
      states[i] = valence[i - 4];
    const int inversions = (perm[0] > perm[1]) + (perm[0] > perm[2]) +
                           (perm[0] > perm[3]) + (perm[1] > perm[2]) +
                           (perm[1] > perm[3]) + (perm[2] > perm[3]);
    const double sign = (inversions % 2) ? -1.0 : 1.0;
    amplitudes[wordIndex(states, particles)] += sign / std::sqrt(24.0);
  } while (std::next_permutation(perm.begin(), perm.end()));
}

struct ValencePair {
  int twoS, twoMS, twoT, twoMT;
  std::vector<std::array<int, 2>> states; // (q at particle 4, q at 5)
  std::vector<double> amplitudes;
};

// The six antisymmetric valence-pair states of the SU(4) 6-plet:
// (S,T) = (1,0) with M_S = 1, 0, -1 and (0,1) with M_T = 1, 0, -1.
std::vector<ValencePair> valencePairs() {
  const double s2 = 1.0 / std::sqrt(2.0);
  std::vector<ValencePair> out;
  // q: 0 = up p, 1 = up n, 2 = down p, 3 = down n.
  out.push_back({2, 2, 0, 0, {{0, 1}, {1, 0}}, {s2, -s2}});
  out.push_back(
      {2, 0, 0, 0, {{0, 3}, {2, 1}, {3, 0}, {1, 2}}, {0.5, 0.5, -0.5, -0.5}});
  out.push_back({2, -2, 0, 0, {{2, 3}, {3, 2}}, {s2, -s2}});
  out.push_back({0, 0, 2, 2, {{0, 2}, {2, 0}}, {s2, -s2}});
  out.push_back(
      {0, 0, 2, 0, {{0, 3}, {1, 2}, {2, 1}, {3, 0}}, {0.5, 0.5, -0.5, -0.5}});
  out.push_back({0, 0, 2, -2, {{1, 3}, {3, 1}}, {s2, -s2}});
  return out;
}

} // namespace

std::vector<ClusterInternalState> clusterInternalStates(int particles) {
  if (particles != 5 && particles != 6)
    throw std::invalid_argument("clusterInternalStates supports A=5,6");
  const int wordCount = 1 << particles;
  std::vector<ClusterInternalState> out;
  if (particles == 5) {
    for (int v = 0; v < 4; ++v) {
      ClusterInternalState st;
      st.particles = particles;
      st.twoS = 1;
      st.twoMS = spinBitOf(v) == 0 ? 1 : -1;
      st.twoT = 1;
      st.twoMT = isoBitOf(v) == 0 ? 1 : -1;
      st.amplitudes.assign((size_t)wordCount * wordCount, 0.0);
      addCoreState(st.amplitudes, particles, {v});
      out.push_back(std::move(st));
    }
    return out;
  }
  for (const ValencePair &pair : valencePairs()) {
    ClusterInternalState st;
    st.particles = particles;
    st.twoS = pair.twoS;
    st.twoMS = pair.twoMS;
    st.twoT = pair.twoT;
    st.twoMT = pair.twoMT;
    st.amplitudes.assign((size_t)wordCount * wordCount, 0.0);
    for (size_t t = 0; t < pair.states.size(); ++t) {
      std::vector<double> part((size_t)wordCount * wordCount, 0.0);
      addCoreState(part, particles, {pair.states[t][0], pair.states[t][1]});
      for (size_t k = 0; k < part.size(); ++k)
        st.amplitudes[k] += pair.amplitudes[t] * part[k];
    }
    out.push_back(std::move(st));
  }
  return out;
}

double clusterPermutationOverlap(const ClusterInternalState &bra,
                                 const ClusterInternalState &ket,
                                 const std::vector<int> &p) {
  const int A = ket.particles;
  if (bra.particles != A)
    throw std::invalid_argument("cluster overlap: particles do not match");
  if ((int)p.size() != A)
    throw std::invalid_argument("cluster overlap: permutation length");
  const int wordCount = 1 << A;
  if ((int)ket.amplitudes.size() != wordCount * wordCount ||
      (int)bra.amplitudes.size() != wordCount * wordCount)
    throw std::invalid_argument("cluster overlap: amplitudes size");
  double sum = 0.0;
  for (int sw = 0; sw < wordCount; ++sw) {
    const int psw = permuteWord(sw, p);
    for (int iw = 0; iw < wordCount; ++iw) {
      const double a = ket.amplitudes[(size_t)sw * wordCount + iw];
      if (a == 0.0)
        continue;
      const int piw = permuteWord(iw, p);
      sum += bra.amplitudes[(size_t)psw * wordCount + piw] * a;
    }
  }
  return sum;
}

std::vector<double> explicitClusterWeights(int particles, int component) {
  // The weights depend only on (A, component) and cost an O(A! * 4^A)
  // overlap sweep, so keep a small bounded cache (vectors are copied out to
  // preserve the value-return API).
  static std::mutex mutex;
  static std::map<std::pair<int, int>, std::vector<double>> cache;
  {
    std::lock_guard<std::mutex> lock(mutex);
    auto it = cache.find({particles, component});
    if (it != cache.end())
      return it->second;
  }
  const auto states = clusterInternalStates(particles);
  if (component < 0 || component >= (int)states.size())
    throw std::invalid_argument("explicitClusterWeights: bad component");
  const ClusterInternalState &chi = states[component];
  const SpatialWeights sw = spatialWeights(particles);
  const int np = (int)sw.labels.size();
  double factorial = 1.0;
  for (int k = 2; k <= particles; ++k)
    factorial *= k;
  std::vector<double> weights(np);
  for (int p = 0; p < np; ++p) {
    const double c = clusterPermutationOverlap(chi, chi, sw.labels[p]);
    weights[p] = permutationSign(sw.labels[p]) * c / factorial;
  }
  std::lock_guard<std::mutex> lock(mutex);
  cache.emplace(std::make_pair(particles, component), weights);
  return weights;
}

namespace {

struct SparseAmplitude {
  int sw{0};
  int iw{0};
  double value{0.0};
};

// Compact nonzero amplitudes of each cluster component (the explicit core
// construction has only O(A!) entries per component even though the dense
// word tensor has 4^A entries).
std::vector<std::vector<SparseAmplitude>>
sparseClusterStates(const std::vector<ClusterInternalState> &states) {
  std::vector<std::vector<SparseAmplitude>> out(states.size());
  for (size_t a = 0; a < states.size(); ++a) {
    const int W = 1 << states[a].particles;
    const auto &amp = states[a].amplitudes;
    for (int sw = 0; sw < W; ++sw)
      for (int iw = 0; iw < W; ++iw) {
        const double v = amp[(size_t)sw * W + iw];
        if (v != 0.0)
          out[a].push_back({sw, iw, v});
      }
  }
  return out;
}

// Action of the pair spin-isospin operator as a short linear combination of
// idle/spin-swap/isospin-swap terms. Swaps exchange the two bits of the pair
// in the spin or isospin word respectively:
//   sigma_i.sigma_j = 2 S_ij - 1,
//   1S0 = (1 - S_ij)(1 + T_ij)/4,
//   3S1 = (1 + S_ij)(1 - T_ij)/4.
struct PairOpTerm {
  double coeff{1.0};
  bool swapSpin{false};
  bool swapIso{false};
};

std::vector<PairOpTerm> pairOperatorTerms(ClusterPairOperator op) {
  switch (op) {
  case ClusterPairOperator::Identity:
    return {{1.0, false, false}};
  case ClusterPairOperator::SpinSpin:
    return {{2.0, true, false}, {-1.0, false, false}};
  case ClusterPairOperator::Project1S0:
    return {{0.25, false, false},
            {-0.25, true, false},
            {0.25, false, true},
            {-0.25, true, true}};
  case ClusterPairOperator::Project3S1:
    return {{0.25, false, false},
            {0.25, true, false},
            {-0.25, false, true},
            {-0.25, true, true}};
  }
  throw std::invalid_argument("clusterPairBlocks: unknown pair operator");
}

int swapBits(int word, int i, int j) {
  const int bi = (word >> i) & 1;
  const int bj = (word >> j) & 1;
  if (bi == bj)
    return word;
  return word ^ (1 << i) ^ (1 << j);
}

struct SparseTransition {
  int sw{0};
  int iw{0};
  double coeff{0.0};
};

void applyPairSpinTransitionSparse(int sw, int iw, int particles, int pair,
                                   int s, int t, int msPrime, int ms,
                                   std::vector<SparseTransition> &out) {
  out.clear();
  if (s < 0 || s > 1 || t < 0 || t > 1)
    throw std::invalid_argument(
        "clusterPairTransitionBlocks: spin/isospin must be 0 or 1");
  if (s == 0 && (msPrime != 0 || ms != 0))
    throw std::invalid_argument(
        "clusterPairTransitionBlocks: s=0 has only ms=0");
  if (s == 1 && (msPrime < 0 || msPrime > 2 || ms < 0 || ms > 2))
    throw std::invalid_argument(
        "clusterPairTransitionBlocks: s=1 ms index must be 0..2");
  int pi = -1, pj = -1, index = 0;
  for (int a = 0; a < particles && pi < 0; ++a)
    for (int b = a + 1; b < particles; ++b, ++index)
      if (index == pair) {
        pi = a;
        pj = b;
        break;
      }
  if (pi < 0)
    throw std::invalid_argument(
        "clusterPairTransitionBlocks: invalid pair index");
  const int bitI = 1 << pi, bitJ = 1 << pj;
  const double invSqrt2 = 1.0 / std::sqrt(2.0);
  auto spinPatterns = [&](int msIdx, int bi[2], int bj[2], double coef[2]) {
    int n = 0;
    if (s == 1) {
      if (msIdx == 0) {
        bi[0] = 0;
        bj[0] = 0;
        coef[0] = 1.0;
        n = 1;
      } else if (msIdx == 1) {
        bi[0] = 0;
        bj[0] = 1;
        coef[0] = invSqrt2;
        bi[1] = 1;
        bj[1] = 0;
        coef[1] = invSqrt2;
        n = 2;
      } else {
        bi[0] = 1;
        bj[0] = 1;
        coef[0] = 1.0;
        n = 1;
      }
    } else {
      bi[0] = 0;
      bj[0] = 1;
      coef[0] = invSqrt2;
      bi[1] = 1;
      bj[1] = 0;
      coef[1] = -invSqrt2;
      n = 2;
    }
    return n;
  };
  int biK[2], bjK[2], biB[2], bjB[2];
  double cK[2], cB[2];
  const int nK = spinPatterns(ms, biK, bjK, cK);
  const int nB = spinPatterns(msPrime, biB, bjB, cB);
  const int bi = (sw >> pi) & 1, bj = (sw >> pj) & 1;
  double ketCoef = 0.0;
  for (int k = 0; k < nK; ++k)
    if (bi == biK[k] && bj == bjK[k]) {
      ketCoef = cK[k];
      break;
    }
  if (ketCoef == 0.0)
    return;
  const int baseSpin = sw & ~bitI & ~bitJ;
  const int ci = (iw >> pi) & 1, cj = (iw >> pj) & 1;
  for (int b = 0; b < nB; ++b) {
    const int swNew = baseSpin | (biB[b] ? bitI : 0) | (bjB[b] ? bitJ : 0);
    const double spinFac = ketCoef * cB[b];
    if (t == 0) {
      if (ci == cj)
        continue;
      const int iwSwap = iw ^ bitI ^ bitJ;
      out.push_back({swNew, iw, 0.5 * spinFac});
      out.push_back({swNew, iwSwap, -0.5 * spinFac});
    } else {
      if (ci == cj) {
        out.push_back({swNew, iw, spinFac});
      } else {
        const int iwSwap = iw ^ bitI ^ bitJ;
        out.push_back({swNew, iw, 0.5 * spinFac});
        out.push_back({swNew, iwSwap, 0.5 * spinFac});
      }
    }
  }
}

} // namespace

ClusterPairBlocks clusterPairBlocks(int particles, ClusterPairOperator op) {
  const auto states = clusterInternalStates(particles);
  const int nint = (int)states.size();
  const SpatialWeights sw = spatialWeights(particles);
  const int nperm = (int)sw.labels.size();
  const int npair = particles * (particles - 1) / 2;
  const auto sparse = sparseClusterStates(states);
  const std::vector<PairOpTerm> terms = pairOperatorTerms(op);
  const int W = 1 << particles;
  double factorial = 1.0;
  for (int k = 2; k <= particles; ++k)
    factorial *= k;
  // Permutation maps for bits in spin and isospin words.
  std::vector<int> permMaps((size_t)nperm * W);
  for (int q = 0; q < nperm; ++q)
    for (int w = 0; w < W; ++w)
      permMaps[(size_t)q * W + w] = permuteWord(w, sw.labels[q]);
  // Pair list in lexicographic order (matches sector pair numbering).
  std::vector<std::pair<int, int>> pairs;
  for (int i = 0; i < particles; ++i)
    for (int j = i + 1; j < particles; ++j)
      pairs.emplace_back(i, j);
  ClusterPairBlocks out;
  out.particles = particles;
  out.components = nint;
  out.pairs = npair;
  out.permutations = nperm;
  out.op = op;
  out.data.assign((size_t)nperm * npair * nint * nint, 0.0);
  for (int q = 0; q < nperm; ++q) {
    const int sign = permutationSign(sw.labels[q]);
    for (int p = 0; p < npair; ++p) {
      const int pi = pairs[(size_t)p].first;
      const int pj = pairs[(size_t)p].second;
      for (int b = 0; b < nint; ++b) {
        for (const SparseAmplitude &amp : sparse[(size_t)b]) {
          const int qsw = permMaps[(size_t)q * W + amp.sw];
          const int qiw = permMaps[(size_t)q * W + amp.iw];
          const double base = sign * amp.value / factorial;
          for (const PairOpTerm &term : terms) {
            const int fsw = term.swapSpin ? swapBits(qsw, pi, pj) : qsw;
            const int fiw = term.swapIso ? swapBits(qiw, pi, pj) : qiw;
            const size_t off = (size_t)fsw * W + fiw;
            for (int a = 0; a < nint; ++a) {
              const double va = states[(size_t)a].amplitudes[off];
              if (va == 0.0)
                continue;
              out.data[(((size_t)q * npair + p) * nint + a) * nint + b] +=
                  base * term.coeff * va;
            }
          }
        }
      }
    }
  }
  return out;
}

ClusterPairTransitionBlocks
clusterPairTransitionBlocks(int particles, int s, int t, int msPrime, int ms) {
  if (particles != 5 && particles != 6)
    throw std::invalid_argument("clusterPairTransitionBlocks supports A=5,6");
  if (s < 0 || s > 1 || t < 0 || t > 1)
    throw std::invalid_argument(
        "clusterPairTransitionBlocks: spin/isospin must be 0 or 1");
  if (s == 0 && (msPrime != 0 || ms != 0))
    throw std::invalid_argument(
        "clusterPairTransitionBlocks: s=0 has only ms=0");
  if (s == 1 && (msPrime < 0 || msPrime > 2 || ms < 0 || ms > 2))
    throw std::invalid_argument(
        "clusterPairTransitionBlocks: s=1 ms index must be 0..2");
  const auto states = clusterInternalStates(particles);
  const int nint = (int)states.size();
  const SpatialWeights sw = spatialWeights(particles);
  const int nperm = (int)sw.labels.size();
  const int npair = particles * (particles - 1) / 2;
  const auto sparse = sparseClusterStates(states);
  const int W = 1 << particles;
  double factorial = 1.0;
  for (int k = 2; k <= particles; ++k)
    factorial *= k;
  std::vector<int> permMaps((size_t)nperm * W);
  for (int q = 0; q < nperm; ++q)
    for (int w = 0; w < W; ++w)
      permMaps[(size_t)q * W + w] = permuteWord(w, sw.labels[q]);
  ClusterPairTransitionBlocks out;
  out.particles = particles;
  out.components = nint;
  out.pairs = npair;
  out.permutations = nperm;
  out.data.assign((size_t)nperm * npair * nint * nint, 0.0);
  std::vector<SparseTransition> moved;
  for (int q = 0; q < nperm; ++q) {
    const int sign = permutationSign(sw.labels[q]);
    for (int p = 0; p < npair; ++p) {
      for (int b = 0; b < nint; ++b) {
        for (const SparseAmplitude &amp : sparse[(size_t)b]) {
          const int qsw = permMaps[(size_t)q * W + amp.sw];
          const int qiw = permMaps[(size_t)q * W + amp.iw];
          applyPairSpinTransitionSparse(qsw, qiw, particles, p, s, t, msPrime,
                                        ms, moved);
          if (moved.empty())
            continue;
          const double base = sign * amp.value / factorial;
          for (const SparseTransition &tr : moved) {
            const size_t off = (size_t)tr.sw * W + tr.iw;
            for (int a = 0; a < nint; ++a) {
              const double va = states[(size_t)a].amplitudes[off];
              if (va == 0.0)
                continue;
              out.data[(((size_t)q * npair + p) * nint + a) * nint + b] +=
                  base * tr.coeff * va;
            }
          }
        }
      }
    }
  }
  return out;
}

std::vector<int> clusterPairPermutationMap(int particles) {
  if (particles < 5 || particles > 6)
    throw std::invalid_argument("clusterPairPermutationMap supports A=5,6");
  const SpatialWeights sw = spatialWeights(particles);
  const int npair = particles * (particles - 1) / 2;
  std::vector<std::pair<int, int>> pairs;
  pairs.reserve((size_t)npair);
  for (int i = 0; i < particles; ++i)
    for (int j = i + 1; j < particles; ++j)
      pairs.emplace_back(i, j);
  std::vector<int> out(sw.labels.size() * (size_t)npair, 0);
  for (size_t q = 0; q < sw.labels.size(); ++q) {
    const auto &label = sw.labels[q];
    for (int k = 0; k < npair; ++k) {
      int i = label[(size_t)pairs[(size_t)k].first];
      int j = label[(size_t)pairs[(size_t)k].second];
      if (i > j)
        std::swap(i, j);
      int mapped = -1;
      for (int kk = 0; kk < npair; ++kk)
        if (pairs[(size_t)kk].first == i && pairs[(size_t)kk].second == j) {
          mapped = kk;
          break;
        }
      if (mapped < 0)
        throw std::logic_error("clusterPairPermutationMap: bad pair image");
      out[q * (size_t)npair + (size_t)k] = mapped;
    }
  }
  return out;
}

std::shared_ptr<const ClusterPairBlocks>
clusterPairBlocksCached(int particles, ClusterPairOperator op) {
  static std::mutex mutex;
  static std::map<std::pair<int, int>, std::shared_ptr<const ClusterPairBlocks>>
      cache;
  const auto key = std::make_pair(particles, (int)op);
  std::lock_guard<std::mutex> lock(mutex);
  auto it = cache.find(key);
  if (it == cache.end())
    it = cache
             .emplace(key, std::make_shared<ClusterPairBlocks>(
                               clusterPairBlocks(particles, op)))
             .first;
  return it->second;
}

std::shared_ptr<const ClusterPairTransitionBlocks>
clusterPairTransitionBlocksCached(int particles, int s, int t, int msPrime,
                                  int ms) {
  static std::mutex mutex;
  static std::map<std::tuple<int, int, int, int, int>,
                  std::shared_ptr<const ClusterPairTransitionBlocks>>
      cache;
  const auto key = std::make_tuple(particles, s, t, msPrime, ms);
  std::lock_guard<std::mutex> lock(mutex);
  auto it = cache.find(key);
  if (it == cache.end())
    it = cache
             .emplace(key, std::make_shared<ClusterPairTransitionBlocks>(
                               clusterPairTransitionBlocks(particles, s, t,
                                                           msPrime, ms)))
             .first;
  return it->second;
}

std::vector<Sector> clusterSectorPartners(int particles, int L) {
  std::vector<Sector> out;
  if (particles == 5 && (L == 0 || L == 1)) {
    if (L == 0) {
      out.push_back(Sector{5, 0, 1, 1, 1, orbitalParity(0)});
    } else {
      out.push_back(Sector{5, 1, 1, 1, 1, orbitalParity(1)});
      out.push_back(Sector{5, 1, 1, 3, 1, orbitalParity(1)});
    }
  } else if (particles == 6 && L == 0) {
    out.push_back(Sector{6, 0, 2, 2, 0, orbitalParity(0)});
    out.push_back(Sector{6, 0, 0, 0, 2, orbitalParity(0)});
  }
  return out;
}

bool isClusterSector(const Sector &sector) {
  for (int L = 0; L <= 1; ++L)
    for (const Sector &s : clusterSectorPartners(sector.particles, L))
      if (s.particles == sector.particles && s.L == sector.L &&
          s.twoS == sector.twoS && s.twoJ == sector.twoJ &&
          s.twoT == sector.twoT && s.parity == sector.parity)
        return true;
  return false;
}

} // namespace gausscode
