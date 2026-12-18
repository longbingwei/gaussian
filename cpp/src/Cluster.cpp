// Explicit cluster spin-isospin states and antisymmetrizer weights for
// P4b-4: SU(4)-singlet alpha core on particles 0..3 times the valence
// nucleon (A=5) or antisymmetric valence pair (A=6), their permutation
// overlaps and the (S,T,J) partner resolution
// (CG_FewBody [eq:cluster-internal], [eq:cluster-weights]).
#include "gausscode/Cluster.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <stdexcept>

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
  return weights;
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
