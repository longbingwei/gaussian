// Explicit orbital-independent sector metadata and spin-isospin basis for P4b.
// Spin-isospin states are constructed by repeated Clebsch-Gordan coupling of
// A spin-1/2 doublets to the maximum magnetic weight M_S = S and M_T = T;
// all operator matrices are obtained by projecting the corresponding bit-word
// actions onto this basis.
#include "gausscode/Sector.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numeric>
#include <stdexcept>

#include "gausscode/Angular.h"
#include "gausscode/Orbital.h"

namespace gausscode {

namespace {

std::string halfString(int twoValue) {
  if (twoValue % 2 == 0)
    return std::to_string(twoValue / 2);
  return std::to_string(twoValue) + "/2";
}

// States of A spin-1/2 particles with total S=twoS/2 and M=twoM/2.
// Each returned vector has length 2^A; bit i (0=+1/2, 1=-1/2) is particle i.
std::vector<std::vector<double>> spinStates(int particles, int twoS, int twoM) {
  if (particles < 1)
    return {};
  if (twoS < 0 || std::abs(twoM) > twoS || ((twoS - twoM) % 2) != 0 ||
      ((twoS - particles) % 2) != 0)
    return {};
  if (particles == 1) {
    if (twoS != 1)
      return {};
    std::vector<double> v(2, 0.0);
    v[twoM == 1 ? 0 : 1] = 1.0;
    return {v};
  }
  const int wordCount = 1 << particles;
  std::vector<std::vector<double>> out;
  // Couple the first particles-1 spin to the last spin-1/2.
  for (int twoSp = 0; twoSp <= particles - 1; ++twoSp) {
    if (((twoSp - (particles - 1)) % 2) != 0)
      continue;
    // Number of prior copies is independent of M; take the maximum over
    // the two m2 choices.
    int copies = 0;
    for (int twoM2 : {-1, 1}) {
      const int twoM1 = twoM - twoM2;
      if (std::abs(twoM1) > twoSp || ((twoSp - twoM1) % 2) != 0)
        continue;
      copies =
          std::max((int)spinStates(particles - 1, twoSp, twoM1).size(), copies);
    }
    for (int q = 0; q < copies; ++q) {
      std::vector<double> v(wordCount, 0.0);
      for (int twoM2 : {-1, 1}) {
        const int twoM1 = twoM - twoM2;
        if (std::abs(twoM1) > twoSp || ((twoSp - twoM1) % 2) != 0)
          continue;
        const auto prev = spinStates(particles - 1, twoSp, twoM1);
        if (q >= (int)prev.size())
          continue;
        const double cg = clebschGordan(twoSp, 1, twoM1, twoM2, twoS, twoM);
        if (cg == 0.0)
          continue;
        const int bit = twoM2 == 1 ? 0 : 1;
        const int offset = bit << (particles - 1);
        for (int idx = 0; idx < (int)prev[q].size(); ++idx)
          v[idx | offset] += cg * prev[q][idx];
      }
      double norm2 = 0.0;
      for (double x : v)
        norm2 += x * x;
      if (norm2 > 0.0) {
        const double inv = 1.0 / std::sqrt(norm2);
        for (double &x : v)
          x *= inv;
        out.push_back(std::move(v));
      }
    }
  }
  return out;
}

int swapBits(int word, int i, int j) {
  const int bi = (word >> i) & 1;
  const int bj = (word >> j) & 1;
  if (bi == bj)
    return word;
  return word ^ (1 << i) ^ (1 << j);
}

std::vector<double> swapBoth(const std::vector<double> &v, int wordCount, int i,
                             int j) {
  std::vector<double> out(v.size(), 0.0);
  for (int sw = 0; sw < wordCount; ++sw)
    for (int iw = 0; iw < wordCount; ++iw)
      out[(size_t)swapBits(sw, i, j) * wordCount + swapBits(iw, i, j)] =
          v[(size_t)sw * wordCount + iw];
  return out;
}

std::vector<double> swapSpinOnly(const std::vector<double> &v, int wordCount,
                                 int i, int j) {
  std::vector<double> out(v.size(), 0.0);
  for (int sw = 0; sw < wordCount; ++sw)
    for (int iw = 0; iw < wordCount; ++iw)
      out[(size_t)swapBits(sw, i, j) * wordCount + iw] =
          v[(size_t)sw * wordCount + iw];
  return out;
}

std::vector<double> swapIsoOnly(const std::vector<double> &v, int wordCount,
                                int i, int j) {
  std::vector<double> out(v.size(), 0.0);
  for (int sw = 0; sw < wordCount; ++sw)
    for (int iw = 0; iw < wordCount; ++iw)
      out[(size_t)sw * wordCount + swapBits(iw, i, j)] =
          v[(size_t)sw * wordCount + iw];
  return out;
}

double dot(const std::vector<double> &a, const std::vector<double> &b) {
  double s = 0.0;
  for (size_t i = 0; i < a.size(); ++i)
    s += a[i] * b[i];
  return s;
}

// Pair (i, j) in Geometry's lexicographic i < j order.
void pairIndices(int particles, int pair, int &i, int &j, const char *what) {
  i = -1;
  j = -1;
  int index = 0;
  for (int a = 0; a < particles && i < 0; ++a)
    for (int b = a + 1; b < particles; ++b, ++index) {
      if (index == pair) {
        i = a;
        j = b;
        break;
      }
    }
  if (i < 0 || j < 0)
    throw std::invalid_argument(std::string(what) + ": invalid pair index");
}

// Apply the spin-1/2 operator s_i^a (a = 0,1,2 for x,y,z) of particle i
// to a product-basis word vector (length 2^A x 2^A: spin word outer,
// isospin word inner). Bit 0 of a spin word is m = +1/2.
std::vector<std::complex<double>> applySpinHalf(const std::vector<double> &v,
                                                int wordCount, int i, int a) {
  std::vector<std::complex<double>> out((size_t)wordCount * wordCount);
  for (int sw = 0; sw < wordCount; ++sw) {
    const int bit = (sw >> i) & 1;
    for (int iw = 0; iw < wordCount; ++iw) {
      const double amp = v[(size_t)sw * wordCount + iw];
      if (amp == 0.0)
        continue;
      const size_t idx = (size_t)sw * wordCount + iw;
      if (a == 2) {
        out[idx] += std::complex<double>((bit == 0 ? 0.5 : -0.5) * amp, 0.0);
      } else {
        const size_t flipped = (size_t)(sw ^ (1 << i)) * wordCount + iw;
        if (a == 0)
          out[flipped] += std::complex<double>(0.5 * amp, 0.0);
        else
          // s_y = sigma_y/2: |up> -> (i/2)|down>, |down> -> (-i/2)|up>.
          out[flipped] +=
              std::complex<double>(0.0, (bit == 0 ? 0.5 : -0.5) * amp);
      }
    }
  }
  return out;
}

std::vector<std::complex<double>>
applyPairSpinTensorWord(const std::vector<double> &v, int wordCount, int i,
                        int j, int a, int b) {
  const auto first = applySpinHalf(v, wordCount, j, b);
  // Apply s_i^a to the combined vector: convert back through a generic
  // complex spin action.
  auto applyComplex = [&](const std::vector<std::complex<double>> &in,
                          int particle, int comp) {
    std::vector<std::complex<double>> out((size_t)wordCount * wordCount);
    for (int sw = 0; sw < wordCount; ++sw) {
      const int bit = (sw >> particle) & 1;
      for (int iw = 0; iw < wordCount; ++iw) {
        const std::complex<double> amp = in[(size_t)sw * wordCount + iw];
        if (amp == std::complex<double>(0.0, 0.0))
          continue;
        const size_t idx = (size_t)sw * wordCount + iw;
        if (comp == 2) {
          out[idx] += (bit == 0 ? 0.5 : -0.5) * amp;
        } else {
          const size_t flipped =
              (size_t)(sw ^ (1 << particle)) * wordCount + iw;
          if (comp == 0)
            out[flipped] += 0.5 * amp;
          else
            out[flipped] +=
                std::complex<double>(0.0, bit == 0 ? 0.5 : -0.5) * amp;
        }
      }
    }
    return out;
  };
  // s_i^a s_j^b v
  auto ab = applyComplex(first, i, a);
  // s_i^b s_j^a v
  const auto second = applySpinHalf(v, wordCount, j, a);
  auto ba = applyComplex(second, i, b);
  for (size_t k = 0; k < ab.size(); ++k)
    ab[k] = 0.5 * (ab[k] + ba[k]);
  return ab;
}

// Apply |s ms'><s ms| P^t_{ij} to a product-basis word vector (spin word
// outer, isospin word inner). ms indices are 0,1,2 -> m_s=+1,0,-1 for s=1
// and 0 only for s=0.
std::vector<double> applyPairSpinTransitionWord(const std::vector<double> &v,
                                                int particles, int wc, int pair,
                                                int s, int t, int msPrime,
                                                int ms) {
  if (s < 0 || s > 1 || t < 0 || t > 1)
    throw std::invalid_argument(
        "pairSpinTransition: spin/isospin must be 0 or 1");
  if (s == 0 && (msPrime != 0 || ms != 0))
    throw std::invalid_argument("pairSpinTransition: s=0 has only ms=0");
  if (s == 1 && (msPrime < 0 || msPrime > 2 || ms < 0 || ms > 2))
    throw std::invalid_argument(
        "pairSpinTransition: s=1 ms index must be 0..2");
  int pi = -1, pj = -1, index = 0;
  for (int a = 0; a < particles && pi < 0; ++a)
    for (int b = a + 1; b < particles; ++b, ++index)
      if (index == pair) {
        pi = a;
        pj = b;
        break;
      }
  if (pi < 0)
    throw std::invalid_argument("pairSpinTransition: invalid pair index");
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
  std::vector<double> moved((size_t)wc * wc, 0.0);
  for (int sw = 0; sw < wc; ++sw) {
    const int bi = (sw >> pi) & 1, bj = (sw >> pj) & 1;
    double ketCoef = 0.0;
    for (int k = 0; k < nK; ++k)
      if (bi == biK[k] && bj == bjK[k]) {
        ketCoef = cK[k];
        break;
      }
    if (ketCoef == 0.0)
      continue;
    const int baseSpin = sw & ~bitI & ~bitJ;
    for (int b = 0; b < nB; ++b) {
      const int swNew = baseSpin | (biB[b] ? bitI : 0) | (bjB[b] ? bitJ : 0);
      const double spinFac = ketCoef * cB[b];
      for (int iw = 0; iw < wc; ++iw) {
        const double amp = v[(size_t)sw * wc + iw];
        if (amp == 0.0)
          continue;
        const int ci = (iw >> pi) & 1, cj = (iw >> pj) & 1;
        auto add = [&](int iwNew, double factor) {
          moved[(size_t)swNew * wc + iwNew] += amp * spinFac * factor;
        };
        if (t == 0) {
          if (ci == cj)
            continue;
          const int iwSwap = iw ^ bitI ^ bitJ;
          add(iw, 0.5);
          add(iwSwap, -0.5);
        } else {
          if (ci == cj) {
            add(iw, 1.0);
          } else {
            const int iwSwap = iw ^ bitI ^ bitJ;
            add(iw, 0.5);
            add(iwSwap, 0.5);
          }
        }
      }
    }
  }
  return moved;
}

} // namespace

bool validSector(const Sector &sector) {
  if (sector.particles < 2 || sector.particles > 6 || sector.L < 0)
    return false;
  if (sector.twoS < 0 || sector.twoT < 0 || sector.twoJ < 0)
    return false;
  if (sector.twoS > sector.particles || sector.twoT > sector.particles)
    return false;
  if (((sector.twoS - sector.particles) % 2) != 0 ||
      ((sector.twoT - sector.particles) % 2) != 0)
    return false;
  if (sector.parity != orbitalParity(sector.L))
    return false;
  const int twoL = 2 * sector.L;
  if (sector.twoJ < std::abs(twoL - sector.twoS) ||
      sector.twoJ > twoL + sector.twoS)
    return false;
  if (((sector.twoJ - twoL - sector.twoS) % 2) != 0)
    return false;
  return true;
}

void validateSector(const Sector &sector) {
  if (!validSector(sector))
    throw std::invalid_argument("invalid total J/parity/T sector");
}

std::string sectorLabel(const Sector &sector) {
  validateSector(sector);
  return "A=" + std::to_string(sector.particles) +
         " L=" + std::to_string(sector.L) +
         " 2S+1=" + std::to_string(sector.twoS + 1) +
         " J=" + halfString(sector.twoJ) + " T=" + halfString(sector.twoT) +
         " parity=" + (sector.parity > 0 ? "+" : "-");
}

std::string sectorNamedText(const Sector &sector) {
  validateSector(sector);
  return "L=" + std::to_string(sector.L) + ", S=" + halfString(sector.twoS) +
         ", J=" + halfString(sector.twoJ) + ", T=" + halfString(sector.twoT) +
         ", parity=" + (sector.parity > 0 ? "+" : "-");
}

SpinIsospinSpace spinIsospinSpace(int particles, int twoS, int twoT) {
  return spinIsospinSpace(particles, twoS, twoT, twoS, twoT);
}

SpinIsospinSpace spinIsospinSpace(int particles, int twoS, int twoT, int twoMS,
                                  int twoMT) {
  if (particles < 2 || particles > 4)
    throw std::invalid_argument("spinIsospinSpace supports A=2..4");
  if (std::abs(twoMS) > twoS || std::abs(twoMT) > twoT ||
      ((twoS - twoMS) % 2) != 0 || ((twoT - twoMT) % 2) != 0)
    throw std::invalid_argument(
        "spinIsospinSpace: invalid magnetic quantum numbers");
  const auto spins = spinStates(particles, twoS, twoMS);
  const auto isos = spinStates(particles, twoT, twoMT);
  if (spins.empty() || isos.empty())
    throw std::invalid_argument("no spin-isospin states for this S,T,M");
  const int wordCount = 1 << particles;
  SpinIsospinSpace space;
  space.particles = particles;
  space.twoS = twoS;
  space.twoT = twoT;
  space.twoMS = twoMS;
  space.twoMT = twoMT;
  space.wordCount = wordCount;
  space.dim = (int)(spins.size() * isos.size());
  space.basis.reserve(space.dim);
  for (const auto &s : spins)
    for (const auto &t : isos) {
      std::vector<double> v((size_t)wordCount * wordCount, 0.0);
      for (int sw = 0; sw < wordCount; ++sw)
        for (int iw = 0; iw < wordCount; ++iw)
          v[(size_t)sw * wordCount + iw] = s[sw] * t[iw];
      space.basis.push_back(std::move(v));
    }
  return space;
}

std::vector<double> SpinIsospinSpace::pairProjector(int pair, int s,
                                                    int t) const {
  if (s < 0 || s > 1 || t < 0 || t > 1)
    throw std::invalid_argument("pair spin/isospin must be 0 or 1");
  int i = -1, j = -1, index = 0;
  for (int a = 0; a < particles && i < 0; ++a)
    for (int b = a + 1; b < particles; ++b, ++index) {
      if (index == pair) {
        i = a;
        j = b;
        break;
      }
    }
  if (i < 0 || j < 0)
    throw std::invalid_argument("pairProjector: invalid pair index");
  const int signS = (s == 1) ? 1 : -1;
  const int signT = (t == 1) ? 1 : -1;
  std::vector<double> out((size_t)dim * dim, 0.0);
  for (int b = 0; b < dim; ++b) {
    const auto &v = basis[b];
    const auto vBoth = swapBoth(v, wordCount, i, j);
    const auto vS = swapSpinOnly(v, wordCount, i, j);
    const auto vT = swapIsoOnly(v, wordCount, i, j);
    for (int a = 0; a < dim; ++a) {
      const double val = 0.25 * (dot(basis[a], v) + signT * dot(basis[a], vT) +
                                 signS * dot(basis[a], vS) +
                                 signS * signT * dot(basis[a], vBoth));
      out[(size_t)a * dim + b] = val;
    }
  }
  return out;
}

std::vector<double> SpinIsospinSpace::pairSpinTransition(int pair, int s, int t,
                                                         int msPrime,
                                                         int ms) const {
  if (s < 0 || s > 1 || t < 0 || t > 1)
    throw std::invalid_argument(
        "pairSpinTransition: spin/isospin must be 0 or 1");
  if (s == 0 && (msPrime != 0 || ms != 0))
    throw std::invalid_argument("pairSpinTransition: s=0 has only ms=0");
  if (s == 1 && (msPrime < 0 || msPrime > 2 || ms < 0 || ms > 2))
    throw std::invalid_argument(
        "pairSpinTransition: s=1 ms index must be 0..2");
  std::vector<double> out((size_t)dim * dim, 0.0);
  for (int col = 0; col < dim; ++col) {
    const std::vector<double> moved = applyPairSpinTransitionWord(
        basis[(size_t)col], particles, wordCount, pair, s, t, msPrime, ms);
    for (int row = 0; row < dim; ++row) {
      double sum = 0.0;
      for (size_t z = 0; z < basis[(size_t)row].size(); ++z)
        sum += basis[(size_t)row][z] * moved[z];
      out[(size_t)row * dim + col] = sum;
    }
  }
  return out;
}

std::vector<double>
SpinIsospinSpace::permutationMatrix(const std::vector<int> &p,
                                    bool signedAction) const {
  if ((int)p.size() != particles)
    throw std::invalid_argument("permutation has wrong length");
  std::vector<int> sorted = p;
  std::sort(sorted.begin(), sorted.end());
  for (int i = 0; i < particles; ++i)
    if (sorted[i] != i)
      throw std::invalid_argument("permutation is not a bijection");
  int inversions = 0;
  for (int a = 0; a < particles; ++a)
    for (int b = a + 1; b < particles; ++b)
      if (p[a] > p[b])
        ++inversions;
  const double sign = (signedAction && (inversions % 2)) ? -1.0 : 1.0;
  std::vector<double> out((size_t)dim * dim, 0.0);
  for (int b = 0; b < dim; ++b) {
    std::vector<double> moved(basis[b].size(), 0.0);
    for (int sw = 0; sw < wordCount; ++sw) {
      int swept = 0;
      for (int i = 0; i < particles; ++i)
        swept |= ((sw >> i) & 1) << p[i];
      for (int iw = 0; iw < wordCount; ++iw) {
        int iwNew = 0;
        for (int i = 0; i < particles; ++i)
          iwNew |= ((iw >> i) & 1) << p[i];
        moved[(size_t)swept * wordCount + iwNew] =
            basis[b][(size_t)sw * wordCount + iw];
      }
    }
    for (int a = 0; a < dim; ++a)
      out[(size_t)a * dim + b] = sign * dot(basis[a], moved);
  }
  return out;
}

std::vector<std::complex<double>>
SpinIsospinSpace::applyPairSpinTensor(const std::vector<double> &v, int pair,
                                      int a, int b) const {
  if ((int)v.size() != wordCount * wordCount)
    throw std::invalid_argument("applyPairSpinTensor: vector size mismatch");
  if (a < 0 || a > 2 || b < 0 || b > 2)
    throw std::invalid_argument("applyPairSpinTensor: component must be 0..2");
  int i = -1, j = -1;
  pairIndices(particles, pair, i, j, "applyPairSpinTensor");
  return applyPairSpinTensorWord(v, wordCount, i, j, a, b);
}

std::vector<std::complex<double>>
SpinIsospinSpace::applyPairTensor(const std::vector<double> &v, int pair,
                                  int component) const {
  if (component < 0 || component > 4)
    throw std::invalid_argument("applyPairTensor: component must be 0..4");
  const CartesianWeight w = solidHarmonicWeight(component);
  std::vector<std::complex<double>> out((size_t)wordCount * wordCount);
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 3; ++b) {
      if (w[(size_t)(a * 3 + b)] == 0.0)
        continue;
      const auto term = applyPairSpinTensor(v, pair, a, b);
      for (size_t k = 0; k < out.size(); ++k)
        out[k] += w[(size_t)(a * 3 + b)] * term[k];
    }
  return out;
}

std::vector<std::complex<double>>
SpinIsospinSpace::applyPairScalar(const std::vector<double> &v,
                                  int pair) const {
  if ((int)v.size() != wordCount * wordCount)
    throw std::invalid_argument("applyPairScalar: vector size mismatch");
  int i = -1, j = -1;
  pairIndices(particles, pair, i, j, "applyPairScalar");
  std::vector<std::complex<double>> out((size_t)wordCount * wordCount);
  for (int a = 0; a < 3; ++a) {
    const auto term = applyPairSpinTensorWord(v, wordCount, i, j, a, a);
    for (size_t k = 0; k < out.size(); ++k)
      out[k] += term[k];
  }
  return out;
}

std::vector<std::complex<double>>
SpinIsospinSpace::pairSpinTensor(int pair, int a, int b) const {
  std::vector<std::complex<double>> out((size_t)dim * dim);
  for (int col = 0; col < dim; ++col) {
    const auto img = applyPairSpinTensor(basis[(size_t)col], pair, a, b);
    for (int row = 0; row < dim; ++row) {
      std::complex<double> sum(0.0, 0.0);
      for (size_t w = 0; w < img.size(); ++w)
        sum += basis[(size_t)row][w] * img[w];
      out[(size_t)row * dim + col] = sum;
    }
  }
  return out;
}

std::vector<std::complex<double>>
SpinIsospinSpace::pairTensor(int pair, int component) const {
  std::vector<std::complex<double>> out((size_t)dim * dim);
  for (int col = 0; col < dim; ++col) {
    const auto img = applyPairTensor(basis[(size_t)col], pair, component);
    for (int row = 0; row < dim; ++row) {
      std::complex<double> sum(0.0, 0.0);
      for (size_t w = 0; w < img.size(); ++w)
        sum += basis[(size_t)row][w] * img[w];
      out[(size_t)row * dim + col] = sum;
    }
  }
  return out;
}

std::vector<std::complex<double>> SpinIsospinSpace::pairScalar(int pair) const {
  std::vector<std::complex<double>> out((size_t)dim * dim);
  for (int col = 0; col < dim; ++col) {
    const auto img = applyPairScalar(basis[(size_t)col], pair);
    for (int row = 0; row < dim; ++row) {
      std::complex<double> sum(0.0, 0.0);
      for (size_t w = 0; w < img.size(); ++w)
        sum += basis[(size_t)row][w] * img[w];
      out[(size_t)row * dim + col] = sum;
    }
  }
  return out;
}

std::vector<double> spinIsospinPairSpinTransition(const SpinIsospinSpace &bra,
                                                  const SpinIsospinSpace &ket,
                                                  int pair, int s, int t,
                                                  int msPrime, int ms) {
  if (bra.particles != ket.particles || bra.wordCount != ket.wordCount)
    throw std::invalid_argument(
        "spinIsospinPairSpinTransition: spaces do not match");
  if ((int)bra.basis.size() != bra.dim || (int)ket.basis.size() != ket.dim)
    throw std::invalid_argument("spinIsospinPairSpinTransition: invalid space");
  std::vector<double> out((size_t)bra.dim * ket.dim, 0.0);
  for (int col = 0; col < ket.dim; ++col) {
    const std::vector<double> moved =
        applyPairSpinTransitionWord(ket.basis[(size_t)col], ket.particles,
                                    ket.wordCount, pair, s, t, msPrime, ms);
    for (int row = 0; row < bra.dim; ++row) {
      double sum = 0.0;
      for (size_t z = 0; z < bra.basis[(size_t)row].size(); ++z)
        sum += bra.basis[(size_t)row][z] * moved[z];
      out[(size_t)row * ket.dim + col] = sum;
    }
  }
  return out;
}

} // namespace gausscode
