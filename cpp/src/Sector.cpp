// Explicit orbital-independent sector metadata and spin-isospin basis for P4b.
// Spin-isospin states are constructed by repeated Clebsch-Gordan coupling of
// A spin-1/2 doublets to the maximum magnetic weight M_S = S and M_T = T;
// all operator matrices are obtained by projecting the corresponding bit-word
// actions onto this basis.
#include "gausscode/Sector.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

#include "gausscode/Angular.h"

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

SpinIsospinSpace spinIsospinSpace(int particles, int twoS, int twoT) {
  if (particles < 2 || particles > 4)
    throw std::invalid_argument("spinIsospinSpace supports A=2..4");
  const auto spins = spinStates(particles, twoS, twoS);
  const auto isos = spinStates(particles, twoT, twoT);
  if (spins.empty() || isos.empty())
    throw std::invalid_argument("no spin-isospin states for this S,T");
  const int wordCount = 1 << particles;
  SpinIsospinSpace space;
  space.particles = particles;
  space.twoS = twoS;
  space.twoT = twoT;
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

} // namespace gausscode
