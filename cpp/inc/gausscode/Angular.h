#ifndef GAUSSCODE_ANGULAR_H
#define GAUSSCODE_ANGULAR_H

#include <string>

namespace gausscode {

// Coupled pair partial-wave channel (l, s, j, t). s and t are 0 or 1;
// l and j are integers. Pair antisymmetry for two nucleons requires
// (-1)^(l+s+t) = -1 (odd l+s+t), enforced by validPairChannel.
struct PairChannel {
  int l{0};
  int s{0};
  int j{0};
  int t{0};
};

inline bool operator==(const PairChannel &a, const PairChannel &b) {
  return a.l == b.l && a.s == b.s && a.j == b.j && a.t == b.t;
}
inline bool operator!=(const PairChannel &a, const PairChannel &b) {
  return !(a == b);
}

bool pairAntisymmetry(const PairChannel &channel);
bool validPairChannel(const PairChannel &channel);
void validatePairChannel(const PairChannel &channel);
std::string pairChannelLabel(const PairChannel &channel);

// Spatial parity of an orbital angular momentum.
int orbitalParity(int l);

// Clebsch-Gordan coefficient <j1 m1 j2 m2 | J M>, with every angular
// momentum argument passed doubled (twoJ = 2 J, twoM = 2 M). Returns 0 for
// forbidden magnetic or triangle quantum numbers; does not allocate.
double clebschGordan(int twoJ1, int twoJ2, int twoM1, int twoM2, int twoJ,
                     int twoM);

// Unitary recoupling coefficient from ((j1 j2) J12 j3) J to
// (j1 (j2 j3) J23) J, using doubled angular momenta. The sum over m values
// is evaluated directly with clebschGordan, which also makes the
// Condon-Shortley phase convention explicit.
double recouplingCoefficient(int twoJ1, int twoJ2, int twoJ3, int twoJ12,
                             int twoJ23, int twoJ);

} // namespace gausscode

#endif
