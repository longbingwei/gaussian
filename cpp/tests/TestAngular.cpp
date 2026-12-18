// P4b-1 angular algebra checks: pair-channel validation/labels,
// Clebsch-Gordan coefficients and recoupling orthogonality.
#include "TestHarness.h"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "gausscode/Angular.h"

using namespace gausscode;

int main() {
  // Pair channels: antisymmetry (-1)^(l+s+t) = -1 and triangle rules.
  {
    const PairChannel s10{0, 0, 0, 1};
    const PairChannel s31{0, 1, 1, 0};
    const PairChannel d31{2, 1, 1, 0};
    const PairChannel p30{1, 1, 0, 1};
    CHECK(validPairChannel(s10));
    CHECK(validPairChannel(s31));
    CHECK(validPairChannel(d31));
    CHECK(validPairChannel(p30));
    CHECK(pairChannelLabel(s10) == "1S0");
    CHECK(pairChannelLabel(s31) == "3S1");
    CHECK(pairChannelLabel(d31) == "3D1");
    CHECK(pairChannelLabel(p30) == "3P0");
    CHECK(orbitalParity(0) == 1);
    CHECK(orbitalParity(2) == 1);
    CHECK(orbitalParity(1) == -1);
    const PairChannel badParity{0, 1, 1, 1}; // l+s+t = 2
    CHECK(!validPairChannel(badParity));
    bool threw = false;
    try {
      validatePairChannel(badParity);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
    const PairChannel badTriangle{1, 0, 0, 0}; // |l-s| = 1 > j
    CHECK(!validPairChannel(badTriangle));
  }
  // Clebsch-Gordan: exact special cases and fixed-J completeness.
  {
    const double root2 = std::sqrt(2.0);
    CHECK_CLOSE(clebschGordan(1, 1, 1, 1, 2, 2), 1.0, 1e-15);
    CHECK_CLOSE(std::fabs(clebschGordan(1, 1, 1, -1, 0, 0)), 1.0 / root2,
                1e-15);
    CHECK_CLOSE(std::fabs(clebschGordan(1, 1, -1, 1, 0, 0)), 1.0 / root2,
                1e-15);
    // For fixed J,M the squared coefficients over all m1+m2=M sum to 1.
    for (int twoJ : {0, 2}) {
      const int twoM = twoJ == 0 ? 0 : 2;
      double sum = 0.0;
      for (int twoM1 = -1; twoM1 <= 1; twoM1 += 2)
        for (int twoM2 = -1; twoM2 <= 1; twoM2 += 2) {
          const double c = clebschGordan(1, 1, twoM1, twoM2, twoJ, twoM);
          sum += c * c;
        }
      CHECK_CLOSE(sum, 1.0, 1e-15);
    }
    // Coupling 1 and 1/2: <1 0 1/2 1/2 | 3/2 1/2> = sqrt(2/3), and the
    // J=1/2 partner has weight 1/3.
    CHECK_CLOSE(clebschGordan(2, 1, 0, 1, 3, 1), std::sqrt(2.0 / 3.0), 1e-14);
    CHECK_CLOSE(clebschGordan(2, 1, 0, 1, 1, 1), -std::sqrt(1.0 / 3.0), 1e-14);
  }
  // Recoupling orthogonality for three spin-1/2 particles.
  {
    for (int twoJ : {1, 3}) {
      std::vector<int> values;
      for (int twoJ12 : {0, 2})
        if (std::abs(twoJ12 - 1) <= twoJ && twoJ <= twoJ12 + 1)
          values.push_back(twoJ12);
      for (int a : values) {
        double sum = 0.0;
        for (int b : values) {
          const double u = recouplingCoefficient(1, 1, 1, a, b, twoJ);
          sum += u * u;
        }
        CHECK_CLOSE(sum, 1.0, 1e-12);
      }
    }
    // J=1/2 recoupling matrix is orthogonal.
    double m[2][2];
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b)
        m[a][b] = recouplingCoefficient(1, 1, 1, 2 * a, 2 * b, 1);
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b) {
        double dot = 0.0;
        for (int c = 0; c < 2; ++c)
          dot += m[a][c] * m[b][c];
        CHECK_CLOSE(dot, a == b ? 1.0 : 0.0, 1e-12);
      }
    std::printf("  recoupling J=1/2 matrix: [%.6f %.6f; %.6f %.6f]\n", m[0][0],
                m[0][1], m[1][0], m[1][1]);
  }
  return gausscode_test::finish("TestAngular");
}
