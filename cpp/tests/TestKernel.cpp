// Analytic kernel checks for A=2..4 (ports of test_vacuum_gaussian_pairs and
// test_two_body_kernels of tests/test_solver.py). The A=3,4 vacuum ratios
// exercise Geometry pair frames at d=2,3 and the permutation transforms.
#include "TestHarness.h"

#include <cmath>
#include <string>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/Geometry.h"
#include "gausscode/Interaction.h"
#include "gausscode/Solver.h"

using namespace gausscode;

int main() {
  // Vacuum Gaussian pair ratios (CG_FewBody [eq:scalar],
  // [eq:local-pair], [eq:separable-force]) for A = 2, 3, 4.
  const double b = 1.41, B = 1.0 / (b * b);
  for (int A = 2; A <= 4; ++A) {
    const Geometry geo(A);
    const int d = A - 1;
    const auto &J = geo.jacobiT();
    // Jacobi rows: orthonormal columns (J^T J = I).
    for (int a = 0; a < d; ++a)
      for (int c = 0; c < d; ++c) {
        double s = 0.0;
        for (int i = 0; i < A; ++i)
          s += J[(size_t)i * d + a] * J[(size_t)i * d + c];
        CHECK_CLOSE(s, a == c ? 1.0 : 0.0, 1e-14);
      }
    // Pair frames of [eq:pair]: orthonormal rows, last row n_ij.
    CHECK(geo.nPairs() == A * (A - 1) / 2);
    for (int p = 0; p < geo.nPairs(); ++p) {
      const double *n = &geo.directions()[(size_t)p * d];
      const double *F = &geo.frames()[(size_t)p * d * d];
      double nn = 0.0;
      for (int k = 0; k < d; ++k)
        nn += n[k] * n[k];
      CHECK_CLOSE(nn, 1.0, 1e-14);
      for (int r = 0; r < d; ++r) {
        double rn = 0.0;
        for (int k = 0; k < d; ++k)
          rn += F[r * d + k] * n[k];
        CHECK_CLOSE(rn, r == d - 1 ? 1.0 : 0.0, 1e-13);
        for (int q = 0; q < d; ++q) {
          double s = 0.0;
          for (int k = 0; k < d; ++k)
            s += F[r * d + k] * F[q * d + k];
          CHECK_CLOSE(s, r == q ? 1.0 : 0.0, 1e-13);
        }
      }
    }
    Basis iso;
    iso.particles = A;
    iso.dim = d;
    iso.shapes = 1;
    for (int k = 0; k < d; ++k)
      for (int l = 0; l < d; ++l)
        iso.widths.push_back(k == l ? B : 0.0);
    for (int k = 0; k < d; ++k)
      iso.directions.push_back(J[(size_t)(A - 1) * d + k]);
    for (const std::string kind : {"local", "separable"}) {
      const Interaction f = defaultInteraction(kind);
      const Slots s = spatialMatrices(A, iso, f);
      const double norm = s.at(0, 0, 0);
      const double r = f.rangeFm;
      const double factor =
          kind == "separable"
              ? std::pow(4.0 * b * r / (4.0 * b * b + r * r), 3.0)
              : std::pow(1.0 + 2.0 * b * b / (r * r), -1.5);
      CHECK_CLOSE(s.at(2, 0, 0) / norm, 0.5 * A * (A - 1) * factor, 1e-11);
      CHECK_CLOSE(s.at(1, 0, 0) / norm, 3.0 * (A - 1) / (4.0 * b * b), 1e-11);
      CHECK_CLOSE(s.at(3, 0, 0) / norm, 1.5 * (A - 1) * b * b, 1e-11);
      CHECK_CLOSE(norm, std::pow(2.0 * B, -1.5 * d), 1e-11 * norm);
    }
  }

  // Two-body closed forms [eq:two-body-kernels] for a small width set.
  const std::vector<double> widths = {std::exp(0.3), std::exp(1.1),
                                      std::exp(-0.4)};
  Basis small;
  small.particles = 2;
  small.dim = 1;
  small.shapes = (int)widths.size();
  for (double a : widths) {
    small.widths.push_back(a);
    small.directions.push_back(1.0);
  }
  for (const std::string kind : {"local", "separable"}) {
    const Interaction f = defaultInteraction(kind);
    const double kappa = 4.0 / (f.rangeFm * f.rangeFm);
    const Slots s = spatialMatrices(2, small, f);
    for (size_t i = 0; i < widths.size(); ++i)
      for (size_t j = 0; j < widths.size(); ++j) {
        const double a = widths[i], c = widths[j];
        const double norm = std::pow(a + c, -1.5);
        CHECK_CLOSE(s.at(0, (int)i, (int)j), norm, 1e-11 * std::fabs(norm));
        CHECK_CLOSE(s.at(1, (int)i, (int)j), norm * 1.5 * a * c / (a + c),
                    1e-11 * norm);
        CHECK_CLOSE(s.at(3, (int)i, (int)j), norm * 3.0 / (a + c),
                    1e-11 * norm);
        const double expected =
            kind == "local" ? std::pow(a + c + kappa, -1.5)
                            : std::pow(2.0 * kappa, 1.5) /
                                  std::pow((a + kappa) * (c + kappa), 1.5);
        CHECK_CLOSE(s.at(2, (int)i, (int)j), expected,
                    1e-10 * std::fabs(expected));
        // L=1 slots stay zero at d=1.
        CHECK(s.at(4, (int)i, (int)j) == 0.0 && s.at(7, (int)i, (int)j) == 0.0);
      }
  }
  return gausscode_test::finish("TestKernel");
}
