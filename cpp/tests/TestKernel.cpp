// Analytic kernel checks (ports of test_vacuum_gaussian_pairs,
// test_two_body_kernels, test_five_body_pauli_projection and
// test_six_body_pair_kernels of legacy/tests/test_solver.py). The A=3,4 vacuum
// ratios and A=6 pair kernels exercise the Geometry pair frames at
// d=2..5, the [41]/[42] weights and both pair branches.
#include "TestHarness.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/Geometry.h"
#include "gausscode/Interaction.h"
#include "gausscode/Solver.h"
#include "gausscode/Symmetry.h"

using namespace gausscode;

namespace {

// Determinant of a d x d row-major matrix (partial pivoting).
double determinant(const double *m, int d) {
  double a[25];
  std::copy(m, m + d * d, a);
  double det = 1.0;
  for (int k = 0; k < d; ++k) {
    int piv = k;
    for (int i = k + 1; i < d; ++i)
      if (std::fabs(a[i * d + k]) > std::fabs(a[piv * d + k]))
        piv = i;
    if (piv != k) {
      for (int j = 0; j < d; ++j)
        std::swap(a[k * d + j], a[piv * d + j]);
      det = -det;
    }
    if (a[k * d + k] == 0.0)
      return 0.0;
    det *= a[k * d + k];
    for (int i = k + 1; i < d; ++i) {
      const double f = a[i * d + k] / a[k * d + k];
      for (int j = k + 1; j < d; ++j)
        a[i * d + j] -= f * a[k * d + j];
    }
  }
  return det;
}

} // namespace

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

  // Five-body Pauli-null projection (CG_FewBody [eq:projector-41]): the
  // symmetric L=0 Gaussian is Pauli null; the L=1 projected primitive has
  // the [eq:scalar] ratios.
  {
    const double b5 = 1.3;
    const Geometry geo(5);
    const int d = 4;
    Basis basis;
    basis.particles = 5;
    basis.dim = d;
    basis.shapes = 1;
    for (int k = 0; k < d; ++k)
      for (int l = 0; l < d; ++l)
        basis.widths.push_back(k == l ? 1.0 / (b5 * b5) : 0.0);
    for (int k = 0; k < d; ++k)
      basis.directions.push_back(geo.jacobiT()[(size_t)4 * d + k]);
    const Slots s = spatialMatrices(5, basis, Interaction());
    const double norm = s.at(4, 0, 0); // L=1 overlap
    CHECK(norm > 0.0);
    CHECK(std::fabs(s.at(0, 0, 0)) / norm < 1e-12);
    CHECK_CLOSE(s.at(5, 0, 0) / norm, 7.0 / (2.0 * b5 * b5), 5e-12);
    CHECK_CLOSE(s.at(7, 0, 0) / norm, 7.0 * b5 * b5, 5e-12);
  }

  // Six-body pair kernels (port of test_six_body_pair_kernels): recover
  // the kernel element for the [42] weights, d=5 frames and both pair
  // branches by integrating after the separable insertion on both sides.
  {
    const Geometry geo(6);
    const int d = 5;
    const SpatialWeights sw = spatialWeights(6);
    const auto transforms = permutationTransforms(geo, sw.labels);
    const double diagonal[5] = {0.2, 0.24, 0.31, 0.5, 0.7};
    double bm[25] = {};
    for (int k = 0; k < d; ++k)
      bm[k * d + k] = diagonal[k];
    Basis basis;
    basis.particles = 6;
    basis.dim = d;
    basis.shapes = 1;
    basis.widths.assign(bm, bm + 25);
    basis.directions.assign(5, 0.0);
    for (const std::string kind : {"local", "separable"}) {
      const Interaction f = defaultInteraction(kind);
      const double kappa = 4.0 / (f.rangeFm * f.rangeFm);
      double expected = 0.0;
      for (int p = 0; p < geo.nPairs(); ++p) {
        const double *n = &geo.directions()[(size_t)p * d];
        double along[25], normal[25];
        for (int a = 0; a < d; ++a)
          for (int c = 0; c < d; ++c) {
            along[a * d + c] = n[a] * n[c];
            normal[a * d + c] = (a == c ? 1.0 : 0.0) - along[a * d + c];
          }
        auto project = [&](const double *W, double *outB, double &outAmp) {
          double Wn[5] = {}, mixed[5] = {};
          for (int u = 0; u < d; ++u)
            for (int v = 0; v < d; ++v)
              Wn[u] += W[u * d + v] * n[v];
          for (int u = 0; u < d; ++u)
            for (int v = 0; v < d; ++v)
              mixed[u] += normal[u * d + v] * Wn[v];
          double a = kappa;
          for (int u = 0; u < d; ++u)
            a += n[u] * Wn[u];
          double tmp[25] = {};
          for (int u = 0; u < d; ++u)
            for (int v = 0; v < d; ++v) {
              double s = 0.0;
              for (int x = 0; x < d; ++x)
                s += normal[u * d + x] * W[x * d + v];
              tmp[u * d + v] = s;
            }
          for (int u = 0; u < d; ++u)
            for (int v = 0; v < d; ++v) {
              double s = kappa * along[u * d + v] - mixed[u] * mixed[v] / a;
              for (int x = 0; x < d; ++x)
                s += tmp[u * d + x] * normal[x * d + v];
              outB[u * d + v] = s;
            }
          outAmp = std::pow(2.0 * kappa / a, 1.5);
        };
        for (size_t q = 0; q < sw.labels.size(); ++q) {
          const double *T = &transforms[q * d * d];
          double TB[25] = {}, rot[25] = {};
          for (int a = 0; a < d; ++a)
            for (int b = 0; b < d; ++b) {
              double s = 0.0;
              for (int c = 0; c < d; ++c)
                s += T[a * d + c] * bm[c * d + b];
              TB[a * d + b] = s;
            }
          for (int a = 0; a < d; ++a)
            for (int b = 0; b < d; ++b) {
              double s = 0.0;
              for (int c = 0; c < d; ++c)
                s += TB[a * d + c] * T[b * d + c];
              rot[a * d + b] = s;
            }
          double matrix[25], amp = 1.0;
          if (kind == "local") {
            for (int i = 0; i < 25; ++i)
              matrix[i] = bm[i] + rot[i] + kappa * along[i];
          } else {
            double left[25], right[25], ampL = 1.0, ampR = 1.0;
            project(bm, left, ampL);
            project(rot, right, ampR);
            for (int i = 0; i < 25; ++i)
              matrix[i] = left[i] + right[i];
            amp = ampL * ampR;
          }
          const double det = determinant(matrix, d);
          expected += sw.weights[q] * amp * std::pow(det, -1.5);
        }
      }
      const Slots s = spatialMatrices(6, basis, f);
      CHECK_CLOSE(s.at(2, 0, 0), expected, 1e-10);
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
