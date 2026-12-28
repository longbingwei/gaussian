// Momentum-space pair kernels and NN table contraction (P4a): grid, modified
// spherical Bessel functions, Parseval and free kinetic energy with the
// 2^(3/4) leg factor, the spectral kernel against the position-space pair
// kernels for manufactured separable and local Gaussian tables (A=2, A=3
// with spectator correlations), mesh refinement and angular projections.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include <filesystem>
#include <fstream>
#include <sstream>

#include "gausscode/Basis.h"
#include "gausscode/Geometry.h"
#include "gausscode/Hash.h"
#include "gausscode/Interaction.h"
#include "gausscode/Momentum.h"
#include "gausscode/Solver.h"
#include "gausscode/SpinLocal.h"

#include "gausscode/extended/TableKernels.h"
using namespace gausscode;

namespace {

constexpr double kPi = 3.14159265358979323846;

// Rotated width B' = O^T B O for a rotation matrix O (row-major d x d).
std::vector<double> rotateWidth(const std::vector<double> &B, int d,
                                const std::vector<double> &O) {
  std::vector<double> tmp((size_t)d * d), out((size_t)d * d);
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b) {
      double s = 0.0;
      for (int c = 0; c < d; ++c)
        s += O[(size_t)a * d + c] * B[(size_t)c * d + b];
      tmp[(size_t)a * d + b] = s;
    }
  for (int a = 0; a < d; ++a)
    for (int b = 0; b < d; ++b) {
      double s = 0.0;
      for (int c = 0; c < d; ++c)
        s += tmp[(size_t)a * d + c] * O[(size_t)b * d + c];
      out[(size_t)a * d + b] = s;
    }
  return out;
}

} // namespace

int main() {
  // 1. Grid: ascending positive nodes and accurate integrals.
  {
    const RadialGrid g = glTailGrid(48, 32, 8.0);
    CHECK((int)g.p.size() == 80);
    bool ascending = true;
    for (size_t i = 1; i < g.p.size(); ++i)
      if (!(g.p[i] > g.p[i - 1]))
        ascending = false;
    CHECK(ascending && g.p.front() > 0.0);
    double i0 = 0.0, i1 = 0.0, i2 = 0.0;
    for (size_t i = 0; i < g.p.size(); ++i) {
      i0 += g.w[i] * std::exp(-g.p[i]);
      i1 += g.w[i] * std::exp(-g.p[i] * g.p[i]);
      i2 += g.w[i] * g.p[i] * g.p[i] * std::exp(-g.p[i] * g.p[i]);
    }
    CHECK_CLOSE(i0, 1.0, 1e-10);
    CHECK_CLOSE(i1, 0.5 * std::sqrt(kPi), 1e-12);
    CHECK_CLOSE(i2, 0.25 * std::sqrt(kPi), 1e-12);
  }
  // 2. Modified spherical Bessel functions: closed forms, parity, limits.
  {
    for (double x : {0.3, 1.0, 5.0, 20.0}) {
      const double i0 = std::sinh(x) / x;
      const double i1 = (x * std::cosh(x) - std::sinh(x)) / (x * x);
      const double i2 =
          ((x * x + 3.0) * std::sinh(x) - 3.0 * x * std::cosh(x)) / (x * x * x);
      CHECK_CLOSE(modifiedSphericalBessel(0, x), i0, 1e-12 * i0);
      CHECK_CLOSE(modifiedSphericalBessel(1, x), i1, 1e-10 * i0);
      CHECK_CLOSE(modifiedSphericalBessel(2, x), i2, 1e-9 * i0);
      // parity i_l(-x) = (-1)^l i_l(x)
      CHECK_CLOSE(modifiedSphericalBessel(0, -x), i0, 1e-12 * i0);
      CHECK_CLOSE(modifiedSphericalBessel(1, -x), -i1, 1e-10 * i0);
      CHECK_CLOSE(modifiedSphericalBessel(2, -x), i2, 1e-9 * i0);
    }
    CHECK_CLOSE(modifiedSphericalBessel(0, 0.0), 1.0, 0.0);
    CHECK(modifiedSphericalBessel(1, 0.0) == 0.0);
    CHECK(modifiedSphericalBessel(2, 0.0) == 0.0);
    // Small-x series: i_1 = x/3 + x^3/30 + ..., i_2 = x^2/15 + x^4/210 + ...
    const double x = 1e-6;
    CHECK_CLOSE(modifiedSphericalBessel(1, x) / x, 1.0 / 3.0, 1e-12);
    CHECK_CLOSE(modifiedSphericalBessel(2, x) / (x * x), 1.0 / 15.0, 1e-12);
    const double s4 = 0.4;
    CHECK_CLOSE(modifiedSphericalBessel(1, s4),
                s4 / 3.0 + std::pow(s4, 3) / 30.0 + std::pow(s4, 5) / 840.0 +
                    std::pow(s4, 7) / 45360.0 + std::pow(s4, 9) / 3991680.0,
                1e-12);
    // Scaled form is finite and positive at large x.
    const double s = scaledModifiedSphericalBessel(2, 700.0);
    CHECK(s > 0.0 && s < 0.01);
  }
  // 3. Angular factor 4 pi i_l(c p'p): parity and scalar limit; brute-force
  //    angular quadrature of the l=0 projection.
  {
    const double c = 0.37, pp = 1.3, p = 0.8;
    CHECK_CLOSE(angularFactor(0, c, pp, p), angularFactor(0, -c, pp, p), 1e-14);
    CHECK_CLOSE(angularFactor(1, -c, pp, p), -angularFactor(1, c, pp, p),
                1e-12);
    CHECK_CLOSE(angularFactor(2, -c, pp, p), angularFactor(2, c, pp, p), 1e-14);
    // Gauss-Legendre in cos(theta) of (4 pi) * angular average of exp(c p'p u)
    const int n = 64;
    std::vector<double> xg(n), wg(n);
    for (int i = 0; i < n; ++i) {
      double z = std::cos(kPi * (i + 0.75) / (n + 0.5)), dp = 0;
      for (int it = 0; it < 100; ++it) {
        double p1 = 1.0, p2 = 0.0;
        for (int k = 0; k < n; ++k) {
          const double p3 = p2;
          p2 = p1;
          p1 = ((2.0 * k + 1) * z * p2 - k * p3) / (k + 1.0);
        }
        dp = n * (z * p1 - p2) / (z * z - 1.0);
        const double dz = p1 / dp;
        z -= dz;
        if (std::fabs(dz) < 1e-16)
          break;
      }
      xg[n - 1 - i] = z;
      wg[n - 1 - i] = 2.0 / ((1 - z * z) * dp * dp);
    }
    double scalar = 0.0;
    for (int i = 0; i < n; ++i)
      scalar += wg[i] * std::exp(c * pp * p * xg[i]);
    CHECK_CLOSE(2.0 * kPi * scalar, angularFactor(0, c, pp, p), 1e-10);
    // l=2 via Funk-Hecke: int_{-1}^1 P_2(u) exp(x u) du = 2 i_2(x)
    double l2 = 0.0;
    for (int i = 0; i < n; ++i)
      l2 += wg[i] * 0.5 * (3.0 * xg[i] * xg[i] - 1.0) *
            std::exp(c * pp * p * xg[i]);
    CHECK_CLOSE(l2, 2.0 * modifiedSphericalBessel(2, c * pp * p),
                1e-10 * (1.0 + std::fabs(l2)));
    CHECK_CLOSE(4.0 * kPi * modifiedSphericalBessel(2, c * pp * p),
                angularFactor(2, c, pp, p), 1e-10);
  }
  // 4. Parseval: norm of a primitive in the p-measure; 2^(3/4) leg factors
  //    and the SU(4) (unnormalized) convention.
  {
    const RadialGrid g = glTailGrid(64, 48, 12.0);
    // d = 2 and d = 3 anisotropic SPD widths.
    const double B2[4] = {2.0, 0.6, 0.6, 1.5};
    const double B3[9] = {1.8, 0.5, 0.2, 0.5, 1.4, 0.3, 0.2, 0.3, 1.1};
    for (int d : {2, 3}) {
      const double *B = d == 2 ? B2 : B3;
      double det = 1.0;
      if (d == 2)
        det = B2[0] * B2[3] - B2[1] * B2[2];
      else {
        det = B3[0] * (B3[4] * B3[8] - B3[5] * B3[7]) -
              B3[1] * (B3[3] * B3[8] - B3[5] * B3[6]) +
              B3[2] * (B3[3] * B3[7] - B3[4] * B3[6]);
      }
      for (bool normalized : {false, true}) {
        // Same B for bra and ket in any pair frame. The full 3D transition
        // density at p'=p is norm exp(-(a+b-c) p^2); Parseval integrates
        // 4 pi p^2 dp of it (all pair angles).
        std::vector<double> frame((size_t)d * d, 0.0);
        for (int k = 0; k < d; ++k)
          frame[(size_t)k * d + k] = 1.0;
        const SpectralKernel sk =
            pairSpectralKernel(B, B, d, frame.data(), normalized);
        double norm = 0.0;
        for (size_t i = 0; i < g.p.size(); ++i) {
          const double p = g.p[i];
          const double density =
              sk.norm * std::exp(-(sk.a + sk.b - sk.c) * p * p);
          norm += 4.0 * kPi * g.w[i] * p * p * density;
        }
        const double expected =
            normalized ? 1.0 : std::pow(std::pow(2.0, d) * det, -1.5);
        CHECK_CLOSE(norm, expected, 1e-10 * expected);
        // Diagonal l=0 partial-wave projection weighted by i_0 is bounded.
        double l0 = 0.0;
        for (size_t i = 0; i < g.p.size(); ++i) {
          const double p = g.p[i];
          l0 += g.w[i] * p * p * spectralKernelValue(sk, 0, p, p);
        }
        CHECK(l0 <= norm * (1.0 + 1e-9) && l0 > 0.0);
      }
    }
    // d = 1 (deuteron pair): the two-body case of finding 4.
    const double Ba = 0.8, Bb = 1.9;
    const double f1[1] = {1.0};
    for (bool normalized : {false, true}) {
      const SpectralKernel sk = pairSpectralKernel(&Ba, &Ba, 1, f1, normalized);
      double norm = 0.0;
      for (size_t i = 0; i < g.p.size(); ++i) {
        const double p = g.p[i];
        const double density =
            sk.norm * std::exp(-(sk.a + sk.b - sk.c) * p * p);
        norm += 4.0 * kPi * g.w[i] * p * p * density;
      }
      const double expected =
          normalized ? 1.0 : std::pow(std::pow(2.0, 1) * Ba, -1.5);
      CHECK_CLOSE(norm, expected, 1e-10 * expected);
      (void)Bb;
    }
  }
  // 5. Free kinetic energy of a pair in momentum space equals the
  //    position-space pair kinetic expectation.
  {
    const RadialGrid g = glTailGrid(64, 48, 12.0);
    const double K = 41.4674518;
    const double Ba[4] = {1.6, 0.3, 0.3, 1.0};
    const double Bb[4] = {0.9, -0.15, -0.15, 1.3};
    // total width inverse for the position-space formula (d = 2)
    const double M[4] = {Ba[0] + Bb[0], Ba[1] + Bb[1], Ba[2] + Bb[2],
                         Ba[3] + Bb[3]};
    const double det = M[0] * M[3] - M[1] * M[2];
    const double C[4] = {M[3] / det, -M[1] / det, -M[2] / det, M[0] / det};
    const Geometry geo(3); // d = 2, three pairs
    const auto &frames = geo.frames();
    for (int pair = 0; pair < geo.nPairs(); ++pair) {
      const double *n = &frames[(size_t)pair * 4 + 2]; // last row: pair dir
      // n^T Ba C Bb n; compute v = C Bb n once.
      double v[2] = {0, 0};
      for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
          v[a] += C[a * 2 + b] * (Bb[b * 2] * n[0] + Bb[b * 2 + 1] * n[1]);
      double x[2] = {0, 0};
      for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
          x[a] += Ba[a * 2 + b] * v[b];
      const double value = n[0] * x[0] + n[1] * x[1];
      const double position = 0.5 * K * 3.0 * value * std::pow(det, -1.5);
      const SpectralKernel sk =
          pairSpectralKernel(Ba, Bb, 2, &frames[(size_t)pair * 4], false);
      double momentum = 0.0;
      for (size_t i = 0; i < g.p.size(); ++i) {
        const double p = g.p[i];
        const double density =
            sk.norm * std::exp(-(sk.a + sk.b - sk.c) * p * p);
        momentum += 4.0 * kPi * g.w[i] * p * p * density * (K * p * p);
      }
      CHECK_CLOSE(momentum, position, 1e-9 * std::fabs(position));
    }
  }
  // 6. Manufactured separable S-wave block reproduces the separable pair
  //    kernel slot (A=2 and A=3 with spectator correlations).
  {
    const RadialGrid g = glTailGrid(64, 48, 12.0);
    for (int particles : {2, 3}) {
      const Interaction force = defaultInteraction("separable");
      const std::vector<double> widths =
          particles == 2 ? std::vector<double>{0.35, 0.6, 1.1, 2.0}
                         : std::vector<double>{};
      Basis basis;
      if (particles == 2) {
        basis.particles = 2;
        basis.dim = 1;
        basis.shapes = (int)widths.size();
        basis.widths = widths;
        basis.directions.assign(widths.size(), 1.0);
      } else {
        // Anisotropic A=3 primitives with off-diagonal correlations.
        const std::vector<double> b1 = {1.1, 0.4, 0.4, 0.9};
        const std::vector<double> b2 = {0.7, -0.25, -0.25, 1.3};
        const std::vector<double> b3 = {1.6, 0.2, 0.2, 0.6};
        const std::vector<double> rot = {std::cos(0.6), -std::sin(0.6),
                                         std::sin(0.6), std::cos(0.6)};
        const std::vector<double> b4 = rotateWidth(b1, 2, rot);
        basis.particles = 3;
        basis.dim = 2;
        basis.shapes = 4;
        for (const auto *b : {&b1, &b2, &b3, &b4})
          basis.widths.insert(basis.widths.end(), b->begin(), b->end());
        basis.directions.assign((size_t)4 * 2, 0.0);
        for (int k = 0; k < 4; ++k) {
          basis.directions[(size_t)k * 2 + 1] = 1.0; // direction along x_2
        }
      }
      const NNTable table = separableTable(g, 1.0, force.rangeFm);
      const std::vector<double> op =
          momentumPairOperator(particles, basis, table, NNBlock::S3S1);
      const Slots slots = spatialMatrices(particles, basis, force);
      const int n = basis.shapes;
      double scale = 0.0;
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          scale = std::max(scale, std::fabs(slots.at(2, i, j)));
      double err = 0.0;
      bool finite = true;
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
          const double d = std::fabs(op[(size_t)i * n + j] - slots.at(2, i, j));
          if (!std::isfinite(d))
            finite = false;
          else
            err = std::max(err, d);
        }
      std::printf(
          "  separable A=%d: max |momentum - kernel| = %.3e (scale %.3e)\n",
          particles, err, scale);
      CHECK(finite);
      CHECK(err <= 1e-7 * scale);
    }
  }
  // 6b. SU(4) momentum pair kernel for A=4..6 (one isotropic shape): the
  //     separable table reproduces the position-space pair kernel slot.
  {
    const RadialGrid g = glTailGrid(48, 24, 12.0);
    for (int particles : {4, 5, 6}) {
      const Interaction force = defaultInteraction("separable");
      Basis basis;
      basis.particles = particles;
      basis.dim = particles - 1;
      basis.shapes = 1;
      // Break particle-permutation symmetry so the projected pair sum is
      // nonzero at A=5 ([41] L=0 forbids a fully symmetric Gaussian) and A=6.
      basis.widths.assign((size_t)basis.dim * basis.dim, 0.0);
      for (int a = 0; a < basis.dim; ++a)
        basis.widths[(size_t)a * basis.dim + a] = 0.5 + 0.2 * a;
      basis.directions.assign(basis.dim, 0.0);
      const NNTable table = separableTable(g, 1.0, force.rangeFm);
      const std::vector<double> op =
          momentumPairOperator(particles, basis, table, NNBlock::S3S1);
      const Slots slots = spatialMatrices(particles, basis, force);
      const double scale = std::fabs(slots.at(2, 0, 0));
      const double err = std::fabs(op[0] - slots.at(2, 0, 0));
      std::printf(
          "  separable A=%d: max |momentum - kernel| = %.3e (scale %.3e)\n",
          particles, err, scale);
      CHECK(std::isfinite(err));
      CHECK(err <= 1e-7 * std::max(scale, 1e-30));
    }
  }
  // 7. Manufactured local Gaussian reproduces the local pair kernel slot
  //    (A=2 and A=3 with anisotropic spectator correlations).
  {
    const RadialGrid g = glTailGrid(96, 64, 16.0);
    for (int particles : {2, 3}) {
      const Interaction force = defaultInteraction("local");
      Basis basis;
      if (particles == 2) {
        const std::vector<double> widths = {0.35, 0.6, 1.1, 2.0};
        basis.particles = 2;
        basis.dim = 1;
        basis.shapes = (int)widths.size();
        basis.widths = widths;
        basis.directions.assign(widths.size(), 1.0);
      } else {
        const std::vector<double> b1 = {1.1, 0.4, 0.4, 0.9};
        const std::vector<double> b2 = {0.7, -0.25, -0.25, 1.3};
        const std::vector<double> b3 = {1.6, 0.2, 0.2, 0.6};
        const std::vector<double> rot = {std::cos(0.6), -std::sin(0.6),
                                         std::sin(0.6), std::cos(0.6)};
        const std::vector<double> b4 = rotateWidth(b1, 2, rot);
        basis.particles = 3;
        basis.dim = 2;
        basis.shapes = 4;
        for (const auto *b : {&b1, &b2, &b3, &b4})
          basis.widths.insert(basis.widths.end(), b->begin(), b->end());
        basis.directions.assign((size_t)4 * 2, 0.0);
        for (int k = 0; k < 4; ++k)
          basis.directions[(size_t)k * 2 + 1] = 1.0;
      }
      const NNTable table = localGaussianTable(g, 1.0, force.rangeFm, 16);
      const std::vector<double> op =
          momentumScalarOperator(particles, basis, table);
      const Slots slots = spatialMatrices(particles, basis, force);
      const int n = basis.shapes;
      double scale = 0.0;
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          scale = std::max(scale, std::fabs(slots.at(2, i, j)));
      double err = 0.0;
      bool finite = true;
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
          const double d = std::fabs(op[(size_t)i * n + j] - slots.at(2, i, j));
          if (!std::isfinite(d))
            finite = false;
          else
            err = std::max(err, d);
        }
      std::printf("  local A=%d: max |momentum - kernel| = %.3e (scale %.3e)\n",
                  particles, err, scale);
      CHECK(finite);
      CHECK(err <= 1e-7 * scale);
    }
  }
  // 7b. Partial-wave cutoff refinement for the local Gaussian at A=3
  //     (nonzero spectator correlations): truncating the scalar l sum.
  {
    const RadialGrid g = glTailGrid(64, 48, 12.0);
    const Interaction force = defaultInteraction("local");
    const std::vector<double> b1 = {1.1, 0.4, 0.4, 0.9};
    const std::vector<double> b2 = {0.7, -0.25, -0.25, 1.3};
    const std::vector<double> b3 = {1.6, 0.2, 0.2, 0.6};
    Basis basis;
    basis.particles = 3;
    basis.dim = 2;
    basis.shapes = 3;
    for (const auto *b : {&b1, &b2, &b3})
      basis.widths.insert(basis.widths.end(), b->begin(), b->end());
    basis.directions.assign(6, 0.0);
    for (int k = 0; k < 3; ++k)
      basis.directions[(size_t)k * 2 + 1] = 1.0;
    const Slots slots = spatialMatrices(3, basis, force);
    double previous = 1e9;
    for (int lmax : {0, 1, 2, 4, 8, 12}) {
      const NNTable table = localGaussianTable(g, 1.0, force.rangeFm, lmax);
      const std::vector<double> op = momentumScalarOperator(3, basis, table);
      double err = 0.0;
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          err = std::max(err,
                         std::fabs(op[(size_t)i * 3 + j] - slots.at(2, i, j)));
      std::printf("  l-cutoff lmax=%2d: err %.3e\n", lmax, err);
      CHECK(err <= previous * (1.0 + 1e-12) || err < 1e-12);
      previous = err;
    }
    // Even pair partial waves carry the scalar-kernel signal here: the
    // l=0 truncation is the 4.6e-4 error, l<=2 already 9e-7.
    CHECK(previous < 1e-10);
  }
  // 8. Mesh refinement: errors decrease with the grid size.
  {
    const Interaction force = defaultInteraction("separable");
    const std::vector<double> widths = {0.5, 1.0, 2.0};
    Basis basis;
    basis.particles = 2;
    basis.dim = 1;
    basis.shapes = 3;
    basis.widths = widths;
    basis.directions.assign(3, 1.0);
    const Slots slots = spatialMatrices(2, basis, force);
    double previous = 1e9;
    for (int n : {16, 24, 32, 48}) {
      const RadialGrid g = glTailGrid(n, n, 10.0);
      const NNTable table = separableTable(g, 1.0, force.rangeFm);
      const std::vector<double> op =
          momentumPairOperator(2, basis, table, NNBlock::S3S1);
      double err = 0.0;
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          err = std::max(err,
                         std::fabs(op[(size_t)i * 3 + j] - slots.at(2, i, j)));
      std::printf("  refinement n=%d: err %.3e\n", n, err);
      CHECK(err < previous || err < 1e-12);
      previous = err;
    }
  }
  // 8b. Table text I/O round trip, sha256 and tamper rejection.
  {
    const RadialGrid g = glTailGrid(12, 6, 8.0);
    NNTable table = localGaussianTable(g, -3.0, 2.0, 3);
    table.preset = "manufactured_local";
    table.producer = "unit-test";
    table.regulator = "none";
    const std::filesystem::path path =
        std::filesystem::temp_directory_path() / "gausscode_test_nn.txt";
    writeNNTable(path.string(), table);
    const NNTable back = readNNTable(path.string());
    CHECK(back.size() == table.size());
    CHECK(back.preset == "manufactured_local");
    CHECK(back.sha256.size() == 64);
    CHECK(back.manifestSha256.size() == 64);
    CHECK(!back.codeVersion.empty() && !back.codeCommit.empty());
    CHECK(back.gaussianPower == 0 && back.nz == 0 && back.lambdaRegMev == 0.0);
    CHECK(!back.job.empty());
    for (int i = 0; i < back.size(); ++i) {
      CHECK_CLOSE(back.p[i], table.p[i], 0.0);
      CHECK_CLOSE(back.w[i], table.w[i], 0.0);
    }
    for (int i = 0; i < back.size() * back.size(); ++i)
      CHECK_CLOSE(back.s3s1[i], table.s3s1[i], 0.0);
    CHECK(back.scalar.size() == 4);
    for (int l = 0; l < 4; ++l)
      for (int i = 0; i < back.size() * back.size(); ++i)
        CHECK_CLOSE(back.scalar[(size_t)l][i], table.scalar[(size_t)l][i], 0.0);
    // Tamper: change one block number, keep length; the hash must fail.
    {
      std::ifstream in(path, std::ios::binary);
      std::ostringstream ss;
      ss << in.rdbuf();
      std::string text = ss.str();
      const size_t pos = text.find("block 3S1");
      const size_t digit = text.find('0', pos + 20);
      text[digit] = text[digit] == '5' ? '4' : '5';
      std::ofstream out(path, std::ios::binary);
      out << text;
    }
    bool threw = false;
    try {
      (void)readNNTable(path.string());
    } catch (const std::runtime_error &) {
      threw = true;
    }
    CHECK(threw);
    // Non-finite block values are rejected by both writer and importer.
    NNTable bad = table;
    bad.s3s1[0] = std::numeric_limits<double>::quiet_NaN();
    bool writeThrew = false;
    try {
      writeNNTable(path.string(), bad);
    } catch (const std::invalid_argument &) {
      writeThrew = true;
    }
    CHECK(writeThrew);
    // Build a table whose body is valid but contains nan and has a matching
    // fresh SHA-256, to exercise the reader's own finite check.
    {
      std::ifstream in(path, std::ios::binary);
      std::ostringstream ss;
      ss << in.rdbuf();
      std::string text = ss.str();
      const size_t bodyPos = text.find("block ");
      std::string header = text.substr(0, bodyPos);
      std::string body = text.substr(bodyPos);
      const size_t block3 = body.find("block 3S1\n");
      const size_t valStart = block3 + std::string("block 3S1\n").size();
      const size_t valEnd = body.find(' ', valStart);
      body.replace(valStart, valEnd - valStart, "nan");
      const size_t shaPos = header.find("sha256 ");
      const size_t shaEnd = header.find('\n', shaPos);
      const std::string shaLine = "sha256 " + sha256Hex(body);
      header = header.substr(0, shaPos) + shaLine + header.substr(shaEnd);
      std::ofstream out(path, std::ios::binary);
      out << header << body;
    }
    threw = false;
    try {
      (void)readNNTable(path.string());
    } catch (const std::runtime_error &) {
      threw = true;
    }
    CHECK(threw);
    std::filesystem::remove(path);
    // Interpolation rejects non-finite arguments and table values.
    const NNTable good =
        localGaussianTable(glTailGrid(8, 4, 8.0), -3.0, 2.0, 1);
    bool interpThrew = false;
    try {
      (void)interpolateTable(
          good, good.s3s1, std::numeric_limits<double>::quiet_NaN(), good.p[1]);
    } catch (const std::invalid_argument &) {
      interpThrew = true;
    }
    CHECK(interpThrew);
  }
  // 8b2. Generic partial-wave blocks (P4a-4): pw tokens, channels manifest,
  //      findBlock lookup and malformed/duplicate rejections.
  {
    const RadialGrid g = glTailGrid(12, 6, 8.0);
    NNTable table = localGaussianTable(g, -3.0, 2.0, 1);
    const int np = table.size();
    PWBlock blk;
    blk.lp = 2;
    blk.l = 2;
    blk.s = 1;
    blk.j = 2;
    blk.t = 0;
    blk.values.assign((size_t)np * np, 0.0);
    for (int i = 0; i < np; ++i)
      for (int j = 0; j < np; ++j)
        blk.values[(size_t)i * np + j] = 0.001 * (i + 1) * (j + 1) - 0.5;
    table.pw.push_back(blk);
    table.channels = "1S0 3D2";
    const std::filesystem::path path =
        std::filesystem::temp_directory_path() / "gausscode_test_nn_pw.txt";
    writeNNTable(path.string(), table);
    const NNTable back = readNNTable(path.string());
    CHECK(back.pw.size() == 1);
    CHECK(back.channels == "1S0 3D2");
    CHECK(back.pw[0].lp == 2 && back.pw[0].l == 2 && back.pw[0].s == 1 &&
          back.pw[0].j == 2 && back.pw[0].t == 0);
    for (size_t k = 0; k < blk.values.size(); ++k)
      CHECK_CLOSE(back.pw[0].values[k], blk.values[k], 0.0);
    CHECK(back.findBlock(2, 2, 1, 2, 0) == &back.pw[0].values);
    CHECK(back.findBlock(2, 2, 1, 3, 0) == nullptr);
    CHECK(back.findBlock(0, 0, 0, 0, 1) == &back.s1s0);
    CHECK(back.findBlock(0, 0, 1, 1, 0) == &back.s3s1);
    // The local Gaussian table has no D/P blocks: nullptr.
    CHECK(back.findBlock(0, 2, 1, 1, 0) == nullptr);
    CHECK(back.findBlock(2, 0, 1, 1, 0) == nullptr);
    CHECK(back.findBlock(2, 2, 1, 1, 0) == nullptr);
    CHECK(back.findBlock(1, 1, 1, 0, 1) == nullptr); // p30 empty
    // Invalid pw quantum numbers are rejected by the writer.
    {
      NNTable bad = table;
      bad.pw[0].s = 2;
      bool writeThrew = false;
      try {
        writeNNTable(path.string(), bad);
      } catch (const std::invalid_argument &) {
        writeThrew = true;
      }
      CHECK(writeThrew);
      NNTable badL = table;
      badL.pw[0].l = -1;
      CHECK([&] {
        try {
          writeNNTable(path.string(), badL);
        } catch (const std::invalid_argument &) {
          return true;
        }
        return false;
      }());
      NNTable badParity = table;
      badParity.pw[0].lp = 0;
      badParity.pw[0].l = 0;
      badParity.pw[0].s = 0;
      badParity.pw[0].j = 0;
      badParity.pw[0].t = 0;
      CHECK([&] {
        try {
          writeNNTable(path.string(), badParity);
        } catch (const std::invalid_argument &) {
          return true;
        }
        return false;
      }());
      NNTable badSym = table;
      badSym.s1s0.assign((size_t)np * np, 0.0);
      badSym.s1s0[0] = 1.0;
      badSym.s1s0[1] = 2.0;
      CHECK([&] {
        try {
          writeNNTable(path.string(), badSym);
        } catch (const std::invalid_argument &) {
          return true;
        }
        return false;
      }());
      NNTable badAdj = table;
      badAdj.sd.assign((size_t)np * np, 0.0);
      badAdj.ds.assign((size_t)np * np, 0.0);
      badAdj.sd[0] = 1.0;
      badAdj.ds[0] = 2.0;
      CHECK([&] {
        try {
          writeNNTable(path.string(), badAdj);
        } catch (const std::invalid_argument &) {
          return true;
        }
        return false;
      }());
    }
    // Reader rejections: patch the token in the body, recompute the hash.
    auto rewriteToken = [&](const std::string &from, const std::string &to) {
      std::ifstream in(path, std::ios::binary);
      std::ostringstream ss;
      ss << in.rdbuf();
      std::string text = ss.str();
      const size_t bodyPos = text.find("block ");
      std::string header = text.substr(0, bodyPos);
      std::string body = text.substr(bodyPos);
      const size_t pos = body.find(from);
      CHECK(pos != std::string::npos);
      if (pos == std::string::npos)
        return;
      body.replace(pos, from.size(), to);
      const size_t shaPos = header.find("sha256 ");
      const size_t shaEnd = header.find('\n', shaPos);
      header = header.substr(0, shaPos) + "sha256 " + sha256Hex(body) +
               header.substr(shaEnd);
      std::ofstream out(path, std::ios::binary);
      out << header << body;
    };
    const std::string token = "block pw:2,2,1,2,0";
    const std::vector<std::pair<std::string, std::string>> badTokens = {
        {token, "block pw:2,2,3,2,0"},   // s out of range
        {token, "block pw:2,2,1,5,0"},   // triangle violation
        {token, "block pw:0,0,0,0,1"},   // duplicates a named block
        {token, "block pw:0,0,0,0,0"},   // parity violation
        {token, "block pw:2,2,1"},       // malformed
        {token, "block pw:2,2,1,2,0.5"}, // non-integer field
    };
    for (const auto &rep : badTokens) {
      writeNNTable(path.string(), table);
      rewriteToken(rep.first, rep.second);
      bool threw = false;
      try {
        (void)readNNTable(path.string());
      } catch (const std::runtime_error &) {
        threw = true;
      }
      CHECK(threw);
    }
    // Duplicate pw block: writer rejects; reader rejects a duplicated body.
    {
      NNTable dup = table;
      dup.pw.push_back(blk);
      CHECK([&] {
        try {
          writeNNTable(path.string(), dup);
        } catch (const std::invalid_argument &) {
          return true;
        }
        return false;
      }());
      NNTable one;
      one.p = table.p;
      one.w = table.w;
      one.pw.push_back(blk);
      writeNNTable(path.string(), one);
      std::ifstream in(path.string(), std::ios::binary);
      std::ostringstream ss;
      ss << in.rdbuf();
      std::string text = ss.str();
      const size_t bodyPos = text.find("block ");
      std::string header = text.substr(0, bodyPos);
      std::string body = text.substr(bodyPos);
      body += body;
      const size_t shaPos = header.find("sha256 ");
      const size_t shaEnd = header.find('\n', shaPos);
      header = header.substr(0, shaPos) + "sha256 " + sha256Hex(body) +
               header.substr(shaEnd);
      {
        std::ofstream out(path.string(), std::ios::binary);
        out << header << body;
      }
      bool threw = false;
      try {
        (void)readNNTable(path.string());
      } catch (const std::runtime_error &) {
        threw = true;
      }
      CHECK(threw);
    }
    // Reader rejects a non-symmetric diagonal block (valid hash).
    {
      writeNNTable(path.string(), table);
      std::ifstream in(path.string(), std::ios::binary);
      std::ostringstream ss;
      ss << in.rdbuf();
      std::string text = ss.str();
      const size_t bodyPos = text.find("block ");
      std::string header = text.substr(0, bodyPos);
      std::string body = text.substr(bodyPos);
      const std::string hdr = "block 3S1\n";
      const size_t bpos = body.find(hdr);
      CHECK(bpos != std::string::npos);
      if (bpos != std::string::npos) {
        const size_t rowStart = bpos + hdr.size();
        const size_t sp1 = body.find(' ', rowStart);
        const size_t numEnd = body.find(' ', sp1 + 1);
        body.replace(sp1 + 1, numEnd - (sp1 + 1), "12345.0");
      }
      const size_t shaPos = header.find("sha256 ");
      const size_t shaEnd = header.find('\n', shaPos);
      header = header.substr(0, shaPos) + "sha256 " + sha256Hex(body) +
               header.substr(shaEnd);
      {
        std::ofstream out(path.string(), std::ios::binary);
        out << header << body;
      }
      bool threw = false;
      try {
        (void)readNNTable(path.string());
      } catch (const std::runtime_error &) {
        threw = true;
      }
      CHECK(threw);
    }
    std::filesystem::remove(path);
  }
  // 8c. Solver with an NN table: SU(4) deuteron with a manufactured
  //     separable table equals the same separable force without the table.
  {
    const RadialGrid g = glTailGrid(64, 48, 12.0);
    const Interaction plain = defaultInteraction("separable");
    Basis basis;
    basis.particles = 2;
    basis.dim = 1;
    basis.shapes = 6;
    basis.widths = {0.2, 0.4, 0.8, 1.2, 1.8, 2.5};
    basis.directions.assign(6, 1.0);
    Interaction withNN = plain;
    withNN.strengthMev = 0.0;
    const NNTable table = separableTable(g, plain.strengthMev, plain.rangeFm);
    std::vector<double> extra =
        momentumPairOperator(2, basis, table, NNBlock::S3S1);
    SolveExtras extras;
    extras.extraPotentials[0] = &extra;
    const LevelRow a =
        solveNucleus(2, {0.0}, plain, basis, 1, 1e-8, "0", 0.0).levels.at(0);
    const LevelRow b = solveNucleus(2, {0.0}, withNN, basis, 1, 1e-8, "0", 0.0,
                                    nullptr, nullptr, nullptr, EigenOptions{},
                                    nullptr, PhysConst{}, extras)
                           .levels.at(0);
    std::printf("  deuteron SU(4) separable: E plain %.9f vs NN %.9f\n",
                a.energyMev, b.energyMev);
    CHECK_CLOSE(b.energyMev, a.energyMev, 1e-8);
    CHECK(b.rank == a.rank);
  }
  // 8d. Spin-local A=3,4 with a single isotropic shape: a separable NN table
  //     (1S0 = 3S1 = V) matches the SU(4) path with block V; a spin-dependent
  //     split (1S0 = V, 3S1 = 0) matches SU(4) with V/2 (equal pair
  //     spin-isospin weights in the [111] and alpha states).
  {
    const RadialGrid g = glTailGrid(64, 48, 12.0);
    const Interaction spin = defaultInteraction("spin-local");
    const double R = spin.rangeFm;
    const double b = 0.9; // dimensionless spin-local width
    const double bPhys = b / (R * R);
    for (int particles : {3, 4}) {
      const int d = particles - 1;
      Basis spinBasis;
      spinBasis.particles = particles;
      spinBasis.dim = d;
      spinBasis.shapes = 1;
      spinBasis.widths.assign((size_t)d * d, 0.0);
      for (int a = 0; a < d; ++a)
        spinBasis.widths[(size_t)a * d + a] = b;
      spinBasis.directions.assign(d, 0.0);
      Basis su4Basis = spinBasis;
      su4Basis.widths.assign((size_t)d * d, 0.0);
      for (int a = 0; a < d; ++a)
        su4Basis.widths[(size_t)a * d + a] = bPhys;
      const NNTable base = separableTable(g, -5.0, R);
      double energy[2] = {0.0, 0.0};
      const double split[2][2] = {{1.0, 1.0}, {1.0, 0.0}};
      for (int k = 0; k < 2; ++k) {
        NNTable spinTable = base;
        spinTable.s1s0 = base.s3s1;
        spinTable.s3s1 = base.s3s1;
        for (double &v : spinTable.s1s0)
          v *= split[k][0];
        for (double &v : spinTable.s3s1)
          v *= split[k][1];
        Interaction fnn = spin;
        fnn.strengthMev = 0.0;
        fnn.spinMev = 0.0;
        std::vector<double> spinExtra =
            momentumSpinLocalPotential(particles, spinBasis, spinTable, R);
        SolveExtras spinExtras;
        spinExtras.extraPotentials[0] = &spinExtra;
        const SolveResult sl = solveNucleus(
            particles, {0.0}, fnn, spinBasis, 1, 1e-8, "0", 2e-8, nullptr,
            nullptr, nullptr, EigenOptions{}, nullptr, PhysConst{}, spinExtras);
        energy[k] = sl.levels.at(0).energyMev;
        NNTable su4Table = base;
        su4Table.s3s1 = base.s3s1;
        const double weight = 0.5 * (split[k][0] + split[k][1]);
        for (double &v : su4Table.s3s1)
          v *= weight;
        Interaction fsu4 = defaultInteraction("separable");
        fsu4.rangeFm = R;
        fsu4.strengthMev = 0.0;
        std::vector<double> su4Extra =
            momentumPairOperator(particles, su4Basis, su4Table, NNBlock::S3S1);
        SolveExtras su4Extras;
        su4Extras.extraPotentials[0] = &su4Extra;
        const SolveResult su = solveNucleus(
            particles, {0.0}, fsu4, su4Basis, 1, 1e-8, "0", 0.0, nullptr,
            nullptr, nullptr, EigenOptions{}, nullptr, PhysConst{}, su4Extras);
        const double esu = su.levels.at(0).energyMev;
        std::printf("  A=%d spin-local vs SU(4), split (%g,%g): %.9f vs "
                    "%.9f\n",
                    particles, split[k][0], split[k][1], energy[k], esu);
        CHECK_CLOSE(energy[k], esu, 1e-8);
      }
      CHECK(energy[1] > energy[0]); // less attractive with 3S1 = 0
    }
  }
  // 9. Validation: D-wave blocks are rejected in the L=0 adapter.
  {
    const RadialGrid g = glTailGrid(8, 4, 6.0);
    const NNTable table = separableTable(g, 1.0, 1.77479439);
    Basis basis;
    basis.particles = 2;
    basis.dim = 1;
    basis.shapes = 1;
    basis.widths = {0.5};
    basis.directions = {1.0};
    bool threw = false;
    try {
      (void)momentumPairOperator(2, basis, table, NNBlock::SD);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
  }
  return gausscode_test::finish("TestMomentum");
}
