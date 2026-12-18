// P4b-3 explicit A=3,4 L=0 spin-isospin sector matrices and cross-sector
// spin-isospin blocks.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "gausscode/ExplicitSpin.h"
#include "gausscode/Interaction.h"
#include "gausscode/Sector.h"
#include "gausscode/Solver.h"
#include "gausscode/SpinLocal.h"

using namespace gausscode;

namespace {

double maxAbsDifference(const std::vector<double> &a,
                        const std::vector<double> &b) {
  CHECK(a.size() == b.size());
  double d = 0.0;
  for (size_t i = 0; i < std::min(a.size(), b.size()); ++i)
    d = std::max(d, std::fabs(a[i] - b[i]));
  return d;
}

void checkSymmetric(const std::vector<double> &M, int n, const char *what) {
  double scale = 0.0, asym = 0.0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      scale = std::max(scale, std::fabs(M[(size_t)i * n + j]));
      asym = std::max(asym,
                      std::fabs(M[(size_t)i * n + j] - M[(size_t)j * n + i]));
    }
  CHECK(asym <= 1e-11 * std::max(scale, 1e-30));
  (void)what;
}

} // namespace

int main() {
  // L=0 explicit sector energies agree with the legacy spin-local solver
  // for the known triton and alpha S,T sectors.
  {
    Basis triBasis;
    triBasis.particles = 3;
    triBasis.dim = 2;
    triBasis.shapes = 2;
    triBasis.widths = {1.0, 0.2, 0.2, 0.8, 0.7, -0.1, -0.1, 1.2};
    triBasis.directions.assign(4, 0.0);
    const Interaction spin = defaultInteraction("spin-local");
    const double legacy =
        solveNucleus(3, {0.0}, spin, triBasis, 1, 1e-8, "0", 0.0)
            .levels.at(0)
            .energyMev;
    const double explicitE =
        solveExplicitSpinSector(3, triBasis, spin, 1, 1, 0.0, 1, 1e-8)
            .at(0)
            .energyMev;
    std::printf("  triton L=0 spin-local %.9f vs explicit %.9f\n", legacy,
                explicitE);
    CHECK_CLOSE(explicitE, legacy, 1e-8);

    Basis alphaBasis;
    alphaBasis.particles = 4;
    alphaBasis.dim = 3;
    alphaBasis.shapes = 2;
    alphaBasis.widths = {1.0, 0.1,   0.0, 0.1,   0.8, 0.05, 0.0, 0.05, 1.1,
                         0.6, -0.05, 0.0, -0.05, 1.2, 0.1,  0.0, 0.1,  0.9};
    alphaBasis.directions.assign(6, 0.0);
    const double legacyAlpha =
        solveNucleus(4, {0.0}, spin, alphaBasis, 1, 1e-8, "0", 0.0)
            .levels.at(0)
            .energyMev;
    const double explicitAlpha =
        solveExplicitSpinSector(4, alphaBasis, spin, 0, 0, 0.0, 1, 1e-8)
            .at(0)
            .energyMev;
    std::printf("  alpha L=0 spin-local %.9f vs explicit %.9f\n", legacyAlpha,
                explicitAlpha);
    CHECK_CLOSE(explicitAlpha, legacyAlpha, 1e-8);
  }
  // Other A=3,4 S,T sectors construct finite symmetric matrices.
  {
    Basis tri;
    tri.particles = 3;
    tri.dim = 2;
    tri.shapes = 1;
    tri.widths = {1.0, 0.0, 0.0, 1.0};
    tri.directions = {0.0, 0.0};
    const ExplicitSectorMatrices m =
        buildExplicitSectorMatrices(3, tri, 3, 1); // S=3/2,T=1/2
    CHECK(m.internalDim == 2);
    checkSymmetric(m.overlap, m.internalDim * m.shapes, "overlap");
    checkSymmetric(m.central, m.internalDim * m.shapes, "central");
    for (double v : m.central)
      CHECK(std::isfinite(v));
    Basis alpha;
    alpha.particles = 4;
    alpha.dim = 3;
    alpha.shapes = 1;
    alpha.widths = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    alpha.directions.assign(3, 0.0);
    const ExplicitSectorMatrices ma =
        buildExplicitSectorMatrices(4, alpha, 4, 0); // S=2,T=0
    CHECK(ma.internalDim == 2);
    checkSymmetric(ma.overlap, ma.internalDim * ma.shapes, "alpha overlap");
    for (double v : ma.overlap)
      CHECK(std::isfinite(v));
  }
  // Cross-sector spin-isospin blocks: same-space agreement with stored
  // projectors/permutations, orthogonality of different S spaces.
  {
    const SpinIsospinSpace tri = spinIsospinSpace(3, 1, 1);
    const SpinIsospinSpace triH = spinIsospinSpace(3, 3, 1);
    const auto overlap = spinIsospinOverlap(tri, tri);
    std::vector<double> identity((size_t)tri.dim * tri.dim, 0.0);
    for (int i = 0; i < tri.dim; ++i)
      identity[(size_t)i * tri.dim + i] = 1.0;
    CHECK(maxAbsDifference(overlap, identity) < 1e-12);
    const auto crossOverlap = spinIsospinOverlap(tri, triH);
    CHECK(maxAbsDifference(
              crossOverlap,
              std::vector<double>((size_t)tri.dim * triH.dim, 0.0)) < 1e-12);
    const auto pSame = spinIsospinPairProjector(tri, tri, 0, 0, 1);
    CHECK(maxAbsDifference(pSame, tri.pairProjector(0, 0, 1)) < 1e-12);
    const auto pCross = spinIsospinPairProjector(tri, triH, 0, 0, 1);
    CHECK(maxAbsDifference(
              pCross, std::vector<double>((size_t)tri.dim * triH.dim, 0.0)) <
          1e-12);
    const auto permSame = spinIsospinPermutation(tri, tri, {1, 0, 2}, true);
    CHECK(maxAbsDifference(permSame, tri.permutationMatrix({1, 0, 2}, true)) <
          1e-12);
  }
  return gausscode_test::finish("TestExplicitSector");
}
