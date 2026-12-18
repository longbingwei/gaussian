// P4b-3 explicit A=3,4 L=0 spin-isospin sector matrices and cross-sector
// spin-isospin blocks.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <unistd.h>

#include "gausscode/ExplicitSpin.h"
#include "gausscode/Fixture.h"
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
    const LevelRow legacyRow =
        solveNucleus(3, {0.0}, spin, triBasis, 1, 1e-8, "0", 0.0).levels.at(0);
    const double legacy = legacyRow.energyMev;
    const SolveResult explicitRes = solveExplicitSector(
        3, triBasis, spin, {0.0}, 1, 1e-8, Sector{3, 0, 1, 1, 1, 1});
    const LevelRow &explicitRow = explicitRes.levels.at(0);
    std::printf("  triton L=0 spin-local %.9f vs explicit %.9f, ppr %.9f vs "
                "%.9f\n",
                legacy, explicitRow.energyMev,
                legacyRow.pointProtonRadiusFm.value_or(0.0),
                explicitRow.pointProtonRadiusFm.value_or(0.0));
    CHECK_CLOSE(explicitRow.energyMev, legacy, 1e-8);
    CHECK_CLOSE(explicitRow.pointProtonRadiusFm.value_or(0.0),
                legacyRow.pointProtonRadiusFm.value_or(0.0), 1e-8);

    Basis alphaBasis;
    alphaBasis.particles = 4;
    alphaBasis.dim = 3;
    alphaBasis.shapes = 2;
    alphaBasis.widths = {1.0, 0.1,   0.0, 0.1,   0.8, 0.05, 0.0, 0.05, 1.1,
                         0.6, -0.05, 0.0, -0.05, 1.2, 0.1,  0.0, 0.1,  0.9};
    alphaBasis.directions.assign(6, 0.0);
    const LevelRow legacyAlphaRow =
        solveNucleus(4, {0.0}, spin, alphaBasis, 1, 1e-8, "0", 0.0)
            .levels.at(0);
    const SolveResult explicitAlphaRes = solveExplicitSector(
        4, alphaBasis, spin, {0.0}, 1, 1e-8, Sector{4, 0, 0, 0, 0, 1});
    const LevelRow &explicitAlphaRow = explicitAlphaRes.levels.at(0);
    std::printf("  alpha L=0 spin-local %.9f vs explicit %.9f, ppr %.9f vs "
                "%.9f\n",
                legacyAlphaRow.energyMev, explicitAlphaRow.energyMev,
                legacyAlphaRow.pointProtonRadiusFm.value_or(0.0),
                explicitAlphaRow.pointProtonRadiusFm.value_or(0.0));
    CHECK_CLOSE(explicitAlphaRow.energyMev, legacyAlphaRow.energyMev, 1e-8);
    CHECK_CLOSE(explicitAlphaRow.pointProtonRadiusFm.value_or(0.0),
                legacyAlphaRow.pointProtonRadiusFm.value_or(0.0), 1e-8);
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
  // Fixture v4 sector metadata and CLI dispatch.
  {
    const std::filesystem::path dir =
        std::filesystem::temp_directory_path() /
        ("gausscode_test_sector_" + std::to_string((long long)getpid()));
    std::filesystem::create_directories(dir);
    const std::filesystem::path fixture = dir / "triton_v4.txt";
    const std::filesystem::path csv = dir / "out.csv";
    {
      std::ofstream out(fixture);
      out << "# fewbody-cg basis fixture v4\n"
          << "system triton\n"
          << "A 3\n"
          << "channel 0\n"
          << "sector 0 1 1 1 1\n"
          << "force spin-local 2.06472 -38.814608 -5.013184\n"
          << "kernel_force spin-local 2.06472 -38.814608 -5.013184\n"
          << "physconst hbarC=197.3269804 mN=939.0 mpi=138.03 gA=1.29 "
             "fpi=92.4 massP=938.27208943 r_proton=0.84075 "
             "r2_neutron=-0.1155\n"
          << "overlap_tolerance 1e-8\n"
          << "diagonal_floor 0.0\n"
          << "traps 0.0\n"
          << "levels 1\n"
          << "shapes 2\n"
          << "widths\n"
          << "1.0 0.2 0.2 0.8\n"
          << "0.7 -0.1 -0.1 1.2\n"
          << "directions\n"
          << "0 0\n"
          << "0 0\n";
    }
    const Fixture fx = readFixture(fixture.string());
    CHECK(fx.hasSector);
    CHECK(fx.sector.particles == 3 && fx.sector.L == 0 && fx.sector.twoS == 1 &&
          fx.sector.twoJ == 1 && fx.sector.twoT == 1 && fx.sector.parity == 1);
    const std::string command =
        std::string("\"") + GAUSSCODE_BINARY + "\" triton --basis \"" +
        fixture.string() + "\" --csv \"" + csv.string() + "\"> /dev/null 2>&1";
    CHECK(std::system(command.c_str()) == 0);
    std::ifstream in(csv);
    std::string header, row;
    std::getline(in, header);
    std::getline(in, row);
    CHECK(header.find("energy_mev") != std::string::npos);
    CHECK(row.find("A=3 L=0") != std::string::npos);
    std::filesystem::remove_all(dir);
  }
  return gausscode_test::finish("TestExplicitSector");
}
