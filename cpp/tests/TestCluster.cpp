// P4b-4: explicit A=5,6 cluster spin-isospin states, explicit
// antisymmetrizer weights matching the SU(4) [41]/[42] projectors, partner
// resolution, spectrum parity with explicit weights and CLI sector labels.
#include "TestHarness.h"
#include "TestSections.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

#include <unistd.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "gausscode/Cluster.h"
#include "gausscode/ClusterSpin.h"
#include "gausscode/EftOperators.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/Fixture.h"
#include "gausscode/Geometry.h"
#include "gausscode/Interaction.h"
#include "gausscode/Momentum.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/Perturbation.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/Sector.h"
#include "gausscode/Solver.h"
#include "gausscode/Symmetry.h"
#include "gausscode/extended/TableSolver.h"

#include "gausscode/extended/TableKernels.h"
using namespace gausscode;
namespace fs = std::filesystem;

namespace {

double maxAbsDifference(const std::vector<double> &a,
                        const std::vector<double> &b) {
  CHECK(a.size() == b.size());
  double d = 0.0;
  for (size_t i = 0; i < std::min(a.size(), b.size()); ++i)
    d = std::max(d, std::fabs(a[i] - b[i]));
  return d;
}

int swapBits(int word, int i, int j) {
  const int bi = (word >> i) & 1;
  const int bj = (word >> j) & 1;
  if (bi == bj)
    return word;
  return word ^ (1 << i) ^ (1 << j);
}

// sum_{a<b} <chi| sigma_a.sigma_b |chi> (or tau): swap P_ab gives
// sigma_a.sigma_b = 2 P^spin_ab - 1 on the spin (isospin) word.
double pairSum(const ClusterInternalState &st, bool spin) {
  const int A = st.particles, wc = 1 << A;
  double sum = 0.0;
  for (int a = 0; a < A; ++a)
    for (int b = a + 1; b < A; ++b) {
      double ex = 0.0;
      for (int sw = 0; sw < wc; ++sw) {
        const int sw2 = spin ? swapBits(sw, a, b) : sw;
        for (int iw = 0; iw < wc; ++iw) {
          const int iw2 = spin ? iw : swapBits(iw, a, b);
          ex += st.amplitudes[(size_t)sw * wc + iw] *
                st.amplitudes[(size_t)sw2 * wc + iw2];
        }
      }
      sum += 2.0 * ex - 1.0;
    }
  return sum;
}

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

// Cholesky inverse/determinant for the independent spin-block check.
double spdInverseDet(const double *A, int d, double *inv) {
  double L[25] = {};
  for (int r = 0; r < d; ++r) {
    for (int c = 0; c <= r; ++c) {
      double s = A[r * d + c];
      for (int k = 0; k < c; ++k)
        s -= L[r * d + k] * L[c * d + k];
      if (r == c)
        L[r * d + r] = std::sqrt(s);
      else
        L[r * d + c] = s / L[c * d + c];
    }
  }
  double det = 1.0;
  for (int r = 0; r < d; ++r)
    det *= L[r * d + r] * L[r * d + r];
  double Linv[25] = {};
  for (int r = 0; r < d; ++r) {
    Linv[r * d + r] = 1.0 / L[r * d + r];
    for (int c = r + 1; c < d; ++c) {
      double s = 0.0;
      for (int k = r; k < c; ++k)
        s += L[c * d + k] * Linv[k * d + r];
      Linv[c * d + r] = -s / L[c * d + c];
    }
  }
  for (int r = 0; r < d; ++r)
    for (int c = 0; c < d; ++c) {
      double s = 0.0;
      for (int k = std::max(r, c); k < d; ++k)
        s += Linv[k * d + r] * Linv[k * d + c];
      inv[r * d + c] = s;
    }
  return det;
}

Basis truncateBasis(const Basis &src, int shapes) {
  const int n = std::min(shapes, src.shapes);
  Basis out;
  out.particles = src.particles;
  out.dim = src.dim;
  out.shapes = n;
  out.widths.assign(src.widths.begin(),
                    src.widths.begin() + (size_t)n * src.dim * src.dim);
  out.directions.assign(src.directions.begin(),
                        src.directions.begin() + (size_t)n * src.dim);
  return out;
}

Basis smallBasis(int particles, int shapes) {
  Basis b;
  b.particles = particles;
  b.dim = particles - 1;
  b.shapes = shapes;
  b.widths.assign((size_t)shapes * b.dim * b.dim, 0.0);
  for (int s = 0; s < shapes; ++s) {
    double *B = &b.widths[(size_t)s * b.dim * b.dim];
    // Isotropic identity for the first shape (A=6 valence-exchange
    // invariant), a generic diagonally dominant matrix for the others.
    if (s == 0) {
      for (int a = 0; a < b.dim; ++a)
        B[a * b.dim + a] = 1.0;
    } else {
      for (int a = 0; a < b.dim; ++a) {
        B[a * b.dim + a] = 0.7 + 0.1 * a + 0.05 * s;
        for (int c = a + 1; c < b.dim; ++c) {
          const double v = 0.02 * (a + 1) - 0.01 * c;
          B[a * b.dim + c] = v;
          B[c * b.dim + a] = v;
        }
      }
    }
  }
  b.directions.assign((size_t)shapes * b.dim, 0.0);
  if (particles == 5) {
    b.directions = {1.0, 0.0, 0.0, 0.0, 0.2, 0.8, -0.3, 0.1};
  } else {
    for (int s = 0; s < shapes; ++s)
      for (int a = 0; a < b.dim; ++a)
        b.directions[(size_t)s * b.dim + a] = 0.1 * (a + 1) * (s + 1);
  }
  return b;
}

fs::path fixtureDirectory() {
  if (const char *env = std::getenv("GAUSSCODE_FIXTURES"))
    return fs::path(env);
  return fs::path(GAUSSCODE_BINARY).parent_path() / "fixtures";
}

std::vector<std::string> splitCsvLine(const std::string &line) {
  std::vector<std::string> out;
  std::string field;
  for (char c : line) {
    if (c == ',') {
      out.push_back(field);
      field.clear();
    } else if (c != '\r') {
      field.push_back(c);
    }
  }
  out.push_back(field);
  return out;
}

void writeFixtureV4(const fs::path &path, const std::string &system, int A,
                    const std::string &channel, const std::string &sectorLine,
                    const Interaction &force, const Basis &basis,
                    const Basis &alpha, const std::vector<double> &traps,
                    int levels, double overlapTolerance, double diagonalFloor) {
  std::ofstream out(path);
  out << std::setprecision(17);
  out << "# fewbody-cg basis fixture v4\n";
  out << "system " << system << "\n";
  out << "A " << A << "\n";
  out << "channel " << channel << "\n";
  if (!sectorLine.empty())
    out << "sector " << sectorLine << "\n";
  for (const char *key : {"force", "kernel_force"})
    out << key << " " << force.kind << " " << force.rangeFm << " "
        << force.strengthMev << " " << force.spinMev << "\n";
  if (force.separablePair)
    out << "separable_pair " << force.separablePair->singletMev << " "
        << force.separablePair->singletRangeFm << " "
        << force.separablePair->tripletMev << " "
        << force.separablePair->tripletRangeFm << "\n";
  out << "physconst hbarC=197.3269804 mN=939.0 mpi=138.03 gA=1.29 "
         "fpi=92.4 massP=938.27208943 r_proton=0.84075 "
         "r2_neutron=-0.1155\n";
  out << "overlap_tolerance " << overlapTolerance << "\n";
  out << "diagonal_floor " << diagonalFloor << "\n";
  out << "traps";
  for (double t : traps)
    out << " " << t;
  out << "\n";
  out << "levels " << levels << "\n";
  out << "shapes " << basis.shapes << "\n";
  out << "widths\n";
  for (int s = 0; s < basis.shapes; ++s) {
    for (int k = 0; k < basis.dim * basis.dim; ++k)
      out << (k ? " " : "")
          << basis.widths[(size_t)s * basis.dim * basis.dim + k];
    out << "\n";
  }
  out << "directions\n";
  for (int s = 0; s < basis.shapes; ++s) {
    for (int k = 0; k < basis.dim; ++k)
      out << (k ? " " : "") << basis.directions[(size_t)s * basis.dim + k];
    out << "\n";
  }
  out << "alpha_shapes " << alpha.shapes << "\n";
  out << "alpha_widths\n";
  for (int s = 0; s < alpha.shapes; ++s) {
    for (int k = 0; k < 9; ++k)
      out << (k ? " " : "") << alpha.widths[(size_t)s * 9 + k];
    out << "\n";
  }
  out << "alpha_directions\n";
  for (int s = 0; s < alpha.shapes; ++s) {
    for (int k = 0; k < 3; ++k)
      out << (k ? " " : "") << alpha.directions[(size_t)s * 3 + k];
    out << "\n";
  }
}

void checkSameLevels(const SolveResult &a, const SolveResult &b,
                     double tolerance) {
  CHECK(a.levels.size() == b.levels.size());
  if (a.levels.size() != b.levels.size())
    return;
  CHECK(a.rank == b.rank);
  for (size_t i = 0; i < a.levels.size(); ++i) {
    const LevelRow &ra = a.levels[i], &rb = b.levels[i];
    CHECK(ra.channel == rb.channel);
    CHECK(ra.index == rb.index);
    CHECK_CLOSE(rb.energyMev, ra.energyMev, tolerance);
    CHECK_CLOSE(rb.matterRadiusFm, ra.matterRadiusFm, 1e-7);
    if (ra.relativeEnergyMev && rb.relativeEnergyMev)
      CHECK_CLOSE(*rb.relativeEnergyMev, *ra.relativeEnergyMev, tolerance);
    else
      CHECK(!ra.relativeEnergyMev.has_value() ==
            !rb.relativeEnergyMev.has_value());
  }
}

} // namespace

int main(int argc, char **argv) {
  const std::vector<std::string> sections = {
      "states",     "solves",     "l2",  "pt",       "pt_ppi",
      "pt_stageb5", "pt_stageb6", "cli", "separable"};
  const gausscode_test::SectionSelection selection =
      gausscode_test::parseSectionSelection(argc, argv, sections);
  if (!selection.valid) {
    std::fprintf(stderr, "TestCluster: %s\n", selection.error.c_str());
    return 2;
  }
  if (selection.list) {
    gausscode_test::printSections(sections);
    return 0;
  }
  const fs::path dir = fixtureDirectory();
  const fs::path nalphaPath = dir / "nalpha_reduced.txt";
  const fs::path a6Path = dir / "a6_free.txt";
  Fixture nalphaFx, a6Fx;
  Basis nalphaBasis, nalphaAlpha, a6Basis, a6Alpha;
  const bool haveNalpha = fs::exists(nalphaPath);
  const bool haveA6 = fs::exists(a6Path);
  if (selection.run("solves") || selection.run("cli")) {
    if (haveNalpha) {
      nalphaFx = readFixture(nalphaPath.string());
      nalphaBasis = truncateBasis(nalphaFx.basis, 60);
      nalphaAlpha = truncateBasis(nalphaFx.alphaBasis, 30);
    }
    if (haveA6) {
      a6Fx = readFixture(a6Path.string());
      a6Basis = truncateBasis(a6Fx.basis, 30);
      a6Alpha = truncateBasis(a6Fx.alphaBasis, 12);
    }
  }
  gausscode_test::runSelectedSection(selection, "states", [&]() {
    // 1. Explicit cluster states: orthonormal, S^2 and T^2 eigenstates.
    for (int A : {5, 6}) {
      const auto states = clusterInternalStates(A);
      const int expected = A == 5 ? 4 : 6;
      CHECK((int)states.size() == expected);
      std::vector<int> id(A);
      std::iota(id.begin(), id.end(), 0);
      for (int a = 0; a < expected; ++a) {
        const ClusterInternalState &sa = states[a];
        CHECK(sa.particles == A);
        double norm2 = 0.0;
        for (double v : sa.amplitudes)
          norm2 += v * v;
        CHECK_CLOSE(norm2, 1.0, 1e-12);
        const double S = 0.5 * sa.twoS, T = 0.5 * sa.twoT;
        CHECK_CLOSE(pairSum(sa, true), 2.0 * S * (S + 1.0) - 1.5 * A, 1e-12);
        CHECK_CLOSE(pairSum(sa, false), 2.0 * T * (T + 1.0) - 1.5 * A, 1e-12);
        for (int b = 0; b < expected; ++b)
          CHECK_CLOSE(clusterPermutationOverlap(sa, states[b], id),
                      a == b ? 1.0 : 0.0, 1e-12);
      }
    }
    std::printf("  cluster internal states A=5 (4) and A=6 (6) OK\n");
  });

  // 2. Explicit antisymmetrizer weights reproduce the SU(4) [41]/[42]
  //    projector weights up to the constants 1/4 (A=5) and 1/9 (A=6).
  gausscode_test::runSelectedSection(selection, "states", [&]() {
    const SpatialWeights sw5 = spatialWeights(5);
    const auto st5 = clusterInternalStates(5);
    const std::vector<double> w5 = explicitClusterWeights(5, 0);
    CHECK(w5.size() == sw5.labels.size());
    int coreCount = 0;
    double sum = 0.0;
    for (size_t p = 0; p < sw5.labels.size(); ++p) {
      const auto &lab = sw5.labels[p];
      const int sgn = permutationSign(lab);
      const double c = clusterPermutationOverlap(st5[0], st5[0], lab);
      const double expectedCore = (lab[4] == 4) ? 1.0 : -0.25;
      CHECK_CLOSE(sgn * c, expectedCore, 1e-12);
      if (lab[4] == 4)
        ++coreCount;
      CHECK_CLOSE(w5[p] * 4.0, sw5.weights[p], 1e-13);
      CHECK_CLOSE(w5[p], sgn * c / 120.0, 1e-13);
      sum += w5[p];
      for (int b = 1; b < 4; ++b)
        CHECK_CLOSE(clusterPermutationOverlap(st5[b], st5[0], lab), 0.0, 1e-13);
    }
    CHECK(coreCount == 24);
    CHECK_CLOSE(sum, 0.0, 1e-12);
    for (int comp = 1; comp < 4; ++comp)
      CHECK(maxAbsDifference(explicitClusterWeights(5, comp), w5) < 1e-13);

    const SpatialWeights sw6 = spatialWeights(6);
    const auto st6 = clusterInternalStates(6);
    const std::vector<double> w6 = explicitClusterWeights(6, 0);
    CHECK(w6.size() == sw6.labels.size());
    const double classValue[3] = {1.0 / 6.0, -0.25, 1.0};
    double sum6 = 0.0;
    for (size_t p = 0; p < sw6.labels.size(); ++p) {
      const auto &lab = sw6.labels[p];
      const int sgn = permutationSign(lab);
      const double c = clusterPermutationOverlap(st6[0], st6[0], lab);
      const int overlap = (lab[4] >= 4 ? 1 : 0) + (lab[5] >= 4 ? 1 : 0);
      CHECK_CLOSE(sgn * c, classValue[overlap], 1e-12);
      CHECK_CLOSE(w6[p] * 9.0, sw6.weights[p], 1e-13);
      sum6 += w6[p];
      for (int b = 1; b < 6; ++b)
        CHECK_CLOSE(clusterPermutationOverlap(st6[b], st6[0], lab), 0.0, 1e-13);
    }
    CHECK_CLOSE(sum6, 0.0, 1e-12);
    for (int comp = 1; comp < 6; ++comp)
      CHECK(maxAbsDifference(explicitClusterWeights(6, comp), w6) < 1e-13);
    std::printf("  explicit weights match [41]/[42] projectors (1/4, 1/9)\n");
  });

  // 2b. Cluster pair spin-isospin blocks: permutation identity matches the
  //     explicit antisymmetrizer weights; the summed spin-spin operator
  //     reproduces the total-S relation on every cluster component.
  gausscode_test::runSelectedSection(selection, "states", [&]() {
    for (int A : {5, 6}) {
      const auto states = clusterInternalStates(A);
      const int nint = (int)states.size();
      double factorial = 1.0;
      for (int k = 2; k <= A; ++k)
        factorial *= k;
      const auto id = clusterPairBlocks(A, ClusterPairOperator::Identity);
      const auto ss = clusterPairBlocks(A, ClusterPairOperator::SpinSpin);
      const auto p1 = clusterPairBlocks(A, ClusterPairOperator::Project1S0);
      const auto p3 = clusterPairBlocks(A, ClusterPairOperator::Project3S1);
      const auto w = explicitClusterWeights(A, 0);
      CHECK(id.components == nint && id.pairs == A * (A - 1) / 2);
      CHECK((int)id.permutations == (int)w.size());
      double idErr = 0.0, ssErr = 0.0, scale = 0.0;
      for (int q = 0; q < id.permutations; ++q)
        for (int p = 0; p < id.pairs; ++p)
          for (int a = 0; a < nint; ++a)
            for (int b = 0; b < nint; ++b) {
              const double expected = (a == b) ? w[(size_t)q] : 0.0;
              idErr = std::max(idErr, std::fabs(id.at(q, p, a, b) - expected));
              CHECK(std::isfinite(ss.at(q, p, a, b)));
              CHECK(std::isfinite(p1.at(q, p, a, b)));
              CHECK(std::isfinite(p3.at(q, p, a, b)));
              scale = std::max(scale, std::fabs(ss.at(q, p, a, b)));
            }
      for (int a = 0; a < nint; ++a) {
        const double S = 0.5 * states[(size_t)a].twoS;
        const double total = 2.0 * S * (S + 1.0) - 1.5 * A;
        double sum = 0.0;
        for (int p = 0; p < id.pairs; ++p)
          sum += ss.at(0, p, a, a);
        ssErr = std::max(ssErr, std::fabs(sum - total / factorial));
      }
      CHECK(idErr < 1e-12);
      CHECK(ssErr < 1e-11 * std::max(1.0, scale));
      std::printf("  cluster pair blocks A=%d: identity %.1e spin-spin %.1e\n",
                  A, idErr, ssErr);
    }
    // General pair spin-isospin transition blocks reduce to the projectors.
    {
      const ClusterPairBlocks p1s0 =
          clusterPairBlocks(5, ClusterPairOperator::Project1S0);
      const ClusterPairBlocks p3s1 =
          clusterPairBlocks(5, ClusterPairOperator::Project3S1);
      const ClusterPairTransitionBlocks tr0 =
          clusterPairTransitionBlocks(5, 0, 1, 0, 0);
      double d0 = 0.0;
      for (int q = 0; q < p1s0.permutations; ++q)
        for (int p = 0; p < p1s0.pairs; ++p)
          for (int a = 0; a < p1s0.components; ++a)
            for (int b = 0; b < p1s0.components; ++b)
              d0 = std::max(
                  d0, std::fabs(tr0.at(q, p, a, b) - p1s0.at(q, p, a, b)));
      CHECK(d0 < 1e-12);
      const ClusterPairTransitionBlocks t10 =
          clusterPairTransitionBlocks(5, 1, 0, 0, 0);
      const ClusterPairTransitionBlocks t11 =
          clusterPairTransitionBlocks(5, 1, 0, 1, 1);
      const ClusterPairTransitionBlocks t12 =
          clusterPairTransitionBlocks(5, 1, 0, 2, 2);
      double d3 = 0.0;
      for (int q = 0; q < p3s1.permutations; ++q)
        for (int p = 0; p < p3s1.pairs; ++p)
          for (int a = 0; a < p3s1.components; ++a)
            for (int b = 0; b < p3s1.components; ++b) {
              const double sum =
                  t10.at(q, p, a, b) + t11.at(q, p, a, b) + t12.at(q, p, a, b);
              d3 = std::max(d3, std::fabs(sum - p3s1.at(q, p, a, b)));
            }
      CHECK(d3 < 1e-12);
      std::printf("  cluster pair transition blocks: 1S0 %.1e 3S1-sum %.1e\n",
                  d0, d3);
    }
  });

  // 2b2. R288: independent spin-spin block and pair-image validation.
  // The expected spin block applies sigma_i.sigma_j directly to physical
  // pairs (i,j) and U_q bit permutations, without clusterPairBlocks or
  // clusterPairPermutationMap; the expected p1/p3 blocks use the same
  // direct bit operators. This independently checks the pair image map
  // used by the analytic cluster and transition table kernels.
  gausscode_test::runSelectedSection(selection, "states", [&]() {
    for (int A : {5, 6}) {
      Basis b;
      b.particles = A;
      b.dim = A - 1;
      b.shapes = 1;
      const int d = b.dim;
      b.widths.assign((size_t)d * d, 0.0);
      b.directions.assign((size_t)d, 0.0);
      for (int a = 0; a < d; ++a)
        for (int c = 0; c < d; ++c)
          b.widths[(size_t)a * d + c] =
              (a == c) ? (0.7 + 0.11 * a) : 0.013 * (a + c + 1);
      const double rangeFm = 2.0;
      const ClusterSpinMatrices m =
          buildClusterSpinMatrices(A, b, rangeFm, PhysConst{}, 0);
      const auto states = clusterInternalStates(A);
      const int nint = (int)states.size();
      const SpatialWeights sw = spatialWeights(A);
      const std::vector<int> pairMap = clusterPairPermutationMap(A);
      const ClusterPairBlocks p1 =
          clusterPairBlocks(A, ClusterPairOperator::Project1S0);
      const ClusterPairBlocks p3 =
          clusterPairBlocks(A, ClusterPairOperator::Project3S1);
      const ClusterPairTransitionBlocks tr1s0 =
          clusterPairTransitionBlocks(A, 0, 1, 0, 0);
      const ClusterPairTransitionBlocks tr3a =
          clusterPairTransitionBlocks(A, 1, 0, 0, 0);
      const ClusterPairTransitionBlocks tr3b =
          clusterPairTransitionBlocks(A, 1, 0, 1, 1);
      const ClusterPairTransitionBlocks tr3c =
          clusterPairTransitionBlocks(A, 1, 0, 2, 2);
      const Geometry geo(A);
      const auto &frames = geo.frames();
      const int npair = geo.nPairs();
      const int W = 1 << A;
      double factorial = 1.0;
      for (int k = 2; k <= A; ++k)
        factorial *= k;
      std::vector<std::pair<int, int>> pairs;
      for (int i = 0; i < A; ++i)
        for (int j = i + 1; j < A; ++j)
          pairs.emplace_back(i, j);
      const KetBuffers kb = ketBuffers(A, b, false, nullptr);
      const double *Bi = &b.widths[0];
      const double formWidth = 4.0 / (rangeFm * rangeFm);
      std::vector<double> spinExpected((size_t)nint * nint, 0.0);
      double projectErr = 0.0, scale = 0.0;
      for (int q = 0; q < p1.permutations; ++q) {
        const auto &label = sw.labels[(size_t)q];
        const double sign = permutationSign(label);
        const double *Brot = &kb.widths[(size_t)(kb.offsets[0] + q) * d * d];
        double sum[25] = {}, inv[25] = {};
        for (int z = 0; z < d * d; ++z)
          sum[z] = Bi[z] + Brot[z];
        const double det = spdInverseDet(sum, d, inv);
        const double ov = std::pow(det, -1.5);
        std::vector<int> seen((size_t)npair, 0);
        for (int k = 0; k < npair; ++k) {
          const int mapped = pairMap[(size_t)q * npair + k];
          CHECK(mapped >= 0 && mapped < npair);
          if (mapped >= 0 && mapped < npair)
            ++seen[(size_t)mapped];
          const int i = pairs[(size_t)k].first;
          const int j = pairs[(size_t)k].second;
          const double *nk = &frames[((size_t)k * d + (d - 1)) * d];
          double dotn = 0.0;
          for (int a = 0; a < d; ++a)
            for (int c = 0; c < d; ++c)
              dotn += nk[a] * inv[a * d + c] * nk[c];
          const double local = ov * std::pow(1.0 + formWidth * dotn, -1.5);
          for (int a = 0; a < nint; ++a)
            for (int b2 = 0; b2 < nint; ++b2) {
              double me1 = 0.0, me3 = 0.0, meSpin = 0.0;
              for (int sw0 = 0; sw0 < W; ++sw0) {
                const int swP = permuteWord(sw0, label);
                const int swS = permuteWord(swapBits(sw0, i, j), label);
                for (int iw0 = 0; iw0 < W; ++iw0) {
                  const double ampB =
                      states[(size_t)b2].amplitudes[(size_t)sw0 * W + iw0];
                  if (ampB == 0.0)
                    continue;
                  const int iwP = permuteWord(iw0, label);
                  const int iwS = permuteWord(swapBits(iw0, i, j), label);
                  const double aPP =
                      states[(size_t)a].amplitudes[(size_t)swP * W + iwP];
                  const double aSP =
                      states[(size_t)a].amplitudes[(size_t)swS * W + iwP];
                  const double aPS =
                      states[(size_t)a].amplitudes[(size_t)swP * W + iwS];
                  const double aSS =
                      states[(size_t)a].amplitudes[(size_t)swS * W + iwS];
                  me1 += ampB * 0.25 * (aPP - aSP + aPS - aSS);
                  me3 += ampB * 0.25 * (aPP + aSP - aPS - aSS);
                  meSpin += ampB * (2.0 * aSP - aPP);
                }
              }
              const double spinPref = sign / factorial;
              const double pref = spinPref * local;
              spinExpected[(size_t)a * nint + b2] += pref * meSpin;
              const double e1 = spinPref * me1;
              const double e3 = spinPref * me3;
              const double tr3 = tr3a.at(q, mapped, a, b2) +
                                 tr3b.at(q, mapped, a, b2) +
                                 tr3c.at(q, mapped, a, b2);
              projectErr =
                  std::max(projectErr,
                           std::max({std::fabs(e1 - p1.at(q, mapped, a, b2)),
                                     std::fabs(e3 - p3.at(q, mapped, a, b2)),
                                     std::fabs(e1 - tr1s0.at(q, mapped, a, b2)),
                                     std::fabs(e3 - tr3)}));
              scale = std::max({scale, std::fabs(e1), std::fabs(e3),
                                std::fabs(p1.at(q, mapped, a, b2)),
                                std::fabs(p3.at(q, mapped, a, b2)),
                                std::fabs(tr1s0.at(q, mapped, a, b2)),
                                std::fabs(tr3)});
            }
        }
        for (int k = 0; k < npair; ++k)
          CHECK(seen[(size_t)k] == 1);
      }
      double spinErr = 0.0, spinScale = 0.0;
      for (int a = 0; a < nint; ++a)
        for (int b2 = 0; b2 < nint; ++b2) {
          const size_t z = (size_t)a * nint + b2;
          spinErr = std::max(spinErr, std::fabs(spinExpected[z] - m.spin[z]));
          spinScale = std::max(
              {spinScale, std::fabs(spinExpected[z]), std::fabs(m.spin[z])});
        }
      CHECK(scale > 1e-12);
      CHECK(projectErr <= 1e-10 * std::max(1.0, scale));
      CHECK(spinScale > 1e-12);
      CHECK(spinErr <= 1e-10 * std::max(1.0, spinScale));
      std::printf("  independent spin/pair-block A=%d: p1/p3 %.2e spin %.2e\n",
                  A, projectErr / std::max(1.0, scale),
                  spinErr / std::max(1.0, spinScale));
    }
  });

  // 2c. A=5,6 spin-local cluster solver: central limit matches the SU(4)
  //     local path, A=5 components stay degenerate, and A=6 splits the
  //     (S,T)=(1,0)/(0,1) partners by the total-spin sigma.sigma factor.
  gausscode_test::runSelectedSection(selection, "solves", [&]() {
    const Basis a4 = smallBasis(4, 1);
    auto anisotropic = [](int A) {
      Basis b;
      b.particles = A;
      b.dim = A - 1;
      b.shapes = 1;
      b.widths.assign((size_t)b.dim * b.dim, 0.0);
      for (int a = 0; a < b.dim; ++a)
        for (int c = 0; c < b.dim; ++c)
          b.widths[(size_t)a * b.dim + c] =
              (a == c) ? 1.0 + 0.13 * a : 0.015 * (a + c + 1);
      b.directions.assign((size_t)b.dim, 0.0);
      for (int a = 0; a < b.dim; ++a)
        b.directions[(size_t)a] = 0.11 * (a + 1);
      return b;
    };
    const Basis b5 = anisotropic(5);
    const Basis b6 = anisotropic(6);
    const std::vector<double> traps = {20.0};
    const Interaction local =
        makeInteraction("local", 2.0, -10.0, 0.0, true, true, true);
    const Interaction spin0 =
        makeInteraction("spin-local", 2.0, -10.0, 0.0, true, true, true);
    const SolveResult l5 = solveNalpha(traps, local, b5, a4, 1, 1e-8, "S");
    const SolveResult s5 = solveNalpha(traps, spin0, b5, a4, 1, 1e-8, "S");
    CHECK(l5.levels.size() == 1 && s5.levels.size() == 1);
    CHECK_CLOSE(
        *s5.levels[0].relativeEnergyMev, *l5.levels[0].relativeEnergyMev,
        1e-8 * std::max(1.0, std::fabs(*l5.levels[0].relativeEnergyMev)));
    CHECK_CLOSE(*s5.levels[0].alphaEnergyMev, *l5.levels[0].alphaEnergyMev,
                1e-8 * std::max(1.0, std::fabs(*l5.levels[0].alphaEnergyMev)));
    const SolveResult l5P = solveNalpha(traps, local, b5, a4, 1, 1e-8, "P");
    const SolveResult s5P = solveNalpha(traps, spin0, b5, a4, 1, 1e-8, "P");
    CHECK(l5P.levels.size() == 1 && s5P.levels.size() == 1);
    CHECK_CLOSE(
        *s5P.levels[0].relativeEnergyMev, *l5P.levels[0].relativeEnergyMev,
        1e-7 * std::max(1.0, std::fabs(*l5P.levels[0].relativeEnergyMev)));
    const SolveResult l6 = solveA6(traps, local, b6, a4, 1, 1e-8);
    const SolveResult s6 = solveA6(traps, spin0, b6, a4, 1, 1e-8);
    CHECK(l6.levels.size() == 1 && s6.levels.size() == 1);
    CHECK_CLOSE(
        *s6.levels[0].relativeEnergyMev, *l6.levels[0].relativeEnergyMev,
        1e-8 * std::max(1.0, std::fabs(*l6.levels[0].relativeEnergyMev)));
    CHECK_CLOSE(*s6.levels[0].alphaEnergyMev, *l6.levels[0].alphaEnergyMev,
                1e-8 * std::max(1.0, std::fabs(*l6.levels[0].alphaEnergyMev)));

    const ClusterSpinMatrices m5 =
        buildClusterSpinMatrices(5, b5, spin0.rangeFm);
    CHECK(m5.components == 4 && m5.shapes == 1);
    const double norm5 = m5.overlap[0];
    const double r5 = m5.spin[0] / norm5;
    for (int a = 0; a < 4; ++a)
      for (int b2 = 0; b2 < 4; ++b2) {
        const double got = m5.spin[(size_t)a * 4 + b2] / norm5;
        const double want = (a == b2) ? r5 : 0.0;
        CHECK_CLOSE(got, want, 1e-12 * std::max(1.0, std::fabs(r5)));
      }
    const ClusterSpinMatrices m6 =
        buildClusterSpinMatrices(6, b6, spin0.rangeFm);
    CHECK(m6.components == 6 && m6.shapes == 1);
    const int N6 = 6;
    CHECK((int)m6.overlap.size() == N6 * N6);
    const double norm6 = m6.overlap[0];
    const double r0 = m6.spin[0] / norm6;
    const double r3 = m6.spin[(size_t)3 * N6 + 3] / norm6;
    for (int a = 0; a < 6; ++a)
      for (int b2 = 0; b2 < 6; ++b2) {
        const double got = m6.spin[(size_t)a * N6 + b2] / norm6;
        const double want = (a == b2) ? ((a < 3) ? r0 : r3) : 0.0;
        CHECK_CLOSE(got, want, 1e-12 * std::max(1.0, std::fabs(r0)));
      }
    const Interaction spinOnly =
        makeInteraction("spin-local", 2.0, 0.0, -2.0, true, true, true);
    const SolveResult split = solveA6(traps, spinOnly, b6, a4, 6, 1e-8);
    CHECK(split.levels.size() == 6);
    for (int k = 1; k < 3; ++k)
      CHECK_CLOSE(split.levels[(size_t)k].energyMev, split.levels[1].energyMev,
                  1e-9);
    for (int k = 4; k < 6; ++k)
      CHECK_CLOSE(split.levels[(size_t)k].energyMev, split.levels[4].energyMev,
                  1e-9);
    const double dE =
        std::fabs(split.levels[4].energyMev - split.levels[1].energyMev);
    const double expected = std::fabs(spinOnly.spinMev) * std::fabs(r0 - r3);
    CHECK_CLOSE(dE, expected, 1e-8 * std::max(1.0, expected));
    std::printf("  A=5,6 spin-local central parity and A=6 splitting %.6f\n",
                dE);
  });

  // 2d. A=5,6 cluster NN-table S-wave potential (O30 phase 3): linearity,
  //     block additivity, symmetry, derivative-contact table solve and
  //     scalar many-body terms in the spin-local cluster path.
  gausscode_test::runSelectedSection(selection, "solves", [&]() {
    auto anisotropic = [](int A) {
      Basis b;
      b.particles = A;
      b.dim = A - 1;
      b.shapes = 1;
      b.widths.assign((size_t)b.dim * b.dim, 0.0);
      for (int a = 0; a < b.dim; ++a)
        for (int c = 0; c < b.dim; ++c)
          b.widths[(size_t)a * b.dim + c] =
              (a == c) ? 1.0 + 0.13 * a : 0.015 * (a + c + 1);
      b.directions.assign((size_t)b.dim, 0.0);
      for (int a = 0; a < b.dim; ++a)
        b.directions[(size_t)a] = 0.11 * (a + 1);
      return b;
    };
    const Basis a4 = smallBasis(4, 1);
    const Basis b5 = anisotropic(5);
    const Basis b6 = anisotropic(6);
    NNTable tab;
    tab.p = {0.4, 0.8};
    tab.w = {0.2, 0.15};
    tab.s1s0 = {1.0, 0.2, 0.2, 0.5};
    tab.s3s1 = {0.3, -0.1, -0.1, 0.7};
    for (int A : {5, 6}) {
      const Basis &b = A == 5 ? b5 : b6;
      const int nint = A == 5 ? 4 : 6;
      const int N = nint;
      const auto full = buildClusterPairWavePotential(A, b, tab);
      CHECK((int)full.size() == N * N);
      double symErr = 0.0, scale = 0.0;
      for (int r = 0; r < N; ++r)
        for (int c = 0; c < N; ++c) {
          CHECK(std::isfinite(full[(size_t)r * N + c]));
          symErr = std::max(symErr, std::fabs(full[(size_t)r * N + c] -
                                              full[(size_t)c * N + r]));
          scale = std::max(scale, std::fabs(full[(size_t)r * N + c]));
        }
      CHECK(symErr < 1e-12 * std::max(1.0, scale));
      NNTable only1 = tab, only3 = tab;
      only1.s3s1.clear();
      only3.s1s0.clear();
      const auto v1 = buildClusterPairWavePotential(A, b, only1);
      const auto v3 = buildClusterPairWavePotential(A, b, only3);
      NNTable twice = tab;
      for (double &v : twice.s1s0)
        v *= 2.0;
      for (double &v : twice.s3s1)
        v *= 2.0;
      const auto v2 = buildClusterPairWavePotential(A, b, twice);
      double linErr = 0.0, addErr = 0.0;
      for (size_t z = 0; z < full.size(); ++z) {
        linErr = std::max(linErr, std::fabs(v2[z] - 2.0 * full[z]));
        addErr = std::max(addErr, std::fabs(full[z] - v1[z] - v3[z]));
      }
      CHECK(linErr < 1e-12 * std::max(1.0, scale));
      CHECK(addErr < 1e-12 * std::max(1.0, scale));
      if (A == 6) {
        // Derivative-contact table (1S0/3S1 S-wave) and an in-memory NN
        // solve change the relative A=6 energy consistently and finitely.
        const RadialGrid cg = glTailGrid(8, 4, 4.0);
        EftRegulator reg;
        EftContactCoefficients cc;
        cc.c2sMevFm5 = 1.0;
        cc.c2tMevFm5 = -0.5;
        const NNTable contact = eftContactTable(cg, cc, reg);
        const auto vc = buildClusterPairWavePotential(A, b, contact);
        CHECK(vc.size() == full.size());
        for (double v : vc)
          CHECK(std::isfinite(v));
        const Interaction base =
            makeInteraction("spin-local", 2.0, -10.0, -2.0, true, true, true);
        const std::vector<double> traps = {20.0};
        const SolveResult r0 = solveA6(traps, base, b, a4, 1, 1e-8);
        const std::vector<double> extra =
            clusterTablePotential(A, b, contact, 0);
        const std::vector<double> alpha = tableAlphaGrounds(
            traps, base, a4, contact, 1e-8, PhysConst{}, 0.0, true);
        SolveExtras x;
        x.extraPotentials[0] = &extra;
        x.alphaGroundsOverride = &alpha;
        const SolveResult r1 =
            solveA6(traps, base, b, a4, 1, 1e-8, nullptr, nullptr,
                    EigenOptions{}, nullptr, PhysConst{}, nullptr, 0.0, x);
        CHECK(std::isfinite(r1.levels[0].energyMev));
        CHECK(std::isfinite(*r0.levels[0].relativeEnergyMev));
        CHECK(std::isfinite(*r1.levels[0].relativeEnergyMev));
        CHECK(std::fabs(*r1.levels[0].relativeEnergyMev -
                        *r0.levels[0].relativeEnergyMev) > 1e-10);
      }
    }
    // Scalar many-body terms in the spin-local cluster path match the SU(4)
    // local path at equal central strength (including the alpha reference).
    const std::vector<double> traps = {20.0};
    const std::vector<ForceTerm> terms = {{3, 0.4, -2.0}, {4, 0.3, -1.0}};
    Interaction loc =
        makeInteraction("local", 2.0, -10.0, 0.0, true, true, true);
    loc.terms = terms;
    Interaction sp =
        makeInteraction("spin-local", 2.0, -10.0, 0.0, true, true, true);
    sp.terms = terms;
    const SolveResult l5 = solveNalpha(traps, loc, b5, a4, 1, 1e-8, "S");
    const SolveResult s5 = solveNalpha(traps, sp, b5, a4, 1, 1e-8, "S");
    CHECK(l5.levels.size() == 1 && s5.levels.size() == 1);
    CHECK_CLOSE(
        *s5.levels[0].relativeEnergyMev, *l5.levels[0].relativeEnergyMev,
        1e-7 * std::max(1.0, std::fabs(*l5.levels[0].relativeEnergyMev)));
    const SolveResult l6 = solveA6(traps, loc, b6, a4, 1, 1e-8);
    const SolveResult s6 = solveA6(traps, sp, b6, a4, 1, 1e-8);
    CHECK(l6.levels.size() == 1 && s6.levels.size() == 1);
    CHECK_CLOSE(
        *s6.levels[0].relativeEnergyMev, *l6.levels[0].relativeEnergyMev,
        1e-7 * std::max(1.0, std::fabs(*l6.levels[0].relativeEnergyMev)));
    std::printf("  A=5,6 cluster NN table and many-body terms parity OK\n");
  });

  // 2e. O30 phase 4 target-set smoke: combined spin-local central+spin,
  //     scalar 3NF and S-wave NN-table/contact potential in one A=5/A=6
  //     H0, plus the CLI path with --term and --nn-table.
  gausscode_test::runSelectedSection(selection, "solves", [&]() {
    auto anisotropic = [](int A) {
      Basis b;
      b.particles = A;
      b.dim = A - 1;
      b.shapes = 1;
      b.widths.assign((size_t)b.dim * b.dim, 0.0);
      for (int a = 0; a < b.dim; ++a)
        for (int c = 0; c < b.dim; ++c)
          b.widths[(size_t)a * b.dim + c] =
              (a == c) ? 1.0 + 0.13 * a : 0.015 * (a + c + 1);
      b.directions.assign((size_t)b.dim, 0.0);
      for (int a = 0; a < b.dim; ++a)
        b.directions[(size_t)a] = 0.11 * (a + 1);
      return b;
    };
    const Basis a4 = smallBasis(4, 1);
    const Basis b5 = anisotropic(5);
    const Basis b6 = anisotropic(6);
    const RadialGrid cg = glTailGrid(8, 4, 4.0);
    EftRegulator reg;
    EftContactCoefficients cc;
    cc.c2sMevFm5 = 1.0;
    cc.c2tMevFm5 = -0.5;
    const NNTable contact = eftContactTable(cg, cc, reg);
    const std::vector<double> traps = {20.0};
    const Interaction target =
        makeInteraction("spin-local", 2.0, -10.0, -2.0, true, true, true);
    const std::vector<ForceTerm> targetTerms = {{3, 0.4, -2.0}, {4, 0.3, -1.0}};
    Interaction targetForce = target;
    targetForce.terms = targetTerms;
    const std::vector<double> targetExtra5 =
        clusterTablePotential(5, b5, contact, 0);
    const std::vector<double> targetAlpha5 = tableAlphaGrounds(
        traps, targetForce, a4, contact, 1e-8, PhysConst{}, 0.0, false);
    SolveExtras targetX5;
    targetX5.extraPotentials[0] = &targetExtra5;
    targetX5.alphaGroundsOverride = &targetAlpha5;
    const SolveResult t5 = solveNalpha(
        traps, targetForce, b5, a4, 1, 1e-8, "S", nullptr, nullptr,
        EigenOptions{}, nullptr, PhysConst{}, nullptr, 0.0, targetX5);
    const std::vector<double> targetExtra6 =
        clusterTablePotential(6, b6, contact, 0);
    const std::vector<double> targetAlpha6 = tableAlphaGrounds(
        traps, targetForce, a4, contact, 1e-8, PhysConst{}, 0.0, true);
    SolveExtras targetX6;
    targetX6.extraPotentials[0] = &targetExtra6;
    targetX6.alphaGroundsOverride = &targetAlpha6;
    const SolveResult t6 =
        solveA6(traps, targetForce, b6, a4, 1, 1e-8, nullptr, nullptr,
                EigenOptions{}, nullptr, PhysConst{}, nullptr, 0.0, targetX6);
    CHECK(t5.levels.size() == 1 && t6.levels.size() == 1);
    CHECK(std::isfinite(t5.levels[0].energyMev));
    CHECK(std::isfinite(t6.levels[0].energyMev));
    CHECK(std::isfinite(*t5.levels[0].relativeEnergyMev));
    CHECK(std::isfinite(*t6.levels[0].relativeEnergyMev));

    const fs::path tmp =
        fs::temp_directory_path() /
        ("gausscode_test_cluster_spin_" + std::to_string((long long)getpid()));
    fs::create_directories(tmp);
    const fs::path fx = tmp / "nalpha_spin.txt";
    const fs::path tab = tmp / "contact.txt";
    const fs::path csv = tmp / "out.csv";
    writeFixtureV4(fx, "n-alpha", 5, "S", "", target, b5, a4, traps, 1, 1e-8,
                   0.0);
    writeNNTable(tab.string(), contact);
    const std::string cmd =
        std::string("\"") + GAUSSCODE_BINARY + "\" n-alpha --basis \"" +
        fx.string() + "\" --channel S --nn-table \"" + tab.string() +
        "\" --term 3,0.4,-2.0 --term 4,0.3,-1.0 --omega0 20 --csv \"" +
        csv.string() + "\" > /dev/null 2>&1";
    CHECK(std::system(cmd.c_str()) == 0);
    std::ifstream in(csv);
    std::string headerLine, dataLine;
    std::getline(in, headerLine);
    std::getline(in, dataLine);
    CHECK(!dataLine.empty());
    const auto fields = splitCsvLine(dataLine);
    CHECK(fields.size() > 12 && fields[12].rfind("spin-local", 0) == 0 &&
          fields[12].find("+3b") != std::string::npos);
    CHECK(fields.size() > 9);
    if (fields.size() > 9) {
      const double rel = std::stod(fields[9]);
      CHECK_CLOSE(
          rel, *t5.levels[0].relativeEnergyMev,
          1e-7 * std::max(1.0, std::fabs(*t5.levels[0].relativeEnergyMev)));
    }
    const fs::path csvP = tmp / "outP.csv";
    const std::string cmdP =
        std::string("\"") + GAUSSCODE_BINARY + "\" n-alpha --basis \"" +
        fx.string() + "\" --channel P --nn-table \"" + tab.string() +
        "\" --term 3,0.4,-2.0 --term 4,0.3,-1.0 --omega0 20 --csv \"" +
        csvP.string() + "\" > /dev/null 2>&1";
    CHECK(std::system(cmdP.c_str()) == 0);
    std::ifstream inP(csvP);
    std::string hP, dP;
    std::getline(inP, hP);
    std::getline(inP, dP);
    CHECK(!dP.empty());
    fs::remove_all(tmp);
    std::printf("  A=5,6 combined spin-local+3NF+NN target smoke OK\n");
  });

  // 2e-b. R297: SU(4) --nn-table CLI path through GausscodeDirectHandler
  // for n-alpha and a6, with table extras and alpha-ground overrides.
  gausscode_test::runSelectedSection(selection, "solves", [&]() {
    const Basis a4 = smallBasis(4, 1);
    const Basis b5 = smallBasis(5, 2);
    Basis b6 = smallBasis(6, 1);
    // Slightly anisotropic A=6 width avoids the zero [42] projection of a
    // fully isotropic single Gaussian.
    for (int a = 0; a < 5; ++a)
      b6.widths[(size_t)a * 5 + a] = 1.0 + 0.05 * a;
    b6.directions = {1.0, 0.0, 0.0, 0.0, 0.0};
    NNTable table;
    table.p = {0.4, 0.8};
    table.w = {0.2, 0.15};
    table.s1s0 = {-1.0, -0.2, -0.2, -0.8};
    table.s3s1 = {-2.0, -0.4, -0.4, -1.5};
    const Interaction su4 =
        makeInteraction("separable", 2.0, -10.0, 0.0, true, true, true);
    const std::vector<double> traps = {20.0};
    const PhysConst pc;
    const std::vector<double> alpha5 =
        tableAlphaGrounds(traps, su4, a4, table, 1e-8, pc, 0.0, false);
    const std::vector<double> extra5 = su4TablePotential(5, b5, table);
    SolveExtras x5;
    x5.extraPotentials[0] = &extra5;
    x5.alphaGroundsOverride = &alpha5;
    const SolveResult ref5 =
        solveNalpha(traps, su4, b5, a4, 1, 1e-8, "S", nullptr, nullptr,
                    EigenOptions{}, nullptr, pc, nullptr, 0.0, x5);
    const SolveResult plain5 =
        solveNalpha(traps, su4, b5, a4, 1, 1e-8, "S", nullptr, nullptr,
                    EigenOptions{}, nullptr, pc);
    CHECK(ref5.levels.size() == 1 && plain5.levels.size() == 1);
    CHECK(std::isfinite(*ref5.levels[0].relativeEnergyMev));
    CHECK(std::fabs(*ref5.levels[0].relativeEnergyMev -
                    *plain5.levels[0].relativeEnergyMev) > 1e-10);
    const std::vector<double> alpha6 =
        tableAlphaGrounds(traps, su4, a4, table, 1e-8, pc, 0.0, true);
    const std::vector<double> extra6 = su4TablePotential(6, b6, table);
    SolveExtras x6;
    x6.extraPotentials[0] = &extra6;
    x6.alphaGroundsOverride = &alpha6;
    const SolveResult ref6 =
        solveA6(traps, su4, b6, a4, 1, 1e-8, nullptr, nullptr, EigenOptions{},
                nullptr, pc, nullptr, 0.0, x6);
    const SolveResult plain6 = solveA6(traps, su4, b6, a4, 1, 1e-8, nullptr,
                                       nullptr, EigenOptions{}, nullptr, pc);
    CHECK(ref6.levels.size() == 1 && plain6.levels.size() == 1);
    CHECK(std::isfinite(*ref6.levels[0].relativeEnergyMev));
    CHECK(std::fabs(*ref6.levels[0].relativeEnergyMev -
                    *plain6.levels[0].relativeEnergyMev) > 1e-10);

    const fs::path tmp =
        fs::temp_directory_path() / ("gausscode_test_cluster_su4_table_" +
                                     std::to_string((long long)getpid()));
    fs::create_directories(tmp);
    const fs::path tab = tmp / "su4.txt";
    writeNNTable(tab.string(), table);
    auto csvRel = [](const fs::path &path, bool &ok) {
      std::ifstream in(path);
      std::string header, row;
      std::getline(in, header);
      std::getline(in, row);
      if (row.empty()) {
        ok = false;
        return 0.0;
      }
      const auto fields = splitCsvLine(row);
      if (fields.size() <= 12) {
        ok = false;
        return 0.0;
      }
      ok = fields[12].find("+nn") != std::string::npos;
      return std::stod(fields[9]);
    };
    {
      const fs::path fx = tmp / "na_su4.txt";
      const fs::path csv = tmp / "na_su4.csv";
      writeFixtureV4(fx, "n-alpha", 5, "S", "", su4, b5, a4, traps, 1, 1e-8,
                     0.0);
      const std::string cmd =
          std::string("\"") + GAUSSCODE_BINARY + "\" n-alpha --basis \"" +
          fx.string() + "\" --channel S --nn-table \"" + tab.string() +
          "\" --omega0 20 --csv \"" + csv.string() + "\" > /dev/null 2>&1";
      CHECK(std::system(cmd.c_str()) == 0);
      bool ok = false;
      const double rel = csvRel(csv, ok);
      CHECK(ok);
      CHECK_CLOSE(
          rel, *ref5.levels[0].relativeEnergyMev,
          1e-7 * std::max(1.0, std::fabs(*ref5.levels[0].relativeEnergyMev)));
    }
    {
      const fs::path fx = tmp / "a6_su4.txt";
      const fs::path csv = tmp / "a6_su4.csv";
      writeFixtureV4(fx, "a6", 6, "0+ [42]", "", su4, b6, a4, traps, 1, 1e-8,
                     0.0);
      const std::string cmd =
          std::string("\"") + GAUSSCODE_BINARY + "\" a6 --basis \"" +
          fx.string() + "\" --nn-table \"" + tab.string() +
          "\" --omega0 20 --csv \"" + csv.string() + "\" > /dev/null 2>&1";
      CHECK(std::system(cmd.c_str()) == 0);
      bool ok = false;
      const double rel = csvRel(csv, ok);
      CHECK(ok);
      CHECK_CLOSE(
          rel, *ref6.levels[0].relativeEnergyMev,
          1e-7 * std::max(1.0, std::fabs(*ref6.levels[0].relativeEnergyMev)));
    }
    fs::remove_all(tmp);
    std::printf("  SU(4) n-alpha/a6 CLI --nn-table table-extra parity OK\n");
  });

  // 2f. A=5 P-channel linear NN-table potential (O30 phase 5): linearity,
  //     symmetry and finite solve shift.
  gausscode_test::runSelectedSection(selection, "solves", [&]() {
    Basis b;
    b.particles = 5;
    b.dim = 4;
    b.shapes = 1;
    b.widths.assign(16, 0.0);
    for (int a = 0; a < 4; ++a)
      for (int c = 0; c < 4; ++c)
        b.widths[(size_t)a * 4 + c] =
            (a == c) ? 1.0 + 0.13 * a : 0.015 * (a + c + 1);
    b.directions.assign(4, 0.0);
    for (int a = 0; a < 4; ++a)
      b.directions[(size_t)a] = 0.11 * (a + 1);
    const Basis a4 = smallBasis(4, 1);
    const RadialGrid cg = glTailGrid(8, 4, 4.0);
    EftRegulator reg;
    EftContactCoefficients cc;
    cc.c2sMevFm5 = 1.0;
    cc.c2tMevFm5 = -0.5;
    const NNTable contact = eftContactTable(cg, cc, reg);
    const auto full = buildClusterLinearPairWavePotential(5, b, contact);
    CHECK(full.size() == 16);
    double symErr = 0.0, scale = 0.0;
    for (int r = 0; r < 4; ++r)
      for (int c = 0; c < 4; ++c) {
        CHECK(std::isfinite(full[(size_t)r * 4 + c]));
        symErr = std::max(symErr, std::fabs(full[(size_t)r * 4 + c] -
                                            full[(size_t)c * 4 + r]));
        scale = std::max(scale, std::fabs(full[(size_t)r * 4 + c]));
      }
    CHECK(symErr < 1e-12 * std::max(1.0, scale));
    NNTable only1 = contact, only3 = contact;
    only1.s3s1.clear();
    only3.s1s0.clear();
    const auto v1 = buildClusterLinearPairWavePotential(5, b, only1);
    const auto v3 = buildClusterLinearPairWavePotential(5, b, only3);
    double addErr = 0.0;
    for (size_t z = 0; z < full.size(); ++z)
      addErr = std::max(addErr, std::fabs(full[z] - v1[z] - v3[z]));
    CHECK(addErr < 1e-12 * std::max(1.0, scale));
    const std::vector<double> traps = {20.0};
    const Interaction sp =
        makeInteraction("spin-local", 2.0, -10.0, -2.0, true, true, true);
    const SolveResult r0 = solveNalpha(traps, sp, b, a4, 1, 1e-8, "P");
    const std::vector<double> spExtra = clusterTablePotential(5, b, contact, 1);
    const std::vector<double> spAlpha = tableAlphaGrounds(
        traps, sp, a4, contact, 1e-8, PhysConst{}, 0.0, false);
    SolveExtras spX;
    spX.extraPotentials[1] = &spExtra;
    spX.alphaGroundsOverride = &spAlpha;
    const SolveResult r1 =
        solveNalpha(traps, sp, b, a4, 1, 1e-8, "P", nullptr, nullptr,
                    EigenOptions{}, nullptr, PhysConst{}, nullptr, 0.0, spX);
    // A=5 P-channel higher partial waves (3P0, generic pw) and scalar blocks
    // in the linear cluster kernel: symmetry, linearity and a table solve.
    {
      NNTable wave;
      wave.p = {0.4, 0.8};
      wave.w = {0.2, 0.15};
      const double wscale = 1e5;
      wave.p30 = {wscale, 0.3 * wscale, 0.3 * wscale, 0.5 * wscale};
      wave.pw.push_back(
          {1,
           1,
           0,
           1,
           0,
           {0.2 * wscale, 0.05 * wscale, 0.05 * wscale, 0.4 * wscale}});
      wave.scalar.push_back({0.1, 0.02, 0.02, 0.15});
      const std::vector<double> vall =
          buildClusterLinearPairWavePotential(5, b, wave);
      NNTable p30only = wave;
      p30only.s1s0.assign(4, 0.0);
      p30only.s3s1.assign(4, 0.0);
      p30only.sd.clear();
      p30only.pw.clear();
      p30only.scalar.clear();
      const std::vector<double> vp =
          buildClusterLinearPairWavePotential(5, b, p30only);
      double sym = 0.0, mx = 0.0;
      for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c) {
          sym = std::max(
              sym, std::fabs(vp[(size_t)r * 4 + c] - vp[(size_t)c * 4 + r]));
          mx = std::max(mx, std::fabs(vp[(size_t)r * 4 + c]));
        }
      CHECK(sym < 1e-12 * std::max(1.0, mx));
      CHECK(mx > 1e-8);
      (void)vall;
      NNTable p30x2 = p30only;
      for (double &x : p30x2.p30)
        x *= 2.0;
      const std::vector<double> vp2 =
          buildClusterLinearPairWavePotential(5, b, p30x2);
      double lin = 0.0;
      for (size_t z = 0; z < vp.size(); ++z)
        lin = std::max(lin, std::fabs(vp2[z] - 2.0 * vp[z]));
      CHECK(lin < 1e-12 * std::max(1.0, mx));
      const std::vector<ExplicitTensorTerm> p30Terms = {
          {&wave.p30, 1, 1, 1, 0, 1, 1.0, &wave}};
      const std::vector<double> vpExplicit =
          buildClusterLinearPairWavePotential(5, b, wave, p30Terms, 0);
      double exDiff = 0.0;
      for (size_t z = 0; z < vp.size(); ++z)
        exDiff = std::max(exDiff, std::fabs(vpExplicit[z] - vp[z]));
      CHECK(exDiff < 1e-13 * std::max(1.0, mx));
      const std::vector<double> spwExtra =
          clusterTablePotential(5, b, p30only, 1);
      const std::vector<double> spwAlpha = tableAlphaGrounds(
          traps, sp, a4, p30only, 1e-8, PhysConst{}, 0.0, false);
      SolveExtras spwX;
      spwX.extraPotentials[1] = &spwExtra;
      spwX.alphaGroundsOverride = &spwAlpha;
      const SolveResult rp30 =
          solveNalpha(traps, sp, b, a4, 1, 1e-8, "P", nullptr, nullptr,
                      EigenOptions{}, nullptr, PhysConst{}, nullptr, 0.0, spwX);
      CHECK(std::isfinite(rp30.levels[0].energyMev));
      CHECK(std::fabs(rp30.levels[0].energyMev - r0.levels[0].energyMev) >
            1e-12);
      std::printf("  A=5 P 3P0/pw/scalar linear kernel: max %.3e, solve "
                  "shift %.3e\n",
                  mx, rp30.levels[0].energyMev - r0.levels[0].energyMev);
    }
    CHECK(r0.levels.size() == 1 && r1.levels.size() == 1);
    CHECK(std::isfinite(*r0.levels[0].relativeEnergyMev));
    CHECK(std::isfinite(*r1.levels[0].relativeEnergyMev));
    CHECK(std::fabs(*r1.levels[0].relativeEnergyMev -
                    *r0.levels[0].relativeEnergyMev) > 1e-10);
    std::printf("  A=5 P-channel linear NN table smoke OK\n");
  });

  // 3. Partner resolution.
  gausscode_test::runSelectedSection(selection, "states", [&]() {
    const auto p50 = clusterSectorPartners(5, 0);
    CHECK(p50.size() == 1);
    if (!p50.empty())
      CHECK(p50[0].particles == 5 && p50[0].L == 0 && p50[0].twoS == 1 &&
            p50[0].twoJ == 1 && p50[0].twoT == 1 && p50[0].parity == 1);
    const auto p51 = clusterSectorPartners(5, 1);
    CHECK(p51.size() == 2);
    if (p51.size() == 2)
      CHECK(p51[0].twoJ == 1 && p51[1].twoJ == 3 && p51[0].parity == -1 &&
            p51[1].parity == -1);
    const auto p60 = clusterSectorPartners(6, 0);
    CHECK(p60.size() == 2);
    if (p60.size() == 2)
      CHECK(p60[0].twoS == 2 && p60[0].twoJ == 2 && p60[0].twoT == 0 &&
            p60[1].twoS == 0 && p60[1].twoJ == 0 && p60[1].twoT == 2);
    for (const auto &list : {p50, p51, p60})
      for (const Sector &s : list) {
        CHECK(validSector(s));
        CHECK(isClusterSector(s));
      }
    CHECK(clusterSectorPartners(6, 1).empty());
    CHECK(!isClusterSector(Sector{5, 0, 3, 3, 1, 1})); // S=3/2 [not 41]
    CHECK(!isClusterSector(Sector{5, 1, 3, 3, 1, -1}));
    CHECK(!isClusterSector(Sector{5, 2, 1, 3, 1, 1}));  // L=2
    CHECK(!isClusterSector(Sector{6, 1, 1, 1, 1, -1})); // A=6 L=1
    CHECK(!isClusterSector(Sector{6, 0, 2, 0, 2, 1}));  // wrong J
  });

  // 4. Kernel-level proportionality of explicit vs SU(4) weights.
  gausscode_test::runSelectedSection(selection, "states", [&]() {
    const auto w5 = explicitClusterWeights(5, 0);
    const Basis b5 = smallBasis(5, 2);
    for (const char *kind : {"separable", "local"}) {
      const Interaction force = defaultInteraction(kind);
      const Slots def = spatialMatrices(5, b5, force, false);
      const Slots exp = spatialMatrices(5, b5, force, false, &w5);
      std::vector<double> defData, expData;
      for (size_t k = 0; k < def.data.size(); ++k) {
        defData.push_back(def.data[k]);
        expData.push_back(exp.data[k] * 4.0);
      }
      const double scale = std::max(
          1e-30,
          maxAbsDifference(defData, std::vector<double>(defData.size(), 0.0)));
      CHECK(maxAbsDifference(expData, defData) < 1e-10 * scale);
    }
    const auto w6 = explicitClusterWeights(6, 0);
    const Basis b6 = smallBasis(6, 2);
    for (const char *kind : {"separable", "local"}) {
      const Interaction force = defaultInteraction(kind);
      const Slots def = spatialMatrices(6, b6, force, false);
      const Slots exp = spatialMatrices(6, b6, force, false, &w6);
      std::vector<double> defData, expData;
      for (size_t k = 0; k < def.data.size(); ++k) {
        defData.push_back(def.data[k]);
        expData.push_back(exp.data[k] * 9.0);
      }
      const double scale = std::max(
          1e-30,
          maxAbsDifference(defData, std::vector<double>(defData.size(), 0.0)));
      CHECK(maxAbsDifference(expData, defData) < 1e-10 * scale);
      // The valence-exchange reduction agrees for tau-invariant weights.
      const Slots red = spatialMatrices(6, b6, force, true, &w6);
      const double scaleExp = std::max(
          1e-30, maxAbsDifference(exp.data,
                                  std::vector<double>(exp.data.size(), 0.0)));
      CHECK(maxAbsDifference(red.data, exp.data) < 1e-11 * scaleExp);
      // A non-tau-invariant override falls back to the full permutation
      // lists and still matches the explicit unreduced result.
      std::vector<double> broken = w6;
      broken[0] += 1e-3;
      const Slots redBroken = spatialMatrices(6, b6, force, true, &broken);
      const Slots fullBroken = spatialMatrices(6, b6, force, false, &broken);
      const double scaleBroken = std::max(
          1e-30,
          maxAbsDifference(fullBroken.data,
                           std::vector<double>(fullBroken.data.size(), 0.0)));
      CHECK(maxAbsDifference(redBroken.data, fullBroken.data) <
            1e-11 * scaleBroken);
    }
    std::printf("  explicit-weight kernel slots match SU(4) (1/4, 1/9)\n");
  });

  // 5. Memory estimate: the entry count follows ketLists, keeping the
  //    valence-exchange reduction for tau-invariant overrides and the full
  //    lists for non-invariant ones.
  gausscode_test::runSelectedSection(selection, "states", [&]() {
    const SpatialWeights sw = spatialWeights(6);
    const Basis b = smallBasis(6, 2);
    const auto w6 = explicitClusterWeights(6, 0);
    const int reduced = ketEntryCount(6, b.shapes, b.widths);
    CHECK(ketEntryCount(6, b.shapes, b.widths, &w6) == reduced);
    std::vector<double> broken = w6;
    broken[0] += 1e-3;
    CHECK(ketEntryCount(6, b.shapes, b.widths, &broken) ==
          b.shapes * (int)sw.labels.size());
    // Same entry count as the materialised lists.
    const KetLists kl = ketLists(6, b.shapes, b.widths, &broken);
    CHECK((int)kl.weights.size() == b.shapes * (int)sw.labels.size());
  });

  gausscode_test::runSelectedSection(selection, "solves", [&]() {
    // 6. Spectrum parity on truncated generated fixtures.
    if (haveNalpha) {
      const auto w5 = explicitClusterWeights(5, 0);
      const SolveResult def =
          solveNalpha(nalphaFx.traps, nalphaFx.kernelForce, nalphaBasis,
                      nalphaAlpha, 1, nalphaFx.overlapTolerance, "both");
      const SolveResult exp = solveNalpha(
          nalphaFx.traps, nalphaFx.kernelForce, nalphaBasis, nalphaAlpha, 1,
          nalphaFx.overlapTolerance, "both", nullptr, nullptr, EigenOptions{},
          nullptr, nalphaFx.physConst, &w5);
      checkSameLevels(def, exp, 1e-8);
      std::printf("  n-alpha explicit weights parity (%zu rows)\n",
                  exp.levels.size());
    } else {
      std::printf("  nalpha_reduced.txt missing: parity test skipped\n");
    }
    if (haveA6) {
      const auto w6 = explicitClusterWeights(6, 0);
      const SolveResult def = solveA6(a6Fx.traps, a6Fx.kernelForce, a6Basis,
                                      a6Alpha, 1, a6Fx.overlapTolerance);
      const SolveResult exp =
          solveA6(a6Fx.traps, a6Fx.kernelForce, a6Basis, a6Alpha, 1,
                  a6Fx.overlapTolerance, nullptr, nullptr, EigenOptions{},
                  nullptr, a6Fx.physConst, &w6);
      checkSameLevels(def, exp, 1e-8);
      std::printf("  A=6 explicit weights parity (%zu rows)\n",
                  exp.levels.size());
    } else {
      std::printf("  a6_free.txt missing: parity test skipped\n");
    }
  });

  // 7. CLI sector labels for n-alpha and a6 (v4 fixture sector line and
  //    --sector; invalid partners rejected).
  gausscode_test::runSelectedSection(selection, "cli", [&]() {
    const fs::path tmp =
        fs::temp_directory_path() /
        ("gausscode_test_cluster_" + std::to_string((long long)getpid()));
    fs::create_directories(tmp);
    if (haveNalpha) {
      const fs::path plain = tmp / "nalpha_plain.txt";
      const fs::path sect = tmp / "nalpha_sector.txt";
      const fs::path bad = tmp / "nalpha_bad.txt";
      writeFixtureV4(plain, "n-alpha", 5, "both", "", nalphaFx.kernelForce,
                     nalphaBasis, nalphaAlpha, nalphaFx.traps, 1,
                     nalphaFx.overlapTolerance, 0.0);
      writeFixtureV4(sect, "n-alpha", 5, "both", "0 1 1 1 1",
                     nalphaFx.kernelForce, nalphaBasis, nalphaAlpha,
                     nalphaFx.traps, 1, nalphaFx.overlapTolerance, 0.0);
      writeFixtureV4(bad, "n-alpha", 5, "both", "0 3 3 1 1",
                     nalphaFx.kernelForce, nalphaBasis, nalphaAlpha,
                     nalphaFx.traps, 1, nalphaFx.overlapTolerance, 0.0);
      const fs::path csvPlain = tmp / "plain.csv";
      const fs::path csvSect = tmp / "sect.csv";
      const fs::path csvP = tmp / "p.csv";
      const fs::path csvPJ = tmp / "pj.csv";
      auto run = [&](const fs::path &basis, const std::string &extra,
                     const fs::path &out) {
        const std::string cmd = std::string("\"") + GAUSSCODE_BINARY +
                                "\" n-alpha --basis \"" + basis.string() +
                                "\"" + extra + " --csv \"" + out.string() +
                                "\"> /dev/null 2>&1";
        return std::system(cmd.c_str());
      };
      CHECK(run(plain, "", csvPlain) == 0);
      CHECK(run(sect, "", csvSect) == 0);
      CHECK(run(plain, " --channel P", csvP) == 0);
      CHECK(run(plain, " --sector 1,1,3,1,-1", csvPJ) == 0);
      CHECK(run(bad, "", tmp / "bad.csv") != 0);
      CHECK(run(plain, " --sector 0,3,3,1,1", tmp / "bad2.csv") != 0);
      CHECK(run(plain, " --sector 0,1,1,1,1 --channel P", tmp / "bad3.csv") !=
            0);
      auto readRows = [](const fs::path &path) {
        std::ifstream in(path);
        std::string line;
        std::vector<std::vector<std::string>> rows;
        std::getline(in, line);
        while (std::getline(in, line))
          if (!line.empty())
            rows.push_back(splitCsvLine(line));
        return rows;
      };
      const auto rowsPlain = readRows(csvPlain);
      const auto rowsSect = readRows(csvSect);
      std::vector<std::vector<std::string>> rowsPlainS;
      for (const auto &row : rowsPlain)
        if (row.size() > 1 && row[1] == "S")
          rowsPlainS.push_back(row);
      CHECK(!rowsPlainS.empty() && rowsPlainS.size() == rowsSect.size());
      for (size_t r = 0; r < rowsSect.size() && r < rowsPlainS.size(); ++r) {
        CHECK(rowsSect[r].size() > 6 && rowsPlainS[r].size() > 6);
        CHECK(rowsSect[r][1].find("A=5 L=0") != std::string::npos);
        CHECK_CLOSE(std::stod(rowsSect[r][6]), std::stod(rowsPlainS[r][6]),
                    1e-12);
      }
      const auto rowsP = readRows(csvP);
      const auto rowsPJ = readRows(csvPJ);
      CHECK(!rowsP.empty() && rowsP.size() == rowsPJ.size());
      for (size_t r = 0; r < rowsPJ.size() && r < rowsP.size(); ++r) {
        CHECK(rowsPJ[r].size() > 6 && rowsP[r].size() > 6);
        CHECK(rowsPJ[r][1].find("A=5 L=1") != std::string::npos);
        CHECK(rowsPJ[r][1].find("J=3/2") != std::string::npos);
        CHECK_CLOSE(std::stod(rowsPJ[r][6]), std::stod(rowsP[r][6]), 1e-12);
      }
      std::printf("  n-alpha CLI sector labels (%zu S rows, %zu P rows)\n",
                  rowsSect.size(), rowsPJ.size());
    }
    if (haveA6) {
      const fs::path plain = tmp / "a6_plain.txt";
      const fs::path sect = tmp / "a6_sector.txt";
      writeFixtureV4(plain, "a6", 6, "0+ [42]", "", a6Fx.kernelForce, a6Basis,
                     a6Alpha, a6Fx.traps, 1, a6Fx.overlapTolerance, 1e-8);
      writeFixtureV4(sect, "a6", 6, "0+ [42]", "0 2 2 0 1", a6Fx.kernelForce,
                     a6Basis, a6Alpha, a6Fx.traps, 1, a6Fx.overlapTolerance,
                     1e-8);
      const fs::path csvPlain = tmp / "a6_plain.csv";
      const fs::path csvSect = tmp / "a6_sect.csv";
      auto run = [&](const std::string &basis, const fs::path &out) {
        const std::string cmd = std::string("\"") + GAUSSCODE_BINARY +
                                "\" a6 --basis \"" + basis + "\" --csv \"" +
                                out.string() + "\"> /dev/null 2>&1";
        return std::system(cmd.c_str());
      };
      CHECK(run(plain.string(), csvPlain) == 0);
      CHECK(run(sect.string(), csvSect) == 0);
      auto readRows = [](const fs::path &path) {
        std::ifstream in(path);
        std::string line;
        std::vector<std::vector<std::string>> rows;
        std::getline(in, line);
        while (std::getline(in, line))
          if (!line.empty())
            rows.push_back(splitCsvLine(line));
        return rows;
      };
      const auto rowsPlain = readRows(csvPlain);
      const auto rowsSect = readRows(csvSect);
      CHECK(!rowsPlain.empty() && rowsPlain.size() == rowsSect.size());
      for (size_t r = 0; r < rowsSect.size() && r < rowsPlain.size(); ++r) {
        CHECK(rowsSect[r].size() > 6 && rowsPlain[r].size() > 6);
        CHECK(rowsSect[r][1].find("A=6 L=0") != std::string::npos);
        CHECK(rowsSect[r][1].find("J=1") != std::string::npos);
        CHECK_CLOSE(std::stod(rowsSect[r][6]), std::stod(rowsPlain[r][6]),
                    1e-12);
      }
      std::printf("  a6 CLI sector labels (%zu rows)\n", rowsSect.size());
    }
    fs::remove_all(tmp);
  });

  // 2f. O30 Phase C.2: A=5,6 spin-local perturbative W1/W2 driver (single
  // internal cluster component channel, scalar many-body and S-wave table
  // sources, A=5 P channel, inventory mapping and radius observable).
  gausscode_test::runSelectedSection(selection, "l2", [&]() {
    auto anis = [](int A) {
      Basis b;
      b.particles = A;
      b.dim = A - 1;
      b.shapes = 2;
      const int d = b.dim;
      b.widths.assign((size_t)2 * d * d, 0.0);
      b.directions.assign((size_t)2 * d, 0.0);
      for (int s = 0; s < 2; ++s) {
        double *B = &b.widths[(size_t)s * d * d];
        for (int a = 0; a < d; ++a)
          for (int c = 0; c < d; ++c)
            B[a * d + c] = (a == c) ? (1.0 + 0.13 * a + 0.07 * s)
                                    : 0.015 * (a + c + 1) +
                                          0.004 * (s + 1) * (a + 1) * (c + 1);
        for (int a = 0; a < d; ++a)
          b.directions[(size_t)s * d + a] = 0.11 * (a + 1) * (s + 1);
      }
      return b;
    };
    const PhysConst pc;
    const Interaction spin =
        makeInteraction("spin-local", 2.0, -10.0, -2.0, true, true, true);
    // 2g. Quadratic L=2 cluster primitive matrices (R91): finite, symmetric,
    // unambiguous quadratic scaling under direction scaling, and SPD overlap.
    for (int A : {5, 6}) {
      const Basis b = anis(A);
      const ClusterSpinMatrices m =
          buildClusterSpinMatrices(A, b, spin.rangeFm, pc, 2);
      const int nint = A == 5 ? 4 : 6;
      const int n = b.shapes;
      const int N = nint * n;
      CHECK((int)m.overlap.size() == N * N);
      CHECK(m.components == nint && m.shapes == n);
      for (const auto *M :
           {&m.overlap, &m.kinetic, &m.rho, &m.central, &m.spin}) {
        double sym = 0.0, scale = 0.0;
        for (int r = 0; r < N; ++r)
          for (int c = 0; c < N; ++c) {
            CHECK(std::isfinite((*M)[(size_t)r * N + c]));
            sym = std::max(sym, std::fabs((*M)[(size_t)r * N + c] -
                                          (*M)[(size_t)c * N + r]));
            scale = std::max(scale, std::fabs((*M)[(size_t)r * N + c]));
          }
        CHECK(sym < 1e-12 * std::max(1.0, scale));
      }
      // Overlap positive definite on the retained component blocks.
      const CanonicalResult can =
          canonicalize(m.overlap, {}, 1e-8, A == 6 ? 1e-8 : 0.0);
      CHECK(can.map.rank >= 1);
      Basis scaled = b;
      for (double &v : scaled.directions)
        v *= 2.0;
      const ClusterSpinMatrices m2 =
          buildClusterSpinMatrices(A, scaled, spin.rangeFm, pc, 2);
      auto checkScale = [&](const std::vector<double> &a,
                            const std::vector<double> &b) {
        double err = 0.0, scale = 0.0;
        for (size_t z = 0; z < a.size(); ++z) {
          err = std::max(err, std::fabs(b[z] - 16.0 * a[z]));
          scale = std::max(scale, std::fabs(16.0 * a[z]));
        }
        CHECK(err < 1e-11 * std::max(1.0, scale));
      };
      checkScale(m.overlap, m2.overlap);
      checkScale(m.kinetic, m2.kinetic);
      checkScale(m.rho, m2.rho);
      checkScale(m.central, m2.central);
      checkScale(m.spin, m2.spin);
    }
    // 2h. L=2 pair-wave kernels (scalar-quadratic and quadratic-quadratic)
    // and the coupled L=0/L=2 cluster direct solver (R92).
    {
      Basis a4;
      a4.particles = 4;
      a4.dim = 3;
      a4.shapes = 1;
      a4.widths.assign(9, 0.0);
      a4.directions.assign(3, 0.0);
      for (int i = 0; i < 3; ++i) {
        a4.widths[(size_t)i * 3 + i] = 1.0 + 0.1 * i;
        a4.directions[(size_t)i] = 0.1 * (i + 1);
      }
      for (int A : {5, 6}) {
        // One shape keeps the 25 component kernel calls and the D/SD
        // solves fast while still exercising every component block.
        const Basis b = truncateBasis(anis(A), 1);
        const int nint = A == 5 ? 4 : 6;
        const int n = b.shapes;
        const int N2 = nint * n;
        NNTable t;
        t.p = {0.4, 0.8};
        t.w = {0.2, 0.15};
        t.s1s0 = {0.5, 0.1, 0.1, 0.3};
        t.s3s1 = {0.3, -0.05, -0.05, 0.2};
        t.sd = {1.0, 0.2, 0.2, 0.5};
        t.ds = t.sd; // adjoint-Hermitian SD/DS pair for symmetric blocks
        t.d3d1 = {0.8, 0.2, 0.2, 0.6};
        const auto terms = clusterNNTableTerms(t);
        CHECK(!terms.empty());
        auto blockMax = [&](const std::vector<double> &M, int ca, int cb) {
          double mx = 0.0;
          for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
              mx = std::max(
                  mx, std::fabs(
                          M[(size_t)(ca * n + i) * N2 + (size_t)(cb * n + j)]));
          return mx;
        };
        double crossMax = 0.0;
        std::vector<std::vector<double>> sq(5);
        for (int c = 0; c < 5; ++c) {
          sq[(size_t)c] = buildClusterScalarQuadraticPairWavePotential(
              A, b, b, t, terms, c);
#ifdef _OPENMP
          if (c == 0) {
            const int originalThreads = omp_get_max_threads();
            omp_set_num_threads(1);
            const auto serial = buildClusterScalarQuadraticPairWavePotential(
                A, b, b, t, terms, 0);
            omp_set_num_threads(4);
            const auto parallel = buildClusterScalarQuadraticPairWavePotential(
                A, b, b, t, terms, 0);
            omp_set_num_threads(originalThreads);
            CHECK(serial.size() == parallel.size());
            double diff = 0.0, scale = 0.0;
            for (size_t z = 0; z < std::min(serial.size(), parallel.size());
                 ++z) {
              diff = std::max(diff, std::fabs(serial[z] - parallel[z]));
              scale = std::max(
                  {scale, std::fabs(serial[z]), std::fabs(parallel[z])});
            }
            CHECK(diff <= 1e-12 * std::max(1.0, scale));
          }
#endif
          const auto &M = sq[(size_t)c];
          CHECK((int)M.size() == N2 * N2);
          double mx = 0.0;
          for (double v : M) {
            CHECK(std::isfinite(v));
            mx = std::max(mx, std::fabs(v));
          }
          crossMax = std::max(crossMax, mx);
          if (A == 6) {
            // Only the S=1,T=0 internal block (components 0..2) couples
            // L=0 to L=2; the S=0,T=1 block (3..5) stays zero by J
            // selection.
            for (int ca = 0; ca < nint; ++ca)
              for (int cb = 0; cb < nint; ++cb)
                if (ca >= 3 || cb >= 3)
                  CHECK(blockMax(M, ca, cb) < 1e-12);
          }
        }
        if (A == 5) {
          CHECK(crossMax < 1e-12);
        } else {
          CHECK(crossMax > 1e-10);
          CHECK(blockMax(sq[0], 0, 0) > 1e-10);
          CHECK(blockMax(sq[0], 1, 1) > 1e-10);
          CHECK(blockMax(sq[0], 0, 1) < 1e-12);
          CHECK(blockMax(sq[2], 0, 1) > 1e-10);
          CHECK(blockMax(sq[2], 1, 2) > 1e-10);
          CHECK(blockMax(sq[2], 0, 0) < 1e-12);
          CHECK(blockMax(sq[3], 0, 2) > 1e-10);
          CHECK(blockMax(sq[3], 0, 3) < 1e-12);
        }
        NNTable t2 = t;
        auto scaleBlock = [](std::vector<double> &v) {
          for (double &x : v)
            x *= 2.0;
        };
        scaleBlock(t2.s1s0);
        scaleBlock(t2.s3s1);
        scaleBlock(t2.sd);
        scaleBlock(t2.ds);
        scaleBlock(t2.d3d1);
        // Scalar-quadratic linearity in a table rescaling.
        const auto sqScaled = buildClusterScalarQuadraticPairWavePotential(
            A, b, b, t2, clusterNNTableTerms(t2), 0);
        double sqLin = 0.0, sqScale = 0.0;
        for (size_t z = 0; z < sqScaled.size(); ++z) {
          sqLin =
              std::max(sqLin, std::fabs(sqScaled[z] - 2.0 * sq[(size_t)0][z]));
          sqScale = std::max(sqScale, std::fabs(sq[(size_t)0][z]));
        }
        CHECK(sqLin < 1e-10 * std::max(1.0, sqScale));
        // Full phased quadratic-quadratic block: Hermitian after the
        // component phases, nonzero, and linear in a table rescaling.
        auto qqBlock = [&](const NNTable &tab, int cb, int ck) {
          const CartesianWeight wb = solidHarmonicWeight(cb);
          const CartesianWeight wk = solidHarmonicWeight(ck);
          std::array<std::complex<double>, 9> awb{}, awk{};
          for (int z = 0; z < 9; ++z) {
            awb[(size_t)z] = std::complex<double>(wb[(size_t)z], 0.0);
            awk[(size_t)z] = std::complex<double>(wk[(size_t)z], 0.0);
          }
          const auto raw = buildClusterQuadraticQuadraticPairWavePotential(
              A, b, awb, b, awk, tab, clusterNNTableTerms(tab));
          std::vector<double> out(raw.size());
          const std::complex<double> pb = (cb == 2 || cb == 4)
                                              ? std::complex<double>(0.0, 1.0)
                                              : std::complex<double>(1.0, 0.0);
          const std::complex<double> pk = (ck == 2 || ck == 4)
                                              ? std::complex<double>(0.0, 1.0)
                                              : std::complex<double>(1.0, 0.0);
          const std::complex<double> fac = std::conj(pb) * pk;
          for (size_t z = 0; z < raw.size(); ++z)
            out[z] = std::real(fac * raw[z]);
          return out;
        };
        std::vector<double> qq((size_t)5 * N2 * 5 * N2, 0.0);
        double qmax = 0.0, qsym = 0.0;
        for (int cb = 0; cb < 5; ++cb)
          for (int ck = 0; ck < 5; ++ck) {
            const auto M = qqBlock(t, cb, ck);
            CHECK((int)M.size() == N2 * N2);
            for (int r = 0; r < N2; ++r)
              for (int c = 0; c < N2; ++c)
                qq[(size_t)(cb * N2 + r) * (5 * N2) + (ck * N2 + c)] =
                    M[(size_t)r * N2 + c];
          }
        for (int r = 0; r < 5 * N2; ++r)
          for (int c = 0; c < 5 * N2; ++c) {
            qmax = std::max(qmax, std::fabs(qq[(size_t)r * (5 * N2) + c]));
            qsym = std::max(qsym, std::fabs(qq[(size_t)r * (5 * N2) + c] -
                                            qq[(size_t)c * (5 * N2) + r]));
          }
        CHECK(qmax > 1e-12);
        CHECK(qsym < 1e-10 * std::max(qmax, 1e-12));
        const auto M1 = qqBlock(t, 0, 0);
        const auto M2 = qqBlock(t2, 0, 0);
        double lin = 0.0, linScale = 0.0;
        for (size_t z = 0; z < M1.size(); ++z) {
          lin = std::max(lin, std::fabs(M2[z] - 2.0 * M1[z]));
          linScale = std::max(linScale, std::fabs(M1[z]));
        }
        CHECK(lin < 1e-10 * std::max(1.0, linScale));

        const Interaction f = spin;
        const std::vector<double> traps = {20.0};
        const std::vector<double> extraD =
            clusterOrbitalTablePotential(A, b, b, t, false);
        const std::vector<double> alpha =
            tableAlphaGrounds(traps, f, a4, t, 1e-8, PhysConst{}, 0.0, A == 6);
        SolveExtras xD;
        xD.clusterOrbitalPotential = &extraD;
        xD.alphaGroundsOverride = &alpha;
        const SolveResult rd = solveClusterOrbital(
            A, traps, f, b, b, a4, 1, 1e-8, "D", nullptr, nullptr,
            EigenOptions{}, nullptr, PhysConst{}, 0.0, xD);
        std::vector<RetainedState> retained;
        const std::vector<double> extraSD =
            clusterOrbitalTablePotential(A, b, b, t, true);
        SolveExtras xSD;
        xSD.clusterOrbitalPotential = &extraSD;
        xSD.alphaGroundsOverride = &alpha;
        const SolveResult rsd = solveClusterOrbital(
            A, traps, f, b, b, a4, 1, 1e-8, "SD", nullptr, &retained,
            EigenOptions{}, nullptr, PhysConst{}, 0.0, xSD);
        const Interaction f0 = spin;
        const SolveResult rd0 =
            solveClusterOrbital(A, traps, f0, b, b, a4, 1, 1e-8, "D");
        CHECK(rd.levels.size() == 1 && rsd.levels.size() == 1);
        CHECK(std::isfinite(rd.levels[0].energyMev));
        CHECK(std::isfinite(rsd.levels[0].energyMev));
        CHECK(rd.levels[0].relativeEnergyMev &&
              rd.levels[0].matterRadiusFm > 0);
        CHECK(std::fabs(rd.levels[0].energyMev - rd0.levels[0].energyMev) >
              1e-10);
        CHECK(std::fabs(rsd.levels[0].energyMev - rd.levels[0].energyMev) >
              1e-10);
        CHECK(retained.size() == 1);
        CHECK(std::isfinite(retained[0].retainedResidual) &&
              std::isfinite(retained[0].discardedResidual));
        CHECK(retained[0].energyMev == rsd.levels[0].energyMev);
        auto expectThrow = [](const auto &fn) {
          try {
            fn();
          } catch (const std::exception &) {
            return true;
          }
          return false;
        };
        Basis badDir = b;
        const int d = A - 1;
        for (int k = 0; k < d; ++k)
          badDir.directions[(size_t)k] = 0.0;
        CHECK(expectThrow([&] {
          solveClusterOrbital(A, {20.0}, f, b, badDir, a4, 1, 1e-8, "D");
        }));
        CHECK(expectThrow([&] {
          solveClusterOrbital(A, {20.0}, f, b, b, a4, 1, 1e-8, "S");
        }));
        Interaction badForce = spin;
        badForce.kind = "local";
        CHECK(expectThrow([&] {
          solveClusterOrbital(A, {20.0}, badForce, b, b, a4, 1, 1e-8, "D");
        }));
        const fs::path tmp =
            fs::temp_directory_path() /
            ("gausscode_test_cluster_l2_" +
             std::to_string((long long)getpid()) + "_" + std::to_string(A));
        fs::create_directories(tmp);
        const fs::path fx = tmp / "spinlocal.txt";
        writeFixtureV4(fx, A == 5 ? "n-alpha" : "a6", A,
                       A == 5 ? "S" : "0+ [42]", "", spin, b, a4, {20.0}, 1,
                       1e-8, A == 6 ? 1e-8 : 0.0);
        for (const std::string &ch : {"D", "SD"}) {
          const fs::path csv = tmp / (ch + ".csv");
          const std::string cmd = std::string("\"") + GAUSSCODE_BINARY + "\" " +
                                  (A == 5 ? "n-alpha" : "a6") + " --basis \"" +
                                  fx.string() + "\" --channel " + ch +
                                  " --csv \"" + csv.string() +
                                  "\" > /dev/null 2>&1";
          CHECK(std::system(cmd.c_str()) == 0);
          std::ifstream in(csv);
          std::string header, data;
          std::getline(in, header);
          std::getline(in, data);
          const auto fields = splitCsvLine(data);
          CHECK(fields.size() > 2 && fields[1] == ch);
        }
        fs::remove_all(tmp);
        std::printf("  A=%d L2 kernels: cross max %.3e qq max %.3e sym %.1e; "
                    "D %.6f SD %.6f MeV\n",
                    A, crossMax, qmax, qsym, rd.levels[0].energyMev,
                    rsd.levels[0].energyMev);
      }
    }
  });

  gausscode_test::runSelectedSection(selection, "pt", [&]() {
    auto anis = [](int A) {
      Basis b;
      b.particles = A;
      b.dim = A - 1;
      b.shapes = 2;
      const int d = b.dim;
      b.widths.assign((size_t)2 * d * d, 0.0);
      b.directions.assign((size_t)2 * d, 0.0);
      for (int s = 0; s < 2; ++s) {
        double *B = &b.widths[(size_t)s * d * d];
        for (int a = 0; a < d; ++a)
          for (int c = 0; c < d; ++c)
            B[a * d + c] = (a == c) ? (1.0 + 0.13 * a + 0.07 * s)
                                    : 0.015 * (a + c + 1) +
                                          0.004 * (s + 1) * (a + 1) * (c + 1);
        for (int a = 0; a < d; ++a)
          b.directions[(size_t)s * d + a] = 0.11 * (a + 1) * (s + 1);
      }
      return b;
    };
    const PhysConst pc;
    const Interaction spin =
        makeInteraction("spin-local", 2.0, -10.0, -2.0, true, true, true);
    const ForceTerm t3{3, 0.5, -1.5};
    const ForceTerm t4{4, 0.4, 2.5};
    auto quad = [](const std::vector<double> &M, int n,
                   const std::vector<double> &a, const std::vector<double> &b) {
      double s = 0.0;
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          s += a[(size_t)i] * M[(size_t)i * n + j] * b[(size_t)j];
      return s;
    };
    auto sliceComp = [](const std::vector<double> &full, int nint, int n,
                        int comp) {
      std::vector<double> out((size_t)n * n);
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          out[(size_t)i * n + j] = full[(size_t)(comp * n + i) * (nint * n) +
                                        (size_t)(comp * n + j)];
      return out;
    };
    for (int A : {5, 6}) {
      const Basis b = anis(A);
      const int nint = A == 5 ? 4 : 6;
      const int n = b.shapes;
      const ForceTerm w2term = A == 6 ? t4 : t3;
      PerturbativeSectorSpec spec;
      spec.particles = A;
      spec.basis0 = b;
      spec.force = spin;
      spec.h0Mev = 20.0;
      spec.overlapTolerance = 1e-8;
      spec.physConst = pc;
      spec.orbitalL = 0;
      spec.clusterComponent = 0;
      SectorOperatorGroup g1;
      g1.name = "3nf-w1";
      g1.operatorId = "test|3nf-w1";
      g1.manyBodyTerms = {t3};
      SectorOperatorGroup g2;
      g2.name = "4nf-w2";
      g2.operatorId = "test|4nf-w2";
      g2.manyBodyTerms = {w2term};
      spec.w1 = {g1};
      spec.w2 = {g2};
      const PerturbativeSystem sys = buildPerturbativeSystem(spec);
      const PerturbativeLevel lv = solvePerturbativeSystem(sys);
      PerturbativeSectorSpec h0Spec = spec;
      h0Spec.stop = PerturbationStop::H0;
      const PerturbativeSystem sysH = buildPerturbativeSystem(h0Spec);
      CHECK(sysH.w1.sources.empty());
      CHECK(sysH.w2SourceNames.empty());
      const PerturbativeLevel lvH = solvePerturbativeSystem(sysH);
      CHECK(lvH.e1 == 0.0 && lvH.e2 == 0.0);
      CHECK_CLOSE(lvH.e0, lv.e0, 1e-9 * std::max(1.0, std::fabs(lv.e0)));
      CHECK_CLOSE(lvH.matterRadius.r, lv.matterRadius.r,
                  1e-9 * std::max(1.0, lv.matterRadius.r));
      // Independent full-cluster H0 lowest eigenvalue (degeneracy-safe).
      const ClusterSpinMatrices cm =
          buildClusterSpinMatrices(A, b, spin.rangeFm, pc, 0);
      const int Nfull = nint * n;
      std::vector<double> Hfull((size_t)Nfull * Nfull, 0.0);
      const double cTrap = spec.h0Mev * spec.h0Mev / (2.0 * pc.K());
      Interaction gforce = spin;
      gforce.terms = {t3};
      for (size_t z = 0; z < Hfull.size(); ++z)
        Hfull[z] = cm.kinetic[z] + spin.strengthMev * cm.central[z] +
                   spin.spinMev * cm.spin[z] + cTrap * cm.rho[z];
      std::vector<double> scale;
      if (A == 6) {
        scale.resize((size_t)Nfull);
        for (int j = 0; j < n; ++j) {
          const double f = primitiveNormalization(
              &b.widths[(size_t)j * (A - 1) * (A - 1)], A - 1);
          for (int a = 0; a < nint; ++a)
            scale[(size_t)a * n + j] = f;
        }
      }
      const CanonicalResult canFull =
          canonicalize(cm.overlap, {Hfull}, 1e-8, A == 6 ? 1e-8 : 0.0,
                       A == 6 ? &scale : nullptr);
      const RetainedEigenSystem fullEig =
          retainedEigenSystem(canFull.operators[0], canFull.map.rank);
      double bestFull = 1e300;
      for (double e : fullEig.values)
        bestFull = std::min(bestFull, std::fabs(e - lv.e0));
      CHECK(bestFull < 1e-9 * std::max(1.0, std::fabs(lv.e0)));
      // Source / W2 expectations in the selected component.
      const int rank = sys.referenceStates.rank;
      const int N = sys.referenceStates.map.inputShapes;
      const auto &C = sys.referenceStates.map.C;
      const auto &z0 = sys.referenceStates.vectors[0];
      std::vector<double> c((size_t)N, 0.0);
      for (int a = 0; a < N; ++a)
        for (int r = 0; r < rank; ++r)
          c[(size_t)a] += C[(size_t)a * rank + r] * z0[(size_t)r];
      auto retainedSource = [&](const std::vector<double> &M,
                                std::vector<double> &src) {
        std::vector<double> Mc((size_t)N, 0.0);
        for (int a = 0; a < N; ++a)
          for (int b2 = 0; b2 < N; ++b2)
            Mc[(size_t)a] += M[(size_t)a * N + b2] * c[(size_t)b2];
        src.assign((size_t)rank, 0.0);
        for (int r = 0; r < rank; ++r)
          for (int a = 0; a < N; ++a)
            src[(size_t)r] += C[(size_t)a * rank + r] * Mc[(size_t)a];
        return quad(M, N, c, c);
      };
      const std::vector<double> M1full =
          buildClusterManyBodyPotential(A, b, gforce, 0);
      const std::vector<double> M1 = sliceComp(M1full, nint, n, 0);
      Interaction g2force = spin;
      g2force.terms = {w2term};
      const std::vector<double> M2 = sliceComp(
          buildClusterManyBodyPotential(A, b, g2force, 0), nint, n, 0);
      std::vector<double> src1, src2;
      const double ex1 = retainedSource(M1, src1);
      const double ex2 = retainedSource(M2, src2);
      CHECK_CLOSE(lv.e1, ex1, 1e-8 * std::max(1.0, std::fabs(ex1)));
      CHECK_CLOSE(lv.e2Direct, ex2, 1e-8 * std::max(1.0, std::fabs(ex2)));
      CHECK(sys.w2Direct.has_value());
      CHECK_CLOSE(*sys.w2Direct, ex2, 1e-8 * std::max(1.0, std::fabs(ex2)));
      CHECK(lv.sourceNames.size() == 1 && lv.sourceNames[0] == "3nf-w1");
      CHECK(lv.w2SourceNames.size() == 1 && lv.w2SourceNames[0] == "4nf-w2");
      std::vector<double> expected((size_t)sys.space.dim, 0.0);
      for (int r = 0; r < rank; ++r)
        expected[(size_t)r] = src1[(size_t)r];
      const std::vector<double> &got = sys.w1.sources[0].values;
      double srcScale = 0.0, srcDiff = 0.0;
      for (int i = 0; i < sys.space.dim; ++i) {
        srcScale = std::max(srcScale, std::fabs(expected[(size_t)i]));
        srcDiff =
            std::max(srcDiff, std::fabs(got[(size_t)i] - expected[(size_t)i]));
      }
      CHECK(srcDiff < 1e-9 * std::max(1.0, srcScale));
      // Matter radius uses the canonical rho^2 operator.
      const double rho0 = quad(sys.referenceStates.rho, rank, z0, z0);
      const double rM = std::sqrt(std::max(0.0, rho0 / (double)A));
      CHECK_CLOSE(lv.matterRadius.r, rM, 1e-9 * std::max(1.0, rM));
      CHECK(lv.hasW2);
      CHECK_CLOSE(lv.e2, lv.e2Direct + lv.e2Iter,
                  1e-10 * std::max(1.0, std::fabs(lv.e2)));
      std::printf(
          "  A=%d cluster PT: E0 %.6f E1 %.6f E2 %.6f (direct %.6f iter "
          "%.6f) r_m %.5f\n",
          A, lv.e0, lv.e1, lv.e2, lv.e2Direct, lv.e2Iter, lv.matterRadius.r);
    }
    // A=5 P-channel (L=1) spin-local perturbative driver.
    {
      const Basis b = anis(5);
      PerturbativeSectorSpec spec;
      spec.particles = 5;
      spec.basis0 = b;
      spec.force = spin;
      spec.h0Mev = 20.0;
      spec.overlapTolerance = 1e-8;
      spec.physConst = pc;
      spec.orbitalL = 1;
      spec.clusterComponent = 0;
      SectorOperatorGroup g;
      g.name = "3nf-w1";
      g.operatorId = "test|3nf-w1-p";
      g.manyBodyTerms = {t3};
      spec.w1 = {g};
      const PerturbativeSystem sys = buildPerturbativeSystem(spec);
      const PerturbativeLevel lv = solvePerturbativeSystem(sys);
      const int nint = 4, n = b.shapes;
      Interaction gf = spin;
      gf.terms = {t3};
      const std::vector<double> M1 =
          sliceComp(buildClusterManyBodyPotential(5, b, gf, 1), nint, n, 0);
      const int rank = sys.referenceStates.rank;
      const int N = sys.referenceStates.map.inputShapes;
      const auto &C = sys.referenceStates.map.C;
      const auto &z0 = sys.referenceStates.vectors[0];
      std::vector<double> c((size_t)N, 0.0);
      for (int a = 0; a < N; ++a)
        for (int r = 0; r < rank; ++r)
          c[(size_t)a] += C[(size_t)a * rank + r] * z0[(size_t)r];
      std::vector<double> Mc((size_t)N, 0.0);
      for (int a = 0; a < N; ++a)
        for (int b2 = 0; b2 < N; ++b2)
          Mc[(size_t)a] += M1[(size_t)a * N + b2] * c[(size_t)b2];
      const double ex1 = quad(M1, N, c, c);
      CHECK_CLOSE(lv.e1, ex1, 1e-8 * std::max(1.0, std::fabs(ex1)));
      // P-channel table W1 with a 3P0 block in the same driver.
      PerturbativeSectorSpec pspec = spec;
      NNTable ptab;
      ptab.p = {0.4, 0.8};
      ptab.w = {0.2, 0.15};
      ptab.p30 = {1e5, 0.3e5, 0.3e5, 0.5e5};
      SectorOperatorGroup pg;
      pg.name = "3p0-w1";
      pg.operatorId = "test|3p0-w1";
      pg.pairWaveTerms = {{&ptab.p30, 1, 1, 1, 0, 1, 1.0, &ptab}};
      pspec.w1 = {pg};
      const PerturbativeSystem psys = buildPerturbativeSystem(pspec);
      const PerturbativeLevel plv = solvePerturbativeSystem(psys);
      const std::vector<double> Mp = sliceComp(
          buildClusterLinearPairWavePotential(5, b, ptab, pg.pairWaveTerms, 0),
          4, b.shapes, 0);
#ifdef _OPENMP
      {
        const int originalThreads = omp_get_max_threads();
        omp_set_num_threads(1);
        const auto serial = buildClusterLinearPairWavePotential(
            5, b, ptab, pg.pairWaveTerms, 0);
        omp_set_num_threads(4);
        const auto parallel = buildClusterLinearPairWavePotential(
            5, b, ptab, pg.pairWaveTerms, 0);
        omp_set_num_threads(originalThreads);
        CHECK(serial.size() == parallel.size());
        double diff = 0.0, scale = 0.0;
        for (size_t z = 0; z < std::min(serial.size(), parallel.size()); ++z) {
          diff = std::max(diff, std::fabs(serial[z] - parallel[z]));
          scale =
              std::max({scale, std::fabs(serial[z]), std::fabs(parallel[z])});
        }
        CHECK(diff <= 1e-12 * std::max(1.0, scale));
      }
#endif
      const int prank = psys.referenceStates.rank;
      const int pN = psys.referenceStates.map.inputShapes;
      const auto &pC = psys.referenceStates.map.C;
      const auto &pz = psys.referenceStates.vectors[0];
      std::vector<double> pc((size_t)pN, 0.0);
      for (int a = 0; a < pN; ++a)
        for (int r = 0; r < prank; ++r)
          pc[(size_t)a] += pC[(size_t)a * prank + r] * pz[(size_t)r];
      const double pex = quad(Mp, pN, pc, pc);
      CHECK_CLOSE(plv.e1, pex, 1e-8 * std::max(1.0, std::fabs(pex)));
      CHECK(std::fabs(pex) > 1e-8);
      std::printf("  A=5 cluster P PT: E0 %.6f E1 %.6f r_m %.5f | 3P0 E1 "
                  "%.6f\n",
                  lv.e0, lv.e1, lv.matterRadius.r, plv.e1);
    }
    // S-wave table W1 source in the cluster driver and SU4-study inventory
    // mapping for A=5 (3NF FittedShift + Model4NF W1).
    {
      const Basis b = anis(5);
      NNTable tab;
      tab.p = {0.4, 0.8};
      tab.w = {0.2, 0.15};
      tab.s1s0 = {1.0, 0.2, 0.2, 0.5};
      tab.s3s1 = {0.3, -0.1, -0.1, 0.7};
      PerturbativeSectorSpec spec;
      spec.particles = 5;
      spec.basis0 = b;
      spec.force = spin;
      spec.h0Mev = 20.0;
      spec.overlapTolerance = 1e-8;
      spec.physConst = pc;
      SectorOperatorGroup gt;
      gt.name = "nn-w1";
      gt.operatorId = "test|nn-w1";
      gt.pairTerms = {{&tab.s1s0, 0, 0, 1, 0.5, &tab},
                      {&tab.s3s1, 0, 1, 0, 0.25, &tab}};
      spec.w1 = {gt};
      const PerturbativeSystem sys = buildPerturbativeSystem(spec);
      const PerturbativeLevel lv = solvePerturbativeSystem(sys);
      NNTable scaled = tab;
      for (double &v : scaled.s1s0)
        v *= 0.5;
      for (double &v : scaled.s3s1)
        v *= 0.25;
      const std::vector<double> Mfull =
          buildClusterPairWavePotential(5, b, scaled);
      const std::vector<double> M1 = sliceComp(Mfull, 4, b.shapes, 0);
      const int rank = sys.referenceStates.rank;
      const int N = sys.referenceStates.map.inputShapes;
      const auto &C = sys.referenceStates.map.C;
      const auto &z0 = sys.referenceStates.vectors[0];
      std::vector<double> c((size_t)N, 0.0);
      for (int a = 0; a < N; ++a)
        for (int r = 0; r < rank; ++r)
          c[(size_t)a] += C[(size_t)a * rank + r] * z0[(size_t)r];
      const double ex1 = quad(M1, N, c, c);
      CHECK_CLOSE(lv.e1, ex1, 1e-8 * std::max(1.0, std::fabs(ex1)));
      std::printf("  A=5 cluster table W1: E1 %.6f (direct %.6f)\n", lv.e1,
                  ex1);

      // A=5,6 cluster perturbative SD response: L=0 reference plus a
      // quadratic L=2 response block; generic table blocks couple the two
      // through the scalar-quadratic kernel, while W2 cross terms are
      // deferred to third order.
      {
        NNTable strong;
        strong.p = {0.4, 0.8};
        strong.w = {0.2, 0.15};
        strong.sd = {1e5, 0.2e5, 0.2e5, 0.5e5};
        strong.ds = strong.sd;
        strong.d3d1 = {0.8e5, 0.2e5, 0.2e5, 0.6e5};
        NNTable sw;
        sw.p = {0.4, 0.8};
        sw.w = {0.2, 0.15};
        sw.s1s0 = {0.5, 0.1, 0.1, 0.3};
        sw.s3s1 = {0.3, -0.05, -0.05, 0.2};
        for (int A : {5, 6}) {
          const Basis b = truncateBasis(anis(A), 1);
          const int nint = A == 5 ? 4 : 6;
          PerturbativeSectorSpec sd;
          sd.particles = A;
          sd.basis0 = b;
          sd.basis2 = b;
          sd.force = spin;
          sd.h0Mev = 20.0;
          sd.overlapTolerance = 1e-8;
          sd.physConst = pc;
          sd.clusterChannel = "SD";
          sd.clusterComponent = 0;
          PerturbativeSectorSpec legacy = sd;
          legacy.clusterChannel.clear();
          const PerturbativeLevel lvLegacy =
              solvePerturbativeSystem(buildPerturbativeSystem(legacy));
          SectorOperatorGroup cross;
          cross.name = "sd-w1";
          cross.operatorId = "test|sd-w1";
          cross.pairWaveTerms = {{&strong.sd, 0, 2, 1, 1, 0, 1.0, &strong},
                                 {&strong.d3d1, 2, 2, 1, 1, 0, 1.0, &strong}};
          sd.w1 = {cross};
          const PerturbativeSystem sys = buildPerturbativeSystem(sd);
          CHECK(sys.space.blockCount == 2);
          CHECK(sys.space.maps[1].inputShapes == 5 * nint * b.shapes);
          const PerturbativeLevel lv = solvePerturbativeSystem(sys);
          PerturbativeSectorSpec sdH0 = sd;
          sdH0.stop = PerturbationStop::H0;
          const PerturbativeSystem sysH = buildPerturbativeSystem(sdH0);
          CHECK(sysH.w1.sources.empty());
          CHECK(sysH.w2SourceNames.empty());
          CHECK(sysH.space.blockCount == 2);
          const PerturbativeLevel lvH = solvePerturbativeSystem(sysH);
          CHECK(lvH.e1 == 0.0 && lvH.e2 == 0.0);
          CHECK_CLOSE(lvH.e0, lv.e0, 1e-9 * std::max(1.0, std::fabs(lv.e0)));
          CHECK_CLOSE(lvH.matterRadius.r, lv.matterRadius.r,
                      1e-9 * std::max(1.0, lv.matterRadius.r));
          CHECK_CLOSE(lv.e0, lvLegacy.e0,
                      1e-8 * std::max(1.0, std::fabs(lvLegacy.e0)));
          CHECK(std::fabs(lv.e1) < 1e-10 * std::max(1.0, std::fabs(lv.e0)));
          if (A == 5)
            CHECK(std::fabs(lv.e2Iter) < 1e-10);
          else
            CHECK(lv.e2Iter < -1e-12);
          PerturbativeSectorSpec sdw2 = sd;
          sdw2.w1.clear();
          sdw2.w2 = {cross};
          const PerturbativeSystem sysw2 = buildPerturbativeSystem(sdw2);
          CHECK(sysw2.w2DeferredTerms == 2);
          const PerturbativeLevel lvw2 = solvePerturbativeSystem(sysw2);
          CHECK(lvw2.hasW2);
          CHECK_CLOSE(lvw2.e2Direct, 0.0, 1e-12);
          CHECK(std::fabs(lvw2.e2) < 1e-10);
          // Reference-block pair W1 source.
          PerturbativeSectorSpec sdp = sd;
          sdp.w1.clear();
          SectorOperatorGroup pr;
          pr.name = "pair-w1";
          pr.operatorId = "test|pair-w1";
          pr.pairTerms = {{&sw.s1s0, 0, 0, 1, 0.5, &sw},
                          {&sw.s3s1, 0, 1, 0, 0.25, &sw}};
          sdp.w1 = {pr};
          const PerturbativeSystem sysp = buildPerturbativeSystem(sdp);
          const PerturbativeLevel lvp = solvePerturbativeSystem(sysp);
          NNTable scaled = sw;
          for (double &v : scaled.s1s0)
            v *= 0.5;
          for (double &v : scaled.s3s1)
            v *= 0.25;
          const std::vector<double> M = sliceComp(
              buildClusterPairWavePotential(A, b, scaled), nint, b.shapes, 0);
          const int rank = sysp.referenceStates.rank;
          const int N = sysp.referenceStates.map.inputShapes;
          const auto &C = sysp.referenceStates.map.C;
          const auto &z0 = sysp.referenceStates.vectors[0];
          std::vector<double> c((size_t)N, 0.0);
          for (int a = 0; a < N; ++a)
            for (int r = 0; r < rank; ++r)
              c[(size_t)a] += C[(size_t)a * rank + r] * z0[(size_t)r];
          const double ex1 = quad(M, N, c, c);
          CHECK_CLOSE(lvp.e1, ex1, 1e-8 * std::max(1.0, std::fabs(ex1)));
          std::printf("  A=%d cluster SD PT: E0 %.6f cross E2 %.6f pair E1 "
                      "%.6f r %.5f\n",
                      A, lv.e0, lv.e2Iter, lvp.e1, lv.matterRadius.r);
        }
        // Table-driven SD: W1 table blocks enter W1 (pair reference plus
        // cross L0<->L2 sources); H0 block-0 matches the S driver.
        const Basis b = truncateBasis(anis(5), 1);
        NNTable h0;
        h0.p = {0.4, 0.8};
        h0.w = {0.2, 0.15};
        h0.s1s0 = {0.5, 0.1, 0.1, 0.3};
        h0.s3s1 = {0.3, -0.05, -0.05, 0.2};
        h0.sd.assign(4, 0.0);
        h0.ds.assign(4, 0.0);
        h0.d3d1.assign(4, 0.0);
        NNTable w1 = h0;
        w1.sd = strong.sd;
        w1.ds = strong.ds;
        w1.d3d1 = strong.d3d1;
        auto tableSet =
            std::make_shared<TablePotentialSet>(makeTablePotentialSet(
                TablePieces::Incremental, std::make_shared<NNTable>(h0),
                std::make_shared<NNTable>(w1), nullptr));
        PerturbativeSectorSpec td;
        td.particles = 5;
        td.basis0 = b;
        td.basis2 = b;
        td.force =
            makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
        td.h0Mev = 20.0;
        td.overlapTolerance = 1e-8;
        td.physConst = pc;
        td.clusterChannel = "SD";
        td.tables = tableSet;
        const PerturbativeSystem syst = buildPerturbativeSystem(td);
        const PerturbativeLevel lvt = solvePerturbativeSystem(syst);
        CHECK(syst.tensorMode == "perturbative");
        bool sawPair = false, sawD = false;
        for (const std::string &nm : lvt.sourceNames) {
          if (nm == "nn-w1:1S0" || nm == "nn-w1:3S1")
            sawPair = true;
          if (nm == "nn-w1:SD" || nm == "nn-w1:DS" || nm == "nn-w1:D3D1")
            sawD = true;
        }
        CHECK(sawPair && sawD);
        // A=5 L=0<->L=2 is forbidden by total-J selection, so the table
        // cross sources are present but their second-order contribution is
        // zero; the reference-block pair source still gives E1 != 0.
        CHECK(std::fabs(lvt.e2Iter) < 1e-10);
        CHECK(std::fabs(lvt.e1) > 1e-8);
        std::printf("  A=5 cluster SD table-driven PT: E0 %.6f E1 %.6f "
                    "E2 %.6f\n",
                    lvt.e0, lvt.e1, lvt.e2);
      }

      OperatorInventory inv;
      inv.prescription = OrderingPrescription::SU4Study;
      InventoryTerm nnc;
      nnc.label = "nn-common";
      nnc.kind = InventoryKind::NNCommon;
      nnc.strength = -10.0;
      nnc.rangeFm = 2.0;
      nnc.fitted = true;
      nnc.regulator = "none";
      nnc.source = "test";
      inv.terms.push_back(nnc);
      InventoryTerm base3;
      base3.label = "3nf";
      base3.kind = InventoryKind::Scalar3NF;
      base3.strength = -1.5;
      base3.kappaFm2 = 0.5;
      base3.fitted = true;
      base3.regulator = "none";
      base3.source = "test";
      inv.terms.push_back(base3);
      InventoryTerm shift;
      shift.label = "shift-3nf";
      shift.kind = InventoryKind::FittedShift;
      shift.strength = 0.3;
      shift.fitted = true;
      shift.shifts = "3nf";
      shift.regulator = "none";
      shift.source = "test";
      inv.terms.push_back(shift);
      InventoryTerm four;
      four.label = "4nf-w1";
      four.kind = InventoryKind::Model4NF;
      four.strength = 2.5;
      four.kappaFm2 = 0.4;
      four.placement = InventoryPlacement::W1;
      four.regulator = "none";
      four.source = "test";
      inv.terms.push_back(four);
      applyOrdering(inv);
      validateInventory(inv);
      PerturbativeSectorSpec invSpec;
      invSpec.particles = 5;
      invSpec.basis0 = b;
      invSpec.force =
          makeInteraction("spin-local", 2.0, -10.0, 0.0, true, true, true);
      invSpec.force.terms = {{3, 0.5, -1.5}};
      invSpec.h0Mev = 20.0;
      invSpec.overlapTolerance = 1e-8;
      invSpec.physConst = pc;
      const PerturbativeSectorSpec filled =
          sectorSpecFromInventory(inv, invSpec);
      CHECK(filled.w1.size() == 2);
      const PerturbativeLevel lvInv = perturbSector(filled);
      CHECK(lvInv.sourceNames.size() == 2);
      bool sawShift = false, saw4 = false;
      for (const std::string &nm : lvInv.sourceNames) {
        if (nm == "shift-3nf")
          sawShift = true;
        if (nm == "4nf-w1")
          saw4 = true;
      }
      CHECK(sawShift && saw4);
      std::printf("  A=5 cluster inventory PT: E0 %.6f E1 %.6f E2 %.6f\n",
                  lvInv.e0, lvInv.e1, lvInv.e2);

      // CLI smoke: n-alpha spin-local fixture + SU4-study inventory.
      const fs::path tmp =
          fs::temp_directory_path() /
          ("gausscode_test_cluster_pt_" + std::to_string((long long)getpid()));
      fs::create_directories(tmp);
      const Basis a4 = smallBasis(4, 2);
      Interaction cliForce =
          makeInteraction("spin-local", 2.0, -10.0, 0.0, true, true, true);
      const fs::path fx = tmp / "n5.txt";
      writeFixtureV4(fx, "n-alpha", 5, "S", "", cliForce, b, a4, {20.0}, 1,
                     1e-8, 0.0);
      const fs::path invFile = tmp / "su4_5.inv";
      {
        std::ofstream out(invFile);
        out << "gausscode operator inventory v1\n"
               "prescription = su4-study\n"
               "term label=nn-common kind=NNCommon strength=-10.0 "
               "range_fm=2.0 fitted=yes regulator=none source=test\n"
               "term label=3nf kind=Scalar3NF strength=-1.5 "
               "kappa_fm2=0.5 fitted=yes regulator=none source=test\n"
               "term label=shift-3nf kind=FittedShift strength=0.3 "
               "fitted=yes shifts=3nf regulator=none source=test\n"
               "term label=4nf-w1 kind=Model4NF strength=2.5 "
               "kappa_fm2=0.4 placement=W1 regulator=none source=test\n";
      }
      const fs::path csv = tmp / "pt.csv";
      const fs::path rec = tmp / "pt.record";
      const std::string cmd =
          std::string("\"") + GAUSSCODE_BINARY + "\" n-alpha --basis \"" +
          fx.string() + "\" --channel S --term 3,0.5,-1.5 --inventory \"" +
          invFile.string() + "\" --csv \"" + csv.string() + "\" --record \"" +
          rec.string() + "\" > /dev/null 2>&1";
      CHECK(std::system(cmd.c_str()) == 0);
      {
        std::ifstream in(csv);
        std::string header, data;
        std::getline(in, header);
        std::getline(in, data);
        const auto row = splitCsvLine(data);
        CHECK(row.size() == 47);
        if (row.size() == 47) {
          CHECK(row[0] == "n-alpha");
          CHECK(row[1] == "A=5 cluster S");
          CHECK(row[22] == "su4-study");
          CHECK(row[23] == "W1");
          CHECK(row[24] == "W1-only");
          CHECK_CLOSE(std::stod(row[8]), lvInv.e0,
                      1e-8 * std::max(1.0, std::fabs(lvInv.e0)));
          CHECK_CLOSE(std::stod(row[9]), lvInv.e1,
                      1e-8 * std::max(1.0, std::fabs(lvInv.e1)));
        }
      }
      {
        std::ifstream in(rec);
        std::string line;
        std::getline(in, line);
        CHECK(line.find(" 4nf=W1 ") != std::string::npos);
        CHECK(line.find(" status=ok") != std::string::npos);
      }
      // Coupled SD cluster perturbation through the same fixture/inventory.
      const fs::path csvSd = tmp / "pt_sd.csv";
      const std::string cmdSd =
          std::string("\"") + GAUSSCODE_BINARY + "\" n-alpha --basis \"" +
          fx.string() + "\" --channel SD --term 3,0.5,-1.5 --inventory \"" +
          invFile.string() + "\" --csv \"" + csvSd.string() +
          "\" > /dev/null 2>&1";
      CHECK(std::system(cmdSd.c_str()) == 0);
      {
        std::ifstream in(csvSd);
        std::string header, data;
        std::getline(in, header);
        std::getline(in, data);
        const auto row = splitCsvLine(data);
        CHECK(row.size() == 47);
        if (row.size() == 47) {
          CHECK(row[0] == "n-alpha");
          CHECK(row[1] == "A=5 cluster SD");
          CHECK_CLOSE(std::stod(row[8]), lvInv.e0,
                      1e-8 * std::max(1.0, std::fabs(lvInv.e0)));
        }
      }
      // A=6 SD CLI smoke with an anisotropic one-shape basis.
      const Basis b6 = truncateBasis(anis(6), 1);
      const fs::path fx6 = tmp / "a6.txt";
      writeFixtureV4(fx6, "a6", 6, "0+ [42]", "", cliForce, b6, a4, {20.0}, 1,
                     1e-8, 1e-8);
      const fs::path csv6 = tmp / "pt6.csv";
      const std::string cmd6 =
          std::string("\"") + GAUSSCODE_BINARY + "\" a6 --basis \"" +
          fx6.string() + "\" --channel SD --term 3,0.5,-1.5 --inventory \"" +
          invFile.string() + "\" --csv \"" + csv6.string() +
          "\" > /dev/null 2>&1";
      CHECK(std::system(cmd6.c_str()) == 0);
      {
        std::ifstream in(csv6);
        std::string header, data;
        std::getline(in, header);
        std::getline(in, data);
        const auto row = splitCsvLine(data);
        CHECK(row.size() == 47);
        if (row.size() == 47)
          CHECK(row[1] == "A=6 cluster SD");
      }
      std::printf("  A=5,6 cluster inventory CLI PT OK\n");
      fs::remove_all(tmp);
    }
  });

  // R288: the mixed L0/L2 reference-ordering guard remains enforced.
  gausscode_test::runSelectedSection(selection, "pt", [&]() {
    Basis b0, b2;
    b0.particles = 5;
    b0.dim = 4;
    b0.shapes = 1;
    b0.widths.assign(16, 0.0);
    b0.directions.assign(4, 0.0);
    for (int a = 0; a < 4; ++a)
      for (int c = 0; c < 4; ++c)
        b0.widths[(size_t)a * 4 + c] =
            (a == c) ? (100.0 + 3.0 * a) : 0.2 * (a + c + 1);
    b2 = b0;
    for (int a = 0; a < 4; ++a)
      for (int c = 0; c < 4; ++c)
        b2.widths[(size_t)a * 4 + c] =
            (a == c) ? (0.5 + 0.03 * a) : 0.01 * (a + c + 1);
    b2.directions = {0.1, 0.2, 0.3, 0.4};
    PerturbativeSectorSpec spec;
    spec.particles = 5;
    spec.basis0 = b0;
    spec.basis2 = b2;
    spec.force = makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
    spec.h0Mev = 1.0;
    spec.overlapTolerance = 1e-8;
    spec.physConst = PhysConst{};
    spec.clusterChannel = "SD";
    spec.clusterComponent = 0;
    bool threw = false;
    std::string msg;
    try {
      (void)buildPerturbativeSystem(spec);
    } catch (const std::exception &e) {
      threw = true;
      msg = e.what();
    }
    CHECK(threw &&
          msg.find("cluster reference is not the lowest retained state") !=
              std::string::npos);
  });

  // 2g. O30 R95: PPI-inspired cluster inventory (analytic separable pair
  // H0, zero-strength spin-local basis force, scalar many-body H0 terms,
  // separable NN coupling FittedShifts and cluster perturbative sources).
  gausscode_test::runSelectedSection(selection, "pt_ppi", [&]() {
    const PhysConst pc;
    auto anis = [](int A) {
      Basis b;
      b.particles = A;
      b.dim = A - 1;
      b.shapes = 2;
      const int d = b.dim;
      b.widths.assign((size_t)2 * d * d, 0.0);
      b.directions.assign((size_t)2 * d, 0.0);
      for (int s = 0; s < 2; ++s) {
        double *B = &b.widths[(size_t)s * d * d];
        for (int a = 0; a < d; ++a)
          for (int c = 0; c < d; ++c)
            B[a * d + c] = (a == c) ? (1.0 + 0.13 * a + 0.07 * s)
                                    : 0.015 * (a + c + 1) +
                                          0.004 * (s + 1) * (a + 1) * (c + 1);
        for (int a = 0; a < d; ++a)
          b.directions[(size_t)s * d + a] = 0.11 * (a + 1) * (s + 1);
      }
      return b;
    };
    auto sliceComp = [](const std::vector<double> &full, int nint, int n,
                        int comp) {
      std::vector<double> out((size_t)n * n);
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          out[(size_t)i * n + j] = full[(size_t)(comp * n + i) * (nint * n) +
                                        (size_t)(comp * n + j)];
      return out;
    };
    OperatorInventory inv;
    inv.prescription = OrderingPrescription::PPIInspired;
    auto makeTerm = [](const std::string &label, InventoryKind kind,
                       const std::string &channel, double strength) {
      InventoryTerm t;
      t.label = label;
      t.kind = kind;
      t.channel = channel;
      t.strength = strength;
      t.regulator = "none";
      t.source = "test";
      return t;
    };
    InventoryTerm s =
        makeTerm("nn-singlet-h0", InventoryKind::NNSinglet, "", -17.0);
    s.fitted = true;
    s.rangeFm = 1.8;
    s.regulator = "separable";
    inv.terms.push_back(s);
    InventoryTerm t =
        makeTerm("nn-triplet-h0", InventoryKind::NNTriplet, "", -9.0);
    t.fitted = true;
    t.rangeFm = 1.25;
    t.regulator = "separable";
    inv.terms.push_back(t);
    InventoryTerm t3 = makeTerm("3nf", InventoryKind::Scalar3NF, "", -5.0);
    t3.fitted = true;
    t3.kappaFm2 = 2.0;
    inv.terms.push_back(t3);
    InventoryTerm shift3 =
        makeTerm("shift-3nf", InventoryKind::FittedShift, "", 0.3);
    shift3.fitted = true;
    shift3.shifts = "3nf";
    inv.terms.push_back(shift3);
    const RadialGrid hgrid = glTailGrid(32, 16, 8.0);
    const NNTable unitS = separableTable(hgrid, 1.0, s.rangeFm);
    InventoryTerm shiftS =
        makeTerm("shift-singlet", InventoryKind::FittedShift, "", -0.5);
    shiftS.fitted = true;
    shiftS.shifts = "nn-singlet-h0";
    shiftS.regulator = "separable";
    shiftS.table = std::make_shared<NNTable>(unitS);
    inv.terms.push_back(shiftS);
    applyOrdering(inv);
    validateInventory(inv);

    // Analytic separable pair H0: L=0 and L=2 parity against the existing
    // cluster momentum-table kernels; L=2 selection from a quadratic table.
    for (int A : {5, 6}) {
      const Basis b = truncateBasis(anis(A), 1);
      SeparablePairForce sep;
      sep.singletMev = s.strength;
      sep.singletRangeFm = s.rangeFm;
      sep.tripletMev = t.strength;
      sep.tripletRangeFm = t.rangeFm;
      const RadialGrid grid = glTailGrid(32, 16, 8.0);
      const NNTable us = separableTable(grid, 1.0, sep.singletRangeFm);
      const NNTable ut = separableTable(grid, 1.0, sep.tripletRangeFm);
      NNTable tab;
      tab.p = grid.p;
      tab.w = grid.w;
      tab.s1s0.resize(us.s1s0.size());
      tab.s3s1.assign(ut.s3s1.size(), 0.0);
      for (size_t z = 0; z < tab.s1s0.size(); ++z)
        tab.s1s0[z] = sep.singletMev * us.s1s0[z];
      for (size_t z = 0; z < tab.s3s1.size(); ++z)
        tab.s3s1[z] = sep.tripletMev * ut.s3s1[z];
      const auto a0 = buildClusterSeparablePairPotential(A, b, sep, 0);
      const auto m0 = buildClusterPairWavePotential(A, b, tab);
      double d0 = 0.0, s0 = 0.0;
      for (size_t z = 0; z < a0.size(); ++z) {
        d0 = std::max(d0, std::fabs(a0[z] - m0[z]));
        s0 = std::max(s0, std::fabs(m0[z]));
      }
      CHECK(s0 > 1e-8 && d0 < 1e-8 * s0);
      const auto a2 = buildClusterSeparablePairPotential(A, b, sep, 2);
      CartesianWeight w0 = solidHarmonicWeight(0);
      std::array<std::complex<double>, 9> aw{};
      for (int z = 0; z < 9; ++z)
        aw[(size_t)z] = std::complex<double>(w0[(size_t)z], 0.0);
      const auto qq = buildClusterQuadraticQuadraticPairWavePotential(
          A, b, aw, b, aw, tab, clusterNNTableTerms(tab));
      double d2 = 0.0, s2 = 0.0;
      for (size_t z = 0; z < a2.size(); ++z) {
        d2 = std::max(d2, std::fabs(a2[z] - qq[z].real()));
        s2 = std::max(s2, std::fabs(qq[z].real()));
        CHECK(std::fabs(qq[z].imag()) < 1e-10 * std::max(1.0, s2));
      }
      CHECK(s2 > 1e-8 && d2 < 1e-5 * s2);
      // Zero-strength separable H0 is identically zero.
      SeparablePairForce zero = sep;
      zero.singletMev = 0.0;
      zero.tripletMev = 0.0;
      const auto az = buildClusterSeparablePairPotential(A, b, zero, 2);
      double zm = 0.0;
      for (double v : az)
        zm = std::max(zm, std::fabs(v));
      CHECK(zm == 0.0);
      std::printf("  A=%d separable pair H0: L0 rel %.2e L2 rel %.2e\n", A,
                  d0 / std::max(1.0, s0), d2 / std::max(1.0, s2));
    }
    {
      Basis b = truncateBasis(anis(6), 1);
      SeparablePairForce sep;
      bool threw = false;
      try {
        (void)buildClusterSeparablePairPotential(6, b, sep, 1);
      } catch (const std::invalid_argument &) {
        threw = true;
      }
      CHECK(threw);
    }

    // PPI API: A=5 S, P and SD, A=6 L=0 and SD.
    for (int A : {5, 6}) {
      const Basis b = truncateBasis(anis(A), 1);
      PerturbativeSectorSpec base;
      base.particles = A;
      base.basis0 = b;
      base.basis2 = b;
      base.force =
          makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
      base.force.terms = {{3, 2.0, -5.0}};
      base.h0Mev = 20.0;
      base.overlapTolerance = 1e-8;
      base.physConst = pc;
      base.clusterComponent = 0;
      const PerturbativeSectorSpec filled = sectorSpecFromInventory(inv, base);
      CHECK(filled.separableH0.has_value());
      CHECK(filled.separableH0->singletMev == -17.0);
      CHECK(filled.separableH0->tripletMev == -9.0);
      CHECK(filled.separableH0->singletRangeFm == 1.8);
      CHECK(filled.w1.size() == 2);
      const PerturbativeLevel lv = perturbSector(filled);
      bool sawShiftS = false, sawShift3 = false;
      for (const std::string &nm : lv.sourceNames) {
        if (nm == "shift-singlet")
          sawShiftS = true;
        if (nm == "shift-3nf")
          sawShift3 = true;
      }
      CHECK(sawShiftS && sawShift3);
      CHECK(std::isfinite(lv.e0) && std::fabs(lv.e1) > 1e-8);
      // Isolate the separable NN coupling shift and match its direct
      // expectation in the reference state.
      PerturbativeSectorSpec onlyS = filled;
      onlyS.w1.clear();
      for (const SectorOperatorGroup &g : filled.w1)
        if (g.name == "shift-singlet")
          onlyS.w1.push_back(g);
      const PerturbativeLevel lvS = perturbSector(onlyS);
      const std::vector<double> primS = sliceComp(
          buildClusterPairWavePotential(A, b,
                                        [&] {
                                          NNTable scaled = unitS;
                                          for (double &v : scaled.s1s0)
                                            v *= -0.5;
                                          scaled.s3s1.assign(scaled.s3s1.size(),
                                                             0.0);
                                          return scaled;
                                        }()),
          A == 5 ? 4 : 6, b.shapes, 0);
      const PerturbativeSystem sysS = buildPerturbativeSystem(onlyS);
      const int rank = sysS.referenceStates.rank;
      const int N = sysS.referenceStates.map.inputShapes;
      const auto &C = sysS.referenceStates.map.C;
      const auto &z0 = sysS.referenceStates.vectors[0];
      std::vector<double> c((size_t)N, 0.0);
      for (int a = 0; a < N; ++a)
        for (int r = 0; r < rank; ++r)
          c[(size_t)a] += C[(size_t)a * rank + r] * z0[(size_t)r];
      double expect = 0.0;
      for (int a = 0; a < N; ++a)
        for (int c2 = 0; c2 < N; ++c2)
          expect += c[(size_t)a] * primS[(size_t)a * N + c2] * c[(size_t)c2];
      CHECK_CLOSE(lvS.e1, expect, 1e-8 * std::max(1.0, std::fabs(expect)));
      std::printf("  A=%d PPI L0: E0 %.6f E1 %.6f shift-singlet E1 %.6f\n", A,
                  lv.e0, lv.e1, lvS.e1);

      PerturbativeSectorSpec sd = filled;
      sd.clusterChannel = "SD";
      const PerturbativeSystem sysSd = buildPerturbativeSystem(sd);
      CHECK(sysSd.space.blockCount == 2);
      const PerturbativeLevel lvSd = solvePerturbativeSystem(sysSd);
      CHECK_CLOSE(lvSd.e0, lv.e0, 1e-8 * std::max(1.0, std::fabs(lv.e0)));
      CHECK_CLOSE(lvSd.e1, lv.e1, 1e-8 * std::max(1.0, std::fabs(lv.e1)));
      std::printf("  A=%d PPI SD: E0 %.6f E1 %.6f E2 %.6f\n", A, lvSd.e0,
                  lvSd.e1, lvSd.e2);
      if (A == 5) {
        PerturbativeSectorSpec p = filled;
        p.orbitalL = 1;
        const PerturbativeLevel lvp = perturbSector(p);
        CHECK(std::isfinite(lvp.e0) && std::isfinite(lvp.e1));
        // O33 Phase 2: a 3P0 DerivativeContact reaches the cluster A=5
        // P and SD pair-wave source paths through the inventory.
        OperatorInventory withCp0 = inv;
        InventoryTerm cp0;
        cp0.label = "cp0";
        cp0.kind = InventoryKind::DerivativeContact;
        cp0.channel = "3P0";
        cp0.strength = 0.1;
        cp0.fitted = true;
        cp0.regulator = "gaussian2:Lambda=600MeV";
        cp0.source = "test";
        cp0.table = std::make_shared<NNTable>(
            eftContactTable(hgrid, EftContactCoefficients{0.0, 0.0, 1.0, 0.0},
                            EftRegulator{600.0, 2, pc.hbarC}));
        withCp0.terms.push_back(cp0);
        applyOrdering(withCp0);
        validateInventory(withCp0);
        PerturbativeSectorSpec pCp0Spec = base;
        pCp0Spec.orbitalL = 1;
        const PerturbativeSectorSpec pCp0 =
            sectorSpecFromInventory(withCp0, pCp0Spec);
        const SectorOperatorGroup *cp0Group = nullptr;
        for (const SectorOperatorGroup &g : pCp0.w1)
          if (g.name == "cp0")
            cp0Group = &g;
        CHECK(cp0Group != nullptr && cp0Group->pairWaveTerms.size() == 1);
        const PerturbativeLevel lvP = perturbSector(
            withCp0.terms.size() == inv.terms.size() + 1 ? pCp0 : pCp0);
        bool sawP = false;
        for (const std::string &nm : lvP.sourceNames)
          if (nm == "cp0")
            sawP = true;
        CHECK(sawP && std::isfinite(lvP.e1) && std::isfinite(lvP.e2));
        PerturbativeSectorSpec sdCp0Spec = pCp0;
        sdCp0Spec.orbitalL = 0;
        sdCp0Spec.clusterChannel = "SD";
        const PerturbativeLevel lvSdCp0 = perturbSector(sdCp0Spec);
        CHECK(std::isfinite(lvSdCp0.e1) && std::isfinite(lvSdCp0.e2));
        std::printf("  A=5 3P0 inventory source: P E1 %.6f E2 %.6f | SD "
                    "E1 %.6f\n",
                    lvP.e1, lvP.e2, lvSdCp0.e1);
      }
    }

    // CLI PPI inventory: n-alpha S and SD rows (no table file needed with
    // only the 3NF FittedShift W1 source).
    const fs::path tmp =
        fs::temp_directory_path() /
        ("gausscode_test_cluster_ppi_" + std::to_string((long long)getpid()));
    fs::create_directories(tmp);
    const Basis b5 = truncateBasis(anis(5), 1);
    const Basis a4 = smallBasis(4, 2);
    const fs::path fx = tmp / "n5.txt";
    writeFixtureV4(
        fx, "n-alpha", 5, "S", "",
        makeInteraction("spin-local", 2.0, -10.0, 0.0, true, true, true), b5,
        a4, {20.0}, 1, 1e-8, 0.0);
    const fs::path invFile = tmp / "ppi.inv";
    {
      std::ofstream out(invFile);
      out << "gausscode operator inventory v1\n"
             "prescription = ppi-inspired\n"
             "term label=nn-singlet-h0 kind=NNSinglet strength=-17.0 "
             "range_fm=1.8 fitted=yes regulator=separable source=test\n"
             "term label=nn-triplet-h0 kind=NNTriplet strength=-9.0 "
             "range_fm=1.25 fitted=yes regulator=separable source=test\n"
             "term label=3nf kind=Scalar3NF strength=-5.0 "
             "kappa_fm2=2.0 fitted=yes regulator=none source=test\n"
             "term label=shift-3nf kind=FittedShift strength=0.3 "
             "fitted=yes shifts=3nf regulator=none source=test\n";
    }
    OperatorInventory cliInv = readOperatorInventory(invFile);
    PerturbativeSectorSpec cliBase;
    cliBase.particles = 5;
    cliBase.basis0 = b5;
    cliBase.basis2 = b5;
    cliBase.force =
        makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
    cliBase.force.terms = {{3, 2.0, -5.0}};
    cliBase.h0Mev = 20.0;
    cliBase.overlapTolerance = 1e-8;
    cliBase.physConst = pc;
    const PerturbativeLevel cliLv =
        perturbSector(sectorSpecFromInventory(cliInv, cliBase));
    const fs::path csv = tmp / "s.csv";
    const std::string cmd =
        std::string("\"") + GAUSSCODE_BINARY + "\" n-alpha --basis \"" +
        fx.string() + "\" --channel S --term 3,2,-5 --inventory \"" +
        invFile.string() + "\" --csv \"" + csv.string() + "\" > /dev/null 2>&1";
    CHECK(std::system(cmd.c_str()) == 0);
    {
      std::ifstream in(csv);
      std::string header, data;
      std::getline(in, header);
      std::getline(in, data);
      const auto row = splitCsvLine(data);
      CHECK(row.size() == 47);
      if (row.size() == 47) {
        CHECK(row[0] == "n-alpha");
        CHECK(row[1] == "A=5 cluster S");
        CHECK(row[22] == "ppi-inspired");
        CHECK_CLOSE(std::stod(row[8]), cliLv.e0,
                    1e-8 * std::max(1.0, std::fabs(cliLv.e0)));
        CHECK_CLOSE(std::stod(row[9]), cliLv.e1,
                    1e-8 * std::max(1.0, std::fabs(cliLv.e1)));
      }
    }
    const fs::path csvSd = tmp / "sd.csv";
    const std::string cmdSd = std::string("\"") + GAUSSCODE_BINARY +
                              "\" n-alpha --basis \"" + fx.string() +
                              "\" --channel SD --term 3,2,-5 --inventory \"" +
                              invFile.string() + "\" --csv \"" +
                              csvSd.string() + "\" > /dev/null 2>&1";
    CHECK(std::system(cmdSd.c_str()) == 0);
    {
      std::ifstream in(csvSd);
      std::string header, data;
      std::getline(in, header);
      std::getline(in, data);
      const auto row = splitCsvLine(data);
      CHECK(row.size() == 47);
      if (row.size() == 47) {
        CHECK(row[1] == "A=5 cluster SD");
        CHECK(row[22] == "ppi-inspired");
        CHECK_CLOSE(std::stod(row[8]), cliLv.e0,
                    1e-8 * std::max(1.0, std::fabs(cliLv.e0)));
      }
    }
    fs::remove_all(tmp);
    std::printf("  A=5,6 PPI cluster inventory API/CLI OK\n");
  });

  // 2h. O30 R96: cluster Stage B coupled L=0/L=2 reference (table-driven
  // H0 tensor/cross, dense W1/W2 sources, radii/rho blocks,
  // certified gap and CLI --channel SD --iterate-tensor).
  gausscode_test::runSelectedSection(selection, "pt_stageb5", [&]() {
    const PhysConst pc;
    auto anis = [](int A) {
      Basis b;
      b.particles = A;
      b.dim = A - 1;
      b.shapes = 2;
      const int d = b.dim;
      b.widths.assign((size_t)2 * d * d, 0.0);
      b.directions.assign((size_t)2 * d, 0.0);
      for (int s = 0; s < 2; ++s) {
        double *B = &b.widths[(size_t)s * d * d];
        for (int a = 0; a < d; ++a)
          for (int c = 0; c < d; ++c)
            B[a * d + c] = (a == c) ? (1.0 + 0.13 * a + 0.07 * s)
                                    : 0.015 * (a + c + 1) +
                                          0.004 * (s + 1) * (a + 1) * (c + 1);
        for (int a = 0; a < d; ++a)
          b.directions[(size_t)s * d + a] = 0.11 * (a + 1) * (s + 1);
      }
      return b;
    };
    NNTable h0;
    h0.p = {0.4, 0.8};
    h0.w = {0.2, 0.15};
    h0.s1s0 = {0.5, 0.1, 0.1, 0.3};
    h0.s3s1 = {0.3, -0.05, -0.05, 0.2};
    h0.sd = {1.0, 0.2, 0.2, 0.5};
    h0.ds = h0.sd;
    h0.d3d1 = {0.8, 0.2, 0.2, 0.6};
    NNTable w1 = h0;
    w1.s1s0 = {0.2, 0.05, 0.05, 0.1};
    w1.s3s1 = {0.1, -0.02, -0.02, 0.07};
    w1.sd = {0.3, 0.05, 0.05, 0.15};
    w1.ds = w1.sd;
    w1.d3d1 = {0.25, 0.05, 0.05, 0.2};
    NNTable w2 = w1;
    w2.s1s0 = {0.05, 0.01, 0.01, 0.03};
    w2.s3s1 = {0.04, -0.01, -0.01, 0.02};
    w2.sd = {0.07, 0.01, 0.01, 0.04};
    w2.ds = w2.sd;
    w2.d3d1 = {0.06, 0.01, 0.01, 0.05};
    auto tset = std::make_shared<TablePotentialSet>(makeTablePotentialSet(
        TablePieces::Incremental, std::make_shared<NNTable>(h0),
        std::make_shared<NNTable>(w1), std::make_shared<NNTable>(w2)));
    for (int A : {5}) {
      const Basis b = truncateBasis(anis(A), 1);
      PerturbativeSectorSpec spec;
      spec.particles = A;
      spec.basis0 = b;
      spec.basis2 = b;
      spec.force =
          makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
      spec.h0Mev = 20.0;
      spec.overlapTolerance = 1e-8;
      spec.physConst = pc;
      spec.clusterChannel = "SD";
      spec.tables = tset;
      spec.iterateTensor = true;
      const PerturbativeSystem sys = buildPerturbativeSystem(spec);
      CHECK(sys.tensorMode == "iterated");
      CHECK(sys.referenceBlocks == 2);
      CHECK(sys.space.blockCount == 2);
      CHECK(sys.referenceBlock == -1);
      CHECK(sys.w2DeferredTerms == 0);
      CHECK((int)sys.rhoBlocks.size() == 2);
      CHECK(!sys.w1.sources.empty());
      CHECK(!sys.w2SourceNames.empty());
      CHECK(std::isfinite(sys.dWaveProbability) &&
            sys.dWaveProbability >= 0.0 && sys.dWaveProbability <= 1.0);
      if (A == 6)
        CHECK(sys.dWaveProbability > 1e-8);
      const PerturbativeLevel lv = solvePerturbativeSystem(sys);
      PerturbativeSectorSpec h0Spec = spec;
      h0Spec.stop = PerturbationStop::H0;
      const PerturbativeSystem sysH = buildPerturbativeSystem(h0Spec);
      CHECK(sysH.w1.sources.empty());
      CHECK(sysH.w2SourceNames.empty());
      CHECK(sysH.space.blockCount == 2 && sysH.referenceBlocks == 2);
      const PerturbativeLevel lvH = solvePerturbativeSystem(sysH);
      CHECK(lvH.e1 == 0.0 && lvH.e2 == 0.0 && lvH.responseDimension == 0);
      CHECK_CLOSE(lvH.e0, lv.e0, 1e-9 * std::max(1.0, std::fabs(lv.e0)));
      CHECK_CLOSE(lvH.matterRadius.r, lv.matterRadius.r,
                  1e-9 * std::max(1.0, lv.matterRadius.r));
      CHECK(std::isfinite(lv.e0) && std::isfinite(lv.e1) &&
            std::isfinite(lv.e2));
      CHECK(lv.hasW2);
      CHECK(lv.certifiedGap > 0.0);
      CHECK(lv.referenceBlocks == 2);
      CHECK(std::fabs(lv.dWaveProbability - sys.dWaveProbability) < 1e-12);
      CHECK(lv.matterRadius.r > 0.0 && std::isfinite(lv.matterRadius.r));
      CHECK_CLOSE(lv.e0 + lv.e1 + 0.0, lv.cumulative - lv.e2, 1e-8);
      const ReferenceGroup rg = buildReferenceGroup(spec);
      CHECK(rg.referenceBlocks == 2);
      CHECK(rg.space.blockCount == 2);
      CHECK(rg.gap > 0.0 && std::isfinite(rg.gap));
      CHECK((int)rg.eigenvalues.size() == rg.space.dim);
      CHECK_CLOSE(rg.groundEnergy, lv.e0,
                  1e-8 * std::max(1.0, std::fabs(lv.e0)));
      CHECK_CLOSE(rg.dWaveProbability, sys.dWaveProbability, 1e-12);
      CHECK_CLOSE(rg.matterRadiusFm, lv.matterRadius.r,
                  1e-8 * std::max(1.0, lv.matterRadius.r));
      // R288: independently diagonalize the stored coupled H0 and extract
      // the L=2-block weight/subspace overlap from its lowest eigenvector.
      {
        const RetainedEigenSystem dense =
            retainedEigenSystem(rg.space.h0, rg.space.dim);
        const int off1 = rg.space.offsets[1];
        double l2 = 0.0, overlap = 0.0;
        for (int i = 0; i < rg.space.dim; ++i) {
          overlap += dense.vectors[0][(size_t)i] * rg.reference[(size_t)i];
          if (i >= off1)
            l2 += dense.vectors[0][(size_t)i] * dense.vectors[0][(size_t)i];
        }
        CHECK_CLOSE(l2, rg.dWaveProbability, 1e-12);
        CHECK_CLOSE(std::fabs(overlap), 1.0, 1e-10);
      }
      // Stage B requires tables and the SD channel.
      bool threw = false;
      try {
        PerturbativeSectorSpec bad = spec;
        bad.tables = nullptr;
        (void)buildPerturbativeSystem(bad);
      } catch (const std::invalid_argument &) {
        threw = true;
      }
      CHECK(threw);
      threw = false;
      try {
        PerturbativeSectorSpec bad = spec;
        bad.clusterChannel = "D";
        (void)buildPerturbativeSystem(bad);
      } catch (const std::invalid_argument &) {
        threw = true;
      }
      CHECK(threw);
      std::printf("  A=%d cluster Stage B: dim %d dwave %.3e E0 %.6f "
                  "E1 %.6f E2 %.6f gap %.3e r %.5f\n",
                  A, sys.space.dim, sys.dWaveProbability, lv.e0, lv.e1, lv.e2,
                  lv.certifiedGap, lv.matterRadius.r);
    }
    // CLI cluster Stage B with a table-driven inventory.
    const fs::path tmp =
        fs::temp_directory_path() / ("gausscode_test_cluster_stageb_" +
                                     std::to_string((long long)getpid()));
    fs::create_directories(tmp);
    const fs::path tablePath = tmp / "h0.txt";
    writeNNTable(tablePath.string(), h0);
    const fs::path invFile = tmp / "stageb.inv";
    {
      std::ofstream out(invFile);
      out << "gausscode operator inventory v1\n"
             "prescription = table-driven\n"
             "pieces = incremental\n"
             "term label=nn-h0 kind=NNTablePotential placement=H0 strength=1 "
             "regulator=gaussian source=fdv2 table="
          << tablePath.string() << "\n";
    }
    const Basis b5 = truncateBasis(anis(5), 1);
    const Basis a4 = smallBasis(4, 2);
    const fs::path fx = tmp / "n5.txt";
    writeFixtureV4(
        fx, "n-alpha", 5, "S", "",
        makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true), b5, a4,
        {20.0}, 1, 1e-8, 0.0);
    const fs::path csv = tmp / "stageb.csv";
    const fs::path rec = tmp / "stageb.record";
    const std::string cmd =
        std::string("\"") + GAUSSCODE_BINARY + "\" n-alpha --basis \"" +
        fx.string() + "\" --channel SD --inventory \"" + invFile.string() +
        "\" --iterate-tensor --csv \"" + csv.string() + "\" --record \"" +
        rec.string() + "\" > /dev/null 2>&1";
    CHECK(std::system(cmd.c_str()) == 0);
    {
      std::ifstream in(csv);
      std::string header, data;
      std::getline(in, header);
      std::getline(in, data);
      CHECK(data.find("n-alpha,A=5 cluster SD,") == 0);
      CHECK(data.find(",table-driven,") != std::string::npos);
      CHECK(data.find(",iterated,") != std::string::npos);
    }
    {
      std::ifstream in(rec);
      std::string line;
      std::getline(in, line);
      CHECK(line.find("tensor_mode=iterated") != std::string::npos);
      CHECK(line.find("reference_blocks=2") != std::string::npos);
    }
    fs::remove_all(tmp);
    std::printf("  A=5 cluster Stage B CLI OK\n");
  });

  // A=6 cluster Stage B API checks.
  gausscode_test::runSelectedSection(selection, "pt_stageb6", [&]() {
    const PhysConst pc;
    auto anis = [](int A) {
      Basis b;
      b.particles = A;
      b.dim = A - 1;
      b.shapes = 2;
      const int d = b.dim;
      b.widths.assign((size_t)2 * d * d, 0.0);
      b.directions.assign((size_t)2 * d, 0.0);
      for (int s = 0; s < 2; ++s) {
        double *B = &b.widths[(size_t)s * d * d];
        for (int a = 0; a < d; ++a)
          for (int c = 0; c < d; ++c)
            B[a * d + c] = (a == c) ? (1.0 + 0.13 * a + 0.07 * s)
                                    : 0.015 * (a + c + 1) +
                                          0.004 * (s + 1) * (a + 1) * (c + 1);
        for (int a = 0; a < d; ++a)
          b.directions[(size_t)s * d + a] = 0.11 * (a + 1) * (s + 1);
      }
      return b;
    };
    NNTable h0;
    h0.p = {0.4, 0.8};
    h0.w = {0.2, 0.15};
    h0.s1s0 = {0.5, 0.1, 0.1, 0.3};
    h0.s3s1 = {0.3, -0.05, -0.05, 0.2};
    h0.sd = {1.0, 0.2, 0.2, 0.5};
    h0.ds = h0.sd;
    h0.d3d1 = {0.8, 0.2, 0.2, 0.6};
    NNTable w1 = h0;
    w1.s1s0 = {0.2, 0.05, 0.05, 0.1};
    w1.s3s1 = {0.1, -0.02, -0.02, 0.07};
    w1.sd = {0.3, 0.05, 0.05, 0.15};
    w1.ds = w1.sd;
    w1.d3d1 = {0.25, 0.05, 0.05, 0.2};
    NNTable w2 = w1;
    w2.s1s0 = {0.05, 0.01, 0.01, 0.03};
    w2.s3s1 = {0.04, -0.01, -0.01, 0.02};
    w2.sd = {0.07, 0.01, 0.01, 0.04};
    w2.ds = w2.sd;
    w2.d3d1 = {0.06, 0.01, 0.01, 0.05};
    auto tset = std::make_shared<TablePotentialSet>(makeTablePotentialSet(
        TablePieces::Incremental, std::make_shared<NNTable>(h0),
        std::make_shared<NNTable>(w1), std::make_shared<NNTable>(w2)));
    for (int A : {6}) {
      const Basis b = truncateBasis(anis(A), 1);
      PerturbativeSectorSpec spec;
      spec.particles = A;
      spec.basis0 = b;
      spec.basis2 = b;
      spec.force =
          makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
      spec.h0Mev = 20.0;
      spec.overlapTolerance = 1e-8;
      spec.physConst = pc;
      spec.clusterChannel = "SD";
      spec.tables = tset;
      spec.iterateTensor = true;
      const PerturbativeSystem sys = buildPerturbativeSystem(spec);
      CHECK(sys.tensorMode == "iterated");
      CHECK(sys.referenceBlocks == 2);
      CHECK(sys.space.blockCount == 2);
      CHECK(sys.referenceBlock == -1);
      CHECK(sys.w2DeferredTerms == 0);
      CHECK((int)sys.rhoBlocks.size() == 2);
      CHECK(!sys.w1.sources.empty());
      CHECK(!sys.w2SourceNames.empty());
      CHECK(std::isfinite(sys.dWaveProbability) &&
            sys.dWaveProbability >= 0.0 && sys.dWaveProbability <= 1.0);
      if (A == 6)
        CHECK(sys.dWaveProbability > 1e-8);
      const PerturbativeLevel lv = solvePerturbativeSystem(sys);
      PerturbativeSectorSpec h0Spec = spec;
      h0Spec.stop = PerturbationStop::H0;
      const PerturbativeSystem sysH = buildPerturbativeSystem(h0Spec);
      CHECK(sysH.w1.sources.empty());
      CHECK(sysH.w2SourceNames.empty());
      CHECK(sysH.space.blockCount == 2 && sysH.referenceBlocks == 2);
      const PerturbativeLevel lvH = solvePerturbativeSystem(sysH);
      CHECK(lvH.e1 == 0.0 && lvH.e2 == 0.0 && lvH.responseDimension == 0);
      CHECK_CLOSE(lvH.e0, lv.e0, 1e-9 * std::max(1.0, std::fabs(lv.e0)));
      CHECK_CLOSE(lvH.matterRadius.r, lv.matterRadius.r,
                  1e-9 * std::max(1.0, lv.matterRadius.r));
      CHECK(std::isfinite(lv.e0) && std::isfinite(lv.e1) &&
            std::isfinite(lv.e2));
      CHECK(lv.hasW2);
      CHECK(lv.certifiedGap > 0.0);
      CHECK(lv.referenceBlocks == 2);
      CHECK(std::fabs(lv.dWaveProbability - sys.dWaveProbability) < 1e-12);
      CHECK(lv.matterRadius.r > 0.0 && std::isfinite(lv.matterRadius.r));
      CHECK_CLOSE(lv.e0 + lv.e1 + 0.0, lv.cumulative - lv.e2, 1e-8);
      const ReferenceGroup rg = buildReferenceGroup(spec);
      CHECK(rg.referenceBlocks == 2);
      CHECK(rg.space.blockCount == 2);
      CHECK(rg.gap > 0.0 && std::isfinite(rg.gap));
      CHECK((int)rg.eigenvalues.size() == rg.space.dim);
      CHECK_CLOSE(rg.groundEnergy, lv.e0,
                  1e-8 * std::max(1.0, std::fabs(lv.e0)));
      CHECK_CLOSE(rg.dWaveProbability, sys.dWaveProbability, 1e-12);
      CHECK_CLOSE(rg.matterRadiusFm, lv.matterRadius.r,
                  1e-8 * std::max(1.0, lv.matterRadius.r));
      // R185: absolute A=6 anchor restored from the pre-R166
      // pt_stageb6_ref section. The reference-group cross-check above
      // shares buildClusterStageBSystem with buildPerturbativeSystem, so
      // these pinned values are what catches common-mode drift.
      if (A == 6) {
        CHECK_CLOSE(rg.groundEnergy, 288.76295753944078,
                    1e-8 * std::max(1.0, 288.76295753944078));
        CHECK_CLOSE(rg.dWaveProbability, 1.229177926794011e-08, 1e-12);
        CHECK_CLOSE(rg.matterRadiusFm, 1.1171794065784604,
                    1e-8 * std::max(1.0, 1.1171794065784604));
      }
      // Stage B requires tables and the SD channel.
      bool threw = false;
      try {
        PerturbativeSectorSpec bad = spec;
        bad.tables = nullptr;
        (void)buildPerturbativeSystem(bad);
      } catch (const std::invalid_argument &) {
        threw = true;
      }
      CHECK(threw);
      threw = false;
      try {
        PerturbativeSectorSpec bad = spec;
        bad.clusterChannel = "D";
        (void)buildPerturbativeSystem(bad);
      } catch (const std::invalid_argument &) {
        threw = true;
      }
      CHECK(threw);
      std::printf("  A=%d cluster Stage B: dim %d dwave %.3e E0 %.6f "
                  "E1 %.6f E2 %.6f gap %.3e r %.5f\n",
                  A, sys.space.dim, sys.dWaveProbability, lv.e0, lv.e1, lv.e2,
                  lv.certifiedGap, lv.matterRadius.r);
    }
  });

  // R99: direct dense / SVM / CLI separable singlet/triplet H0 at A=5,6
  // (Set 2 direct target path): analytic SeparablePairForce in
  // force.separablePair with scalar 3NF/4NF H0 terms, S/P/D/SD channels,
  // W1 combined-strength/shift parity, SU(4) alpha-reference limit,
  // fixture round-trip and CLI/job plumbing.
  gausscode_test::runSelectedSection(selection, "separable", [&]() {
    const PhysConst pc;
    auto anis = [](int A) {
      Basis b;
      b.particles = A;
      b.dim = A - 1;
      b.shapes = 2;
      const int d = b.dim;
      b.widths.assign((size_t)2 * d * d, 0.0);
      b.directions.assign((size_t)2 * d, 0.0);
      for (int s = 0; s < 2; ++s) {
        double *B = &b.widths[(size_t)s * d * d];
        for (int a = 0; a < d; ++a)
          for (int c = 0; c < d; ++c)
            B[a * d + c] = (a == c) ? (1.0 + 0.13 * a + 0.07 * s)
                                    : 0.015 * (a + c + 1) +
                                          0.004 * (s + 1) * (a + 1) * (c + 1);
        for (int a = 0; a < d; ++a)
          b.directions[(size_t)s * d + a] = 0.11 * (a + 1) * (s + 1);
      }
      return b;
    };
    const SeparablePairForce sep{-17.0, 1.8, -9.0, 1.25};
    const std::vector<ForceTerm> h0terms = {{3, 2.0, -5.0}, {4, 0.3, -1.0}};
    // Validation and separable additivity of independent singlet/triplet
    // strengths/ranges.
    {
      auto expectBad = [](const SeparablePairForce &bad) {
        bool threw = false;
        try {
          validateSeparablePairForce(bad);
        } catch (const std::invalid_argument &) {
          threw = true;
        }
        return threw;
      };
      CHECK(expectBad(SeparablePairForce{1.0, 0.0, 0.0, 0.0}));
      CHECK(expectBad(SeparablePairForce{0.0, 0.0, 1.0, -1.0}));
      CHECK(expectBad(SeparablePairForce{
          std::numeric_limits<double>::infinity(), 1.0, 0.0, 0.0}));
      validateSeparablePairForce(SeparablePairForce{0.0, 0.0, 0.0, 0.0});
      const Basis b5 = truncateBasis(anis(5), 1);
      const Basis b6 = truncateBasis(anis(6), 1);
      for (int A : {5, 6}) {
        const Basis &b = A == 5 ? b5 : b6;
        for (int ell : {0, 1}) {
          if (ell == 1 && A != 5)
            continue;
          const auto both = buildClusterSeparablePairPotential(A, b, sep, ell);
          const auto onlyS = buildClusterSeparablePairPotential(
              A, b, SeparablePairForce{-17.0, 1.8, 0.0, 0.0}, ell);
          const auto onlyT = buildClusterSeparablePairPotential(
              A, b, SeparablePairForce{0.0, 0.0, -9.0, 1.25}, ell);
          double diff = 0.0, scale = 0.0;
          for (size_t z = 0; z < both.size(); ++z) {
            diff = std::max(diff, std::fabs(both[z] - onlyS[z] - onlyT[z]));
            scale = std::max(scale, std::fabs(both[z]));
          }
          CHECK(scale > 1e-8);
          CHECK(diff < 1e-12 * std::max(1.0, scale));
        }
      }
    }
    for (int A : {5, 6}) {
      const Basis b = truncateBasis(anis(A), 1);
      const Basis a4 = smallBasis(4, 2);
      Interaction fz =
          makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
      fz.separablePair = sep;
      fz.terms = h0terms;
      const double floor = A == 6 ? 1e-8 : 0.0;
      // Primitive H0 parity for L=0 (A=5,6) and L=1 (A=5).
      for (int ell : {0, 1}) {
        if (ell == 1 && A != 5)
          continue;
        const ExplicitSectorStates st =
            clusterSpinReferenceStates(A, b, fz, ell, 20.0, 1e-8, floor, pc);
        const ClusterSpinMatrices m =
            buildClusterSpinMatrices(A, b, 2.0, pc, ell);
        const int n = b.shapes, nint = m.components;
        const int N = nint * n;
        std::vector<double> hPrim((size_t)N * N, 0.0);
        const double cTrap = 20.0 * 20.0 / (2.0 * pc.K());
        const std::vector<double> mb =
            buildClusterManyBodyPotential(A, b, fz, ell);
        const std::vector<double> sp2 =
            buildClusterSeparablePairPotential(A, b, sep, ell);
        for (size_t z = 0; z < hPrim.size(); ++z)
          hPrim[z] = m.kinetic[z] + cTrap * m.rho[z] + mb[z] + sp2[z];
        std::vector<double> scale;
        if (A == 6) {
          scale.resize((size_t)N);
          for (int a = 0; a < nint; ++a)
            for (int j = 0; j < n; ++j)
              scale[(size_t)a * n + j] = primitiveNormalization(
                  &b.widths[(size_t)j * b.dim * b.dim], b.dim);
        }
        const CanonicalResult can = canonicalize(
            m.overlap, {hPrim}, 1e-8, floor, A == 6 ? &scale : nullptr);
        const RetainedEigenSystem eig =
            retainedEigenSystem(can.operators[0], can.map.rank);
        CHECK_CLOSE(st.values[0], eig.values[0],
                    1e-8 * std::max(1.0, std::fabs(eig.values[0])));
        // Both the separable pair and the many-body terms are active.
        Interaction fNoSep = fz;
        fNoSep.separablePair.reset();
        CHECK(
            clusterSpinReferenceStates(A, b, fNoSep, ell, 20.0, 1e-8, floor, pc)
                .values[0] > st.values[0] + 1e-8);
        Interaction fNoTerm = fz;
        fNoTerm.terms.clear();
        CHECK(clusterSpinReferenceStates(A, b, fNoTerm, ell, 20.0, 1e-8, floor,
                                         pc)
                  .values[0] > st.values[0] + 1e-8);
        if (ell == 0)
          std::printf("  A=%d direct separable L0 parity E0 %.6f\n", A,
                      st.values[0]);
      }
      // L=2 (D) and coupled L=0/L=2 (SD) direct dense paths.
      const ExplicitSectorStates sdD =
          clusterOrbitalReferenceStates(A, b, b, fz, false, 20.0, 1e-8, pc);
      const ExplicitSectorStates sd =
          clusterOrbitalReferenceStates(A, b, b, fz, true, 20.0, 1e-8, pc);
      Interaction fNoSep = fz;
      fNoSep.separablePair.reset();
      const ExplicitSectorStates sd0 =
          clusterOrbitalReferenceStates(A, b, b, fNoSep, false, 20.0, 1e-8, pc);
      CHECK(sdD.rank >= 1 && sd.rank >= 1 && std::isfinite(sdD.values[0]) &&
            std::isfinite(sd.values[0]));
      CHECK(sdD.values[0] < sd0.values[0] - 1e-8);
      const SolveResult rD =
          solveClusterOrbital(A, {20.0}, fz, b, b, a4, 1, 1e-8, "D");
      const SolveResult rSD =
          solveClusterOrbital(A, {20.0}, fz, b, b, a4, 1, 1e-8, "SD");
      CHECK(rD.levels.size() == 1 && rSD.levels.size() == 1);
      CHECK(std::isfinite(rD.levels[0].energyMev) &&
            std::isfinite(rSD.levels[0].energyMev));
      CHECK_CLOSE(rD.levels[0].energyMev, sdD.values[0],
                  1e-8 * std::max(1.0, std::fabs(sdD.values[0])));
      CHECK_CLOSE(rSD.levels[0].energyMev, sd.values[0],
                  1e-8 * std::max(1.0, std::fabs(sd.values[0])));
      const SolveResult rS = A == 5
                                 ? solveNalpha({20.0}, fz, b, a4, 1, 1e-8, "S")
                                 : solveA6({20.0}, fz, b, a4, 1, 1e-8);
      CHECK(rS.levels.size() == 1 && rS.levels[0].relativeEnergyMev);
      if (A == 5) {
        const SolveResult rP = solveNalpha({20.0}, fz, b, a4, 1, 1e-8, "P");
        CHECK(rP.levels.size() == 1 && rP.levels[0].relativeEnergyMev &&
              std::isfinite(*rP.levels[0].relativeEnergyMev));
      }
      std::printf("  A=%d direct separable D/SD: %.6f / %.6f (rel %.6f SD "
                  "%.6f)\n",
                  A, rD.levels[0].energyMev, rSD.levels[0].energyMev,
                  *rS.levels[0].relativeEnergyMev, sd.values[0]);

      // W1 singlet/triplet strength shifts in direct H0: finite-difference
      // derivative matches the primitive expectation, and the PPI W1
      // FittedShift pair source matches the same direct separable operator
      // in the selected cluster component.
      const double delta = 1e-4;
      const ExplicitSectorStates st0 =
          clusterSpinReferenceStates(A, b, fz, 0, 20.0, 1e-8, floor, pc);
      const int Nfull = st0.map.inputShapes;
      const int rank = st0.rank;
      std::vector<double> cFull((size_t)Nfull, 0.0);
      for (int a = 0; a < Nfull; ++a)
        for (int k = 0; k < rank; ++k)
          cFull[(size_t)a] +=
              st0.map.C[(size_t)a * rank + k] * st0.vectors[0][(size_t)k];
      for (int ch = 0; ch < 2; ++ch) {
        SeparablePairForce shift{};
        Interaction fp = fz, fm = fz;
        if (ch == 0) {
          shift = SeparablePairForce{delta, 1.8, 0.0, 0.0};
          fp.separablePair->singletMev += delta;
          fm.separablePair->singletMev -= delta;
        } else {
          shift = SeparablePairForce{0.0, 0.0, delta, 1.25};
          fp.separablePair->tripletMev += delta;
          fm.separablePair->tripletMev -= delta;
        }
        const double ep =
            clusterSpinReferenceStates(A, b, fp, 0, 20.0, 1e-8, floor, pc)
                .values[0];
        const double em =
            clusterSpinReferenceStates(A, b, fm, 0, 20.0, 1e-8, floor, pc)
                .values[0];
        const double fdDeriv = (ep - em) / (2.0 * delta);
        const std::vector<double> vShift =
            buildClusterSeparablePairPotential(A, b, shift, 0);
        double expect = 0.0;
        for (int a = 0; a < Nfull; ++a)
          for (int c = 0; c < Nfull; ++c)
            expect += cFull[(size_t)a] * vShift[(size_t)a * Nfull + c] *
                      cFull[(size_t)c];
        CHECK_CLOSE(fdDeriv * delta, expect,
                    1e-4 * std::max(1.0, std::fabs(expect)));
      }
      {
        const RadialGrid grid = glTailGrid(32, 16, 8.0);
        const NNTable us = separableTable(grid, 1.0, 1.8);
        const NNTable ut = separableTable(grid, 1.0, 1.25);
        PerturbativeSectorSpec ps;
        ps.particles = A;
        ps.basis0 = b;
        ps.basis2 = b;
        ps.force =
            makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
        ps.force.terms = h0terms;
        ps.h0Mev = 20.0;
        ps.overlapTolerance = 1e-8;
        ps.physConst = pc;
        ps.clusterComponent = 0;
        ps.separableH0 = sep;
        SectorOperatorGroup gs;
        gs.name = "shift-singlet";
        gs.operatorId = "test|shift-singlet";
        gs.pairTerms = {{&us.s1s0, 0, 0, 1, delta, &us}};
        SectorOperatorGroup gt;
        gt.name = "shift-triplet";
        gt.operatorId = "test|shift-triplet";
        gt.pairTerms = {{&ut.s3s1, 0, 1, 0, delta, &ut}};
        ps.w1 = {gs, gt};
        const PerturbativeSystem sys = buildPerturbativeSystem(ps);
        const PerturbativeLevel lv = solvePerturbativeSystem(sys);
        const int n = b.shapes;
        const int nint = A == 5 ? 4 : 6;
        auto sliceComp = [&](const std::vector<double> &full) {
          std::vector<double> out((size_t)n * n, 0.0);
          for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
              out[(size_t)i * n + j] =
                  full[(size_t)(0 * n + i) * (nint * n) + (size_t)(0 * n + j)];
          return out;
        };
        const SeparablePairForce shiftSum{delta, 1.8, delta, 1.25};
        const std::vector<double> vPpi =
            sliceComp(buildClusterSeparablePairPotential(A, b, shiftSum, 0));
        const int r = sys.referenceStates.rank;
        const int N = sys.referenceStates.map.inputShapes;
        std::vector<double> c((size_t)N, 0.0);
        for (int a = 0; a < N; ++a)
          for (int k = 0; k < r; ++k)
            c[(size_t)a] += sys.referenceStates.map.C[(size_t)a * r + k] *
                            sys.referenceStates.vectors[0][(size_t)k];
        double expect = 0.0;
        for (int a = 0; a < N; ++a)
          for (int cc = 0; cc < N; ++cc)
            expect += c[(size_t)a] * vPpi[(size_t)a * N + cc] * c[(size_t)cc];
        CHECK_CLOSE(lv.e1, expect, 1e-6 * std::max(1.0, std::fabs(expect)));
        // The direct force.separablePair fallback in the perturbative
        // cluster driver gives the same reference energy as separableH0.
        PerturbativeSectorSpec direct = ps;
        direct.w1.clear();
        direct.separableH0.reset();
        direct.force.separablePair = sep;
        const PerturbativeSystem sysD = buildPerturbativeSystem(direct);
        const PerturbativeLevel lvD = solvePerturbativeSystem(sysD);
        CHECK_CLOSE(lvD.e0, lv.e0, 1e-9 * std::max(1.0, std::fabs(lv.e0)));
        std::printf("  A=%d W1 shift parity: PPI E1 %.6f direct expect "
                    "%.6f, direct-H0 E0 %.6f\n",
                    A, lv.e1, expect, lvD.e0);
      }
    }

    // Equal-strength/equal-range SU(4) limit: A=3,4 explicit sectors with
    // 3NF+4NF match the SU(4) separable path; A=5,6 alpha references
    // (including 3NF/4NF and trap-width handling) match the SU(4) alpha
    // ground.
    {
      const double g = -17.0, R = 1.0;
      SeparablePairForce eq{g, R, g, R};
      const std::vector<ForceTerm> terms = {{3, 2.0, -5.0}, {4, 0.3, -1.0}};
      for (int A : {3, 4}) {
        const Basis b = smallBasis(A, 1);
        Interaction fsp =
            makeInteraction("spin-local", R, 0.0, 0.0, true, true, true);
        fsp.separablePair = eq;
        fsp.terms = terms;
        Interaction fsu =
            makeInteraction("separable", R, g, 0.0, true, true, true);
        fsu.terms = terms;
        const int twoS = A == 3 ? 1 : 0;
        const int twoT = A == 3 ? 1 : 0;
        const ExplicitSectorStates st =
            explicitSectorStates(A, b, fsp, twoS, twoT, 0.0, 1e-8, pc, 0);
        const ExplicitSectorStates stPtr =
            explicitSectorStates(A, b, fsp, eq, twoS, twoT, 0.0, 1e-8, pc, 0);
        CHECK_CLOSE(stPtr.values[0], st.values[0],
                    1e-12 * std::max(1.0, std::fabs(st.values[0])));
        const SolveResult su =
            solveNucleus(A, {0.0}, fsu, b, 1, 1e-8, "0", 0.0);
        CHECK_CLOSE(st.values[0], su.levels[0].energyMev,
                    1e-8 * std::max(1.0, std::fabs(su.levels[0].energyMev)));
        std::printf("  SU4 equal-strength A=%d explicit %.9f (SU4 %.9f)\n", A,
                    st.values[0], su.levels[0].energyMev);
      }
      const double gAlpha = -17.0, RAlpha = 1.8;
      SeparablePairForce eqA{gAlpha, RAlpha, gAlpha, RAlpha};
      // R286: equal-strength P^{0,1}+P^{1,0} must equal the SU(4)
      // spatial-identity separable pair on the A=5 S/P and A=6 [42] spaces.
      for (int A : {5, 6}) {
        const Basis b = truncateBasis(anis(A), 2);
        const Basis a4 = smallBasis(4, 2);
        Interaction fsp =
            makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
        fsp.separablePair = eqA;
        fsp.terms = terms;
        Interaction fsu =
            makeInteraction("separable", RAlpha, gAlpha, 0.0, true, true, true);
        fsu.terms = terms;
        Interaction unit = fsu;
        unit.strengthMev = 1.0;
        for (int ell : {0, 1}) {
          if (ell == 1 && A != 5)
            continue;
          const Basis ub = truncateBasis(b, 1);
          const Slots slots = spatialMatrices(A, ub, unit);
          const PrimitiveOperators ops = spatialOperators(slots, unit, ell, pc);
          const double factor = A == 5 ? 4.0 : 9.0;
          for (int comp = 0; comp < (A == 5 ? 4 : 6); ++comp) {
            const std::vector<double> pv = buildClusterSeparablePairPotential(
                A, ub, SeparablePairForce{1.0, RAlpha, 1.0, RAlpha}, ell, comp);
            double maxDiff = 0.0, scale = 0.0;
            for (size_t z = 0; z < pv.size(); ++z) {
              maxDiff = std::max(maxDiff,
                                 std::fabs(factor * pv[z] - ops.potential[z]));
              scale = std::max(scale, std::fabs(ops.potential[z]));
            }
            CHECK(scale > 1e-12);
            CHECK(maxDiff <= 1e-10 * std::max(1.0, scale));
          }
        }
        const std::vector<std::string> channels =
            A == 5 ? std::vector<std::string>{"S", "P"}
                   : std::vector<std::string>{"L0"};
        for (const std::string &channel : channels) {
          const SolveResult sp =
              A == 5 ? solveNalpha({20.0}, fsp, b, a4, 1, 1e-8, channel)
                     : solveA6({20.0}, fsp, b, a4, 1, 1e-8);
          const SolveResult su =
              A == 5 ? solveNalpha({20.0}, fsu, b, a4, 1, 1e-8, channel)
                     : solveA6({20.0}, fsu, b, a4, 1, 1e-8);
          CHECK(sp.levels.size() == 1 && su.levels.size() == 1 &&
                sp.levels[0].alphaEnergyMev && su.levels[0].alphaEnergyMev);
          if (sp.levels.size() != 1 || su.levels.size() != 1)
            continue;
          CHECK_CLOSE(sp.levels[0].energyMev, su.levels[0].energyMev,
                      1e-8 * std::max(1.0, std::fabs(su.levels[0].energyMev)));
          CHECK_CLOSE(
              *sp.levels[0].alphaEnergyMev, *su.levels[0].alphaEnergyMev,
              1e-8 * std::max(1.0, std::fabs(*su.levels[0].alphaEnergyMev)));
          std::printf("  SU4 equal-strength A=%d %s E %.9f (SU4 %.9f) "
                      "alpha %.9f\n",
                      A, channel.c_str(), sp.levels[0].energyMev,
                      su.levels[0].energyMev, *sp.levels[0].alphaEnergyMev);
        }
      }
    }

    // Fixture read/write, malformed-line rejection, CLI dense and job
    // plumbing for direct separable-pair H0.
    {
      const fs::path tmp =
          fs::temp_directory_path() / ("gausscode_test_cluster_sep_direct_" +
                                       std::to_string((long long)getpid()));
      fs::create_directories(tmp);
      const Basis a4 = smallBasis(4, 2);
      Interaction base =
          makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
      base.separablePair = sep;
      for (int A : {5, 6}) {
        const Basis b = truncateBasis(anis(A), 1);
        Interaction fz = base;
        fz.terms = h0terms;
        const std::string sysName = A == 5 ? "n-alpha" : "a6";
        const fs::path fx = tmp / (sysName + "_sep.txt");
        writeFixtureV4(fx, sysName, A, A == 5 ? "S" : "0+ [42]", "", fz, b, a4,
                       {20.0}, 1, 1e-8, A == 6 ? 1e-8 : 0.0);
        const Fixture loaded = readFixture(fx);
        CHECK(loaded.kernelForce.separablePair.has_value());
        if (loaded.kernelForce.separablePair) {
          CHECK_CLOSE(loaded.kernelForce.separablePair->singletMev, -17.0,
                      1e-14);
          CHECK_CLOSE(loaded.kernelForce.separablePair->tripletRangeFm, 1.25,
                      1e-14);
        }
        // Without CLI terms, the fixture sep line is consumed directly.
        Interaction sepOnly = base;
        if (A == 5) {
          const SolveResult apiSep =
              solveNalpha({20.0}, sepOnly, b, a4, 1, 1e-8, "S");
          const fs::path csvSep = tmp / "cli_sep_only.csv";
          const std::string cmd = std::string("\"") + GAUSSCODE_BINARY +
                                  "\" n-alpha --basis \"" + fx.string() +
                                  "\" --channel S --csv \"" + csvSep.string() +
                                  "\" > /dev/null 2>&1";
          CHECK(std::system(cmd.c_str()) == 0);
          std::ifstream in(csvSep);
          std::string hdr, dat;
          std::getline(in, hdr);
          std::getline(in, dat);
          const auto row = splitCsvLine(dat);
          CHECK(row.size() == 16);
          if (row.size() == 16) {
            CHECK_CLOSE(
                std::stod(row[6]), apiSep.levels[0].energyMev,
                1e-8 * std::max(1.0, std::fabs(apiSep.levels[0].energyMev)));
            CHECK(row[12].find("+sep") != std::string::npos);
          }
        }
        // CLI with --separable-pair override and scalar 3NF/4NF terms for
        // all dense channels.
        SeparablePairForce over{-18.0, 1.9, -8.0, 1.3};
        Interaction fzCli = fz;
        fzCli.separablePair = over;
        std::vector<std::string> channels;
        if (A == 5)
          channels = {"S", "P", "D", "SD"};
        else
          channels = {"", "D", "SD"};
        for (const std::string &ch : channels) {
          SolveResult api;
          if (ch == "D" || ch == "SD")
            api = solveClusterOrbital(A, {20.0}, fzCli, b, b, a4, 1, 1e-8, ch);
          else if (A == 5)
            api = solveNalpha({20.0}, fzCli, b, a4, 1, 1e-8,
                              ch.empty() ? "S" : ch);
          else
            api = solveA6({20.0}, fzCli, b, a4, 1, 1e-8);
          const fs::path csv = tmp / ("cli_" + std::to_string(A) + "_" +
                                      (ch.empty() ? "L0" : ch) + ".csv");
          std::string cmd = std::string("\"") + GAUSSCODE_BINARY + "\" " +
                            sysName + " --basis \"" + fx.string() + "\"";
          if (!ch.empty())
            cmd += " --channel " + ch;
          cmd += " --separable-pair -18,1.9,-8,1.3"
                 " --term 3,2,-5 --term 4,0.3,-1 --csv \"" +
                 csv.string() + "\" > /dev/null 2>&1";
          CHECK(std::system(cmd.c_str()) == 0);
          std::ifstream in(csv);
          std::string hdr, dat;
          std::getline(in, hdr);
          std::getline(in, dat);
          const auto row = splitCsvLine(dat);
          CHECK(row.size() == 16);
          if (row.size() == 16) {
            CHECK_CLOSE(std::stod(row[6]), api.levels[0].energyMev,
                        1e-8 *
                            std::max(1.0, std::fabs(api.levels[0].energyMev)));
            CHECK(row[12].find("+sep") != std::string::npos);
            CHECK(row[12].find("+3b") != std::string::npos &&
                  row[12].find("+4b") != std::string::npos);
          }
        }
        // Record carries the separable force provenance and hash.
        if (A == 5) {
          const fs::path rec1 = tmp / "rec1.txt";
          const fs::path rec2 = tmp / "rec2.txt";
          const std::string baseCmd = std::string("\"") + GAUSSCODE_BINARY +
                                      "\" n-alpha --basis \"" + fx.string() +
                                      "\" --channel S --separable-pair ";
          CHECK(std::system((baseCmd + "-17,1.8,-9,1.25 --record \"" +
                             rec1.string() + "\" --csv \"" +
                             (tmp / "r1.csv").string() + "\" > /dev/null 2>&1")
                                .c_str()) == 0);
          CHECK(std::system((baseCmd + "-18,1.9,-9,1.25 --record \"" +
                             rec2.string() + "\" --csv \"" +
                             (tmp / "r2.csv").string() + "\" > /dev/null 2>&1")
                                .c_str()) == 0);
          auto field = [](const std::string &line, const std::string &key) {
            const std::string item = " " + key + "=";
            const size_t p0 = line.find(item);
            if (p0 == std::string::npos)
              return std::string();
            const size_t b = p0 + item.size();
            const size_t e = line.find(' ', b);
            return line.substr(b, e == std::string::npos ? e : e - b);
          };
          std::ifstream in1(rec1), in2(rec2);
          std::string l1, l2;
          std::getline(in1, l1);
          std::getline(in2, l2);
          CHECK(field(l1, "force").find("+sep") != std::string::npos);
          CHECK(!field(l1, "force_sha256").empty());
          CHECK(field(l1, "force_sha256") != field(l2, "force_sha256"));
        }
      }
      // Malformed separable_pair fixture lines and bad CLI values.
      {
        const Basis b = truncateBasis(anis(5), 1);
        Interaction fz = base;
        const fs::path fx = tmp / "n5_sep.txt";
        writeFixtureV4(fx, "n-alpha", 5, "S", "", fz, b, a4, {20.0}, 1, 1e-8,
                       0.0);
        std::string content;
        {
          std::ifstream in(fx);
          std::stringstream ss;
          ss << in.rdbuf();
          content = ss.str();
        }
        auto expectBadFixture = [&](const std::string &repl) {
          const fs::path bad = tmp / "bad_fixture.txt";
          const std::string needle = "separable_pair";
          const size_t pos = content.find(needle);
          CHECK(pos != std::string::npos);
          const size_t eol = content.find('\n', pos);
          std::string out =
              content.substr(0, pos) + repl +
              content.substr(eol == std::string::npos ? eol : eol);
          {
            std::ofstream o(bad);
            o << out;
          }
          bool threw = false;
          try {
            (void)readFixture(bad);
          } catch (const std::exception &) {
            threw = true;
          }
          return threw;
        };
        CHECK(expectBadFixture("separable_pair -17 1.8 -9"));
        CHECK(expectBadFixture("separable_pair -17 0 -9 1.25"));
        CHECK(expectBadFixture(
            "separable_pair -17 1.8 -9 1.25\nseparable_pair -10 1.5 0 0"));
        CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                           "\" n-alpha --basis \"" + fx.string() +
                           "\" --separable-pair -17,1.8,-9 --csv \"" +
                           (tmp / "bad.csv").string() + "\" > /dev/null 2>&1")
                              .c_str()) != 0);
        CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                           "\" n-alpha --basis \"" + fx.string() +
                           "\" --separable-pair -17,0,-9,1.25 --csv \"" +
                           (tmp / "bad.csv").string() + "\" > /dev/null 2>&1")
                              .c_str()) != 0);
        // --separable-pair with an inventory (PPI H0 defines it there).
        const fs::path inv = tmp / "ppi.inv";
        {
          std::ofstream o(inv);
          o << "gausscode operator inventory v1\n"
               "prescription = ppi-inspired\n"
               "term label=nn-singlet-h0 kind=NNSinglet strength=-17 "
               "range_fm=1.8 fitted=yes regulator=separable source=test\n"
               "term label=nn-triplet-h0 kind=NNTriplet strength=-9 "
               "range_fm=1.25 fitted=yes regulator=separable source=test\n";
        }
        CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                           "\" n-alpha --basis \"" + fx.string() +
                           "\" --channel S --separable-pair -17,1.8,-9,1.25 "
                           "--inventory \"" +
                           inv.string() + "\" --csv \"" +
                           (tmp / "badpt.csv").string() + "\" > /dev/null 2>&1")
                              .c_str()) != 0);
      }
      // Job key separable_pair matches the flag invocation byte-for-byte.
      {
        const Basis b = truncateBasis(anis(5), 1);
        Interaction fz =
            makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
        const fs::path fx = tmp / "n5_job.txt";
        writeFixtureV4(fx, "n-alpha", 5, "S", "", fz, b, a4, {20.0}, 1, 1e-8,
                       0.0);
        const fs::path csvFlag = tmp / "job_flag.csv";
        const fs::path csvJob = tmp / "job_job.csv";
        const fs::path job = tmp / "n5.job";
        {
          std::ofstream o(job);
          o << "system = n-alpha\n"
            << "basis = " << fx.string() << "\n"
            << "channel = S\n"
            << "separable_pair = -17,1.8,-9,1.25\n"
            << "csv = " << csvJob.string() << "\n";
        }
        CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY +
                           "\" n-alpha --basis \"" + fx.string() +
                           "\" --channel S --separable-pair -17,1.8,-9,1.25 "
                           "--csv \"" +
                           csvFlag.string() + "\" > /dev/null 2>&1")
                              .c_str()) == 0);
        CHECK(std::system((std::string("\"") + GAUSSCODE_BINARY + "\" job \"" +
                           job.string() + "\" > /dev/null 2>&1")
                              .c_str()) == 0);
        auto slurp = [](const fs::path &path) {
          std::ifstream in(path);
          std::stringstream ss;
          ss << in.rdbuf();
          return ss.str();
        };
        CHECK(slurp(csvFlag) == slurp(csvJob));
      }
      fs::remove_all(tmp);
      std::printf("  A=5,6 direct separable-pair CLI/job/fixture parity OK\n");
    }
  });

  return gausscode_test::finish("TestCluster");
}
