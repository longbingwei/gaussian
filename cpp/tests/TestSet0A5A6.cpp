// O44 split 3: A=5,6 W1 separable central+spin-spin pair source in the
// selected-component S/P and coupled SD-response cluster drivers.
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/Cluster.h"
#include "gausscode/ClusterSpin.h"
#include "gausscode/Interaction.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"

using namespace gausscode;

namespace {

Basis anisotropicBasis(int A) {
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
}

std::vector<double> sliceComponent(const std::vector<double> &full, int nint,
                                   int n, int comp) {
  const int Nfull = nint * n;
  std::vector<double> out((size_t)n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      out[(size_t)i * n + j] =
          full[(size_t)(comp * n + i) * Nfull + (size_t)(comp * n + j)];
  return out;
}

double quadForm(const std::vector<double> &m, int n,
                const std::vector<double> &a, const std::vector<double> &b) {
  double s = 0.0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      s += a[(size_t)i] * m[(size_t)i * n + j] * b[(size_t)j];
  return s;
}

double directPairExpectation(const PerturbativeSystem &sys, int A,
                             const Basis &basis, const SeparablePairForce &sep,
                             int comp, int orbitalL) {
  const auto states = clusterInternalStates(A);
  const int nint = (int)states.size();
  const int n = basis.shapes;
  const std::vector<double> full =
      buildClusterSeparablePairPotential(A, basis, sep, orbitalL);
  const std::vector<double> M = sliceComponent(full, nint, n, comp);
  const int rank = sys.referenceStates.rank;
  const int N = sys.referenceStates.map.inputShapes;
  CHECK(N == n);
  const auto &C = sys.referenceStates.map.C;
  const auto &z0 = sys.referenceStates.vectors[0];
  std::vector<double> c((size_t)N, 0.0);
  for (int a = 0; a < N; ++a)
    for (int r = 0; r < rank; ++r)
      c[(size_t)a] += C[(size_t)a * rank + r] * z0[(size_t)r];
  return quadForm(M, N, c, c);
}

} // namespace

int main() {
  const PhysConst pc;
  const double tol = 1e-8;
  SeparablePairForce sep;
  sep.singletMev = -12.0;
  sep.tripletMev = -6.0;
  sep.singletRangeFm = 1.7;
  sep.tripletRangeFm = 1.7;

  for (int A : {5, 6}) {
    const int nint = A == 5 ? 4 : 6;
    const Basis basis = anisotropicBasis(A);
    const Interaction force =
        makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
    SeparablePairForce h0Pair;
    h0Pair.singletMev = -10.0;
    h0Pair.tripletMev = -10.0;
    h0Pair.singletRangeFm = 2.0;
    h0Pair.tripletRangeFm = 2.0;
    PerturbativeSectorSpec base;
    base.particles = A;
    base.basis0 = basis;
    base.basis2 = basis;
    base.force = force;
    base.separableH0 = h0Pair;
    base.h0Mev = 20.0;
    base.overlapTolerance = tol;
    base.physConst = pc;
    base.clusterComponent = A == 5 ? 0 : 3;
    SectorOperatorGroup pairGroup;
    pairGroup.name = "pair-w1";
    pairGroup.operatorId = "test|pair-w1";
    pairGroup.separablePair = sep;
    base.w1 = {pairGroup};

    // Selected-component L=0 driver.
    const PerturbativeSystem sysS = buildPerturbativeSystem(base);
    CHECK(sysS.space.blockCount == 1);
    const PerturbativeLevel lvS = solvePerturbativeSystem(sysS);
    CHECK(lvS.sourceNames.size() == 1 && lvS.sourceNames[0] == "pair-w1");
    const double expectS =
        directPairExpectation(sysS, A, basis, sep, base.clusterComponent, 0);
    CHECK_CLOSE(lvS.e1, expectS, 1e-7 * std::max(1.0, std::fabs(expectS)));
    CHECK(std::fabs(lvS.e1) > 1e-8);
    CHECK(std::isfinite(lvS.e0) && std::isfinite(lvS.e2));

    // Coupled SD-response driver: the same reference block and W1 pair
    // source, plus the L=0/L=2 response block.
    PerturbativeSectorSpec sd = base;
    sd.clusterChannel = "SD";
    const PerturbativeSystem sysSd = buildPerturbativeSystem(sd);
    CHECK(sysSd.space.blockCount == 2);
    CHECK(sysSd.w1.sources.size() == 1 &&
          sysSd.w1.sources[0].name == "pair-w1");
    const PerturbativeLevel lvSd = solvePerturbativeSystem(sysSd);
    const double expectSd =
        directPairExpectation(sysSd, A, basis, sep, base.clusterComponent, 0);
    CHECK_CLOSE(lvSd.e1, expectSd, 1e-7 * std::max(1.0, std::fabs(expectSd)));
    CHECK_CLOSE(lvSd.e0, lvS.e0, 1e-8 * std::max(1.0, std::fabs(lvS.e0)));
    CHECK_CLOSE(lvSd.e1, lvS.e1, 1e-8 * std::max(1.0, std::fabs(lvS.e1)));
    CHECK(std::isfinite(lvSd.e2));
    CHECK(lvSd.sourceNames.size() == 1 && lvSd.sourceNames[0] == "pair-w1");

    // W1 pair source is independent of the H0 common pair parameters.
    PerturbativeSectorSpec changed = sd;
    changed.w1[0].separablePair->singletMev *= 2.0;
    changed.w1[0].separablePair->tripletMev *= 2.0;
    const PerturbativeLevel lvChanged = perturbSector(changed);
    CHECK_CLOSE(lvChanged.e0, lvSd.e0,
                1e-8 * std::max(1.0, std::fabs(lvSd.e0)));
    CHECK_CLOSE(lvChanged.e1, 2.0 * lvSd.e1,
                1e-8 * std::max(1.0, std::fabs(2.0 * lvSd.e1)));

    // A=6 selected components 0..5 accepted; out-of-range rejected.
    if (A == 6) {
      PerturbativeSectorSpec last = base;
      last.clusterComponent = 5;
      const PerturbativeLevel lvLast = perturbSector(last);
      CHECK(std::isfinite(lvLast.e0) && std::isfinite(lvLast.e1));
      PerturbativeSectorSpec bad = base;
      bad.clusterComponent = nint;
      bool threw = false;
      try {
        (void)buildPerturbativeSystem(bad);
      } catch (const std::invalid_argument &) {
        threw = true;
      }
      CHECK(threw);
    }
    std::printf("  Set0 A=%d cluster %s: E0 %.6f pairE1 %.6f SD E2 %.6f\n", A,
                base.clusterComponent == 0 ? "S" : "c3", lvSd.e0, lvSd.e1,
                lvSd.e2);
  }

  return gausscode_test::finish("TestSet0A5A6");
}
