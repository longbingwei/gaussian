// CG-v2 F5: frozen golden rows through the cgv2 adapter path.
#include "cgv2/SectorAdapter.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <string>
#include <vector>

#include "gausscode/Fixture.h"
#include "gausscode/PerturbativeSector.h"

namespace fs = std::filesystem;
using namespace cgv2;
namespace gs = gausscode;

namespace {

int failures = 0;
void check(bool cond, const char *expr, int line) {
  if (!cond) {
    std::printf("FAIL %s:%d: %s\n", __FILE__, line, expr);
    ++failures;
  }
}
void checkClose(double got, double want, double tol, const char *expr,
                int line) {
  // tol is relative to max(1, |want|); callers pass the relative tolerance,
  // not a pre-scaled value.
  if (!(std::fabs(got - want) <= tol * std::max(1.0, std::fabs(want)))) {
    std::printf("FAIL %s:%d: %s: got %.12g want %.12g\n", __FILE__, line, expr,
                got, want);
    ++failures;
  }
}
#define CHECK(expr) check((expr), #expr, __LINE__)
#define CHECK_CLOSE(got, want, tol)                                            \
  checkClose((got), (want), (tol), #got, __LINE__)

struct Golden {
  const char *set;
  int A;
  const char *channel;
  int twoS;
  int twoT;
  int component;
  double e0;
  double e1;
  double e2;
  double rm;
};

const Golden kGoldens[] = {
    {"set0", 2, "1S0", 0, 2, 0, -1.732014014, -4.810163734, -1.679524070,
     1.977100308},
    {"set0", 2, "3S1", 2, 0, 0, -1.732014014, -2.463045905, -0.456060129,
     1.977100308},
    {"set0", 3, "L0", 0, 0, 0, -7.692873815, -10.021776566, -0.216670513,
     2.080383270},
    {"set0", 4, "L0", 0, 0, 0, -16.332086040, -19.646985006, -0.961473596,
     2.221731116},
    {"set0", 5, "L0", 0, 0, 1, 68.99391417244276, -56.79067939867644,
     -6.473818120326394e-11, 1.5748618668978756},
    {"set0", 6, "L0", 0, 0, 0, 49.42638524966925, -82.37940646296659,
     -2.697028269342936e-11, 1.5645242546271705},
    {"set1", 2, "1S0", 0, 2, 0, -1.732014014, -7.103065341, -3.765263037,
     1.977100308},
    {"set1", 2, "3S1", 2, 0, 0, -1.732014014, -4.755947512, -2.137299470,
     1.977100308},
    {"set1", 3, "L0", 0, 0, 0, -7.692873815, -13.210659654, -0.244801638,
     2.080383270},
    {"set1", 4, "L0", 0, 0, 0, -16.332086040, -25.391350669, -2.158210371,
     2.221731116},
    {"set1", 5, "L0", 0, 0, 1, 68.99391417244276, -94.03848560903879,
     -1.5325275800916503e-07, 1.5748618668978756},
    {"set1", 6, "L0", 0, 0, 0, 49.42638524966925, -134.28915060147907,
     -2.7673445050428906e-10, 1.5645242546271705},
    {"set2", 2, "1S0", 0, 2, 0, -3.394389415, -7.057974245, -2.356730100,
     1.786150670},
    {"set2", 2, "3S1", 2, 0, 0, 0.799635976, -1.728101571, -0.533782781,
     2.441211867},
    {"set2", 3, "L0", 0, 0, 0, -8.710961067, -12.660271348, -0.230821354,
     2.089297617},
    {"set2", 4, "L0", 0, 0, 0, -23.871965571, -25.398388580, -0.826798926,
     2.204596071},
    {"set2", 5, "L0", 0, 0, 1, 77.68090337017432, -66.99418178859185,
     -1.5797691063590522e-10, 1.574861866905017},
    {"set2", 6, "L0", 0, 0, 0, 64.82708553713243, -97.28507743103418,
     -3.87098942322658e-11, 1.5645242546274065},
};

gs::PerturbativeLevel runCase(const fs::path &root, const Golden &g) {
  const fs::path examples = root / "examples" / "force-sets";
  const std::string set = g.set;
  const std::string invName = g.A == 2   ? "deuteron.inv"
                              : g.A == 5 ? "nalpha.inv"
                              : g.A == 6 ? "a6.inv"
                                         : set + ".inv";
  const fs::path inv = examples / set / invName;
  const fs::path fx = examples / "toy-bases" /
                      (g.A == 2   ? "deuteron.txt"
                       : g.A == 3 ? "triton.txt"
                       : g.A == 4 ? "alpha.txt"
                       : g.A == 5 ? "nalpha.txt"
                                  : "a6.txt");
  const gs::Fixture fixture = gs::readFixture(fx.string());
  CHECK(fixture.particles == g.A);
  ReadOptions ro;
  if (g.A == 2) {
    ro.disableW1ThreeNf = true;
    ro.disableW1FourNf = true;
  }
  const ResolvedForceSet forceSet = readForceSetInventory(inv.string(), ro);
  gs::PerturbativeSectorSpec base;
  base.particles = g.A;
  base.basis0 = fixture.basis;
  base.basis2 = fixture.basis;
  base.force = fixture.kernelForce;
  if (g.A == 2) {
    base.twoS = g.twoS;
    base.twoT = g.twoT;
  } else {
    base.twoS = fixture.sector.twoS;
    base.twoT = fixture.sector.twoT;
  }
  base.h0Mev = fixture.traps.empty() ? 0.0 : fixture.traps[0];
  base.overlapTolerance = fixture.overlapTolerance;
  base.physConst = fixture.physConst;
  QuantumContext ctx;
  ctx.particles = g.A;
  ctx.orbitalL = 0;
  if (g.A == 5 || g.A == 6)
    ctx.clusterComponent = g.component;
  const gs::PerturbativeSectorSpec spec = adaptForceSet(forceSet, ctx, base);
  return gs::perturbSector(spec);
}

} // namespace

int main() {
  const fs::path root = fs::path(CGV2_SOURCE_DIR);
  for (const Golden &g : kGoldens) {
    const gs::PerturbativeLevel lv = runCase(root, g);
    const std::string label =
        std::string(g.set) + " A=" + std::to_string(g.A) + " " + g.channel;
    CHECK_CLOSE(lv.e0, g.e0, 2e-5);
    CHECK_CLOSE(lv.e1, g.e1, 2e-5);
    CHECK_CLOSE(lv.e2, g.e2, 2e-5);
    CHECK_CLOSE(lv.matterRadius.r, g.rm, 2e-5);
    std::printf("  %s: E0 %.9f E1 %.9f E2 %.9f r %.9f\n", label.c_str(), lv.e0,
                lv.e1, lv.e2, lv.matterRadius.r);
  }
  if (failures == 0)
    std::printf("TestCgv2GoldenRows: ok (0 failures)\n");
  else
    std::printf("TestCgv2GoldenRows: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
