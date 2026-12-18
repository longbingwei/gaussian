// P2 checks (plan sec. 4): overflow-checked sizes and memory estimates,
// the streamed retained product against the assembled Hamiltonian and the
// adjoint identity, and thick-restart Lanczos against the dense subset
// solver (roots, residuals, orthogonality, nonconvergence fallback).
#include "TestHarness.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Fixture.h"
#include "gausscode/Hash.h"
#include "gausscode/Memory.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Observables.h"
#include "gausscode/Solver.h"

using namespace gausscode;
namespace fs = std::filesystem;

namespace {

void fillRandom(std::vector<double> &z, std::uint64_t &state) {
  for (double &v : z) {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    v = (double)((state >> 11) & 0xfffff) / 1048576.0 - 0.5;
  }
}

double dot(const std::vector<double> &a, const std::vector<double> &b) {
  double s = 0.0;
  for (size_t i = 0; i < a.size(); ++i)
    s += a[i] * b[i];
  return s;
}

double norm(const std::vector<double> &a) { return std::sqrt(dot(a, a)); }

SolveResult solveFixture(const Fixture &fx, const EigenOptions &eigen,
                         EigensolveInfo *info = nullptr,
                         std::vector<RetainedState> *states = nullptr) {
  if (fx.system == "deuteron" || fx.system == "triton" || fx.system == "alpha")
    return solveNucleus(fx.particles, fx.traps, fx.kernelForce, fx.basis,
                        fx.levels, fx.overlapTolerance, fx.channel,
                        fx.diagonalFloor, nullptr, nullptr, states, eigen,
                        info);
  if (fx.system == "n-alpha")
    return solveNalpha(fx.traps, fx.kernelForce, fx.basis, fx.alphaBasis,
                       fx.levels, fx.overlapTolerance, fx.channel, nullptr,
                       states, eigen, info);
  return solveA6(fx.traps, fx.kernelForce, fx.basis, fx.alphaBasis, fx.levels,
                 fx.overlapTolerance, nullptr, states, eigen, info);
}

} // namespace

int main() {
  // 0. SHA-256 test vectors (FIPS 180-4).
  CHECK(sha256Hex("") ==
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
  CHECK(sha256Hex("abc") ==
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
  CHECK(sha256Hex("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq") ==
        "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1");

  // 1. Overflow-checked sizes and memory estimates (no large allocation).
  CHECK(checkedProduct3(20000, 20000, 8, "slots") == 3200000000ULL);
  CHECK(checkedProduct3(16385, 16385, 8, "slots") == 2147745800ULL);
  bool overflow = false;
  try {
    checkedProduct3(std::numeric_limits<std::size_t>::max() / 2, 4, 2, "x");
  } catch (const std::overflow_error &) {
    overflow = true;
  }
  CHECK(overflow);
  CHECK(symEigenWorkspaceBytes(0) == 0);
  CHECK(symEigenWorkspaceBytes(10) > 10ULL * 10ULL * 8ULL);
  CHECK(defaultMemoryLimitBytes() > 0);

  const fs::path small =
      fs::path(GAUSSCODE_FIXTURE_DIR) / "deuteron_small_local_trap.txt";
  const Fixture fx = readFixture(small.string());
  {
    const MemoryEstimate est =
        estimateMemory(fx.particles, fx.basis, fx.kernelForce);
    CHECK(est.total() > 0);
    CHECK(est.total() < (100ULL << 20));
    enforceMemoryBudget(est, 1ULL << 30);
    bool refused = false;
    try {
      enforceMemoryBudget(est, 1);
    } catch (const std::runtime_error &e) {
      refused =
          std::string(e.what()).find("memory estimate") != std::string::npos;
    }
    CHECK(refused);
  }
  {
    // 20,000-shape A=6 basis: the estimate predicts the P9-scale memory
    // without allocating any kernel or matrix buffers.
    Basis big;
    big.particles = 6;
    big.dim = 5;
    big.shapes = 20000;
    big.widths.resize((size_t)20000 * 25, 0.0);
    for (int j = 0; j < 20000; ++j)
      for (int a = 0; a < 5; ++a)
        big.widths[(size_t)j * 25 + a * 5 + a] =
            0.1 * (1.0 + 0.13 * a + (double)(j % 7) * 0.05);
    big.directions.assign((size_t)20000 * 5, 0.0);
    const MemoryEstimate est =
        estimateMemory(6, big, defaultInteraction("separable"));
    CHECK(est.kernelBytes > 30000000000ULL);
    CHECK(est.slotBytes == 2ULL * 8ULL * 20000ULL * 20000ULL * 8ULL);
    CHECK(est.total() > 100000000000ULL);
    bool refused = false;
    try {
      enforceMemoryBudget(est, 1ULL << 20);
    } catch (const std::runtime_error &e) {
      refused =
          std::string(e.what()).find("memory estimate") != std::string::npos;
    }
    CHECK(refused);
    enforceMemoryBudget(est, 1ULL << 40);
    enforceMemoryBudget(est, 0); // disabled
  }

  // 2. Streamed product against the assembled Hamiltonian and the adjoint
  // identity <C z, H_prim C z'> = <z, H_canon z'> with random vectors.
  {
    const Slots slots = spatialMatrices(fx.particles, fx.basis, fx.kernelForce);
    const PrimitiveOperators ops = spatialOperators(slots, fx.kernelForce, 0);
    const CanonicalResult can =
        canonicalize(ops.norm, {ops.kinetic, ops.potential, ops.rho},
                     fx.overlapTolerance, fx.diagonalFloor);
    const int rank = can.map.rank, n = fx.basis.shapes;
    const double cTrap = 2.0 * 2.0 / (2.0 * PhysConst{}.K());
    const auto &T = can.operators[0];
    const auto &V = can.operators[1];
    const auto &R = can.operators[2];
    std::uint64_t state = 0x1234567ULL;
    std::vector<double> z(rank), z2(rank);
    fillRandom(z, state);
    fillRandom(z2, state);
    std::vector<double> yStream;
    applyRetained(T, V, R, cTrap, z, yStream);
    std::vector<double> yAssembled(rank, 0.0);
    for (int i = 0; i < rank; ++i)
      for (int j = 0; j < rank; ++j)
        yAssembled[i] += (T[(size_t)i * rank + j] + V[(size_t)i * rank + j] +
                          cTrap * R[(size_t)i * rank + j]) *
                         z[j];
    std::vector<double> diff(rank);
    for (int i = 0; i < rank; ++i)
      diff[i] = yStream[i] - yAssembled[i];
    CHECK(norm(diff) <= 1e-10 * (norm(yAssembled) + 1e-12));
    // Adjoint identity with z and z2.
    std::vector<double> Cz(n, 0.0), Cz2(n, 0.0);
    for (int i = 0; i < n; ++i)
      for (int k = 0; k < rank; ++k) {
        Cz[i] += can.map.C[(size_t)i * rank + k] * z[k];
        Cz2[i] += can.map.C[(size_t)i * rank + k] * z2[k];
      }
    double lhs = 0.0;
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        lhs +=
            Cz[i] *
            (ops.kinetic[(size_t)i * n + j] + ops.potential[(size_t)i * n + j] +
             cTrap * ops.rho[(size_t)i * n + j]) *
            Cz2[j];
    std::vector<double> y2;
    applyRetained(T, V, R, cTrap, z2, y2);
    const double rhs = dot(z, y2);
    CHECK(std::fabs(lhs - rhs) <=
          1e-10 * (std::fabs(lhs) + std::fabs(rhs) + 1e-12));
    bool threw = false;
    std::vector<double> bad(rank + 1, 0.0), out;
    try {
      applyRetained(T, V, R, cTrap, bad, out);
    } catch (const std::invalid_argument &) {
      threw = true;
    }
    CHECK(threw);
  }

  // 3. Lanczos against the dense subset solver on the committed fixture
  // and, when generated fixtures exist, triton/alpha/a6 default cases.
  const EigenOptions dense;
  EigenOptions lanczos;
  lanczos.solver = EigenSolver::Lanczos;
  std::vector<Fixture> fixtures;
  fixtures.push_back(fx);
  if (const char *dir = std::getenv("GAUSSCODE_FIXTURES")) {
    const fs::path root(dir);
    for (const char *name :
         {"triton_separable.txt", "alpha_separable.txt", "a6_default.txt"}) {
      const fs::path p = root / name;
      if (fs::exists(p))
        fixtures.push_back(readFixture(p.string()));
    }
  }
  for (const Fixture &f : fixtures) {
    std::vector<RetainedState> states;
    EigensolveInfo info;
    const SolveResult dr = solveFixture(f, dense, nullptr);
    const SolveResult lr = solveFixture(f, lanczos, &info, &states);
    CHECK(lr.levels.size() == dr.levels.size());
    CHECK(info.converged);
    CHECK(!info.fellBackToDense);
    CHECK(info.products > 0);
    CHECK((int)info.residuals.size() == f.levels);
    for (double res : info.residuals)
      CHECK(res <= 2.0 * lanczos.tolerance);
    for (size_t i = 0; i < dr.levels.size() && i < lr.levels.size(); ++i) {
      const double eDense = dr.levels[i].energyMev;
      const double eLanc = lr.levels[i].energyMev;
      const double tolE = 1e-8 * std::max(1.0, std::fabs(eDense));
      CHECK_CLOSE(eLanc, eDense, tolE);
      CHECK_CLOSE(lr.levels[i].matterRadiusFm, dr.levels[i].matterRadiusFm,
                  1e-7 * std::max(1.0, dr.levels[i].matterRadiusFm));
    }
    CHECK(states.size() == lr.levels.size());
    if (f.levels >= 2 && states.size() >= 2) {
      CHECK(std::fabs(dot(states[0].z, states[1].z)) < 1e-10);
      CHECK(states[0].retainedResidual <= 1e-9);
      CHECK(states[1].retainedResidual <= 1e-9);
      CHECK(states[0].discardedResidual >= 0.0);
    }
    if (std::string(f.system) == "a6") {
      std::printf("  a6 Lanczos: %d products, %d restarts, %.4f ms/product\n",
                  info.products, info.restarts, info.msPerProduct());
    }
  }

  // 4. Deliberate nonconvergence: tiny restart dimension, zero restarts
  // and an unreachable tolerance fall back to the dense subset solver.
  {
    EigenOptions bad;
    bad.solver = EigenSolver::Lanczos;
    bad.tolerance = 1e-15;
    bad.restartDimension = 2;
    bad.maxRestarts = 0;
    EigensolveInfo info;
    const SolveResult br = solveFixture(fx, bad, &info);
    const SolveResult dr = solveFixture(fx, dense, nullptr);
    CHECK(!info.converged);
    CHECK(info.fellBackToDense);
    for (size_t i = 0; i < dr.levels.size() && i < br.levels.size(); ++i)
      CHECK_CLOSE(br.levels[i].energyMev, dr.levels[i].energyMev,
                  1e-8 * std::max(1.0, std::fabs(dr.levels[i].energyMev)));
  }
  return gausscode_test::finish("TestIterative");
}
