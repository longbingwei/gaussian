// Direct-Hamiltonian solve handler (R232 audit decomposition). Owns the
// direct memory estimate, system dispatch and display-label construction;
// invoked in-process by the facade and gausscode-direct.
#include "gausscode/GausscodeInternal.h"

#include <algorithm>
#include <chrono>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Cluster.h"
#include "gausscode/Csv.h"
#include "gausscode/Fixture.h"
#include "gausscode/Memory.h"
#include "gausscode/Solver.h"

namespace gausscode {

DirectSolveResult runDirectSolve(const SolveInput &in) {
  const Options &opt = in.opt;
  const std::string &command = in.command;
  const Fixture &fx = in.fx;
  const std::vector<double> &traps = in.traps;
  const int lev = in.lev;
  const double cut = in.cut;
  const Interaction &solveForce = in.solveForce;
  const Basis *solveBasis = in.solveBasis;
  const std::optional<Sector> &sector = in.sector;
  const bool clusterSectorMode = in.clusterSectorMode;
  const auto &nn = in.nn;

  // Build the CSV/record display label without changing the underlying
  // force kind: append sorted active body ranks (+2b, +3b, ...) and +nn.
  Interaction displayForce = fx.force;
  if (!solveForce.terms.empty()) {
    std::vector<int> ranks;
    for (const ForceTerm &t : solveForce.terms)
      if (t.bodyRank <= fx.particles) // b > A contributes zero
        ranks.push_back(t.bodyRank);
    std::sort(ranks.begin(), ranks.end());
    ranks.erase(std::unique(ranks.begin(), ranks.end()), ranks.end());
    std::string label = fx.force.kind;
    for (int b : ranks)
      label += "+" + std::to_string(b) + "b";
    displayForce.kind = label;
  }
  if (solveForce.separablePair)
    displayForce.kind += "+sep";
  if (nn)
    displayForce.kind += "+nn";

  MemoryEstimate estimate;
  if (command == "n-alpha" || command == "a6") {
    if (!fx.hasAlphaBasis)
      throw std::runtime_error("fixture has no alpha reference basis");
    const int particles = command == "n-alpha" ? 5 : 6;
    const MemoryEstimate main = estimateMemory(particles, fx.basis, solveForce);
    Basis alpha = fx.alphaBasis;
    if (command == "a6") {
      std::vector<double> unique = traps;
      std::sort(unique.begin(), unique.end());
      unique.erase(std::unique(unique.begin(), unique.end()), unique.end());
      alpha.shapes += (int)unique.size(); // trap-matched widths appended
    }
    const MemoryEstimate alphaEst = estimateMemory(4, alpha, solveForce);
    estimate = main.total() >= alphaEst.total() ? main : alphaEst;
  } else {
    estimate = estimateMemory(fx.particles, *solveBasis, solveForce);
  }

  // Convert the GiB option to bytes: negative means default (75% of RAM),
  // exactly zero disables the cap, positive is an explicit budget.
  const std::size_t limit =
      opt.maxMemoryGb < 0.0
          ? defaultMemoryLimitBytes()
          : (opt.maxMemoryGb == 0.0
                 ? 0
                 : static_cast<std::size_t>(opt.maxMemoryGb * 1024.0 * 1024.0 *
                                            1024.0));
  enforceMemoryBudget(estimate, limit);

  // Dispatch by system. Lanczos statistics are collected only for the
  // iterative path; dense solves leave infoPtr null.
  SolveTimings timings;
  EigensolveInfo info;
  EigensolveInfo *infoPtr =
      opt.eigen.solver == EigenSolver::Lanczos ? &info : nullptr;
  SolveResult result;
  if (clusterSectorMode) {
    if (command == "n-alpha") {
      const std::string name = sector->L == 0 ? "S" : "P";
      result = solveNalpha(traps, solveForce, fx.basis, fx.alphaBasis, lev, cut,
                           name, &timings, nullptr, opt.eigen, infoPtr,
                           opt.physConst, nullptr, fx.diagonalFloor);
    } else {
      result = solveA6(traps, solveForce, fx.basis, fx.alphaBasis, lev, cut,
                       &timings, nullptr, opt.eigen, infoPtr, opt.physConst,
                       nullptr, fx.diagonalFloor);
    }
    // The SU(4) matrices are J- and M-independent: the sector validates
    // the cluster partner and labels the rows.
    for (LevelRow &row : result.levels)
      row.channel = sectorLabel(*sector);
  } else if (sector) {
    result = solveExplicitSector(fx.particles, *solveBasis, solveForce, traps,
                                 lev, cut, *sector, &timings, opt.physConst,
                                 nullptr, fx.diagonalFloor);
  } else if (command == "n-alpha" || command == "a6") {
    const std::string channel =
        opt.channelArg ? *opt.channelArg : (command == "n-alpha" ? "S" : "");
    if (command == "a6" && opt.channelArg && channel != "D" && channel != "SD")
      throw std::runtime_error("a6 --channel expects D or SD");
    if (channel == "D" || channel == "SD") {
      if (solveForce.kind != "spin-local")
        throw std::runtime_error(
            "cluster D/SD channels require a spin-local fixture");
      if (sector)
        throw std::runtime_error(
            "--channel D|SD cannot be combined with --sector");
      const Basis &l2 = fx.hasL2Basis ? fx.l2Basis : fx.basis;
      result = solveClusterOrbital(fx.particles, traps, solveForce, fx.basis,
                                   l2, fx.alphaBasis, lev, cut, channel,
                                   &timings, nullptr, opt.eigen, infoPtr,
                                   opt.physConst, fx.diagonalFloor);
    } else if (command == "n-alpha") {
      const std::string ch = opt.channelArg ? *opt.channelArg : fx.channel;
      result = solveNalpha(traps, solveForce, fx.basis, fx.alphaBasis, lev, cut,
                           ch, &timings, nullptr, opt.eigen, infoPtr,
                           opt.physConst, nullptr, fx.diagonalFloor);
    } else {
      result = solveA6(traps, solveForce, fx.basis, fx.alphaBasis, lev, cut,
                       &timings, nullptr, opt.eigen, infoPtr, opt.physConst,
                       nullptr, fx.diagonalFloor);
    }
  } else {
    result = solveNucleus(fx.particles, traps, solveForce, fx.basis, lev, cut,
                          fx.channel, fx.diagonalFloor, nullptr, &timings,
                          nullptr, opt.eigen, infoPtr, opt.physConst);
  }

  DirectSolveResult out;
  out.result = std::move(result);
  out.timings = timings;
  out.info = info;
  out.estimate = estimate;
  out.limit = limit;
  out.displayForce = displayForce;
  return out;
}

} // namespace gausscode
