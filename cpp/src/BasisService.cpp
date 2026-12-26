// R262: typed basis generation/import service. All front ends parse into
// BasisRequest and share the validation/generation/write path here.
#include "gausscode/BasisService.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/BasisGen.h"
#include "gausscode/Cli.h"
#include "gausscode/Fixture.h"
#include "gausscode/FixtureIo.h"
#include "gausscode/Interaction.h"
#include "gausscode/Svm.h"

namespace gausscode {

BasisResult executeBasisService(const BasisRequest &request) {
  if (request.system.empty())
    throw std::runtime_error("basis command requires a system");
  if (request.outPath.empty())
    throw std::runtime_error("--out FILE is required");
  const int particles = particleCount(request.system);
  if (particles < 2 || particles > 6)
    throw std::invalid_argument("basis command supports A=2..6");
  const bool importMode = request.mode == BasisMode::Import;
  const std::string kind = request.kind.empty() ? "separable" : request.kind;
  if (kind != "separable" && kind != "local" && kind != "spin-local")
    throw std::runtime_error("--kind expects separable, local or spin-local");
  std::string family = request.family;
  if (!family.empty() && family != "compact" && family != "trial")
    throw std::runtime_error("--family expects compact or trial");
  int shapes = request.shapes;
  int alphaShapes = request.alphaShapes;
  int coreShapes = request.coreShapes;
  int relativeWidths = request.relativeWidths;
  uint64_t seed = request.seed;
  bool hasSeed = request.hasSeed;
  int orbitalL = request.orbitalL;
  if (orbitalL < 0 || orbitalL > 2)
    throw std::runtime_error("--orbital-l expects 0, 1 or 2");
  int levels = request.levels;
  if (levels < 1)
    throw std::runtime_error("--levels must be positive");
  double overlapTolerance = request.overlapTolerance;
  if (!(overlapTolerance > 0.0 && overlapTolerance < 1.0))
    throw std::runtime_error(
        "--overlap-tolerance must be between zero and one");
  std::vector<double> traps = request.traps;
  bool hasTraps = request.hasTraps;
  if (traps.empty())
    throw std::runtime_error("--traps needs at least one value");
  const bool hasRange = request.hasRange;
  const bool hasStrength = request.hasStrength;
  const bool hasSpinStrength = request.hasSpinStrength;
  const double range = request.range;
  const double strength = request.strength;
  const double spinStrength = request.spinStrength;
  std::optional<Sector> sectorOpt;
  if (!request.sectorText.empty()) {
    if (kind != "spin-local" || particles > 4)
      throw std::runtime_error(
          "--sector is only supported for spin-local A=3,4 bases");
    sectorOpt = parseSector(request.sectorText, particles, "--sector");
  }
  if (importMode) {
    if (request.hasOrbitalL)
      throw std::runtime_error(
          "basis import takes --sector/--directions, not --orbital-l");
    if (request.widthsPath.empty())
      throw std::runtime_error("basis import requires --widths FILE");
    if (!family.empty() || shapes >= 0 || hasSeed)
      throw std::runtime_error(
          "basis import reads shapes from --widths (--family/--shapes/"
          "--seed are not used)");
    if (!request.addShapesPath.empty() || !request.addDirectionsPath.empty())
      throw std::runtime_error("--add-shapes is for generated bases");
    family = "import";
  } else {
    if (!request.widthsPath.empty() || !request.directionsPath.empty() ||
        !request.alphaWidthsPath.empty() || !request.l2WidthsPath.empty() ||
        !request.l2DirectionsPath.empty() || !request.l1WidthsPath.empty() ||
        !request.l1DirectionsPath.empty())
      throw std::runtime_error(
          "use `basis import` for --widths/--directions/"
          "--alpha-widths/--l2-widths/--l2-directions/--l1-widths/"
          "--l1-directions");
    if (!request.addDirectionsPath.empty() && request.addShapesPath.empty())
      throw std::runtime_error("--add-directions requires --add-shapes");
    if (family.empty())
      family = kind == "spin-local" ? "trial" : "compact";
    if (family == "trial" && kind != "spin-local")
      throw std::runtime_error(
          "the trial family requires --kind spin-local (X/R widths)");
    if (kind == "spin-local" && family != "trial")
      throw std::runtime_error(
          "spin-local basis generation requires --family trial");
    if (orbitalL != 0) {
      if (kind != "spin-local" || (particles != 3 && particles != 4))
        throw std::runtime_error(
            "--orbital-l > 0 requires --kind spin-local and A=3,4");
      if (family != "trial")
        throw std::runtime_error("--orbital-l > 0 requires --family trial");
      if (sectorOpt && sectorOpt->L != orbitalL)
        throw std::runtime_error("--sector L does not match --orbital-l");
    } else if (sectorOpt && sectorOpt->L > 0) {
      orbitalL = sectorOpt->L;
    }
  }
  if (kind == "spin-local" && particles != 3 && particles != 4 && !importMode)
    throw std::runtime_error(
        "spin-local basis generation supports A=3,4 (use basis import for "
        "A=5,6 physical-width spin-local fixtures)");
  if (particles > 4 && kind == "spin-local" && !importMode)
    throw std::runtime_error("trapped SU(4) basis requires separable or local");
  if (particles > 4 && !hasTraps)
    traps = {1.0};
  if (particles > 4)
    for (double t : traps)
      if (!(t > 0.0))
        throw std::runtime_error("trapped basis requires positive --traps");
  // Cluster defaults: n-alpha needs more relative widths to resolve the
  // neutron-alpha wavefunction; a6 keeps the small trap/cluster defaults.
  if (alphaShapes < 0)
    alphaShapes = particles == 5 ? 16 : 8;
  if (coreShapes < 0)
    coreShapes = particles == 5 ? 6 : 4;
  if (relativeWidths < 0)
    relativeWidths = particles == 5 ? 8 : 2;
  if (!importMode) {
    if (shapes < 0)
      shapes = family == "trial" ? 40 : 9;
    if (shapes < 1 || alphaShapes < 1 || coreShapes < 1 ||
        coreShapes > alphaShapes || relativeWidths < 1)
      throw std::runtime_error("invalid shape counts for basis generation");
    if (!hasSeed)
      seed =
          particles == 2
              ? 233
              : (particles == 3
                     ? 513
                     : (particles == 4 ? 817 : (particles == 5 ? 991 : 1669)));
  }
  Interaction baseForce = defaultInteraction(kind);
  Interaction force = makeInteraction(
      kind, hasRange ? range : baseForce.rangeFm,
      hasStrength ? strength : baseForce.strengthMev,
      hasSpinStrength ? spinStrength : baseForce.spinMev, true, true, true);
  if (request.separablePair)
    force.separablePair = *request.separablePair;
  const PhysConst pc;
  Basis basis;
  Basis alphaStore;
  Basis l2Store;
  Basis l1Store;
  const Basis *alphaPtr = nullptr;
  const Basis *l2Ptr = nullptr;
  const Basis *l1Ptr = nullptr;
  std::string sectorLine;
  if (importMode) {
    basis = basisFromWidthsFile(request.widthsPath, particles);
    if (!request.directionsPath.empty())
      applyDirectionsFile(basis, request.directionsPath);
    if (!request.l2WidthsPath.empty() || !request.l2DirectionsPath.empty()) {
      if (request.l2WidthsPath.empty() || request.l2DirectionsPath.empty())
        throw std::runtime_error(
            "L=2 basis import requires both --l2-widths and "
            "--l2-directions");
      if (particles != 3 && particles != 4)
        throw std::runtime_error(
            "L=2 basis import supports triton and alpha only");
      if (kind != "spin-local")
        throw std::runtime_error("L=2 basis import requires --kind spin-local");
      l2Store = basisFromWidthsFile(request.l2WidthsPath, particles);
      applyDirectionsFile(l2Store, request.l2DirectionsPath);
      for (int i = 0; i < l2Store.shapes; ++i) {
        double n2 = 0.0;
        for (int k = 0; k < l2Store.dim; ++k) {
          const double v = l2Store.directions[(size_t)i * l2Store.dim + k];
          n2 += v * v;
        }
        if (!(n2 > 0.0))
          throw std::runtime_error(
              "L=2 basis directions must be nonzero global vectors");
      }
      l2Ptr = &l2Store;
    }
    if (!request.l1WidthsPath.empty() || !request.l1DirectionsPath.empty()) {
      if (request.l1WidthsPath.empty() || request.l1DirectionsPath.empty())
        throw std::runtime_error(
            "L=1 basis import requires both --l1-widths and "
            "--l1-directions");
      if (particles != 3 && particles != 4)
        throw std::runtime_error(
            "L=1 basis import supports triton and alpha only");
      if (kind != "spin-local")
        throw std::runtime_error("L=1 basis import requires --kind spin-local");
      l1Store = basisFromWidthsFile(request.l1WidthsPath, particles);
      applyDirectionsFile(l1Store, request.l1DirectionsPath);
      for (int i = 0; i < l1Store.shapes; ++i) {
        double n2 = 0.0;
        for (int k = 0; k < l1Store.dim; ++k) {
          const double v = l1Store.directions[(size_t)i * l1Store.dim + k];
          n2 += v * v;
        }
        if (!(n2 > 0.0))
          throw std::runtime_error(
              "L=1 basis directions must be nonzero global vectors");
      }
      l1Ptr = &l1Store;
    }
    if (particles > 4) {
      if (!request.alphaWidthsPath.empty())
        alphaStore = basisFromWidthsFile(request.alphaWidthsPath, 4);
      else
        alphaStore = compactBasis(4, alphaShapes, 817, force, pc);
      alphaPtr = &alphaStore;
    } else if (!request.alphaWidthsPath.empty()) {
      throw std::runtime_error("--alpha-widths requires n-alpha or a6");
    }
  } else if (particles <= 4) {
    basis = family == "trial"
                ? trialShapes(particles, force, shapes, seed, pc, orbitalL)
                : compactBasis(particles, shapes, seed, force, pc);
  } else {
    alphaStore = compactBasis(4, alphaShapes, 817, force, pc);
    alphaPtr = &alphaStore;
    if (particles == 5) {
      // Legacy n-alpha construction: alpha cluster products over a relative
      // width grid, the pair-deformed source shapes, then compact A=5 shapes.
      const Basis core = clusterCore(traps, force, alphaShapes, coreShapes,
                                     overlapTolerance, false, pc);
      const double minTrap = *std::min_element(traps.begin(), traps.end());
      const double maxTrap = *std::max_element(traps.begin(), traps.end());
      const Basis relative =
          clusterBasis(core,
                       geomGrid(std::min(0.005, minTrap / 5.0),
                                std::max(60.0, 2.0 * maxTrap), relativeWidths),
                       pc);
      const std::vector<double> deformedGrid = {0.1, 0.35, 0.9,  1.8, 3.5,
                                                7.0, 14.0, 26.0, 48.0};
      const Basis deformed =
          clusterPairSources(headBasis(core, 8), deformedGrid, force, pc);
      const Basis compact = compactBasis(5, shapes, seed, force, pc);
      basis = concatBasis(concatBasis(relative, deformed), compact);
    } else {
      const Basis core = clusterCore(traps, force, alphaShapes, coreShapes,
                                     overlapTolerance, false, pc);
      basis = a6Basis(core, traps, relativeWidths, shapes, seed, force, pc);
    }
  }
  if (!importMode && !request.addShapesPath.empty()) {
    Basis extra = basisFromWidthsFile(request.addShapesPath, particles);
    if (!request.addDirectionsPath.empty())
      applyDirectionsFile(extra, request.addDirectionsPath);
    basis = concatBasis(basis, extra);
  }
  if (sectorOpt) {
    const Sector &sec = *sectorOpt;
    sectorLine = std::to_string(sec.L) + " " + std::to_string(sec.twoS) + " " +
                 std::to_string(sec.twoJ) + " " + std::to_string(sec.twoT) +
                 " " + std::to_string(sec.parity);
    if (sec.L > 0) {
      const Basis *refBasis = &basis;
      if (sec.L == 1 && l1Ptr)
        refBasis = l1Ptr;
      else if (sec.L == 2 && l2Ptr)
        refBasis = l2Ptr;
      for (int i = 0; i < refBasis->shapes; ++i) {
        double n2 = 0.0;
        for (int k = 0; k < refBasis->dim; ++k) {
          const double v = refBasis->directions[(size_t)i * refBasis->dim + k];
          n2 += v * v;
        }
        if (!(n2 > 0.0))
          throw std::runtime_error(
              "sector L>0 requires nonzero directions for every shape");
      }
    }
  }
  FixtureSpec spec;
  spec.system = request.system;
  spec.particles = particles;
  spec.channel = particles == 5 ? "both" : (particles == 6 ? "0+ [42]" : "0");
  spec.force = force;
  spec.kernelForce = force;
  spec.physConst = pc;
  spec.overlapTolerance = overlapTolerance;
  spec.traps = traps;
  spec.levels = levels;
  spec.sectorLine = sectorLine;
  spec.basis = basis;
  spec.l2Basis = l2Ptr;
  spec.l1Basis = l1Ptr;
  spec.alphaBasis = alphaPtr;
  spec.generator = importMode ? "native-import-v1" : "native-basisgen-v1";
  spec.generatorFamily = family;
  spec.generatorSeed = seed;
  spec.generatorRequested = importMode ? basis.shapes : shapes;
  writeFixtureFile(request.outPath, spec);
  return BasisResult{request.outPath, basis.shapes};
}

} // namespace gausscode
