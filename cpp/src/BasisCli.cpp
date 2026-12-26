// Shared basis generation/import service entry point (R261: compiled in
// gausscode_services). Used by gausscode-basis, `gausscode basis` and
// `gausscode-expert basis` so all front ends share one implementation.
#include "gausscode/BasisCli.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/BasisGen.h"
#include "gausscode/Cli.h"
#include "gausscode/Fixture.h"
#include "gausscode/FixtureIo.h"
#include "gausscode/Interaction.h"
#include "gausscode/Svm.h"
#include "gausscode/Version.h"

namespace gausscode {

int runBasisCommand(const std::vector<std::string> &args,
                    const std::string &program) {
  if (args.size() < 2)
    throw std::runtime_error("usage: " + program +
                             " <deuteron|triton|alpha|n-alpha|a6> "
                             "--out FILE ...");
  if (args[1] == "--help" || args[1] == "-h") {
    std::cout
        << "usage: " << program
        << " <deuteron|triton|alpha|n-alpha|a6> "
           "--out FILE\n"
           "       [--kind separable|local|spin-local] "
           "[--family compact|trial]\n"
           "       [--shapes N] [--seed N] [--range FM] [--strength MEV] "
           "[--spin-strength MEV]\n"
           "       [--separable-pair GS,RS,GT,RT]\n"
           "       [--alpha-shapes N] [--core-shapes N] "
           "[--relative-widths N]\n"
           "       [--traps MW ...] [--levels N] [--overlap-tolerance T]\n"
           "       [--add-shapes FILE [--add-directions FILE]]\n"
           "       [--orbital-l 0|1|2] [--sector L,twoS,twoJ,twoT,parity or "
           "named]\n"
        << "       " << program
        << " import <system> --out FILE --widths FILE\n"
           "       [--directions FILE] [--alpha-widths FILE] [--kind ...]\n"
           "       [--sector L,twoS,twoJ,twoT,parity or named] "
           "[--traps MW ...]\n"
           "       [--l2-widths FILE --l2-directions FILE] (v5 Stage B L=2)\n"
           "       [--l1-widths FILE --l1-directions FILE] (v6 Stage C L=1)\n";
    return 0;
  }
  const bool importMode = args[1] == "import";
  if (importMode && args.size() < 3)
    throw std::runtime_error("usage: " + program +
                             " import <system> --out FILE --widths FILE");
  const std::string system = importMode ? args[2] : args[1];
  const int particles = particleCount(system);
  if (particles < 2 || particles > 6)
    throw std::invalid_argument("basis command supports A=2..6");
  std::string outPath;
  std::string kind = "separable";
  std::string family;
  double range = 0.0, strength = 0.0, spinStrength = 0.0;
  bool hasRange = false, hasStrength = false, hasSpinStrength = false;
  std::optional<SeparablePairForce> sepPair;
  int shapes = -1;
  uint64_t seed = 0;
  bool hasSeed = false;
  std::vector<double> traps = {0.0};
  bool hasTraps = false;
  int levels = 1;
  double overlapTolerance = 1e-8;
  int alphaShapes = -1, coreShapes = -1, relativeWidths = -1;
  int orbitalL = 0;
  bool hasOrbitalL = false;
  std::string widthsPath, directionsPath, addShapesPath, addDirectionsPath,
      alphaWidthsPath, sectorText, l2WidthsPath, l2DirectionsPath, l1WidthsPath,
      l1DirectionsPath;
  auto value = [&](size_t &i, const std::string &opt) {
    if (i + 1 >= args.size())
      throw std::runtime_error(opt + " needs a value");
    return args[++i];
  };
  for (size_t i = importMode ? 3 : 2; i < args.size(); ++i) {
    const std::string &a = args[i];
    if (a == "--out") {
      outPath = value(i, a);
    } else if (a == "--kind") {
      kind = value(i, a);
      if (kind != "separable" && kind != "local" && kind != "spin-local")
        throw std::runtime_error(
            "--kind expects separable, local or spin-local");
    } else if (a == "--family") {
      family = value(i, a);
      if (family != "compact" && family != "trial")
        throw std::runtime_error("--family expects compact or trial");
    } else if (a == "--range") {
      range = parseDouble(value(i, a), a);
      hasRange = true;
    } else if (a == "--strength") {
      strength = parseDouble(value(i, a), a);
      hasStrength = true;
    } else if (a == "--spin-strength") {
      spinStrength = parseDouble(value(i, a), a);
      hasSpinStrength = true;
    } else if (a == "--separable-pair") {
      sepPair = parseSeparablePair(value(i, a), a);
    } else if (a == "--shapes") {
      shapes = parseInt(value(i, a), a);
    } else if (a == "--alpha-shapes") {
      alphaShapes = parseInt(value(i, a), a);
    } else if (a == "--core-shapes") {
      coreShapes = parseInt(value(i, a), a);
    } else if (a == "--relative-widths") {
      relativeWidths = parseInt(value(i, a), a);
    } else if (a == "--orbital-l") {
      orbitalL = parseInt(value(i, a), a);
      hasOrbitalL = true;
      if (orbitalL < 0 || orbitalL > 2)
        throw std::runtime_error("--orbital-l expects 0, 1 or 2");
    } else if (a == "--seed") {
      parseSeedFlag(value(i, a), seed, hasSeed);
    } else if (a == "--traps") {
      traps.clear();
      hasTraps = true;
      while (i + 1 < args.size() && args[i + 1].rfind("--", 0) != 0)
        traps.push_back(parseDouble(args[++i], a));
      if (traps.empty())
        throw std::runtime_error("--traps needs at least one value");
    } else if (a == "--levels") {
      levels = parseInt(value(i, a), a);
      if (levels < 1)
        throw std::runtime_error("--levels must be positive");
    } else if (a == "--overlap-tolerance") {
      overlapTolerance = parseDouble(value(i, a), a);
      if (!(overlapTolerance > 0.0 && overlapTolerance < 1.0))
        throw std::runtime_error(
            "--overlap-tolerance must be between zero and one");
    } else if (a == "--widths") {
      widthsPath = value(i, a);
    } else if (a == "--directions") {
      directionsPath = value(i, a);
    } else if (a == "--add-shapes") {
      addShapesPath = value(i, a);
    } else if (a == "--add-directions") {
      addDirectionsPath = value(i, a);
    } else if (a == "--alpha-widths") {
      alphaWidthsPath = value(i, a);
    } else if (a == "--sector") {
      sectorText = value(i, a);
    } else if (a == "--l2-widths") {
      l2WidthsPath = value(i, a);
    } else if (a == "--l2-directions") {
      l2DirectionsPath = value(i, a);
    } else if (a == "--l1-widths") {
      l1WidthsPath = value(i, a);
    } else if (a == "--l1-directions") {
      l1DirectionsPath = value(i, a);
    } else {
      throw std::runtime_error("unrecognized basis option '" + a + "'");
    }
  }
  if (outPath.empty())
    throw std::runtime_error("--out FILE is required");
  std::optional<Sector> sectorOpt;
  if (!sectorText.empty()) {
    if (kind != "spin-local" || particles > 4)
      throw std::runtime_error(
          "--sector is only supported for spin-local A=3,4 bases");
    sectorOpt = parseSector(sectorText, particles, "--sector");
  }
  if (importMode) {
    if (hasOrbitalL)
      throw std::runtime_error(
          "basis import takes --sector/--directions, not --orbital-l");
    if (widthsPath.empty())
      throw std::runtime_error("basis import requires --widths FILE");
    if (!family.empty() || shapes >= 0 || hasSeed)
      throw std::runtime_error(
          "basis import reads shapes from --widths (--family/--shapes/"
          "--seed are not used)");
    if (!addShapesPath.empty() || !addDirectionsPath.empty())
      throw std::runtime_error("--add-shapes is for generated bases");
    family = "import";
  } else {
    if (!widthsPath.empty() || !directionsPath.empty() ||
        !alphaWidthsPath.empty() || !l2WidthsPath.empty() ||
        !l2DirectionsPath.empty() || !l1WidthsPath.empty() ||
        !l1DirectionsPath.empty())
      throw std::runtime_error(
          "use `" + program +
          " import` for --widths/--directions/"
          "--alpha-widths/--l2-widths/--l2-directions/--l1-widths/"
          "--l1-directions");
    if (!addDirectionsPath.empty() && addShapesPath.empty())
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
  if (sepPair)
    force.separablePair = *sepPair;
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
    basis = basisFromWidthsFile(widthsPath, particles);
    if (!directionsPath.empty())
      applyDirectionsFile(basis, directionsPath);
    if (!l2WidthsPath.empty() || !l2DirectionsPath.empty()) {
      if (l2WidthsPath.empty() || l2DirectionsPath.empty())
        throw std::runtime_error(
            "L=2 basis import requires both --l2-widths and "
            "--l2-directions");
      if (particles != 3 && particles != 4)
        throw std::runtime_error(
            "L=2 basis import supports triton and alpha only");
      if (kind != "spin-local")
        throw std::runtime_error("L=2 basis import requires --kind spin-local");
      l2Store = basisFromWidthsFile(l2WidthsPath, particles);
      applyDirectionsFile(l2Store, l2DirectionsPath);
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
    if (!l1WidthsPath.empty() || !l1DirectionsPath.empty()) {
      if (l1WidthsPath.empty() || l1DirectionsPath.empty())
        throw std::runtime_error(
            "L=1 basis import requires both --l1-widths and "
            "--l1-directions");
      if (particles != 3 && particles != 4)
        throw std::runtime_error(
            "L=1 basis import supports triton and alpha only");
      if (kind != "spin-local")
        throw std::runtime_error("L=1 basis import requires --kind spin-local");
      l1Store = basisFromWidthsFile(l1WidthsPath, particles);
      applyDirectionsFile(l1Store, l1DirectionsPath);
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
      if (!alphaWidthsPath.empty())
        alphaStore = basisFromWidthsFile(alphaWidthsPath, 4);
      else
        alphaStore = compactBasis(4, alphaShapes, 817, force, pc);
      alphaPtr = &alphaStore;
    } else if (!alphaWidthsPath.empty()) {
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
  if (!importMode && !addShapesPath.empty()) {
    Basis extra = basisFromWidthsFile(addShapesPath, particles);
    if (!addDirectionsPath.empty())
      applyDirectionsFile(extra, addDirectionsPath);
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
  spec.system = system;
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
  writeFixtureFile(outPath, spec);
  std::cout << "wrote " << outPath << " (" << basis.shapes << " shapes)\n";
  return 0;
}

// Write a schema-v4 fixture from a FixtureSpec (shared by basis, import and
// svm so force/channel/terms/floor provenance is carried faithfully).
// P8a-2: reference-state SVM CLI. Reads an initial fixture, generates native
// candidate batches, writes the accepted fixture and optional SVM record.

} // namespace gausscode
