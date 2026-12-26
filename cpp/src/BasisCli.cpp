// Shared basis CLI adapter (R262): parse metadata-driven options into a
// typed BasisRequest and delegate generation/import to executeBasisService.
// Used by gausscode-basis, `gausscode basis` and `gausscode-expert basis`.
#include "gausscode/BasisCli.h"

#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/BasisService.h"
#include "gausscode/Cli.h"
#include "gausscode/FixtureIo.h"
#include "gausscode/RunnerMetadata.h"

namespace gausscode {
namespace {

std::string basisUsageText(const std::string &program) {
  std::ostringstream os;
  os << "usage: " << program << " <system> --out FILE [basis options]\n";
  os << "       " << program
     << " import <system> --out FILE --widths FILE [basis options]\n";
  os << runnerCommandOptionsHelp(RunnerProfile::Expert, "basis");
  return os.str();
}

} // namespace

int runBasisCommand(const std::vector<std::string> &args,
                    const std::string &program) {
  if (args.size() < 2)
    throw std::runtime_error("usage: " + program +
                             " <deuteron|triton|alpha|n-alpha|a6> "
                             "--out FILE ...");
  if (args[1] == "--help" || args[1] == "-h") {
    std::cout << basisUsageText(program);
    return 0;
  }
  const std::vector<std::string> tokens(args.begin() + 1, args.end());
  const RunnerParsedArgs parsed =
      parseRunnerArgs(RunnerProfile::Expert, tokens, "basis");
  BasisRequest request;
  if (parsed.positional.size() == 1 && parsed.positional[0] != "import") {
    request.mode = BasisMode::Generate;
    request.system = parsed.positional[0];
  } else if (parsed.positional.size() == 2 &&
             parsed.positional[0] == "import") {
    request.mode = BasisMode::Import;
    request.system = parsed.positional[1];
  } else if (parsed.positional.size() == 1 &&
             parsed.positional[0] == "import") {
    throw std::runtime_error("usage: " + program +
                             " import <system> --out FILE --widths FILE");
  } else if (parsed.positional.empty()) {
    throw std::runtime_error("usage: " + program +
                             " <deuteron|triton|alpha|n-alpha|a6> "
                             "--out FILE ...");
  } else {
    throw std::runtime_error("unrecognized basis positional arguments");
  }
  auto path = [&](const char *key, std::string &dst) {
    if (parsed.has(key))
      dst = parsed.last(key);
  };
  path("out", request.outPath);
  if (parsed.has("kind"))
    request.kind = parsed.last("kind");
  if (parsed.has("family"))
    request.family = parsed.last("family");
  if (parsed.has("range")) {
    request.range = parseDouble(parsed.last("range"), "--range");
    request.hasRange = true;
  }
  if (parsed.has("strength")) {
    request.strength = parseDouble(parsed.last("strength"), "--strength");
    request.hasStrength = true;
  }
  if (parsed.has("spin-strength")) {
    request.spinStrength =
        parseDouble(parsed.last("spin-strength"), "--spin-strength");
    request.hasSpinStrength = true;
  }
  if (parsed.has("separable-pair"))
    request.separablePair =
        parseSeparablePair(parsed.last("separable-pair"), "--separable-pair");
  if (parsed.has("shapes"))
    request.shapes = parseInt(parsed.last("shapes"), "--shapes");
  if (parsed.has("alpha-shapes"))
    request.alphaShapes =
        parseInt(parsed.last("alpha-shapes"), "--alpha-shapes");
  if (parsed.has("core-shapes"))
    request.coreShapes = parseInt(parsed.last("core-shapes"), "--core-shapes");
  if (parsed.has("relative-widths"))
    request.relativeWidths =
        parseInt(parsed.last("relative-widths"), "--relative-widths");
  if (parsed.has("orbital-l")) {
    request.orbitalL = parseInt(parsed.last("orbital-l"), "--orbital-l");
    request.hasOrbitalL = true;
  }
  if (parsed.has("seed")) {
    bool hasSeed = false;
    parseSeedFlag(parsed.last("seed"), request.seed, hasSeed);
    request.hasSeed = hasSeed;
  }
  if (parsed.has("traps")) {
    request.traps.clear();
    for (const std::string &token : parsed.values.at("traps"))
      request.traps.push_back(parseDouble(token, "--traps"));
    request.hasTraps = true;
  }
  if (parsed.has("levels"))
    request.levels = parseInt(parsed.last("levels"), "--levels");
  if (parsed.has("overlap-tolerance"))
    request.overlapTolerance =
        parseDouble(parsed.last("overlap-tolerance"), "--overlap-tolerance");
  path("widths", request.widthsPath);
  path("directions", request.directionsPath);
  path("add-shapes", request.addShapesPath);
  path("add-directions", request.addDirectionsPath);
  path("alpha-widths", request.alphaWidthsPath);
  if (parsed.has("sector"))
    request.sectorText = parsed.last("sector");
  path("l2-widths", request.l2WidthsPath);
  path("l2-directions", request.l2DirectionsPath);
  path("l1-widths", request.l1WidthsPath);
  path("l1-directions", request.l1DirectionsPath);

  const BasisResult result = executeBasisService(request);
  std::cout << "wrote " << result.outputPath << " (" << result.shapes
            << " shapes)\n";
  return 0;
}

} // namespace gausscode
