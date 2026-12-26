#ifndef GAUSSCODE_BASIS_SERVICE_H
#define GAUSSCODE_BASIS_SERVICE_H

// R262: typed basis generation/import service shared by gausscode-basis,
// gausscode basis and gausscode-expert basis. The CLI adapter in
// BasisCli.cpp parses metadata into a BasisRequest; executeBasisService
// performs validation, generation/import and fixture writing.

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "gausscode/Interaction.h"

namespace gausscode {

enum class BasisMode { Generate, Import };

struct BasisRequest {
  BasisMode mode{BasisMode::Generate};
  std::string system;
  std::string outPath;
  std::string kind{"separable"};
  std::string family;
  double range{0.0};
  bool hasRange{false};
  double strength{0.0};
  bool hasStrength{false};
  double spinStrength{0.0};
  bool hasSpinStrength{false};
  std::optional<SeparablePairForce> separablePair;
  int shapes{-1};
  uint64_t seed{0};
  bool hasSeed{false};
  std::vector<double> traps{0.0};
  bool hasTraps{false};
  int levels{1};
  double overlapTolerance{1e-8};
  int alphaShapes{-1};
  int coreShapes{-1};
  int relativeWidths{-1};
  int orbitalL{0};
  bool hasOrbitalL{false};
  std::string widthsPath;
  std::string directionsPath;
  std::string addShapesPath;
  std::string addDirectionsPath;
  std::string alphaWidthsPath;
  std::string sectorText;
  std::string l2WidthsPath;
  std::string l2DirectionsPath;
  std::string l1WidthsPath;
  std::string l1DirectionsPath;
};

struct BasisResult {
  std::string outputPath;
  int shapes{0};
};

BasisResult executeBasisService(const BasisRequest &request);

} // namespace gausscode

#endif
