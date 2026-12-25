#ifndef GAUSSCODE_FIXTUREIO_H
#define GAUSSCODE_FIXTUREIO_H

// Shared fixture/basis I/O extracted from the cgv1 app (R227): FixtureSpec
// and schema v4/v5/v6 writer used by the basis and SVM front ends, plus the
// plain widths/directions helpers and seed parser.

#include <cstdint>
#include <string>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/Interaction.h"
#include "gausscode/PhysConst.h"

namespace gausscode {

struct FixtureSpec {
  std::string system;
  int particles{0};
  std::string channel{"0"};
  std::string sectorLine;
  Interaction force;       // display force ("force" line)
  Interaction kernelForce; // assembly force ("kernel_force" line)
  PhysConst physConst{};
  double overlapTolerance{1e-8};
  double diagonalFloor{0.0};
  std::vector<double> traps;
  int levels{1};
  std::vector<double> permWeights;
  std::vector<ForceTerm> terms;
  Basis basis;
  const Basis *l2Basis{nullptr};
  const Basis *l1Basis{nullptr};
  const Basis *alphaBasis{nullptr};
  bool writeV6{false};
  std::string generator;
  std::string generatorFamily;
  uint64_t generatorSeed{0};
  int generatorRequested{0};
  std::vector<std::string> comments;
};

void writeFixtureFile(const std::string &outPath, const FixtureSpec &spec);
Basis headBasis(const Basis &src, int count);
std::vector<double> geomGrid(double lo, double hi, int count);
void parseSeedFlag(const std::string &token, uint64_t &seed, bool &hasSeed);
std::vector<double> readNumbersFile(const std::string &path);
void checkWidthMatrix(const std::vector<double> &B, int d,
                      const std::string &path, int shape);
Basis basisFromWidthsFile(const std::string &path, int particlesOut);
void applyDirectionsFile(Basis &basis, const std::string &path);

} // namespace gausscode

#endif
