#ifndef GAUSSCODE_CLI_H
#define GAUSSCODE_CLI_H

// Shared cgv1/cgv2 CLI scalar parsers and simple conversion helpers (R227).
// Job-key metadata and per-front-end policies live in JobSchema.h.

#include <string>
#include <vector>

#include "gausscode/Interaction.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/Perturbation.h"
#include "gausscode/Sector.h"
#include "gausscode/Solver.h"

namespace gausscode {

enum class OutputFormat { Csv, Table };

double parseDouble(const std::string &token, const std::string &option);
int parseInt(const std::string &token, const std::string &option);
std::vector<std::string> splitComma(const std::string &s);
std::vector<std::string> splitWords(const std::string &s);
ForceTerm parseTerm(const std::string &text, const std::string &what);
int particleCount(const std::string &system);
Sector parseSector(const std::string &text, int particles,
                   const std::string &what);
SeparablePairForce parseSeparablePair(const std::string &token,
                                      const std::string &what);
DerivativePairForce parseDerivativePair(const std::string &token,
                                        const std::string &what);
ForceSetId parseForceSetChoice(const std::string &choice,
                               const std::string &what);
EigenSolver parseSolver(const std::string &choice, const std::string &what);
PerturbationSolver parsePerturbationSolver(const std::string &choice,
                                           const std::string &what);
OutputFormat parseOutputFormat(const std::string &choice,
                               const std::string &what);

} // namespace gausscode

#endif
