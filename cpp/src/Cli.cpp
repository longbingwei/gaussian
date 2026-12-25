// Shared cgv1/cgv2 CLI scalar parsers and conversions (R227). Error text
// matches the former cgv1 app helpers so existing CLI diagnostics stay
// unchanged.
#include "gausscode/Cli.h"

#include <sstream>
#include <stdexcept>

namespace gausscode {

// Parse the whole token: trailing characters are an error, as in argparse.
double parseDouble(const std::string &token, const std::string &option) {
  size_t used = 0;
  const double value = std::stod(token, &used);
  if (used != token.size())
    throw std::runtime_error(option + " expects a number, got '" + token + "'");
  return value;
}

// Integer counterpart of parseDouble, also rejecting trailing characters.
int parseInt(const std::string &token, const std::string &option) {
  size_t used = 0;
  const int value = std::stoi(token, &used);
  if (used != token.size())
    throw std::runtime_error(option + " expects an integer, got '" + token +
                             "'");
  return value;
}

// Split a comma-separated term token without trimming (parseDouble/Int
// validate each field, so whitespace inside a field is rejected).
std::vector<std::string> splitComma(const std::string &s) {
  std::vector<std::string> parts;
  std::string current;
  for (char c : s) {
    if (c == ',') {
      parts.push_back(current);
      current.clear();
    } else {
      current.push_back(c);
    }
  }
  parts.push_back(current);
  return parts;
}

// Whitespace split for repeated job-file term entries.
std::vector<std::string> splitWords(const std::string &s) {
  std::istringstream ss(s);
  std::vector<std::string> words;
  std::string word;
  while (ss >> word)
    words.push_back(word);
  return words;
}

// Parse "b,kappa,g" (body rank, projector kappa, strength) and validate
// through the shared helper.
ForceTerm parseTerm(const std::string &text, const std::string &what) {
  const auto parts = splitComma(text);
  if (parts.size() != 3)
    throw std::runtime_error(what + " expects b,kappa,g");
  ForceTerm term;
  term.bodyRank = parseInt(parts[0], what);
  term.kappa = parseDouble(parts[1], what);
  term.strengthMev = parseDouble(parts[2], what);
  validateForceTerm(term);
  return term;
}

// Particle count of a system name (used to validate explicit sectors).
int particleCount(const std::string &system) {
  if (system == "deuteron")
    return 2;
  if (system == "triton")
    return 3;
  if (system == "alpha")
    return 4;
  if (system == "n-alpha")
    return 5;
  if (system == "a6")
    return 6;
  throw std::invalid_argument("unknown system '" + system + "'");
}

// Parse "L,twoS,twoJ,twoT,parity" for an explicit A=3,4 sector.
Sector parseSector(const std::string &text, int particles,
                   const std::string &what) {
  const auto parts = splitComma(text);
  if (parts.size() != 5)
    throw std::runtime_error(what + " expects L,twoS,twoJ,twoT,parity");
  Sector s;
  s.particles = particles;
  s.L = parseInt(parts[0], what);
  s.twoS = parseInt(parts[1], what);
  s.twoJ = parseInt(parts[2], what);
  s.twoT = parseInt(parts[3], what);
  s.parity = parseInt(parts[4], what);
  validateSector(s);
  return s;
}

SeparablePairForce parseSeparablePair(const std::string &token,
                                      const std::string &what) {
  const std::vector<std::string> parts = splitComma(token);
  if (parts.size() != 4)
    throw std::runtime_error(what + " expects gs,rs,gt,rt (MeV,fm,MeV,fm)");
  SeparablePairForce sep;
  sep.singletMev = parseDouble(parts[0], what);
  sep.singletRangeFm = parseDouble(parts[1], what);
  sep.tripletMev = parseDouble(parts[2], what);
  sep.tripletRangeFm = parseDouble(parts[3], what);
  validateSeparablePairForce(sep);
  return sep;
}

// Force-set selector accepted by --force-set and the job key force_set.
ForceSetId parseForceSetChoice(const std::string &choice,
                               const std::string &what) {
  if (choice == "0" || choice == "set0")
    return ForceSetId::Set0;
  if (choice == "1" || choice == "set1")
    return ForceSetId::Set1;
  if (choice == "2" || choice == "set2")
    return ForceSetId::Set2;
  throw std::runtime_error(what + " expects 0, 1 or 2");
}

// Eigensolver names accepted by --eigen and the job key eigensolver.
EigenSolver parseSolver(const std::string &choice, const std::string &what) {
  if (choice == "dense")
    return EigenSolver::Dense;
  if (choice == "lanczos")
    return EigenSolver::Lanczos;
  throw std::runtime_error(what + " expects dense or lanczos");
}

// Perturbative reduced-solve solver names accepted by --pt-solver and the
// job key pt_solver.
PerturbationSolver parsePerturbationSolver(const std::string &choice,
                                           const std::string &what) {
  if (choice == "dense")
    return PerturbationSolver::Dense;
  if (choice == "cg")
    return PerturbationSolver::ConjugateGradient;
  throw std::runtime_error(what + " expects dense or cg");
}

// Human-readable stdout format (O47): csv is the default and unchanged.
OutputFormat parseOutputFormat(const std::string &choice,
                               const std::string &what) {
  if (choice == "csv")
    return OutputFormat::Csv;
  if (choice == "table")
    return OutputFormat::Table;
  throw std::runtime_error(what + " expects csv or table");
}

} // namespace gausscode
