#ifndef GAUSSCODE_JOBFILE_H
#define GAUSSCODE_JOBFILE_H

// Job-file parsing for the native CLI, same conventions as fdv2
// (../faddeev/fdv2/nn2b/inc/JobFile.h): `key = value` lines, `#` starts
// a comment (trailing included), blank lines are skipped, a physical
// line whose last token is '&' is continued on the next line; lines
// without '=' or with an empty key or value are skipped with a warning
// on stderr; the LAST occurrence of a key wins; unknown keys are
// preserved (provenance).
//
// Command line (loadCli): every token containing '=' is a "key=value"
// override applied on top of the job; the first token without '=' is
// the job file (further bare tokens are ignored with a warning); with
// no job file the job is read from stdin.

#include <istream>
#include <map>
#include <string>
#include <vector>

#include "PhysConst.h"

namespace gausscode {

class JobFile {
 public:
  // tokens are the command-line arguments after the subcommand name.
  // Returns false (message on stderr) if the job file cannot be opened.
  bool loadCli(const std::vector<std::string> &tokens);

  // Merge "key = value" entries from a stream; `srcName` labels warnings.
  void loadStream(std::istream &in, const std::string &srcName);

  // Load a job file; returns false (message on stderr) if unreadable.
  bool loadFile(const std::string &path);

  // Read the job from stdin (srcName "<stdin>").
  void loadStdin();

  bool has(const std::string &key) const;
  std::string get(const std::string &key, const std::string &def) const;
  // True for on/true/yes (case-insensitive); anything else is false.
  bool flag(const std::string &key, bool def) const;
  // Converted with std::stod/std::stoi when present (throws on garbage);
  // `def` is returned when the key is absent.
  double getDouble(const std::string &key, double def) const;
  int getInt(const std::string &key, int def) const;
  void set(const std::string &key, const std::string &val);

  const std::map<std::string, std::string> &all() const { return fJob; }
  const std::string &srcName() const { return fSrc; }

 private:
  std::map<std::string, std::string> fJob;
  std::string fSrc{"<none>"};
};

// "20 40 60" -> {20, 40, 60}; throws std::invalid_argument if empty.
std::vector<double> parseNumList(const std::string &s);

// Apply the physical-constant keys of a job on top of `def`.
// Keys: hbarC, mN (alias massN), mpi (alias massPi), gA, fpi, massP,
// r_proton, r2_neutron. Both spellings of one constant with different
// values throw std::invalid_argument; the result is validated.
PhysConst physConstFromJob(const JobFile &job, const PhysConst &def = {});

} // namespace gausscode

#endif
