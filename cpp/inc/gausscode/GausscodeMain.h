#ifndef GAUSSCODE_GAUSSCODEMAIN_H
#define GAUSSCODE_GAUSSCODEMAIN_H

// Shared cgv1 compatibility entry point (R230/R231). `gausscode` is the
// permanent facade; `gausscode-direct` and `gausscode-legacy` select their
// respective routing modes in-process.

#include <string>
#include <vector>

namespace gausscode {

enum class GausscodeMode { Facade, Direct, Legacy };

int runGausscodeMain(const std::vector<std::string> &args, GausscodeMode mode,
                     const std::string &programName);

} // namespace gausscode

#endif
