#ifndef GAUSSCODE_VERSION_H
#define GAUSSCODE_VERSION_H

#include <string>

namespace gausscode {

// Build-time code provenance (cmake/Version.cmake): project version from
// CMake and the git commit stamped at build time ("unknown" without git,
// "-dirty" when tracked files or the index differ). Written into `--version`,
// run/SVM records, generated fixtures and SVM checkpoints.
std::string codeVersion();
std::string codeCommit();

} // namespace gausscode

#endif
