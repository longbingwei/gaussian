// Build-time version/commit accessors; the values live in the generated
// header written by cmake/Version.cmake into the build tree.
#include "gausscode/Version.h"

#include "gausscode/GeneratedVersion.h"

namespace gausscode {

std::string codeVersion() { return GAUSSCODE_VERSION; }

std::string codeCommit() { return GAUSSCODE_COMMIT; }

} // namespace gausscode
