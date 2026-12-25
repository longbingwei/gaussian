#ifndef GAUSSCODE_BASISCLI_H
#define GAUSSCODE_BASISCLI_H

// Shared basis generation/import entry point (R228). Used by the
// gausscode-basis app and the frozen gausscode basis alias.

#include <string>
#include <vector>

namespace gausscode {

int runBasisCommand(const std::vector<std::string> &args,
                    const std::string &program = "gausscode basis");

} // namespace gausscode

#endif
