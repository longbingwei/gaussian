#ifndef GAUSSCODE_SVMCLI_H
#define GAUSSCODE_SVMCLI_H

// Shared SVM CLI entry point (R229). Used by the gausscode-svm app and the
// frozen gausscode svm alias.

#include <string>
#include <vector>

namespace gausscode {

int runSvmCommand(const std::vector<std::string> &args,
                  const std::string &program = "gausscode svm");

} // namespace gausscode

#endif
