#ifndef GAUSSCODE_JOBSCHEMA_H
#define GAUSSCODE_JOBSCHEMA_H

// Shared job-key metadata seed and per-front-end key policies (R227).
// cgv2 uses the metadata table for --keys/template/suggestions and strict
// rejection; cgv1 keeps its warn/provenance policy with separate key lists.

#include <iosfwd>
#include <string>
#include <vector>

namespace gausscode {

enum class JobKeyType { Bool, String, Path, Double, Int, UInt64, Choice };

struct JobKeyInfo {
  const char *name;
  const char *value;
  const char *help;
  JobKeyType type{JobKeyType::String};
  const char *defaultValue{nullptr};
  const char *allowedValues{nullptr};
};

const std::vector<JobKeyInfo> &cgv2JobKeyInfos();
std::string jobKeyNamesText(const std::vector<JobKeyInfo> &infos);
std::string cgv2JobKeyNamesText();
std::string suggestJobKey(const std::string &key,
                          const std::vector<JobKeyInfo> &infos);
void printJobKeys(std::ostream &os, const std::vector<JobKeyInfo> &infos);
std::string cgv2JobTemplate(const std::string &system, int setNumber);

bool isPhysConstJobKey(const std::string &key);
bool isCgv1NativeJobKey(const std::string &key);
bool isCgv1PythonOnlyJobKey(const std::string &key);
bool isCgv2KnownJobKey(const std::string &key);

} // namespace gausscode

#endif
