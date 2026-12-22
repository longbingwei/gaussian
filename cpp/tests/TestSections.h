#ifndef GAUSSCODE_TEST_SECTIONS_H
#define GAUSSCODE_TEST_SECTIONS_H

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <string>
#include <vector>

namespace gausscode_test {

// Section selection shared by the monolithic native tests. With no options
// every section runs in source order (aggregate oracle); --section limits
// execution to the named sections for per-target CTest entries.
struct SectionSelection {
  bool list{false};
  bool all{true};
  bool valid{true};
  std::string error;
  std::vector<std::string> selected;

  bool run(const std::string &name) const {
    return all ||
           std::find(selected.begin(), selected.end(), name) != selected.end();
  }
};

inline SectionSelection
parseSectionSelection(int argc, char **argv,
                      const std::vector<std::string> &known) {
  SectionSelection out;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--list-sections") {
      out.list = true;
      continue;
    }
    if (arg == "--section") {
      if (i + 1 >= argc) {
        out.valid = false;
        out.error = "--section needs a section name";
        return out;
      }
      const std::string names = argv[++i];
      size_t pos = 0;
      while (pos <= names.size()) {
        const size_t comma = names.find(',', pos);
        const std::string name =
            names.substr(pos, comma == std::string::npos ? comma : comma - pos);
        if (name.empty()) {
          out.valid = false;
          out.error = "empty section name";
          return out;
        }
        if (std::find(known.begin(), known.end(), name) == known.end()) {
          out.valid = false;
          out.error = "unknown section '" + name + "'";
          return out;
        }
        out.selected.push_back(name);
        if (comma == std::string::npos)
          break;
        pos = comma + 1;
      }
      out.all = false;
      continue;
    }
    out.valid = false;
    out.error = "unknown argument '" + arg + "'";
    return out;
  }
  return out;
}

inline void printSections(const std::vector<std::string> &known) {
  for (const std::string &name : known)
    std::printf("%s\n", name.c_str());
}

template <typename Fn>
inline void runSelectedSection(const SectionSelection &selection,
                               const char *name, Fn &&fn) {
  if (!selection.run(name))
    return;
  const auto start = std::chrono::steady_clock::now();
  fn();
  const auto stop = std::chrono::steady_clock::now();
  const double seconds = std::chrono::duration<double>(stop - start).count();
  std::printf("  [section %s] %.3f s\n", name, seconds);
}

} // namespace gausscode_test

#endif
