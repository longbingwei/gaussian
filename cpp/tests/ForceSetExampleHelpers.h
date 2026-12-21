#ifndef GAUSSCODE_TEST_FORCE_SET_EXAMPLE_HELPERS_H
#define GAUSSCODE_TEST_FORCE_SET_EXAMPLE_HELPERS_H

#include "TestHarness.h"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include <unistd.h>

namespace force_set_examples {

namespace fs = std::filesystem;

inline std::vector<std::vector<std::string>> readCsv(const fs::path &path) {
  std::ifstream in(path);
  std::vector<std::vector<std::string>> rows;
  std::string line;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    std::vector<std::string> fields;
    std::string field;
    bool quoted = false;
    for (size_t i = 0; i < line.size(); ++i) {
      const char c = line[i];
      if (quoted) {
        if (c == '"') {
          if (i + 1 < line.size() && line[i + 1] == '"') {
            field += '"';
            ++i;
          } else {
            quoted = false;
          }
        } else {
          field += c;
        }
      } else if (c == '"') {
        quoted = true;
      } else if (c == ',') {
        fields.push_back(field);
        field.clear();
      } else {
        field += c;
      }
    }
    fields.push_back(field);
    rows.push_back(fields);
  }
  return rows;
}

inline std::string readFirstLine(const fs::path &path) {
  std::ifstream in(path);
  std::string line;
  std::getline(in, line);
  return line;
}

inline int runForceSetExamples(const char *setName, int setNumber,
                               const char *testName) {
  struct Case {
    const char *system;
    const char *job;
    int csvRows;
  };
  const Case cases[] = {{"deuteron", "deuteron.job", 2},
                        {"triton", "triton.job", 1},
                        {"alpha", "alpha.job", 1},
                        {"n-alpha", "nalpha.job", 1},
                        {"a6", "a6.job", 1}};
  const fs::path source = fs::path(GAUSSCODE_SOURCE_DIR);
  std::error_code ec;
  fs::current_path(source, ec);
  CHECK(!ec);
  const fs::path dir = source / "examples" / "force-sets" / setName;
  const std::string tag = std::to_string((long long)getpid());
  for (const Case &c : cases) {
    const fs::path jobRel =
        fs::path("examples") / "force-sets" / setName / c.job;
    CHECK(fs::exists(source / jobRel));
    const fs::path csv = fs::temp_directory_path() /
                         ("gausscode_force_set_" + tag + "_" + c.job + ".csv");
    const fs::path rec = fs::temp_directory_path() /
                         ("gausscode_force_set_" + tag + "_" + c.job + ".rec");
    const std::string command = std::string("\"") + GAUSSCODE_BINARY +
                                "\" job \"" + jobRel.string() + "\" csv=\"" +
                                csv.string() + "\" record=\"" + rec.string() +
                                "\" > /dev/null 2>&1";
    const int rc = std::system(command.c_str());
    CHECK(rc == 0);
    if (rc == 0) {
      const auto rows = readCsv(csv);
      CHECK((int)rows.size() == c.csvRows + 1);
      if ((int)rows.size() == c.csvRows + 1) {
        CHECK(rows[0].size() == 47);
        for (int i = 1; i <= c.csvRows; ++i) {
          CHECK(rows[(size_t)i].size() == 47);
          CHECK(!rows[(size_t)i].empty() && rows[(size_t)i][0] == c.system);
          CHECK(rows[(size_t)i][41] == std::to_string(setNumber));
          CHECK(rows[(size_t)i][22].empty());
        }
        if (setNumber == 0 && c.csvRows == 2)
          CHECK(rows[1][1] == "1S0" && rows[2][1] == "3S1");
        if (setNumber == 1) {
          CHECK(rows[1][34] == "incremental");
          CHECK(rows[1][36].size() == 64);
          CHECK(rows[1][35].empty());
        }
      }
      const std::string r = readFirstLine(rec);
      CHECK(r.find(" force_set=" + std::to_string(setNumber) + " ") !=
            std::string::npos);
      CHECK(r.find(" status=ok") != std::string::npos);
      CHECK(r.find(" job=" + jobRel.string()) != std::string::npos);
      if (setNumber == 1) {
        CHECK(r.find(" nn_tables=w1:") != std::string::npos);
        CHECK(r.find(" w1_table_sha256=") != std::string::npos);
        CHECK(r.find(" h0_table_sha256=") != std::string::npos);
      }
      std::printf("  %s %s\n", setName, c.job);
    }
    fs::remove(csv);
    fs::remove(rec);
  }
  return gausscode_test::finish(testName);
}

} // namespace force_set_examples

#endif
