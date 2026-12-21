// Committed job-file examples: run every examples/jobs/*.job through the
// native `job` subcommand from the repository root, override outputs to
// temporary paths, and check that the solver writes a valid CSV row and a
// successful record.
#include "TestHarness.h"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <unistd.h>

namespace fs = std::filesystem;

namespace {

std::string readLine(const fs::path &path, int lineIndex) {
  std::ifstream in(path);
  std::string line;
  for (int i = 0; i <= lineIndex; ++i) {
    if (!std::getline(in, line))
      return "";
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
  }
  return line;
}

std::string firstField(const std::string &line) {
  const size_t comma = line.find(',');
  return comma == std::string::npos ? line : line.substr(0, comma);
}

} // namespace

int main() {
  struct JobCase {
    const char *file;
    const char *system;
  };
  const JobCase cases[] = {
      {"deuteron.job", "deuteron"},
      {"triton.job", "triton"},
      {"alpha.job", "alpha"},
      {"nalpha.job", "n-alpha"},
      {"a6.job", "a6"},
  };

  const fs::path source = fs::path(GAUSSCODE_SOURCE_DIR);
  const fs::path jobs = source / "examples" / "jobs";
  if (!fs::exists(source / "build" / "fixtures" / "deuteron_separable.txt")) {
    std::printf("TestExampleJobs: skipped (build/fixtures missing; run "
                "ExportFixtures)\n");
    return gausscode_test::finish("TestExampleJobs");
  }
  std::error_code ec;
  fs::current_path(source, ec);
  CHECK(!ec);

  const std::string tag = std::to_string((long long)getpid());
  for (const JobCase &c : cases) {
    const fs::path job = jobs / c.file;
    if (!fs::exists(job)) {
      CHECK(false);
      continue;
    }
    const fs::path csv =
        fs::temp_directory_path() /
        ("gausscode_example_job_" + tag + "_" + c.file + ".csv");
    const fs::path rec =
        fs::temp_directory_path() /
        ("gausscode_example_job_" + tag + "_" + c.file + ".rec");
    const std::string command = std::string("\"") + GAUSSCODE_BINARY +
                                "\" job \"" + job.string() + "\" csv=\"" +
                                csv.string() + "\" record=\"" + rec.string() +
                                "\" > /dev/null 2>&1";
    const int rc = std::system(command.c_str());
    CHECK(rc == 0);
    if (rc == 0) {
      const std::string header = readLine(csv, 0);
      const std::string row = readLine(csv, 1);
      CHECK(header.rfind("system,", 0) == 0);
      CHECK(!row.empty());
      CHECK(firstField(row) == c.system);
      const std::string record = readLine(rec, 0);
      CHECK(record.find("status=ok") != std::string::npos);
      CHECK(record.find("job=" + job.string()) != std::string::npos);
      std::printf("  example job %s: %s\n", c.file, c.system);
    }
    fs::remove(csv);
    fs::remove(rec);
  }

  return gausscode_test::finish("TestExampleJobs");
}
