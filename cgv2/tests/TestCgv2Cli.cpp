// CG-v2 R179: thin `gausscode-cgv2` CLI (capabilities + run) tests.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <unistd.h>

#include "cgv2/StateExport.h"
#include "gausscode/Hash.h"

namespace fs = std::filesystem;
using namespace cgv2;
namespace gs = gausscode;

namespace {

int failures = 0;
void check(bool cond, const char *expr, int line) {
  if (!cond) {
    std::printf("FAIL %s:%d: %s\n", __FILE__, line, expr);
    ++failures;
  }
}
void checkClose(double got, double want, double tol, const char *expr,
                int line) {
  if (!(std::fabs(got - want) <= tol * std::max(1.0, std::fabs(want)))) {
    std::printf("FAIL %s:%d: %s: got %.12g want %.12g\n", __FILE__, line, expr,
                got, want);
    ++failures;
  }
}
#define CHECK(expr) check((expr), #expr, __LINE__)
#define CHECK_CLOSE(got, want, tol)                                            \
  checkClose((got), (want), (tol), #got, __LINE__)

std::string readAll(const fs::path &path) {
  std::ifstream in(path, std::ios::binary);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

std::vector<std::vector<std::string>> readCsv(const fs::path &path) {
  std::vector<std::vector<std::string>> rows;
  std::ifstream in(path);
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

int runCapture(const std::string &args, const fs::path &out,
               const fs::path &err, const fs::path &cwd = fs::path()) {
  const std::string bin = std::string("\"") + CGV2_BINARY + "\"";
  std::string cmd = bin + " " + args;
  if (!cwd.empty())
    cmd = "cd \"" + cwd.string() + "\" && " + cmd;
  cmd += " > \"" + out.string() + "\" 2> \"" + err.string() + "\"";
  return std::system(cmd.c_str());
}

struct Golden {
  const char *set;
  int A;
  int component;
};

std::string runArgs(const fs::path &root, const Golden &g, const fs::path &csv,
                    const fs::path &rec, const std::string &extra) {
  const std::string base = (root / "examples" / "force-sets").string();
  std::string args = "run --inventory \"" + base + "/" + g.set + "/" + g.set +
                     ".inv\" --basis \"" + base + "/fixtures/" +
                     (g.A == 2   ? "deuteron.txt"
                      : g.A == 3 ? "triton.txt"
                      : g.A == 4 ? "alpha.txt"
                      : g.A == 5 ? "nalpha.txt"
                                 : "a6.txt") +
                     "\" --force-set " + g.set;
  if (g.A == 2)
    args += " --no-w1-3nf --no-w1-4nf";
  if (g.A == 5 || g.A == 6)
    args += " --component " + std::to_string(g.component);
  args += " --csv \"" + csv.string() + "\" --record \"" + rec.string() + "\"";
  if (extra.size())
    args += " " + extra;
  return args;
}

} // namespace

int main() {
  const fs::path root = fs::path(CGV2_SOURCE_DIR);
  const fs::path dir =
      fs::temp_directory_path() /
      ("gausscode_cgv2_cli_" + std::to_string((long long)getpid()));
  fs::remove_all(dir);
  fs::create_directories(dir);
  const fs::path out = dir / "out.txt";
  const fs::path err = dir / "err.txt";
  const fs::path csv = dir / "out.csv";
  const fs::path rec = dir / "out.rec";
  const fs::path base = root / "examples" / "force-sets";

  // 1. capabilities: valid A=3 twoMT and rejected capability contexts.
  {
    const std::string args = "capabilities --inventory \"" +
                             (base / "set0" / "set0.inv").string() +
                             "\" --particles 3 --two-t 1 --two-mt 1";
    CHECK(runCapture(args, out, err) == 0);
    const std::string text = readAll(out);
    CHECK(text.find("force_set: 0\n") != std::string::npos);
    CHECK(text.find("capability: ok\n") != std::string::npos);
    CHECK(text.find("context: particles=3;orbitalL=0;clusterChannel=none;"
                    "twoMT=1;clusterComponent=none\n") != std::string::npos);
    CHECK(text.find("operator_character: rotation=scalar parity=even") !=
          std::string::npos);
    CHECK(runCapture("capabilities --inventory \"" +
                         (base / "set0" / "set0.inv").string() +
                         "\" --particles 3 --two-t 1 --two-mt 0",
                     out, err) != 0);
    CHECK(readAll(out).find("capability: cgv2 capability:") !=
          std::string::npos);
    CHECK(runCapture("capabilities --inventory \"" +
                         (base / "set0" / "set0.inv").string() +
                         "\" --particles 5",
                     out, err) != 0);
    CHECK(runCapture("capabilities --inventory \"" +
                         (base / "set0" / "set0.inv").string() +
                         "\" --particles 3 --force-set 1",
                     out, err) != 0);
  }

  // 2. run A=2 set0 (two channels): CSV matches golden rows + record.
  {
    const Golden g = {"set0", 2, 0};
    CHECK(runCapture(runArgs(root, g, csv, rec, ""), out, err) == 0);
    const auto rows = readCsv(csv);
    CHECK(rows.size() == 3 && rows[1].size() == 47 && rows[2].size() == 47);
    if (rows.size() == 3 && rows[1].size() == 47 && rows[2].size() == 47) {
      CHECK(rows[1][1] == "1S0" && rows[2][1] == "3S1");
      CHECK_CLOSE(std::stod(rows[1][8]), -1.732014014, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][9]), -4.810163734, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][12]), -1.679524070, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][14]), 1.977100308, 2e-5);
      CHECK_CLOSE(std::stod(rows[2][9]), -2.463045905, 2e-5);
      CHECK_CLOSE(std::stod(rows[2][12]), -0.456060129, 2e-5);
    }
    const std::string record = readAll(rec);
    CHECK(record.find("record: mode=cgv2 ") == 0);
    CHECK(record.find(" force_set=0 ") != std::string::npos);
    CHECK(record.find(" h0_model=su4-common ") != std::string::npos);
    CHECK(record.find(" parameter_set=example-set0-") != std::string::npos);
    CHECK(record.find(" status=ok\n") != std::string::npos);
  }

  // 3. run A=3 set0 with table output: CSV + golden row + provenance footer.
  {
    const Golden g = {"set0", 3, 0};
    CHECK(runCapture(runArgs(root, g, csv, rec, "--format table"), out, err) ==
          0);
    const auto rows = readCsv(csv);
    CHECK(rows.size() == 2 && rows[1].size() == 47);
    if (rows.size() == 2 && rows[1].size() == 47) {
      CHECK_CLOSE(std::stod(rows[1][8]), -10.586904882, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][9]), -10.078706963, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][12]), -0.186206450, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][14]), 2.075704272, 2e-5);
    }
    const std::string table = readAll(out);
    CHECK(table.find("e0_mev") != std::string::npos);
    CHECK(table.find("provenance: force_set=0 h0_model=su4-common") !=
          std::string::npos);
    // twoMT=+1 changes the charge radius (Z=2) and is recorded.
    const fs::path heCsv = dir / "he.csv";
    const fs::path heRec = dir / "he.rec";
    CHECK(runCapture(runArgs(root, g, heCsv, heRec, "--two-mt 1"), out, err) ==
          0);
    const auto heRows = readCsv(heCsv);
    CHECK(heRows.size() == 2 && heRows[1].size() == 47);
    if (rows.size() == 2 && heRows.size() == 2 && rows[1].size() == 47 &&
        heRows[1].size() == 47) {
      CHECK_CLOSE(std::stod(heRows[1][14]), std::stod(rows[1][14]), 1e-8);
      CHECK(std::fabs(std::stod(heRows[1][18]) - std::stod(rows[1][18])) >
            1e-3);
    }
    CHECK(readAll(heRec).find("twoMT=1") != std::string::npos);
  }

  // 4. run A=5 set1 component 1: golden row + record context.
  {
    const Golden g = {"set1", 5, 1};
    CHECK(runCapture(runArgs(root, g, csv, rec, ""), out, err) == 0);
    const auto rows = readCsv(csv);
    CHECK(rows.size() == 2 && rows[1].size() == 47);
    if (rows.size() == 2 && rows[1].size() == 47) {
      CHECK_CLOSE(std::stod(rows[1][8]), 104.509739913, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][9]), -21.274625156, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][12]), -0.000002415, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][14]), 1.574861905, 2e-5);
    }
    const std::string record = readAll(rec);
    CHECK(record.find(" force_set=1 ") != std::string::npos);
    CHECK(record.find(" parameter_set=example-set1-") != std::string::npos);
    CHECK(record.find(";clusterComponent=1 ") != std::string::npos);
  }

  // 5. run --state FILE: reference/psi1 export, labels and record pointer.
  {
    const fs::path state = dir / "state.txt";
    const fs::path stateRec = dir / "state.rec";
    const Golden g3 = {"set0", 3, 0};
    CHECK(runCapture(runArgs(root, g3, csv, stateRec,
                             "--two-mt 1 --state \"" + state.string() + "\""),
                     out, err) == 0);
    const std::string text = readAll(state);
    CHECK(text.rfind("gausscode-cgv2-state v3\n", 0) == 0);
    CHECK(text.find("twoMT 1\n") != std::string::npos);
    CHECK(text.find("clusterConvention -\n") != std::string::npos);
    const StateExport parsed = parseStateExportText(text);
    CHECK(stateExportText(parsed) == text);
    CHECK(parsed.psi1Dimension > 0);
    CHECK(parsed.context.particles == 3 && parsed.context.twoMT.has_value() &&
          *parsed.context.twoMT == 1);
    const auto rows = readCsv(csv);
    CHECK(rows.size() == 2 && rows[1].size() == 47);
    if (rows.size() == 2 && rows[1].size() == 47)
      CHECK(parsed.state.channel == rows[1][1]);
    const std::string record = readAll(stateRec);
    CHECK(record.find(" state_file=" + state.string() +
                      " state_sha256=" + gs::sha256Hex(text) +
                      " status=ok\n") != std::string::npos);
    // Cluster A=5 state carries cluster metadata.
    const fs::path naState = dir / "na_state.txt";
    const Golden g5 = {"set1", 5, 1};
    CHECK(runCapture(runArgs(root, g5, csv, rec,
                             "--state \"" + naState.string() + "\""),
                     out, err) == 0);
    const std::string naText = readAll(naState);
    CHECK(naText.rfind("gausscode-cgv2-state v3\n", 0) == 0);
    CHECK(naText.find("clusterComponent 1\n") != std::string::npos);
    CHECK(naText.find("clusterConvention Cluster.h\n") != std::string::npos);
    const StateExport naParsed = parseStateExportText(naText);
    CHECK(stateExportText(naParsed) == naText);
    CHECK(naParsed.context.particles == 5 &&
          naParsed.context.clusterComponent.has_value() &&
          *naParsed.context.clusterComponent == 1);
    // Multi-channel A=2 runs reject --state.
    const Golden g2 = {"set0", 2, 0};
    CHECK(runCapture(
              runArgs(root, g2, csv, rec,
                      "--state \"" + (dir / "bad_state.txt").string() + "\""),
              out, err) != 0);
    CHECK(readAll(err).find("single-channel") != std::string::npos);
  }

  // 6. Error exits: schema/capability/CLI errors name the problem.
  {
    CHECK(runCapture(
              "run --inventory \"" + (base / "set0" / "set0.inv").string() +
                  "\" --basis \"" +
                  (base / "fixtures" / "triton.txt").string() + "\" --two-mt 0",
              out, err) != 0);
    CHECK(readAll(err).find("twoMT") != std::string::npos);
    CHECK(runCapture("run --inventory \"" +
                         (base / "set0" / "set0.inv").string() +
                         "\" --basis \"" +
                         (base / "fixtures" / "nalpha.txt").string() +
                         "\" --component 9",
                     out, err) != 0);
    CHECK(readAll(err).find("clusterComponent") != std::string::npos);
    CHECK(runCapture("run --basis \"" +
                         (base / "fixtures" / "triton.txt").string() + "\"",
                     out, err) != 0);
    CHECK(readAll(err).find("--inventory") != std::string::npos);
    CHECK(runCapture("capabilities --inventory \"" +
                         (dir / "missing.inv").string() + "\" --particles 3",
                     out, err) != 0);
  }

  fs::remove_all(dir);
  if (failures == 0)
    std::printf("TestCgv2Cli: ok (0 failures)\n");
  else
    std::printf("TestCgv2Cli: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
