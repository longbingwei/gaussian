// CG-v2 R179: thin `gausscode-cgv2` CLI (capabilities + run) tests. R181
// adds full-row parity against the cgv1 CLI, provenance record/column
// checks, stdout CSV and the option-rejection contract.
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

void writeText(const fs::path &path, const std::string &text) {
  std::ofstream out(path);
  out << text;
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

int runCapture(const std::string &binary, const std::string &args,
               const fs::path &out, const fs::path &err,
               const fs::path &cwd = fs::path()) {
  const std::string bin = std::string("\"") + binary + "\"";
  std::string cmd = bin + " " + args;
  if (!cwd.empty())
    cmd = "cd \"" + cwd.string() + "\" && " + cmd;
  cmd += " > \"" + out.string() + "\" 2> \"" + err.string() + "\"";
  return std::system(cmd.c_str());
}

// Value of a `key=value` token in the single-line record (space separated).
std::string recordField(const std::string &record, const std::string &key) {
  std::istringstream in(record);
  std::string token;
  const std::string prefix = key + "=";
  while (in >> token)
    if (token.rfind(prefix, 0) == 0)
      return token.substr(prefix.size());
  return "";
}

struct Golden {
  const char *set;
  int A;
  int component;
};

std::string fixturePath(const fs::path &base, int A) {
  return (base / "toy-bases" /
          (A == 2   ? "deuteron.txt"
           : A == 3 ? "triton.txt"
           : A == 4 ? "alpha.txt"
           : A == 5 ? "nalpha.txt"
                    : "a6.txt"))
      .string();
}

std::string inventoryPath(const fs::path &base, const char *set, int A) {
  const std::string name = A == 2   ? "deuteron.inv"
                           : A == 5 ? "nalpha.inv"
                           : A == 6 ? "a6.inv"
                                    : std::string(set) + ".inv";
  return (base / set / name).string();
}

std::string runArgs(const fs::path &root, const Golden &g, const fs::path &csv,
                    const fs::path &rec, const std::string &extra) {
  const fs::path base = root / "examples" / "force-sets";
  std::string args = "run --inventory \"" + inventoryPath(base, g.set, g.A) +
                     "\" --basis \"" + fixturePath(base, g.A) +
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

// Full 47-column row parity against the cgv1 force-set CLI for the same
// input (R181): catches lost provenance columns as well as numerics.
// Extra per-CLI arguments cover mode/option overlaps that have different
// spellings in the two front ends (R188: A=5 P-wave, --sector override).
void checkParity(const fs::path &root, const fs::path &dir, const char *set,
                 int A, int component,
                 const std::string &cgv1Extra = std::string(),
                 const std::string &cgv2Extra = std::string()) {
  const fs::path base = root / "examples" / "force-sets";
  const char *system = A == 2   ? "deuteron"
                       : A == 3 ? "triton"
                       : A == 4 ? "alpha"
                       : A == 5 ? "n-alpha"
                                : "a6";
  const fs::path gcsv = dir / "cgv1.csv";
  const fs::path ccsv = dir / "cgv2.csv";
  const fs::path out = dir / "out.txt";
  const fs::path err = dir / "err.txt";
  const std::string setStr(set);
  std::string common = "--inventory \"" + inventoryPath(base, set, A) +
                       "\" --basis \"" + fixturePath(base, A) +
                       "\" --force-set " + setStr;
  if (A == 2)
    common += " --no-w1-3nf --no-w1-4nf";
  std::string cgv1args =
      std::string(system) + " " + common + " --csv \"" + gcsv.string() + "\"";
  if (!cgv1Extra.empty())
    cgv1args += " " + cgv1Extra;
  CHECK(runCapture(CGV1_BINARY, cgv1args, out, err) == 0);
  std::string cgv2args = "run " + common;
  if (A == 5 || A == 6)
    cgv2args += " --component " + std::to_string(component);
  if (!cgv2Extra.empty())
    cgv2args += " " + cgv2Extra;
  cgv2args += " --csv \"" + ccsv.string() + "\"";
  CHECK(runCapture(CGV2_BINARY, cgv2args, out, err) == 0);
  const auto want = readCsv(gcsv);
  const auto got = readCsv(ccsv);
  CHECK(want.size() == got.size());
  CHECK(want == got);
  if (want != got && want.size() == got.size() && want.size() >= 2 &&
      want[1].size() == got[1].size()) {
    for (size_t k = 0; k < want[1].size(); ++k)
      if (want[1][k] != got[1][k])
        std::printf("  parity %s A=%d column %zu '%s': cgv1 '%s' cgv2 '%s'\n",
                    set, A, k, want[0][k].c_str(), want[1][k].c_str(),
                    got[1][k].c_str());
  }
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
  const std::string cgv2 = CGV2_BINARY;

  // 1. capabilities: valid A=3 twoMT (default ground-state twoT) and
  // rejected capability contexts.
  {
    const std::string args = "capabilities --inventory \"" +
                             (base / "set0" / "set0.inv").string() +
                             "\" --particles 3 --two-t 1 --two-mt 1";
    CHECK(runCapture(cgv2, args, out, err) == 0);
    const std::string text = readAll(out);
    CHECK(text.find("force_set: 0\n") != std::string::npos);
    CHECK(text.find("ordering: force_set=0; h0_model=su4-common;") !=
          std::string::npos);
    CHECK(text.find("capability: ok\n") != std::string::npos);
    CHECK(text.find("context: particles=3;orbitalL=0;clusterChannel=none;"
                    "twoMT=1;clusterComponent=none\n") != std::string::npos);
    CHECK(text.find("operator_character: rotation=scalar parity=even") !=
          std::string::npos);
    // Without --two-t the A=3 ground-state twice-T (1) is used.
    CHECK(runCapture(cgv2,
                     "capabilities --inventory \"" +
                         (base / "set0" / "set0.inv").string() +
                         "\" --particles 3 --two-mt 1",
                     out, err) == 0);
    CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
    CHECK(runCapture(cgv2,
                     "capabilities --inventory \"" +
                         (base / "set0" / "set0.inv").string() +
                         "\" --particles 3 --two-t 1 --two-mt 0",
                     out, err) != 0);
    CHECK(readAll(out).find("capability: cgv2 capability:") !=
          std::string::npos);
    CHECK(runCapture(cgv2,
                     "capabilities --inventory \"" +
                         (base / "set0" / "set0.inv").string() +
                         "\" --particles 5",
                     out, err) != 0);
    CHECK(runCapture(cgv2,
                     "capabilities --inventory \"" +
                         (base / "set0" / "set0.inv").string() +
                         "\" --particles 3 --force-set 1",
                     out, err) != 0);
    CHECK(runCapture(cgv2,
                     "capabilities --inventory \"" +
                         (base / "set0" / "set0.inv").string() +
                         "\" --basis \"" + fixturePath(base, 3) +
                         "\" --two-mt 1",
                     out, err) == 0);
    CHECK(runCapture(cgv2,
                     "capabilities --inventory \"" +
                         (base / "set0" / "set0.inv").string() +
                         "\" --particles 3 --orbital-l 1",
                     out, err) != 0);
  }

  // 2. run A=2 set0 (two channels): CSV matches golden rows, stdout CSV
  // matches the --csv file, and the record line is compact/complete.
  {
    const Golden g = {"set0", 2, 0};
    CHECK(runCapture(cgv2, runArgs(root, g, csv, rec, ""), out, err) == 0);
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
      CHECK(rows[1][34] == "" && rows[1][36] == ""); // no W1 table
      CHECK(rows[1][38] == "none" && rows[1][39] == "none");
      CHECK(rows[1][40] == "1");
    }
    // Default stdout is the 47-column CSV.
    const fs::path stdoutCsv = dir / "stdout.csv";
    CHECK(runCapture(cgv2,
                     "run --inventory \"" +
                         (base / "set0" / "deuteron.inv").string() +
                         "\" --basis \"" + fixturePath(base, 2) +
                         "\" --force-set 0 --no-w1-3nf --no-w1-4nf",
                     stdoutCsv, err) == 0);
    CHECK(readCsv(stdoutCsv) == rows);
    const std::string record = readAll(rec);
    CHECK(record.find("record: mode=cgv2 ") == 0);
    CHECK(record.find("; ") == std::string::npos);
    CHECK(recordField(record, "mode") == "cgv2");
    CHECK(recordField(record, "force_set") == "0");
    CHECK(recordField(record, "h0_model") == "su4-common");
    CHECK(recordField(record, "parameter_set") == "example-set0-deuteron");
    CHECK(recordField(record, "traps") == "0.5");
    CHECK(recordField(record, "levels") == "1");
    CHECK(recordField(record, "sector").empty());
    CHECK(recordField(record, "overlap_tolerance") == "1e-08");
    CHECK(recordField(record, "stop_at") == "W2");
    // A=2 disables the W1 3NF/4NF terms (--no-w1-3nf --no-w1-4nf).
    CHECK(recordField(record, "pair_observables") ==
          "h0:common:a=6.424212294744346,re=2.5688938135944013");
    CHECK(recordField(record, "pair_targets").empty());
    CHECK(recordField(record, "ordering") ==
          "force_set=0;h0_model=su4-common;iterated=nn-h0;"
          "w1=c1s0-w1,c3s1-w1,pair-w1;w2=none;3nf=none;4nf=none;"
          "iteration=W1-only");
    CHECK(recordField(record, "inventory_tables") == "none");
    CHECK(recordField(record, "reference_blocks") == "1");
    CHECK(recordField(record, "physconst").rfind("hbarC:", 0) == 0);
    CHECK(recordField(record, "status") == "ok");
    CHECK(!recordField(record, "code_version").empty());
    CHECK(!recordField(record, "code_commit").empty());
  }

  // 3. run A=3 set0 with table output: CSV + golden row + provenance footer,
  // sector/overlap record fields and the twoMT charge-radius difference.
  {
    const Golden g = {"set0", 3, 0};
    CHECK(runCapture(cgv2, runArgs(root, g, csv, rec, "--format table"), out,
                     err) == 0);
    const auto rows = readCsv(csv);
    CHECK(rows.size() == 2 && rows[1].size() == 47);
    if (rows.size() == 2 && rows[1].size() == 47) {
      CHECK_CLOSE(std::stod(rows[1][8]), -7.692873815, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][9]), -10.021776566, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][12]), -0.216670513, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][14]), 2.080383270, 2e-5);
    }
    const std::string table = readAll(out);
    CHECK(table.find("system: triton\n") != std::string::npos);
    CHECK(table.find("force set: 0 (su4-common, example-set0-triton)\n") !=
          std::string::npos);
    CHECK(table.find("trap hbar*omega0: 0.0 MeV\n") != std::string::npos);
    CHECK(table.find("stop level: W2\n") != std::string::npos);
    CHECK(table.find("many-body inventory:\n") != std::string::npos);
    CHECK(table.find("  H0  3NF  3nf-h0  kappa=1.0 fm^-2  "
                     "g=12.1012896718457 MeV\n") != std::string::npos);
    CHECK(table.find("           source=fit-B3H-8.4818MeV\n") !=
          std::string::npos);
    CHECK(table.find("  W1  3NF  3nf-w1  kappa=2.0 fm^-2  "
                     "g=-4.0 MeV\n") != std::string::npos);
    CHECK(table.find("  W1  4NF  4nf-w1  kappa=1.2 fm^-2  "
                     "g=1.5 MeV\n") != std::string::npos);
    CHECK(table.find("channel: A=3 L=0 2S+1=2 J=1/2 T=1/2 parity=+\n") !=
          std::string::npos);
    CHECK(table.find("E0") != std::string::npos);
    CHECK(table.find("g_s = g_t = -17.0 MeV, R = 2.0 fm\n") !=
          std::string::npos);
    CHECK(
        table.find("a = 6.424212294744346 fm, r_e = 2.5688938135944013 fm\n") !=
        std::string::npos);
    CHECK(table.find("provenance: force_set=0 h0_model=su4-common\n") !=
          std::string::npos);
    CHECK(table.find("e0_mev") == std::string::npos);
    CHECK(runCapture(cgv2, runArgs(root, g, csv, rec, "--format wide"), out,
                     err) == 0);
    const std::string wide = readAll(out);
    CHECK(wide.find("e0_mev") != std::string::npos);
    CHECK(wide.find("provenance: force_set=0 h0_model=su4-common") !=
          std::string::npos);
    const std::string record = readAll(rec);
    CHECK(record.find("; ") == std::string::npos);
    CHECK(recordField(record, "sector") == "0,1,1,1,1");
    CHECK(recordField(record, "traps") == "0.0");
    CHECK(recordField(record, "context") ==
          "particles=3;orbitalL=0;clusterChannel=none;twoMT=none;"
          "clusterComponent=none");
    // twoMT=+1 changes the charge radius (Z=2) and is recorded.
    const fs::path heCsv = dir / "he.csv";
    const fs::path heRec = dir / "he.rec";
    CHECK(runCapture(cgv2, runArgs(root, g, heCsv, heRec, "--two-mt 1"), out,
                     err) == 0);
    const auto heRows = readCsv(heCsv);
    CHECK(heRows.size() == 2 && heRows[1].size() == 47);
    if (rows.size() == 2 && heRows.size() == 2 && rows[1].size() == 47 &&
        heRows[1].size() == 47) {
      CHECK_CLOSE(std::stod(heRows[1][14]), std::stod(rows[1][14]), 1e-8);
      CHECK(std::fabs(std::stod(heRows[1][18]) - std::stod(rows[1][18])) >
            1e-3);
    }
    CHECK(recordField(readAll(heRec), "context").find("twoMT=1") !=
          std::string::npos);
    // --trap overrides the fixture trap and is recorded.
    const fs::path trapCsv = dir / "trap.csv";
    const fs::path trapRec = dir / "trap.rec";
    CHECK(runCapture(cgv2, runArgs(root, g, trapCsv, trapRec, "--trap 5.0"),
                     out, err) == 0);
    const auto trapRows = readCsv(trapCsv);
    CHECK(trapRows.size() == 2 && trapRows[1].size() == 47);
    if (trapRows.size() == 2 && trapRows[1].size() == 47) {
      CHECK_CLOSE(std::stod(trapRows[1][2]), 5.0, 1e-12);
      CHECK(std::fabs(std::stod(trapRows[1][8]) - std::stod(rows[1][8])) >
            1e-3);
    }
    CHECK(recordField(readAll(trapRec), "traps") == "5.0");
    // R238: named sector syntax is equivalent to the legacy tuple.
    const fs::path namedSectorJob = dir / "named_sector.job";
    writeText(namedSectorJob,
              "system = triton\n"
              "basis = examples/force-sets/toy-bases/triton.txt\n"
              "inventory = examples/force-sets/set0/set0.inv\n"
              "force_set = 0\nomega0 = 0.0\nlevels = 1\n"
              "sector = L=0, S=1/2, J=1/2, T=1/2, parity=+\n");
    CHECK(runCapture(cgv2, "job \"" + namedSectorJob.string() + "\" --check",
                     out, err, root) == 0);
    CHECK(runCapture(cgv2,
                     "capabilities --inventory \"" +
                         (base / "set0" / "set0.inv").string() +
                         "\" --basis \"" + fixturePath(base, 3) +
                         "\" --force-set 0 --sector "
                         "\"L=0, S=1/2, J=1/2, T=1/2, parity=+\"",
                     out, err, root) == 0);
    CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
    // R188: an explicit --sector override changes the sector label and is
    // recorded in the record line.
    const fs::path secCsv = dir / "sector.csv";
    const fs::path secRec = dir / "sector.rec";
    CHECK(runCapture(cgv2,
                     runArgs(root, g, secCsv, secRec, "--sector 0,3,3,3,1"),
                     out, err) == 0);
    CHECK(recordField(readAll(secRec), "sector") == "0,3,3,3,1");
    const auto secRows = readCsv(secCsv);
    CHECK(secRows.size() == 2 && secRows[1].size() == 47);
    if (secRows.size() == 2 && secRows[1].size() == 47)
      CHECK(secRows[1][1].find("T=3/2") != std::string::npos);
  }

  // 4. run A=5 set1 component 1: golden row, table provenance columns and
  // record fields.
  {
    const Golden g = {"set1", 5, 1};
    CHECK(runCapture(cgv2, runArgs(root, g, csv, rec, ""), out, err) == 0);
    const auto rows = readCsv(csv);
    CHECK(rows.size() == 2 && rows[1].size() == 47);
    if (rows.size() == 2 && rows[1].size() == 47) {
      CHECK_CLOSE(std::stod(rows[1][8]), 68.99391417244276, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][9]), -94.03848560903879, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][12]), -1.5325275800916503e-07, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][14]), 1.5748618668978756, 2e-5);
      CHECK(rows[1][34] == "incremental");
      CHECK(rows[1][36].size() == 64);
      CHECK(rows[1][38] == "1S0,3S1");
      CHECK(rows[1][39] == "none");
    }
    const std::string record = readAll(rec);
    CHECK(record.find("; ") == std::string::npos);
    CHECK(recordField(record, "force_set") == "1");
    CHECK(recordField(record, "parameter_set") == "example-set1-nalpha");
    CHECK(recordField(record, "pieces") == "incremental");
    CHECK(recordField(record, "w1_table_sha256").size() == 64);
    CHECK(recordField(record, "consumed_blocks") == "1S0,3S1");
    CHECK(recordField(record, "ignored_blocks") == "none");
    CHECK(recordField(record, "inventory_tables") ==
          "table-w1:" + recordField(record, "w1_table_sha256"));
    CHECK(recordField(record, "context").find(";clusterComponent=1") !=
          std::string::npos);
    // W1 many-body override (--term-w1) replaces the W1 3NF/4NF terms.
    const fs::path ovCsv = dir / "override.csv";
    const fs::path ovRec = dir / "override.rec";
    const Golden g2 = {"set0", 2, 0};
    CHECK(runCapture(cgv2,
                     runArgs(root, g2, ovCsv, ovRec,
                             "--term-w1 3,2.0,-5.0 --term-w1 4,1.2,1.5"),
                     out, err) == 0);
    CHECK(readCsv(ovCsv).size() == 3);
    CHECK(readAll(ovRec).find("record: mode=cgv2 ") == 0);
  }

  // 5. run --state FILE: reference/psi1 export, labels and record pointer.
  {
    const fs::path state = dir / "state.txt";
    const fs::path stateRec = dir / "state.rec";
    const Golden g3 = {"set0", 3, 0};
    CHECK(runCapture(cgv2,
                     runArgs(root, g3, csv, stateRec,
                             "--two-mt 1 --state \"" + state.string() + "\""),
                     out, err) == 0);
    const std::string text = readAll(state);
    CHECK(text.rfind("gausscode-cgv2-state v3\n", 0) == 0);
    CHECK(text.find("twoMT 1\n") != std::string::npos);
    CHECK(text.find("clusterConvention -\n") != std::string::npos);
    CHECK(text.find("permutationConvention explicit-sector\n") !=
          std::string::npos);
    CHECK(text.find("spinIsospinConvention highest-weight\n") !=
          std::string::npos);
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
    CHECK(record.find("; ") == std::string::npos);
    CHECK(recordField(record, "state_file") == state.string());
    CHECK(recordField(record, "state_sha256") == gs::sha256Hex(text));
    CHECK(recordField(record, "status") == "ok");
    // Cluster A=5 state carries cluster metadata.
    const fs::path naState = dir / "na_state.txt";
    const Golden g5 = {"set1", 5, 1};
    CHECK(runCapture(cgv2,
                     runArgs(root, g5, csv, rec,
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
              cgv2,
              runArgs(root, g2, csv, rec,
                      "--state \"" + (dir / "bad_state.txt").string() + "\""),
              out, err) != 0);
    CHECK(readAll(err).find("single-channel") != std::string::npos);
  }

  // 5b. --stop-at H0|W1|W2 (R189): stop levels and state-export mode.
  {
    const Golden g = {"set0", 3, 0};
    const fs::path fullCsv = dir / "stop_full.csv";
    const fs::path fullRec = dir / "stop_full.rec";
    CHECK(runCapture(cgv2, runArgs(root, g, fullCsv, fullRec, ""), out, err) ==
          0);
    const auto full = readCsv(fullCsv);
    CHECK(full.size() == 2 && full[1].size() == 47);
    const fs::path h0Csv = dir / "stop_h0.csv";
    const fs::path h0Rec = dir / "stop_h0.rec";
    CHECK(runCapture(cgv2, runArgs(root, g, h0Csv, h0Rec, "--stop-at H0"), out,
                     err) == 0);
    const auto h0 = readCsv(h0Csv);
    CHECK(h0.size() == 2 && h0[1].size() == 47);
    if (full.size() == 2 && full[1].size() == 47 && h0.size() == 2 &&
        h0[1].size() == 47) {
      CHECK_CLOSE(std::stod(h0[1][8]), std::stod(full[1][8]), 1e-12);
      CHECK(std::stod(h0[1][9]) == 0.0);
      CHECK(std::stod(h0[1][12]) == 0.0);
      CHECK_CLOSE(std::stod(h0[1][13]), std::stod(h0[1][8]), 1e-12);
      CHECK(h0[1][7] == "0");
      CHECK(std::stod(h0[1][15]) == 0.0);
      CHECK(std::stod(h0[1][17]) == 0.0);
      CHECK(std::stod(h0[1][19]) == 0.0);
    }
    CHECK(recordField(readAll(h0Rec), "stop_at") == "H0");
    const fs::path w1Csv = dir / "stop_w1.csv";
    const fs::path w1Rec = dir / "stop_w1.rec";
    CHECK(runCapture(cgv2, runArgs(root, g, w1Csv, w1Rec, "--stop-at W1"), out,
                     err) == 0);
    const auto w1 = readCsv(w1Csv);
    CHECK(w1.size() == 2 && w1[1].size() == 47);
    if (full.size() == 2 && full[1].size() == 47 && w1.size() == 2 &&
        w1[1].size() == 47) {
      CHECK_CLOSE(std::stod(w1[1][8]), std::stod(full[1][8]), 1e-12);
      CHECK_CLOSE(std::stod(w1[1][9]), std::stod(full[1][9]), 1e-12);
      CHECK(std::stod(w1[1][10]) == 0.0 && std::stod(w1[1][11]) == 0.0 &&
            std::stod(w1[1][12]) == 0.0);
      CHECK_CLOSE(std::stod(w1[1][13]),
                  std::stod(full[1][8]) + std::stod(full[1][9]), 1e-9);
      CHECK(w1[1][7] == full[1][7]);
      CHECK_CLOSE(std::stod(w1[1][15]), std::stod(full[1][15]), 1e-12);
      CHECK_CLOSE(std::stod(w1[1][17]), std::stod(full[1][17]), 1e-12);
      CHECK_CLOSE(std::stod(w1[1][19]), std::stod(full[1][19]), 1e-12);
    }
    CHECK(recordField(readAll(w1Rec), "stop_at") == "W1");
    CHECK(recordField(readAll(fullRec), "stop_at") == "W2");
    // --state: H0 stop exports the reference only (v2, no psi1); W1 keeps
    // the first-order v3 state.
    const fs::path h0State = dir / "stop_h0.state";
    const fs::path h0StateCsv = dir / "stop_h0_state.csv";
    const fs::path h0StateRec = dir / "stop_h0_state.rec";
    CHECK(
        runCapture(cgv2,
                   runArgs(root, g, h0StateCsv, h0StateRec,
                           "--stop-at H0 --state \"" + h0State.string() + "\""),
                   out, err) == 0);
    const std::string h0Text = readAll(h0State);
    CHECK(h0Text.rfind("gausscode-cgv2-state v2\n", 0) == 0);
    CHECK(h0Text.find("psi1_dimension") == std::string::npos);
    CHECK(parseStateExportText(h0Text).psi1Dimension == 0);
    const fs::path w1State = dir / "stop_w1.state";
    const fs::path w1StateCsv = dir / "stop_w1_state.csv";
    const fs::path w1StateRec = dir / "stop_w1_state.rec";
    CHECK(
        runCapture(cgv2,
                   runArgs(root, g, w1StateCsv, w1StateRec,
                           "--stop-at W1 --state \"" + w1State.string() + "\""),
                   out, err) == 0);
    const std::string w1Text = readAll(w1State);
    CHECK(w1Text.rfind("gausscode-cgv2-state v3\n", 0) == 0);
    CHECK(parseStateExportText(w1Text).psi1Dimension > 0);
  }

  // 6. Full-row parity against the cgv1 force-set CLI for all systems/sets
  // (R181), including the table-driven Set 1 provenance columns.
  checkParity(root, dir, "set1", 2, 0);
  checkParity(root, dir, "set0", 3, 0);
  checkParity(root, dir, "set1", 4, 0);
  checkParity(root, dir, "set2", 5, 1);
  checkParity(root, dir, "set0", 6, 0);
  // R188: A=5 P-wave parity (cgv1 --channel P, cgv2 --orbital-l 1) and an
  // explicit A=3 --sector override parity.
  checkParity(root, dir, "set0", 5, 1, "--channel P", "--orbital-l 1");
  checkParity(root, dir, "set0", 3, 0, "--sector 0,3,3,3,1",
              "--sector 0,3,3,3,1");

  // 6b. Native job command (R190): committed-job parity, --check
  // preflight, key/flag equivalence, overrides/precedence and rejections.
  {
    // All 15 committed force-set jobs run directly with cgv2: job CSV
    // matches cgv1 job and --check passes without extra component
    // overrides; A=5/6 jobs carry component=0 in the job file.
    const char *systems[] = {"deuteron", "triton", "alpha", "nalpha", "a6"};
    for (const char *set : {"set0", "set1", "set2"}) {
      for (const char *sys : systems) {
        const std::string rel =
            std::string("examples/force-sets/") + set + "/" + sys + ".job";
        const fs::path gcsv = dir / "job_cgv1.csv";
        const fs::path ccsv = dir / "job_cgv2.csv";
        const fs::path crec = dir / "job_cgv2.rec";
        CHECK(runCapture(CGV1_BINARY,
                         "job \"" + rel + "\" csv=\"" + gcsv.string() + "\"",
                         out, err, root) == 0);
        CHECK(runCapture(cgv2,
                         "job \"" + rel + "\" csv=\"" + ccsv.string() +
                             "\" record=\"" + crec.string() + "\"",
                         out, err, root) == 0);
        CHECK(readCsv(gcsv) == readCsv(ccsv));
        CHECK(recordField(readAll(crec), "job") == rel);
        CHECK(runCapture(cgv2, "job \"" + rel + "\" --check", out, err, root) ==
              0);
        CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
      }
    }
    CHECK(runCapture(cgv2, "job \"examples/force-sets/set0/a6.job\" --explain",
                     out, err, root) == 0);
    CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
    // R243/R244: committed realistic A=2 and A=3 example jobs and bases.
    struct RealisticCase {
      const char *job;
      const char *basis320;
      const char *sector;
      const char *twoMt;
    };
    const RealisticCase realisticCases[] = {
        {"examples/force-sets/realistic/triton_l0_320.job",
         "examples/force-sets/bases/triton.txt",
         "L=0, S=1/2, J=1/2, T=1/2, parity=+", "-1"},
        {"examples/force-sets/realistic/triton_l0_640.job",
         "examples/force-sets/bases/triton.txt",
         "L=0, S=1/2, J=1/2, T=1/2, parity=+", "-1"},
        {"examples/force-sets/realistic/triton_l1_640.job",
         "examples/force-sets/bases/triton_l1_320.txt",
         "L=1, S=1/2, J=3/2, T=3/2, parity=-", "-3"},
        {"examples/force-sets/realistic/triton_l2_640.job",
         "examples/force-sets/bases/triton_l2_320.txt",
         "L=2, S=1/2, J=3/2, T=1/2, parity=+", "-1"}};
    for (const RealisticCase &rc : realisticCases) {
      const std::string job = std::string("job \"") + rc.job + "\"";
      CHECK(runCapture(cgv2, job + " --check", out, err, root) == 0);
      CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
      CHECK(runCapture(cgv2, job + " basis=\"" + rc.basis320 + "\" --check",
                       out, err, root) == 0);
      CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
      CHECK(runCapture(cgv2, job + " --explain", out, err, root) == 0);
      const std::string explanation = readAll(out);
      CHECK(explanation.find(std::string("sector: ") + rc.sector +
                             " (job)\n") != std::string::npos);
      CHECK(explanation.find(std::string("two_mt: ") + rc.twoMt + "\n") !=
            std::string::npos);
      CHECK(explanation.find("capability: ok\n") != std::string::npos);
    }
    const std::string deuteronJob =
        "job \"examples/force-sets/realistic/deuteron_160.job\"";
    CHECK(runCapture(cgv2, deuteronJob + " --check", out, err, root) == 0);
    CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
    CHECK(runCapture(cgv2, deuteronJob + " --explain", out, err, root) == 0);
    const std::string deuteronExplanation = readAll(out);
    CHECK(deuteronExplanation.find("sector: none\n") != std::string::npos);
    CHECK(deuteronExplanation.find("two_mt: none\n") != std::string::npos);
    CHECK(deuteronExplanation.find("capability: ok\n") != std::string::npos);
    // R245: committed realistic A=4 alpha L=0/L=1/L=2 jobs and 160/320/640
    // bases.
    struct AlphaCase {
      const char *job;
      const char *bases[3];
      const char *sector;
    };
    const AlphaCase alphaCases[] = {
        {"examples/force-sets/realistic/alpha_l0_640.job",
         {"examples/force-sets/bases/alpha_160.txt",
          "examples/force-sets/bases/alpha_320.txt",
          "examples/force-sets/bases/alpha_640.txt"},
         "L=0, S=0, J=0, T=0, parity=+"},
        {"examples/force-sets/realistic/alpha_l1_640.job",
         {"examples/force-sets/bases/alpha_l1_160.txt",
          "examples/force-sets/bases/alpha_l1_320.txt",
          "examples/force-sets/bases/alpha_l1_640.txt"},
         "L=1, S=0, J=1, T=0, parity=-"},
        {"examples/force-sets/realistic/alpha_l2_640.job",
         {"examples/force-sets/bases/alpha_l2_160.txt",
          "examples/force-sets/bases/alpha_l2_320.txt",
          "examples/force-sets/bases/alpha_l2_640.txt"},
         "L=2, S=0, J=2, T=0, parity=+"}};
    for (const AlphaCase &ac : alphaCases) {
      const std::string job = std::string("job \"") + ac.job + "\"";
      CHECK(runCapture(cgv2, job + " --check", out, err, root) == 0);
      CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
      CHECK(runCapture(cgv2, job + " --explain", out, err, root) == 0);
      const std::string explanation = readAll(out);
      CHECK(explanation.find(std::string("sector: ") + ac.sector +
                             " (job)\n") != std::string::npos);
      CHECK(explanation.find("two_mt: 0\n") != std::string::npos);
      CHECK(explanation.find("capability: ok\n") != std::string::npos);
      for (const char *basis : ac.bases) {
        CHECK(runCapture(cgv2, job + " basis=\"" + basis + "\" --check", out,
                         err, root) == 0);
        CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
      }
    }

    // --check equals capabilities for the same options (and run flag mode
    // also records job=-).
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --check",
                     out, err, root) == 0);
    const std::string checkText = readAll(out);
    CHECK(runCapture(cgv2,
                     "capabilities --inventory \"" +
                         (base / "set0" / "deuteron.inv").string() +
                         "\" --basis \"" + fixturePath(base, 2) +
                         "\" --force-set 0 --no-w1-3nf --no-w1-4nf",
                     out, err) == 0);
    CHECK(checkText == readAll(out));
    CHECK(runCapture(cgv2, runArgs(root, {"set0", 2, 0}, csv, rec, ""), out,
                     err) == 0);
    CHECK(recordField(readAll(rec), "job") == "-");

    // --check writes nothing even when output/state keys are present and
    // ignores format=table.
    const fs::path checkCsv = dir / "check.csv";
    const fs::path checkRec = dir / "check.rec";
    const fs::path checkState = dir / "check.state";
    CHECK(runCapture(
              cgv2,
              "job \"examples/force-sets/set0/triton.job\" --check csv=\"" +
                  checkCsv.string() + "\" record=\"" + checkRec.string() +
                  "\" state=\"" + checkState.string() + "\" --format table",
              out, err, root) == 0);
    CHECK(!fs::exists(checkCsv) && !fs::exists(checkRec) &&
          !fs::exists(checkState));
    CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
    CHECK(readAll(out).find("system,channel") == std::string::npos);

    // --check validates the adapter/materialization, not only the
    // capabilities table, and validates state like run.
    const fs::path badFx = dir / "bad_deuteron.txt";
    {
      std::string text = readAll(base / "toy-bases" / "deuteron.txt");
      const std::string good = "kernel_force spin-local 2.0 0.0 0.0";
      const size_t pos = text.find(good);
      CHECK(pos != std::string::npos);
      if (pos != std::string::npos)
        text.replace(pos, good.size(), "kernel_force spin-local 2.0 -5.0 0.0");
      writeText(badFx, text);
    }
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set2/deuteron.job\" basis=\"" +
                         badFx.string() + "\" --check",
                     out, err, root) != 0);
    CHECK(readAll(out).find("capability: materializeForceSet") !=
          std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --check "
                     "state=\"" +
                         (dir / "bad.state").string() + "\"",
                     out, err, root) != 0);
    CHECK(readAll(err).find("single-channel") != std::string::npos);
    CHECK(!fs::exists(dir / "bad.state"));

    // Key/flag equivalence: job keys produce the same CSV as the flags.
    auto checkJobFlags = [&](const char *jobRel,
                             const std::string &jobOverrides,
                             const std::string &runArgsText) {
      const fs::path a = dir / "key_job.csv";
      const fs::path b = dir / "key_flag.csv";
      CHECK(runCapture(cgv2,
                       "job \"" + std::string(jobRel) + "\" " + jobOverrides +
                           " csv=\"" + a.string() + "\"",
                       out, err, root) == 0);
      CHECK(runCapture(cgv2, runArgsText + " --csv \"" + b.string() + "\"", out,
                       err) == 0);
      CHECK(readCsv(a) == readCsv(b));
    };
    const std::string inv0 =
        "\"" + (base / "set0" / "set0.inv").string() + "\"";
    const std::string inv1 =
        "\"" + (base / "set1" / "set1.inv").string() + "\"";
    const std::string invNalpha =
        "\"" + (base / "set0" / "nalpha.inv").string() + "\"";
    const std::string fx3 = "\"" + fixturePath(base, 3) + "\"";
    const std::string fx5 = "\"" + fixturePath(base, 5) + "\"";
    checkJobFlags("examples/force-sets/set0/triton.job",
                  "stop_at=W1 overlap_tolerance=1e-6",
                  "run --inventory " + inv0 + " --basis " + fx3 +
                      " --force-set 0 --stop-at W1 --overlap-tolerance 1e-6");
    checkJobFlags("examples/force-sets/set0/triton.job",
                  "sector=0,3,3,3,1 two_mt=1",
                  "run --inventory " + inv0 + " --basis " + fx3 +
                      " --force-set 0 --sector 0,3,3,3,1 --two-mt 1");
    checkJobFlags("examples/force-sets/set0/triton.job", "omega0=2.0",
                  "run --inventory " + inv0 + " --basis " + fx3 +
                      " --force-set 0 --trap 2.0");
    checkJobFlags("examples/force-sets/set0/triton.job",
                  "term=3,2.5,-5.5 4,1.3,2.5 no_h0_3nf=yes "
                  "no_h0_4nf=yes",
                  "run --inventory " + inv0 + " --basis " + fx3 +
                      " --force-set 0 --term 3,2.5,-5.5 --term 4,1.3,2.5 "
                      "--no-h0-3nf --no-h0-4nf");
    checkJobFlags(
        "examples/force-sets/set0/triton.job",
        "\"term_w1=3,2.0,-5.0 4,1.2,1.5\"",
        "run --inventory " + inv0 + " --basis " + fx3 +
            " --force-set 0 --term-w1 3,2.0,-5.0 --term-w1 4,1.2,1.5");
    checkJobFlags("examples/force-sets/set0/triton.job",
                  "\"term=3,2.0,-5.0 4,1.2,1.5\"",
                  "run --inventory " + inv0 + " --basis " + fx3 +
                      " --force-set 0 --term 3,2.0,-5.0 --term 4,1.2,1.5");
    const std::string nnW1 =
        "\"" + (base / "set1" / "nn_w1.txt").string() + "\"";
    checkJobFlags("examples/force-sets/set1/triton.job", "nn_table_w1=" + nnW1,
                  "run --inventory " + inv1 + " --basis " + fx3 +
                      " --force-set 1 --nn-table-w1 " + nnW1);
    checkJobFlags("examples/force-sets/set0/nalpha.job",
                  "component=1 orbital_l=1",
                  "run --inventory " + invNalpha + " --basis " + fx5 +
                      " --force-set 0 --trap 20.0 --component 1 --orbital-l 1");
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/nalpha.job\" component=1 "
                     "channel=SD",
                     out, err, root) == 0);
    CHECK(readAll(out).find("A=5 cluster SD") != std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/triton.job\" --check "
                     "particles=3",
                     out, err, root) == 0);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/triton.job\" --check "
                     "particles=4",
                     out, err, root) != 0);
    CHECK(readAll(err).find("does not match the fixture") != std::string::npos);

    // state job key equals --state.
    const fs::path stateJob = dir / "state_job.state";
    const fs::path stateFlag = dir / "state_flag.state";
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/triton.job\" state=\"" +
                         stateJob.string() + "\"",
                     out, err, root) == 0);
    CHECK(runCapture(cgv2,
                     "run --inventory " + inv0 + " --basis " + fx3 +
                         " --force-set 0 --state \"" + stateFlag.string() +
                         "\"",
                     out, err) == 0);
    CHECK(readAll(stateJob) == readAll(stateFlag));

    // Overrides beat the file; --format beats both; format=table with a
    // job key override.
    const fs::path ovCsv = dir / "job_ov.csv";
    const fs::path ovRec = dir / "job_ov.rec";
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" omega0=2.0"
                     " csv=\"" +
                         ovCsv.string() + "\" record=\"" + ovRec.string() +
                         "\"",
                     out, err, root) == 0);
    CHECK(recordField(readAll(ovRec), "traps") == "2.0");
    CHECK(recordField(readAll(ovRec), "job") ==
          "examples/force-sets/set0/deuteron.job");
    const auto ovRows = readCsv(ovCsv);
    CHECK(ovRows.size() == 3 && ovRows[1].size() == 47 &&
          std::stod(ovRows[1][2]) == 2.0);
    const fs::path fmtJob = dir / "fmt.job";
    writeText(fmtJob, "system = deuteron\n"
                      "basis = examples/force-sets/toy-bases/deuteron.txt\n"
                      "inventory = examples/force-sets/set0/deuteron.inv\n"
                      "force_set = 0\nomega0 = 0.5\nlevels = 1\n"
                      "no_w1_3nf = yes\nno_w1_4nf = yes\nformat = table\n");
    CHECK(runCapture(cgv2, "job \"" + fmtJob.string() + "\"", out, err, root) ==
          0);
    CHECK(readAll(out).find("system: deuteron\n") != std::string::npos);
    CHECK(readAll(out).find("E0") != std::string::npos);
    CHECK(readAll(out).find("e0_mev") == std::string::npos);
    CHECK(runCapture(cgv2, "job \"" + fmtJob.string() + "\" format=wide", out,
                     err, root) == 0);
    CHECK(readAll(out).find("e0_mev") != std::string::npos);
    CHECK(runCapture(cgv2, "job \"" + fmtJob.string() + "\" --format wide", out,
                     err, root) == 0);
    CHECK(readAll(out).find("e0_mev") != std::string::npos);
    CHECK(runCapture(cgv2, "job \"" + fmtJob.string() + "\" --format csv", out,
                     err, root) == 0);
    CHECK(readAll(out).rfind("system,channel,", 0) == 0);
    CHECK(runCapture(cgv2, "job \"" + fmtJob.string() + "\" format=csv", out,
                     err, root) == 0);
    CHECK(readAll(out).rfind("system,channel,", 0) == 0);
    CHECK(runCapture(
              cgv2, "job \"" + fmtJob.string() + "\" format=table --format csv",
              out, err, root) == 0);
    CHECK(readAll(out).rfind("system,channel,", 0) == 0);
    CHECK(
        runCapture(cgv2,
                   "job \"" + fmtJob.string() + "\" format=wide --format table",
                   out, err, root) == 0);
    CHECK(readAll(out).find("E0") != std::string::npos);
    CHECK(readAll(out).find("e0_mev") == std::string::npos);
    CHECK(runCapture(cgv2, "job \"" + fmtJob.string() + "\" --format bogus",
                     out, err, root) != 0);
    CHECK(readAll(err).find("--format expects csv, table or wide") !=
          std::string::npos);

    // Rejections: unknown/cgv1-only/constant/two_t keys, levels, omega0
    // list, system mismatch, missing keys/file.
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --check "
                     "bogus=1",
                     out, err, root) != 0);
    CHECK(readAll(err).find("unknown job key 'bogus'") != std::string::npos);
    CHECK(readAll(err).find("known keys:") != std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --check "
                     "iterate_tensor=yes",
                     out, err, root) != 0);
    CHECK(readAll(err).find("unknown job key 'iterate_tensor'") !=
          std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --check "
                     "mN=940",
                     out, err, root) != 0);
    CHECK(readAll(err).find("fixture supplies physconst") != std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --check "
                     "two_t=1",
                     out, err, root) != 0);
    CHECK(readAll(err).find("two_t") != std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --check "
                     "levels=2",
                     out, err, root) != 0);
    CHECK(readAll(err).find("must be 1") != std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --check "
                     "\"omega0=1 2\"",
                     out, err, root) != 0);
    CHECK(readAll(err).find("single value") != std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --check "
                     "trap=1.0",
                     out, err, root) != 0);
    CHECK(readAll(err).find("unknown job key 'trap'") != std::string::npos);
    CHECK(readAll(err).find("did you mean 'omega0'") != std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --check "
                     "stop=W1",
                     out, err, root) != 0);
    CHECK(readAll(err).find("did you mean 'stop_at'") != std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --check "
                     "stop_at=bad",
                     out, err, root) != 0);
    CHECK(readAll(err).find("expects H0, W1 or W2") != std::string::npos);

    // R226: force-set job template, key metadata, and --explain.
    {
      const fs::path tmpl = dir / "r226_triton.job";
      CHECK(runCapture(cgv2,
                       "template triton --force-set 0 --out \"" +
                           tmpl.string() + "\"",
                       out, err, root) == 0);
      const std::string text = readAll(tmpl);
      CHECK(text.find("system = triton\n") != std::string::npos);
      CHECK(text.find("basis = examples/force-sets/toy-bases/triton.txt\n") !=
            std::string::npos);
      CHECK(text.find("inventory = examples/force-sets/set0/set0.inv\n") !=
            std::string::npos);
      CHECK(text.find("force_set = 0\n") != std::string::npos);
      CHECK(text.find("sector = L=0, S=1/2, J=1/2, T=1/2, parity=+\n") !=
            std::string::npos);
      CHECK(text.find("format = table   # csv|table|wide") !=
            std::string::npos);
      CHECK(runCapture(cgv2, "job \"" + tmpl.string() + "\" --check", out, err,
                       root) == 0);
      CHECK(readAll(out).find("capability: ok") != std::string::npos);
      // Template sector override for an A=4 L=1 example.
      CHECK(runCapture(cgv2, "template alpha --force-set 0 --sector 1,0,2,0,-1",
                       out, err, root) == 0);
      CHECK(readAll(out).find("sector = L=1, S=0, J=1, T=0, parity=-\n") !=
            std::string::npos);
      // Template force-set default and rejection.
      CHECK(runCapture(cgv2, "template alpha --sector 0,0,0,0,1", out, err,
                       root) == 0);
      CHECK(readAll(out).find("force_set = 0\n") != std::string::npos);
      CHECK(runCapture(cgv2,
                       "template triton --force-set 0 --sector "
                       "\"L=1, S=1/2, J=3/2, T=1/2, parity=-\"",
                       out, err, root) == 0);
      CHECK(
          readAll(out).find("sector = L=1, S=1/2, J=3/2, T=1/2, parity=-\n") !=
          std::string::npos);
      CHECK(runCapture(cgv2, "template alpha --force-set 3", out, err, root) !=
            0);
      CHECK(readAll(err).find("--force-set expects 0, 1 or 2") !=
            std::string::npos);
      CHECK(runCapture(cgv2, "template helium", out, err, root) != 0);
      CHECK(
          readAll(err).find("expects deuteron, triton, alpha, n-alpha or a6") !=
          std::string::npos);
      // Key metadata listing.
      CHECK(runCapture(cgv2, "job --keys triton", out, err, root) == 0);
      const std::string keys = readAll(out);
      CHECK(keys.find("system = <deuteron|triton|alpha|n-alpha|a6>") !=
            std::string::npos);
      CHECK(keys.find("stop_at = <H0|W1|W2>") != std::string::npos);
      CHECK(keys.find("format = <csv|table|wide>") != std::string::npos);
      CHECK(keys.find("pair_h0_triplet_range_fm") != std::string::npos);
      CHECK(runCapture(cgv2, "job --keys file.job", out, err, root) != 0);
      CHECK(
          readAll(err).find("job --keys optional argument must be a system") !=
          std::string::npos);
      // Every metadata key must have a parser branch (no "no parser"/unknown
      // error when supplied with a dummy value).
      {
        std::istringstream ks(keys);
        std::string line;
        int checkedKeys = 0;
        while (std::getline(ks, line)) {
          if (line.empty() || line[0] == '#')
            continue;
          const size_t nextEq = line.find(" = ");
          if (nextEq == std::string::npos)
            continue;
          const std::string keyName = line.substr(0, nextEq);
          (void)runCapture(cgv2,
                           "job \"examples/force-sets/set0/deuteron.job\" "
                           "--check " +
                               keyName + "=__dummy__",
                           out, err, root);
          const std::string keyErr = readAll(err);
          CHECK(keyErr.find("unknown job key") == std::string::npos);
          CHECK(keyErr.find("has no parser") == std::string::npos);
          ++checkedKeys;
        }
        CHECK(checkedKeys >= 30);
      }
      // Explain resolves fixture/job values without solving or writing.
      const fs::path exCsv = dir / "explain_should_not_exist.csv";
      CHECK(runCapture(cgv2,
                       "job \"examples/force-sets/set0/triton.job\" "
                       "--explain",
                       out, err, root) == 0);
      const std::string explanation = readAll(out);
      CHECK(explanation.find("job: examples/force-sets/set0/triton.job") !=
            std::string::npos);
      CHECK(explanation.find("system: triton\n") != std::string::npos);
      CHECK(explanation.find("force_set: 0\n") != std::string::npos);
      CHECK(explanation.find("omega0: 0.0 (job)\n") != std::string::npos);
      CHECK(explanation.find("stop_at: W2 (default)\n") != std::string::npos);
      CHECK(explanation.find("sector: L=0, S=1/2, J=1/2, T=1/2, parity=+ "
                             "(fixture default)\n") != std::string::npos);
      CHECK(explanation.find("manybody: H0 3NF 3nf-h0 kappa=1.0 fm^-2 "
                             "g=12.1012896718457 MeV "
                             "source=fit-B3H-8.4818MeV\n") !=
            std::string::npos);
      CHECK(explanation.find("manybody: W1 3NF 3nf-w1 kappa=2.0 fm^-2 "
                             "g=-4.0 MeV source=example\n") !=
            std::string::npos);
      CHECK(explanation.find("manybody: W1 4NF 4nf-w1 kappa=1.2 fm^-2 "
                             "g=1.5 MeV source=example\n") !=
            std::string::npos);
      CHECK(explanation.find("capability: ok\n") != std::string::npos);
      CHECK(!fs::exists(exCsv));
    }
    const std::string body =
        "basis = examples/force-sets/toy-bases/deuteron.txt\n"
        "inventory = examples/force-sets/set0/deuteron.inv\n"
        "force_set = 0\nomega0 = 0.5\nlevels = 1\n"
        "no_w1_3nf = yes\nno_w1_4nf = yes\n";
    const fs::path mismatch = dir / "mismatch.job";
    writeText(mismatch, "system = triton\n" + body);
    CHECK(runCapture(cgv2, "job \"" + mismatch.string() + "\" --check", out,
                     err, root) != 0);
    CHECK(readAll(err).find("does not match the fixture system") !=
          std::string::npos);
    const fs::path badSys = dir / "badsys.job";
    writeText(badSys, "system = helium\n" + body);
    CHECK(runCapture(cgv2, "job \"" + badSys.string() + "\" --check", out, err,
                     root) != 0);
    CHECK(readAll(err).find("expects deuteron, triton, alpha, n-alpha or a6") !=
          std::string::npos);
    const fs::path noBasis = dir / "nobasis.job";
    writeText(noBasis, "system = deuteron\n"
                       "inventory = examples/force-sets/set0/deuteron.inv\n"
                       "force_set = 0\nomega0 = 0.5\nlevels = 1\n"
                       "no_w1_3nf = yes\nno_w1_4nf = yes\n");
    CHECK(runCapture(cgv2, "job \"" + noBasis.string() + "\"", out, err,
                     root) != 0);
    CHECK(readAll(err).find("job requires the key 'basis'") !=
          std::string::npos);
    const fs::path noInv = dir / "noinv.job";
    writeText(noInv, "system = deuteron\n"
                     "basis = examples/force-sets/toy-bases/deuteron.txt\n"
                     "force_set = 0\nomega0 = 0.5\nlevels = 1\n"
                     "no_w1_3nf = yes\nno_w1_4nf = yes\n");
    CHECK(runCapture(cgv2, "job \"" + noInv.string() + "\"", out, err, root) !=
          0);
    CHECK(readAll(err).find("job requires the key 'inventory'") !=
          std::string::npos);
    const fs::path noSys = dir / "nosys.job";
    writeText(noSys, body);
    CHECK(runCapture(cgv2, "job \"" + noSys.string() + "\"", out, err, root) !=
          0);
    CHECK(readAll(err).find("job requires the key 'system'") !=
          std::string::npos);
    CHECK(runCapture(cgv2, "job", out, err, root) != 0);
    CHECK(readAll(err).find("job FILE is required") != std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --bogus",
                     out, err, root) != 0);
    CHECK(readAll(err).find("unrecognized option '--bogus'") !=
          std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"" + (dir / "missing.job").string() + "\" --check",
                     out, err, root) != 0);
    CHECK(readAll(err).find("cannot open") != std::string::npos);
    CHECK(runCapture(cgv2, "job --help", out, err) == 0);
    CHECK(readAll(out).find("gausscode-cgv2 job FILE") != std::string::npos);
  }

  // 6c. R199: H0 pair scattering-target job keys and flags.
  {
    const std::string targetArgs = "pair_h0_a_fm=6.424212294744347 "
                                   "pair_h0_re_fm=2.568893813594401";
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --check " +
                         targetArgs,
                     out, err, root) == 0);
    const std::string targetCheck = readAll(out);
    CHECK(targetCheck.find("pair_targets: common:a=6.424212294744347,"
                           "re=2.568893813594401\n") != std::string::npos);
    CHECK(
        targetCheck.find("pair_observables: h0:common:a=6.424212294744347,") !=
        std::string::npos);
    CHECK(targetCheck.find("pair_h0: common:") != std::string::npos);
    // Job keys and flag mode agree (including the probe block).
    CHECK(runCapture(cgv2,
                     "capabilities --inventory \"" +
                         (base / "set0" / "deuteron.inv").string() +
                         "\" --basis \"" + fixturePath(base, 2) +
                         "\" --force-set 0 --no-w1-3nf --no-w1-4nf "
                         "--pair-h0-a-fm 6.424212294744347 "
                         "--pair-h0-re-fm 2.568893813594401",
                     out, err) == 0);
    CHECK(readAll(out) == targetCheck);
    // Record provenance and CSV value with target overrides.
    const fs::path tgtCsv = dir / "target_run.csv";
    const fs::path tgtRec = dir / "target_run.rec";
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" " +
                         targetArgs + " csv=\"" + tgtCsv.string() +
                         "\" record=\"" + tgtRec.string() + "\"",
                     out, err, root) == 0);
    CHECK(recordField(readAll(tgtRec), "pair_targets") ==
          "common:a=6.424212294744347,re=2.568893813594401");
    CHECK(recordField(readAll(tgtRec), "pair_observables") ==
          "h0:common:a=6.424212294744347,re=2.5688938135944013");
    // Partial job targets are rejected (never merged with inventory R/g).
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --check "
                     "pair_h0_a_fm=6.4",
                     out, err, root) != 0);
    CHECK(readAll(err).find("needs exactly two of a_fm, re_fm, range_fm") !=
          std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set2/deuteron.job\" --check "
                     "pair_h0_singlet_a_fm=-18.9 pair_h0_triplet_a_fm=5.42",
                     out, err, root) != 0);
    CHECK(readAll(err).find("needs exactly two of a_fm, re_fm, range_fm") !=
          std::string::npos);
    const auto tgtRows = readCsv(tgtCsv);
    CHECK(tgtRows.size() == 3 && tgtRows[1].size() == 47);
    if (tgtRows.size() == 3 && tgtRows[1].size() == 47)
      CHECK_CLOSE(std::stod(tgtRows[1][8]), -1.732014014, 2e-5);

    // Set 2 independent per-channel targets (separate singlet/triplet R).
    const std::string set2Targets =
        "pair_h0_singlet_a_fm=-18.9 pair_h0_singlet_re_fm=2.75 "
        "pair_h0_triplet_a_fm=5.42 pair_h0_triplet_re_fm=1.753";
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set2/deuteron.job\" --check " +
                         set2Targets,
                     out, err, root) == 0);
    const std::string set2Check = readAll(out);
    CHECK(set2Check.find("pair_targets: singlet:a=-18.9,re=2.75;"
                         "triplet:a=5.42,re=1.753\n") != std::string::npos);
    CHECK(set2Check.find("range_s:") != std::string::npos);
    CHECK(set2Check.find("range_t:") != std::string::npos);
    const fs::path set2Csv = dir / "target_set2.csv";
    const fs::path set2Rec = dir / "target_set2.rec";
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set2/deuteron.job\" " +
                         set2Targets + " csv=\"" + set2Csv.string() +
                         "\" record=\"" + set2Rec.string() + "\"",
                     out, err, root) == 0);
    const auto set2Rows = readCsv(set2Csv);
    CHECK(set2Rows.size() == 3 && set2Rows[1].size() == 47);
    if (set2Rows.size() == 3 && set2Rows[1].size() == 47) {
      CHECK(set2Rows[1][45].find("range_s:") != std::string::npos);
      CHECK(set2Rows[1][45].find("range_t:") != std::string::npos);
    }
    CHECK(recordField(readAll(set2Rec), "pair_targets") ==
          "singlet:a=-18.9,re=2.75;triplet:a=5.42,re=1.753");
    const std::string set2Obs =
        recordField(readAll(set2Rec), "pair_observables");
    CHECK(set2Obs.rfind("h0:singlet:a=-18.9,re=2.7", 0) == 0);
    CHECK(set2Obs.find(";triplet:a=5.42,re=1.75") != std::string::npos);
    // Common targets on Set 2 and per-channel targets on Set 0/1 reject.
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set2/deuteron.job\" --check "
                     "pair_h0_a_fm=1.0 pair_h0_re_fm=2.0",
                     out, err, root) != 0);
    CHECK(readAll(err).find("Set 2 H0 target overrides use") !=
          std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --check "
                     "pair_h0_singlet_a_fm=1.0 pair_h0_singlet_re_fm=2.0 "
                     "pair_h0_triplet_a_fm=1.0 pair_h0_triplet_re_fm=2.0",
                     out, err, root) != 0);
    CHECK(readAll(err).find("Set 0/1 H0 target overrides use") !=
          std::string::npos);
  }

  // 6d. R202: native H0 pair default targets.
  {
    CHECK(runCapture(cgv2, "defaults --force-set 0", out, err) == 0);
    CHECK(readAll(out) == "force_set = 0\n"
                          "pair_h0_a_fm = 14.04720563349528\n"
                          "pair_h0_re_fm = 2.2165\n");
    CHECK(runCapture(cgv2, "defaults --force-set 1", out, err) == 0);
    CHECK(readAll(out) == "force_set = 1\n"
                          "pair_h0_a_fm = 14.04720563349528\n"
                          "pair_h0_re_fm = 2.2165\n");
    CHECK(runCapture(cgv2, "defaults --force-set 2", out, err) == 0);
    CHECK(readAll(out) == "force_set = 2\n"
                          "pair_h0_singlet_a_fm = -23.739\n"
                          "pair_h0_singlet_re_fm = 2.68\n"
                          "pair_h0_triplet_a_fm = 5.42\n"
                          "pair_h0_triplet_re_fm = 1.753\n");
    CHECK(runCapture(cgv2, "defaults", out, err) == 0);
    CHECK(readAll(out).rfind("force_set = 0\n", 0) == 0);
    CHECK(runCapture(cgv2, "defaults --force-set 3", out, err) != 0);
    CHECK(runCapture(cgv2, "--help", out, err) == 0);
    CHECK(readAll(out).find("gausscode-cgv2 defaults") != std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/deuteron.job\" --check",
                     out, err, root) == 0);
    CHECK(readAll(out).find(
              "pair_default_targets: common:a=14.04720563349528,re=2.2165\n") !=
          std::string::npos);
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set2/deuteron.job\" --check",
                     out, err, root) == 0);
    CHECK(readAll(out).find("pair_default_targets: singlet:a=-23.739,"
                            "re=2.68;triplet:a=5.42,re=1.753\n") !=
          std::string::npos);
  }

  // 6e. R214: A=3/4 explicit L=1/2 central force-set runs and state export.
  {
    auto makeLFixture = [&](const char *system, int A, const char *sector,
                            const std::string &name) {
      const fs::path w = dir / (name + "_w.txt");
      const fs::path d = dir / (name + "_d.txt");
      std::ostringstream ws, ds;
      if (A == 3) {
        ws << "1.0 0.0 0.0 1.0\n1.2 0.1 0.1 0.9\n";
        ds << "1.0 0.0\n0.6 0.8\n";
      } else {
        ws << "1.0 0.1 0.0 0.1 1.0 0.0 0.0 0.0 1.1\n"
              "1.2 0.0 0.1 0.0 0.9 0.1 0.1 0.1 1.0\n";
        ds << "1.0 0.2 0.0\n0.1 0.9 0.3\n";
      }
      writeText(w, ws.str());
      writeText(d, ds.str());
      const fs::path fx = dir / (name + ".txt");
      const std::string args =
          std::string("basis import ") + system + " --out \"" + fx.string() +
          "\" --kind spin-local --range 2.0 --strength 0 --spin-strength 0 "
          "--traps 0 --widths \"" +
          w.string() + "\" --directions \"" + d.string() + "\" --sector " +
          sector;
      CHECK(runCapture(CGV1_BINARY, args, out, err, root) == 0);
      return fx.string();
    };
    struct LCase {
      const char *system;
      int A;
      int L;
      const char *sector;
      const char *name;
    };
    const LCase cases[] = {
        {"triton", 3, 1, "1,1,1,1,-1", "triton_l1"},
        {"triton", 3, 2, "2,1,3,1,1", "triton_l2"},
        {"alpha", 4, 1, "1,0,2,0,-1", "alpha_l1"},
        {"alpha", 4, 2, "2,0,4,0,1", "alpha_l2"},
    };
    for (const LCase &tc : cases) {
      const std::string fx = makeLFixture(tc.system, tc.A, tc.sector, tc.name);
      const std::string inv = (base / "set0" / "set0.inv").string();
      // capabilities
      std::string cap = "capabilities --inventory \"" + inv + "\" --basis \"" +
                        fx + "\" --force-set 0 --sector " + tc.sector;
      CHECK(runCapture(cgv2, cap, out, err, root) == 0);
      const std::string capText = readAll(out);
      CHECK(capText.find("capability: ok\n") != std::string::npos);
      CHECK(capText.find("orbitalL=" + std::to_string(tc.L) + ";") !=
            std::string::npos);
      // run with W2 and state export
      const fs::path lcsv = dir / (std::string(tc.name) + ".csv");
      const fs::path lrec = dir / (std::string(tc.name) + ".rec");
      const fs::path lstate = dir / (std::string(tc.name) + ".state");
      std::string run = "run --inventory \"" + inv + "\" --basis \"" + fx +
                        "\" --force-set 0 --sector " + tc.sector +
                        " --stop-at W2 --csv \"" + lcsv.string() +
                        "\" --record \"" + lrec.string() + "\" --state \"" +
                        lstate.string() + "\"";
      CHECK(runCapture(cgv2, run, out, err, root) == 0);
      const auto rows = readCsv(lcsv);
      CHECK(rows.size() == 2 && rows[1].size() == 47);
      if (rows.size() == 2 && rows[1].size() == 47)
        CHECK(rows[1][1].find(std::string("L=") + std::to_string(tc.L)) !=
              std::string::npos);
      CHECK(recordField(readAll(lrec), "sector") == tc.sector);
      CHECK(recordField(readAll(lrec), "context")
                .find("orbitalL=" + std::to_string(tc.L) + ";") !=
            std::string::npos);
      const std::string stateText = readAll(lstate);
      CHECK(stateText.rfind("gausscode-cgv2-state v3\n", 0) == 0);
      CHECK(stateText.find("orbitalL " + std::to_string(tc.L) + "\n") !=
            std::string::npos);
      // job --check with the same fixture and sector
      const fs::path job = dir / (std::string(tc.name) + ".job");
      std::ostringstream js;
      js << "system = " << tc.system << "\n"
         << "basis = " << fx << "\n"
         << "inventory = " << inv << "\n"
         << "force_set = 0\n"
         << "sector = " << tc.sector << "\n"
         << "stop_at = W2\n";
      writeText(job, js.str());
      CHECK(runCapture(cgv2, "job \"" + job.string() + "\" --check", out, err,
                       root) == 0);
      CHECK(readAll(out).find("capability: ok\n") != std::string::npos);
    }
    // Native generated L=1 trial basis runs directly through cgv2.
    {
      const fs::path gen = dir / "triton_l1_generated.txt";
      CHECK(runCapture(CGV1_BINARY,
                       "basis triton --out \"" + gen.string() +
                           "\" --kind spin-local --family trial --shapes 3 "
                           "--seed 513 --range 2.0 --strength 0 "
                           "--spin-strength 0 --traps 0 --orbital-l 1 "
                           "--sector 1,1,1,1,-1",
                       out, err, root) == 0);
      const fs::path gcsv = dir / "triton_l1_generated.csv";
      CHECK(runCapture(cgv2,
                       "run --inventory \"" +
                           (base / "set0" / "set0.inv").string() +
                           "\" --basis \"" + gen.string() +
                           "\" --force-set 0 --sector 1,1,1,1,-1 --csv \"" +
                           gcsv.string() + "\"",
                       out, err, root) == 0);
      const auto grows = readCsv(gcsv);
      CHECK(grows.size() == 2 && grows[1].size() == 47);
      if (grows.size() == 2 && grows[1].size() == 47)
        CHECK(grows[1][1].find("L=1") != std::string::npos);
    }
    // Set 1 S-wave table at L=1.
    {
      const std::string fx =
          makeLFixture("triton", 3, "1,1,1,1,-1", "triton_l1_set1");
      const fs::path rec = dir / "triton_l1_set1.rec";
      std::string args = "run --inventory \"" +
                         (base / "set1" / "set1.inv").string() +
                         "\" --basis \"" + fx +
                         "\" --force-set 1 --sector 1,1,1,1,-1 --record \"" +
                         rec.string() + "\"";
      CHECK(runCapture(cgv2, args, out, err, root) == 0);
      const std::string text = readAll(rec);
      CHECK(text.find("pieces=incremental") != std::string::npos);
      CHECK(recordField(text, "context").find("orbitalL=1;") !=
            std::string::npos);
    }
    // Zero-direction fixture is rejected for L>0 by both run and
    // capabilities.
    CHECK(runCapture(
              cgv2,
              "run --inventory \"" + (base / "set0" / "set0.inv").string() +
                  "\" --basis \"" + (base / "bases" / "triton.txt").string() +
                  "\" --force-set 0 --sector 1,1,1,1,-1",
              out, err, root) != 0);
    CHECK(readAll(err).find("requires nonzero directions") !=
          std::string::npos);
    CHECK(runCapture(cgv2,
                     "capabilities --inventory \"" +
                         (base / "set0" / "set0.inv").string() +
                         "\" --basis \"" +
                         (base / "bases" / "triton.txt").string() +
                         "\" --force-set 0 --sector 1,1,1,1,-1",
                     out, err, root) != 0);
    CHECK(readAll(out).find("requires nonzero directions") !=
          std::string::npos);
    // L=3 is rejected.
    CHECK(runCapture(cgv2,
                     "run --inventory \"" +
                         (base / "set0" / "set0.inv").string() +
                         "\" --basis \"" + (dir / "triton_l1.txt").string() +
                         "\" --force-set 0 --sector 3,1,5,1,-1",
                     out, err, root) != 0);
    CHECK(readAll(err).find("L=0, 1 or 2") != std::string::npos);
  }

  // 6f. R209: many-body query and H0 3NF/4NF disable flags.
  {
    CHECK(
        runCapture(cgv2,
                   "manybody --inventory \"examples/force-sets/set0/set0.inv\"",
                   out, err, root) == 0);
    CHECK(readAll(out) == "h0_3nf = 1.0,12.1012896718457\n"
                          "h0_4nf = none\n"
                          "w1_3nf = 2.0,-4.0\nw1_4nf = 1.2,1.5\n");
    CHECK(
        runCapture(cgv2,
                   "manybody --inventory \"examples/force-sets/set0/set0.inv\" "
                   "--term 3,2.5,-5.5 --no-w1-3nf",
                   out, err, root) == 0);
    CHECK(readAll(out) == "h0_3nf = 2.5,-5.5\nh0_4nf = none\n"
                          "w1_3nf = none\nw1_4nf = 1.2,1.5\n");
    CHECK(
        runCapture(cgv2,
                   "manybody --inventory \"examples/force-sets/set0/set0.inv\" "
                   "--basis examples/force-sets/toy-bases/triton.txt "
                   "--term 3,2.5,-5.5 --no-h0-3nf",
                   out, err, root) == 0);
    CHECK(readAll(out) == "h0_3nf = none\nh0_4nf = none\n"
                          "w1_3nf = 2.0,-4.0\nw1_4nf = 1.2,1.5\n");
    CHECK(runCapture(cgv2,
                     "job \"examples/force-sets/set0/triton.job\" --check "
                     "term=3,2.5,-5.5 no_h0_3nf=yes",
                     out, err, root) == 0);
    const std::string checkOut = readAll(out);
    CHECK(checkOut.find("iterated=nn-h0") != std::string::npos);
    CHECK(checkOut.find("3nf-h0") == std::string::npos);
    CHECK(checkOut.find("3nf=W1;") != std::string::npos);
  }

  // 7. Error exits: schema/capability/CLI errors name the problem.
  {
    CHECK(runCapture(
              cgv2,
              "run --inventory \"" + (base / "set0" / "set0.inv").string() +
                  "\" --basis \"" + fixturePath(base, 3) + "\" --two-mt 0",
              out, err) != 0);
    CHECK(readAll(err).find("twoMT") != std::string::npos);
    CHECK(runCapture(
              cgv2,
              "run --inventory \"" + (base / "set0" / "set0.inv").string() +
                  "\" --basis \"" + fixturePath(base, 5) + "\" --component 9",
              out, err) != 0);
    CHECK(readAll(err).find("clusterComponent") != std::string::npos);
    CHECK(runCapture(cgv2, "run --basis \"" + fixturePath(base, 3) + "\"", out,
                     err) != 0);
    CHECK(readAll(err).find("--inventory") != std::string::npos);
    CHECK(runCapture(cgv2,
                     "capabilities --inventory \"" +
                         (dir / "missing.inv").string() + "\" --particles 3",
                     out, err) != 0);
    // R181 option restrictions.
    CHECK(runCapture(cgv2, runArgs(root, {"set0", 3, 0}, csv, rec, "--two-t 1"),
                     out, err) != 0);
    CHECK(readAll(err).find("--two-t") != std::string::npos);
    CHECK(runCapture(
              cgv2,
              runArgs(root, {"set0", 5, 1}, csv, rec, "--sector 0,1,1,1,1"),
              out, err) != 0);
    CHECK(readAll(err).find("not --sector") != std::string::npos);
    CHECK(runCapture(cgv2,
                     runArgs(root, {"set0", 3, 0}, csv, rec, "--orbital-l 1"),
                     out, err) != 0);
    CHECK(readAll(err).find("--orbital-l is A=5 only") != std::string::npos);
    CHECK(runCapture(cgv2,
                     runArgs(root, {"set0", 5, 1}, csv, rec, "--channel SD"),
                     out, err) == 0);
    const auto sdRows = readCsv(csv);
    CHECK(sdRows.size() == 2 && sdRows[1].size() == 47);
    if (sdRows.size() == 2 && sdRows[1].size() == 47)
      CHECK(sdRows[1][1] == "A=5 cluster SD");
    CHECK(runCapture(
              cgv2,
              "run --inventory \"" + (base / "set0" / "set0.inv").string() +
                  "\" --basis \"" + fixturePath(base, 3) + "\" --format json",
              out, err) != 0);
    CHECK(readAll(err).find("--format expects csv, table or wide") !=
          std::string::npos);
    CHECK(runCapture(cgv2,
                     runArgs(root, {"set0", 3, 0}, csv, rec, "--stop-at H9"),
                     out, err) != 0);
    CHECK(readAll(err).find("H0, W1 or W2") != std::string::npos);
    CHECK(runCapture(cgv2,
                     "capabilities --inventory \"" +
                         (base / "set0" / "set0.inv").string() +
                         "\" --particles 3 --stop-at H0",
                     out, err) != 0);
    CHECK(readAll(err).find("only valid with run") != std::string::npos);
    CHECK(runCapture(cgv2,
                     "bogus --inventory \"" +
                         (base / "set0" / "set0.inv").string() + "\"",
                     out, err) != 0);
    CHECK(readAll(err).find("unknown command") != std::string::npos);
    CHECK(runCapture(cgv2, "--help", out, err) == 0);
    CHECK(readAll(out).find("usage: gausscode-cgv2 run") != std::string::npos);
  }

  fs::remove_all(dir);
  if (failures == 0)
    std::printf("TestCgv2Cli: ok (0 failures)\n");
  else
    std::printf("TestCgv2Cli: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
