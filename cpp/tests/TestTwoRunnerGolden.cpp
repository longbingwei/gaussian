// R255: Set-0 core golden-row provenance contract. Regenerates the
// temporary zero-strength derivative-contact baseline from the default
// Set-0 inventories through gausscode-cgv2 and compares its numeric
// columns (energies/ranks/response; radii ignored per O64) with the
// committed examples/force-sets/set0/core-golden.txt fixture.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <unistd.h>

namespace fs = std::filesystem;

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
               const fs::path &out, const fs::path &err) {
  const std::string cmd = "\"" + binary + "\" " + args + " > \"" +
                          out.string() + "\" 2> \"" + err.string() + "\"";
  return std::system(cmd.c_str());
}

struct GoldenRow {
  std::string system;
  std::string channel;
  int referenceRank{0};
  int totalRank{0};
  int responseDimension{0};
  double e0{0.0};
  double e1{0.0};
  double e2{0.0};
  double cumulative{0.0};
};

std::vector<GoldenRow> readGolden(const fs::path &path) {
  std::vector<GoldenRow> rows;
  std::ifstream in(path);
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    std::istringstream ss(line);
    std::vector<std::string> tokens;
    std::string token;
    while (ss >> token)
      tokens.push_back(token);
    if (tokens.size() < 9)
      continue;
    GoldenRow row;
    const size_t base = tokens.size() - 7;
    row.system = tokens[0];
    for (size_t i = 1; i < base; ++i) {
      if (!row.channel.empty())
        row.channel += " ";
      row.channel += tokens[i];
    }
    row.referenceRank = std::stoi(tokens[base + 0]);
    row.totalRank = std::stoi(tokens[base + 1]);
    row.responseDimension = std::stoi(tokens[base + 2]);
    row.e0 = std::stod(tokens[base + 3]);
    row.e1 = std::stod(tokens[base + 4]);
    row.e2 = std::stod(tokens[base + 5]);
    row.cumulative = std::stod(tokens[base + 6]);
    rows.push_back(row);
  }
  return rows;
}

} // namespace

int main() {
  const fs::path root = fs::path(GAUSSCODE_SOURCE_DIR);
  const fs::path base = root / "examples" / "force-sets";
  const fs::path set0 = base / "set0";
  const fs::path toys = base / "toy-bases";
  const fs::path dir =
      fs::temp_directory_path() /
      ("gausscode_two_runner_golden_" + std::to_string((long long)getpid()));
  fs::remove_all(dir);
  fs::create_directories(dir);
  const fs::path out = dir / "out.txt";
  const fs::path err = dir / "err.txt";
  const std::string cgv2 = CGV2_BINARY;
  const std::vector<GoldenRow> golden = readGolden(set0 / "core-golden.txt");
  CHECK(golden.size() == 4);
  const std::string table = (base / "tables" / "contact.txt").string();

  struct System {
    const char *name;
    const char *standardInv;
    int expectedRows;
  };
  const System systems[] = {
      {"deuteron", "deuteron.inv", 2},
      {"triton", "set0.inv", 1},
      {"alpha", "set0.inv", 1},
  };
  size_t goldenIndex = 0;
  for (const System &system : systems) {
    std::ifstream in(set0 / system.standardInv);
    CHECK((bool)in);
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(in, line)) {
      if (line.find("kind=DerivativeContact") != std::string::npos) {
        const size_t pos = line.find("strength=-0.5");
        if (pos != std::string::npos)
          line.replace(pos, std::string("strength=-0.5").size(),
                       "strength=0.0");
        const size_t tablePos = line.find("table=../tables/contact.txt");
        if (tablePos != std::string::npos)
          line.replace(tablePos,
                       std::string("table=../tables/contact.txt").size(),
                       "table=" + table);
      }
      lines.push_back(line);
    }
    std::string text;
    for (const std::string &row : lines)
      text += row + "\n";
    const fs::path tempInv =
        dir / (std::string(system.name) + "-zero-contact.inv");
    writeText(tempInv, text);
    const fs::path csv = dir / (std::string(system.name) + ".csv");
    std::string args = "run --inventory \"" + tempInv.string() +
                       "\" --basis \"" +
                       (toys / (std::string(system.name) + ".txt")).string() +
                       "\" --force-set 0";
    if (std::string(system.name) == "deuteron")
      args += " --no-w1-3nf --no-w1-4nf";
    args += " --csv \"" + csv.string() + "\"";
    CHECK(runCapture(cgv2, args, out, err) == 0);
    const auto rows = readCsv(csv);
    CHECK((int)rows.size() == system.expectedRows + 1);
    if ((int)rows.size() != system.expectedRows + 1)
      continue;
    for (int r = 1; r <= system.expectedRows; ++r) {
      CHECK(rows[r].size() == 47);
      if (rows[r].size() != 47)
        continue;
      const GoldenRow &g = golden.at(goldenIndex++);
      CHECK(rows[r][0] == g.system);
      CHECK(rows[r][1] == g.channel);
      CHECK(std::stoi(rows[r][5]) == g.referenceRank);
      CHECK(std::stoi(rows[r][6]) == g.totalRank);
      CHECK(std::stoi(rows[r][7]) == g.responseDimension);
      CHECK_CLOSE(std::stod(rows[r][8]), g.e0, 1e-9);
      CHECK_CLOSE(std::stod(rows[r][9]), g.e1, 1e-9);
      CHECK_CLOSE(std::stod(rows[r][12]), g.e2, 1e-9);
      CHECK_CLOSE(std::stod(rows[r][13]), g.cumulative, 1e-9);
    }
  }
  CHECK(goldenIndex == golden.size());

  fs::remove_all(dir);
  if (failures == 0)
    std::printf("TestTwoRunnerGolden: ok (0 failures)\n");
  else
    std::printf("TestTwoRunnerGolden: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
