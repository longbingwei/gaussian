// JobFile parsing (format contract in cpp/inc/gausscode/JobFile.h, fdv2
// semantics): '#' starts a comment (trailing included), blank lines are
// skipped, and physical lines whose last token is '&' are joined across
// continuation lines; malformed entries warn on stderr and are skipped.
// Command-line key=value arguments are applied after the file and override
// it. Unknown keys are deliberately preserved for provenance.
#include "gausscode/JobFile.h"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace gausscode {

namespace {

// Strip ASCII leading/trailing whitespace (including CR from CRLF files).
std::string trim(const std::string &s) {
  size_t b = 0, e = s.size();
  while (b < e && std::isspace(static_cast<unsigned char>(s[b])))
    ++b;
  while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1])))
    --e;
  return s.substr(b, e - b);
}

} // namespace

// Split CLI tokens into key=value overrides and the first bare job path.
// A later bare token is ignored with a warning; with no path, read stdin.
bool JobFile::loadCli(const std::vector<std::string> &tokens) {
  std::map<std::string, std::string> overrides;
  std::string jobPath;
  bool haveJob = false;
  for (const std::string &a : tokens) {
    const size_t eq = a.find('=');
    if (eq != std::string::npos) {
      overrides[trim(a.substr(0, eq))] = trim(a.substr(eq + 1));
    } else if (!haveJob) {
      jobPath = a;
      haveJob = true;
    } else {
      std::fprintf(stderr,
                   "[JobFile] WARNING: multiple job files given ('%s' "
                   "ignored)\n",
                   a.c_str());
    }
  }
  if (!haveJob) {
    loadStdin();
  } else if (!loadFile(jobPath)) {
    return false;
  }
  // CLI overrides win over both the file and stdin (map order is irrelevant
  // because keys are unique after parsing).
  for (const auto &kv : overrides)
    fJob[kv.first] = kv.second;
  return true;
}

// Parse one physical stream; the logical-line buffer accumulates continued
// lines and firstLine remembers where the entry started for diagnostics.
void JobFile::loadStream(std::istream &in, const std::string &srcName) {
  fSrc = srcName;
  std::string line, logicalLine;
  int lineno = 0, firstLine = 0;
  bool continuing = false;
  while (std::getline(in, line)) {
    ++lineno;
    // Comments run to the end of the physical line, before trimming/joining.
    size_t hash = line.find('#');
    if (hash != std::string::npos)
      line.erase(hash);
    line = trim(line);
    if (line.empty())
      continue;
    if (!continuing)
      firstLine = lineno;
    // A separate '&' token at the end continues the value. Requiring
    // whitespace or a lone '&' avoids treating a value suffix as syntax.
    continuing =
        line.back() == '&' &&
        (line.size() == 1 ||
         std::isspace(static_cast<unsigned char>(line[line.size() - 2])));
    if (continuing)
      line = trim(line.substr(0, line.size() - 1));
    if (!logicalLine.empty() && !line.empty())
      logicalLine += ' ';
    logicalLine += line;
    if (continuing)
      continue;
    line.swap(logicalLine);
    logicalLine.clear();
    // Split on the first '='; empty keys/values are malformed entries and
    // are skipped with a warning. Repeated keys follow fdv2: last wins.
    size_t eq = line.find('=');
    if (eq == std::string::npos) {
      std::fprintf(stderr,
                   "[JobFile] WARNING %s:%d: ignored line (no '='): '%s'\n",
                   srcName.c_str(), firstLine, line.c_str());
      continue;
    }
    std::string key = trim(line.substr(0, eq));
    std::string val = trim(line.substr(eq + 1));
    if (key.empty() || val.empty()) {
      std::fprintf(stderr,
                   "[JobFile] WARNING %s:%d: ignored incomplete line: "
                   "'%s'\n",
                   srcName.c_str(), firstLine, line.c_str());
      continue;
    }
    fJob[key] = val;
  }
  if (continuing)
    std::fprintf(stderr,
                 "[JobFile] WARNING %s:%d: ignored unfinished continuation: "
                 "'%s'\n",
                 srcName.c_str(), firstLine, logicalLine.c_str());
}

// Open a named job file; missing paths warn and return false so the CLI can
// exit with an error instead of silently reading defaults.
bool JobFile::loadFile(const std::string &path) {
  std::ifstream in(path);
  if (!in) {
    std::fprintf(stderr, "JobFile: cannot open job file '%s'\n", path.c_str());
    return false;
  }
  loadStream(in, path);
  return true;
}

void JobFile::loadStdin() { loadStream(std::cin, "<stdin>"); }

bool JobFile::has(const std::string &key) const { return fJob.count(key) != 0; }

std::string JobFile::get(const std::string &key, const std::string &def) const {
  auto it = fJob.find(key);
  return it == fJob.end() ? def : it->second;
}

// Boolean flags accept on/true/yes case-insensitively; any other present
// value is false, absent keys return def.
bool JobFile::flag(const std::string &key, bool def) const {
  auto it = fJob.find(key);
  if (it == fJob.end())
    return def;
  std::string v = it->second;
  std::transform(v.begin(), v.end(), v.begin(),
                 [](unsigned char c) { return std::tolower(c); });
  return (v == "on" || v == "true" || v == "yes");
}

double JobFile::getDouble(const std::string &key, double def) const {
  auto it = fJob.find(key);
  return it == fJob.end() ? def : std::stod(it->second);
}

int JobFile::getInt(const std::string &key, int def) const {
  auto it = fJob.find(key);
  return it == fJob.end() ? def : std::stoi(it->second);
}

void JobFile::set(const std::string &key, const std::string &val) {
  fJob[key] = val;
}

// Whitespace-separated list of doubles (omega0, traps, etc.); an empty or
// non-numeric list is rejected unless at least one value parses.
std::vector<double> parseNumList(const std::string &s) {
  std::vector<double> vals;
  std::istringstream ss(s);
  double v;
  while (ss >> v)
    vals.push_back(v);
  if (vals.empty())
    throw std::invalid_argument("parseNumList: empty number list '" + s + "'");
  return vals;
}

// Apply physical-constant job keys on top of def. Alias pairs (mN/massN,
// mpi/massPi) must agree when both are present; validation runs once after
// all keys are applied so conflicting/negative values fail at the boundary.
PhysConst physConstFromJob(const JobFile &job, const PhysConst &def) {
  PhysConst pc = def;
  auto apply = [&](const char *key, const char *alias, double &target) {
    const bool hasKey = job.has(key);
    const bool hasAlias = alias && job.has(alias);
    if (!hasKey && !hasAlias)
      return;
    const double primary = hasKey ? job.getDouble(key, target) : 0.0;
    const double other = hasAlias ? job.getDouble(alias, target) : 0.0;
    if (hasKey && hasAlias && primary != other)
      throw std::invalid_argument(std::string("job keys '") + key + "' and '" +
                                  alias + "' disagree");
    target = hasKey ? primary : other;
  };
  apply("hbarC", nullptr, pc.hbarC);
  apply("mN", "massN", pc.massN);
  apply("mpi", "massPi", pc.massPi);
  apply("gA", nullptr, pc.gA);
  apply("fpi", nullptr, pc.fpi);
  apply("massP", nullptr, pc.massP);
  apply("r_proton", nullptr, pc.protonChargeRadiusFm);
  apply("r2_neutron", nullptr, pc.neutronChargeRadiusSqFm2);
  pc.validate();
  return pc;
}

} // namespace gausscode
