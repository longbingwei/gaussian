// JobFile parsing (format contract in inc/JobFile.h, fdv2 semantics):
// '#' starts a comment (trailing included), blank lines are skipped, and
// physical lines whose last token is '&' are joined; malformed entries
// warn on stderr and are skipped. CLI key=value arguments override the
// file.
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

std::string trim(const std::string &s) {
  size_t b = 0, e = s.size();
  while (b < e && std::isspace(static_cast<unsigned char>(s[b])))
    ++b;
  while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1])))
    --e;
  return s.substr(b, e - b);
}

} // namespace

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
  for (const auto &kv : overrides)
    fJob[kv.first] = kv.second;
  return true;
}

void JobFile::loadStream(std::istream &in, const std::string &srcName) {
  fSrc = srcName;
  std::string line, logicalLine;
  int lineno = 0, firstLine = 0;
  bool continuing = false;
  while (std::getline(in, line)) {
    ++lineno;
    size_t hash = line.find('#');
    if (hash != std::string::npos)
      line.erase(hash);
    line = trim(line);
    if (line.empty())
      continue;
    if (!continuing)
      firstLine = lineno;
    // A separate '&' token at the end continues the value.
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
