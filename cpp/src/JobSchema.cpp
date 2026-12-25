// Shared job-key metadata seed and per-front-end key policies (R227).
// cgv2 metadata is the R226 seed; cgv1 key lists preserve warning and
// provenance behavior.
#include "gausscode/JobSchema.h"

#include <algorithm>
#include <ostream>
#include <stdexcept>
#include <utility>

namespace gausscode {

const std::vector<JobKeyInfo> &cgv2JobKeyInfos() {
  static const std::vector<JobKeyInfo> keys = {
      {"system", "deuteron|triton|alpha|n-alpha|a6", "job system (required)"},
      {"basis", "PATH", "basis fixture path (required)"},
      {"inventory", "PATH", "force-set inventory path (required)"},
      {"force_set", "0|1|2", "force set id (must match inventory)"},
      {"omega0", "NUMBER", "trap hbar*omega0 in MeV (single value)"},
      {"levels", "1", "number of levels (cgv2 supports 1)"},
      {"overlap_tolerance", "(0,1)", "overlap tolerance (default fixture)"},
      {"no_h0_3nf", "yes|no", "disable H0 scalar 3NF"},
      {"no_h0_4nf", "yes|no", "disable H0 scalar 4NF"},
      {"no_w1_3nf", "yes|no", "disable W1 scalar 3NF"},
      {"no_w1_4nf", "yes|no", "disable W1 scalar 4NF"},
      {"nn_table_w1", "PATH", "Set-1 W1 table override"},
      {"term", "b,kappa_fm2,strength_MeV",
       "H0 many-body terms (whitespace list)"},
      {"term_w1", "b,kappa_fm2,strength_MeV",
       "W1 many-body terms (whitespace list)"},
      {"sector", "L,twoS,twoJ,twoT,parity | L=..,S=..,J=..,T=..,parity=+-",
       "A=3,4 explicit reference sector (named or legacy doubled form)"},
      {"two_mt", "INTEGER", "A=3,4 physical M_T projection"},
      {"stop_at", "H0|W1|W2", "perturbation stop level (default W2)"},
      {"channel", "S|P|SD", "A=5,6 cluster channel"},
      {"csv", "PATH", "CSV output path"},
      {"record", "PATH", "record output path"},
      {"format", "csv|table|wide",
       "stdout format (default csv; table=summary, wide=grid)"},
      {"particles", "2..6", "particle count (optional with fixture)"},
      {"orbital_l", "0|1", "A=5 orbital L"},
      {"component", "0..5", "A=5,6 cluster component"},
      {"state", "PATH", "state export path (single-channel run)"},
      {"pair_h0_a_fm", "NUMBER", "Set 0/1 common H0 scattering length"},
      {"pair_h0_re_fm", "NUMBER", "Set 0/1 common H0 effective range"},
      {"pair_h0_range_fm", "NUMBER", "Set 0/1 common H0 range"},
      {"pair_h0_singlet_a_fm", "NUMBER", "Set 2 1S0 H0 scattering length"},
      {"pair_h0_singlet_re_fm", "NUMBER", "Set 2 1S0 H0 effective range"},
      {"pair_h0_singlet_range_fm", "NUMBER", "Set 2 1S0 H0 range"},
      {"pair_h0_triplet_a_fm", "NUMBER", "Set 2 3S1 H0 scattering length"},
      {"pair_h0_triplet_re_fm", "NUMBER", "Set 2 3S1 H0 effective range"},
      {"pair_h0_triplet_range_fm", "NUMBER", "Set 2 3S1 H0 range"}};
  return keys;
}

std::string jobKeyNamesText(const std::vector<JobKeyInfo> &infos) {
  std::string out;
  for (const JobKeyInfo &info : infos) {
    if (!out.empty())
      out += ", ";
    out += info.name;
  }
  return out;
}

std::string cgv2JobKeyNamesText() { return jobKeyNamesText(cgv2JobKeyInfos()); }

int editDistance(const std::string &a, const std::string &b) {
  std::vector<std::vector<int>> d(a.size() + 1, std::vector<int>(b.size() + 1));
  for (size_t i = 0; i <= a.size(); ++i)
    d[i][0] = (int)i;
  for (size_t j = 0; j <= b.size(); ++j)
    d[0][j] = (int)j;
  for (size_t i = 1; i <= a.size(); ++i)
    for (size_t j = 1; j <= b.size(); ++j)
      d[i][j] = std::min({d[i - 1][j] + 1, d[i][j - 1] + 1,
                          d[i - 1][j - 1] + (a[i - 1] == b[j - 1] ? 0 : 1)});
  return d[a.size()][b.size()];
}

std::string suggestJobKey(const std::string &key,
                          const std::vector<JobKeyInfo> &infos) {
  static const std::pair<const char *, const char *> aliases[] = {
      {"trap", "omega0"},    {"hw", "omega0"},         {"stop", "stop_at"},
      {"protons", "two_mt"}, {"z", "two_mt"},          {"mt", "two_mt"},
      {"csv_path", "csv"},   {"record_path", "record"}};
  for (const auto &alias : aliases)
    if (key == alias.first)
      return alias.second;
  std::string best;
  int bestDistance = 1000;
  for (const JobKeyInfo &info : infos) {
    const int distance = editDistance(key, info.name);
    if (distance < bestDistance) {
      bestDistance = distance;
      best = info.name;
    }
  }
  return bestDistance <= 2 ? best : std::string();
}

void printJobKeys(std::ostream &os, const std::vector<JobKeyInfo> &infos) {
  os << "# job keys (shared metadata seed; per-front-end policy applies)\n";
  for (const JobKeyInfo &info : infos)
    os << info.name << " = <" << info.value << ">  # " << info.help << "\n";
}

std::string cgv2JobTemplate(const std::string &system, int setNumber) {
  if (setNumber < 0 || setNumber > 2)
    throw std::runtime_error("force set expects 0, 1 or 2");
  const std::string prefix =
      "examples/force-sets/set" + std::to_string(setNumber) + "/";
  struct Row {
    const char *system;
    const char *basis;
    const char *inventory;
    const char *omega;
    const char *sector;
  };
  static const Row rows[] = {
      {"deuteron", "examples/force-sets/toy-bases/deuteron.txt", "deuteron.inv",
       "0.5", ""},
      {"triton", "examples/force-sets/toy-bases/triton.txt", "setN.inv", "0.0",
       "L=0, S=1/2, J=1/2, T=1/2, parity=+"},
      {"alpha", "examples/force-sets/toy-bases/alpha.txt", "setN.inv", "0.0",
       "L=0, S=0, J=0, T=0, parity=+"},
      {"n-alpha", "examples/force-sets/toy-bases/nalpha.txt", "nalpha.inv",
       "20.0", ""},
      {"a6", "examples/force-sets/toy-bases/a6.txt", "a6.inv", "20.0", ""}};
  for (const Row &row : rows)
    if (system == row.system) {
      std::string inventory = prefix + row.inventory;
      if (std::string(row.inventory) == "setN.inv")
        inventory = prefix + "set" + std::to_string(setNumber) + ".inv";
      std::string out;
      out += "# gausscode-cgv2 force-set job template\n";
      out += "# Allowed keys and defaults: gausscode-cgv2 job --keys " +
             system + "\n";
      out += "system = " + system + "\n";
      out += "basis = " + std::string(row.basis) + "\n";
      out += "inventory = " + inventory + "\n";
      out += "force_set = " + std::to_string(setNumber) + "\n";
      out += "omega0 = " + std::string(row.omega) + "\n";
      out += "levels = 1\n";
      if (system == "deuteron") {
        out += "no_w1_3nf = yes\n";
        out += "no_w1_4nf = yes\n";
      }
      if (std::string(row.sector).size())
        out += "sector = " + std::string(row.sector) + "\n";
      if (system == "n-alpha" || system == "a6") {
        out += "component = 0\n";
        out += "# channel = S   # S|P|SD (A=5), SD or empty (A=6)\n";
      }
      out += "# overlap_tolerance = 1e-08\n";
      out += "# stop_at = W2   # H0|W1|W2\n";
      out += "# format = table   # csv|table|wide (table=summary, wide=grid)\n";
      out += "# csv = out.csv\n";
      out += "# record = out.rec\n";
      out += "# state = out.state   # single-channel run only\n";
      return out;
    }
  throw std::runtime_error(
      "template expects deuteron, triton, alpha, n-alpha or a6");
}

bool isPhysConstJobKey(const std::string &key) {
  static const char *keys[] = {"hbarC",    "mN",        "massN", "mpi",
                               "massPi",   "gA",        "fpi",   "massP",
                               "r_proton", "r2_neutron"};
  for (const char *k : keys)
    if (key == k)
      return true;
  return false;
}

bool isCgv1NativeJobKey(const std::string &key) {
  static const char *keys[] = {"system",
                               "basis",
                               "omega0",
                               "levels",
                               "channel",
                               "overlap_tolerance",
                               "term",
                               "term_w1",
                               "separable_pair",
                               "eigensolver",
                               "lanczos_tol",
                               "lanczos_restarts",
                               "max_memory_gb",
                               "csv",
                               "record",
                               "format",
                               "profile",
                               "nn_table",
                               "sector",
                               "two_mt",
                               "inventory",
                               "force_set",
                               "no_w1_3nf",
                               "no_w1_4nf",
                               "nn_table_w1",
                               "stop_at",
                               "pt_solver",
                               "pt_cg_tol",
                               "pt_cg_max_iterations",
                               "response_svm",
                               "response_candidates",
                               "pt_report",
                               "nn_require_coverage",
                               "iterate_tensor",
                               "stage_b"};
  for (const char *k : keys)
    if (key == k)
      return true;
  return false;
}

bool isCgv1PythonOnlyJobKey(const std::string &key) {
  static const char *keys[] = {
      "force",           "range",       "strength",
      "spin_strength",   "shapes",      "seed",
      "alpha_shapes",    "core_shapes", "compact_shapes",
      "relative_widths", "threads"};
  for (const char *k : keys)
    if (key == k)
      return true;
  return false;
}

bool isCgv2KnownJobKey(const std::string &key) {
  for (const JobKeyInfo &info : cgv2JobKeyInfos())
    if (key == info.name)
      return true;
  return false;
}

} // namespace gausscode
