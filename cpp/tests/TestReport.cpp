// O47 native table output (TableOutput) and the `--format csv|table` /
// `format` CLI switch: renderer layout, optional columns, provenance
// footer, byte-identical default CSV and fast CLI round-trips.
#include "TestHarness.h"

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

#include "gausscode/EftOperators.h"
#include "gausscode/Momentum.h"
#include "gausscode/PhysConst.h"
#include "gausscode/TableOutput.h"

using namespace gausscode;
namespace fs = std::filesystem;

namespace {

void writeFile(const fs::path &path, const std::string &text) {
  std::ofstream out(path);
  out << text;
}

std::string readAll(const fs::path &path) {
  std::ifstream in(path, std::ios::binary);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

std::vector<std::string> lines(const std::string &text) {
  std::vector<std::string> out;
  std::istringstream in(text);
  std::string line;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    out.push_back(line);
  }
  return out;
}

// Aligned cells are separated by runs of at least two spaces (single spaces
// inside a cell stay part of the cell).
std::vector<std::string> columns(const std::string &line) {
  std::vector<std::string> out;
  std::string cur;
  size_t i = 0;
  while (i < line.size()) {
    if (line[i] == ' ') {
      size_t j = i;
      while (j < line.size() && line[j] == ' ')
        ++j;
      if (j - i >= 2) {
        if (!cur.empty()) {
          out.push_back(cur);
          cur.clear();
        }
      } else if (!cur.empty()) {
        cur += ' ';
      }
      i = j;
    } else {
      cur += line[i++];
    }
  }
  if (!cur.empty())
    out.push_back(cur);
  return out;
}

std::vector<std::vector<std::string>> readCsv(const fs::path &path) {
  std::vector<std::vector<std::string>> rows;
  for (const std::string &line : lines(readAll(path))) {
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

int columnIndex(const std::vector<std::string> &header,
                const std::string &name) {
  const auto it = std::find(header.begin(), header.end(), name);
  return it == header.end() ? -1 : (int)(it - header.begin());
}

std::string fixed6(double value) {
  if (value == 0.0)
    value = 0.0;
  char buf[64];
  std::snprintf(buf, sizeof buf, "%.6f", value);
  return buf;
}

std::string runCapture(const std::string &bin, const std::string &args,
                       const fs::path &out, const fs::path &err) {
  const std::string cmd = bin + " " + args + " > \"" + out.string() +
                          "\" 2> \"" + err.string() + "\"";
  return std::to_string(std::system(cmd.c_str()));
}

void writeDeuteronFixture(const fs::path &path) {
  writeFile(path, "# fewbody-cg basis fixture v4\n"
                  "system deuteron\n"
                  "A 2\n"
                  "channel 0\n"
                  "force spin-local 2.0 0.0 0.0\n"
                  "kernel_force spin-local 2.0 0.0 0.0\n"
                  "physconst hbarC=197.3269804 mN=939.0 mpi=138.03 gA=1.29 "
                  "fpi=92.4 massP=938.27208943 r_proton=0.84075 "
                  "r2_neutron=-0.1155\n"
                  "overlap_tolerance 1e-8\n"
                  "diagonal_floor 0.0\n"
                  "traps 0.5\n"
                  "levels 1\n"
                  "shapes 4\n"
                  "widths\n"
                  "0.6\n1.0\n1.7\n3.0\n"
                  "directions\n"
                  "0\n0\n0\n0\n");
}

void writeContactTable(const fs::path &path) {
  const EftRegulator reg{600.0, 2, 197.3269804};
  const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
  EftContactCoefficients cc;
  cc.c2sMevFm5 = 1.0;
  cc.c2tMevFm5 = 1.0;
  writeNNTable(path.string(), eftContactTable(grid, cc, reg));
}

std::string set0InventoryText() {
  return "gausscode operator inventory v1\n"
         "force_set = 0\n"
         "parameter_set = set0-cli\n"
         "h0_model = su4-common\n"
         "term label=nn-h0 kind=NNCommon placement=H0 strength=-30.0 "
         "range_fm=2.0 regulator=none source=test\n"
         "term label=pair-w1 kind=SeparablePair placement=W1 "
         "singlet_strength=-12.0 triplet_strength=-6.0 range_fm=1.7 "
         "regulator=separable source=test\n"
         "term label=c1s0-w1 kind=DerivativeContact channel=1S0 placement=W1 "
         "strength=-0.5 regulator=gaussian2:Lambda=600MeV "
         "source=analytic-contacts table=contact.txt\n"
         "term label=c3s1-w1 kind=DerivativeContact channel=3S1 placement=W1 "
         "strength=-0.5 regulator=gaussian2:Lambda=600MeV "
         "source=analytic-contacts table=contact.txt\n";
}

} // namespace

int main() {
  // 1. Dense renderer: optional columns, missing values, footer, determinism.
  {
    LevelRow a;
    a.system = "triton";
    a.channel = "0";
    a.h0Mev = 12.0;
    a.index = 0;
    a.shapes = 4;
    a.rank = 3;
    a.energyMev = -8.482;
    a.matterRadiusFm = 1.6;
    a.alphaEnergyMev = -7.5;
    a.pointProtonRadiusFm = 1.59;
    a.chargeRadiusFm = 1.6;
    LevelRow b;
    b.system = "triton";
    b.channel = "0";
    b.h0Mev = 12.0;
    b.index = 1;
    b.shapes = 4;
    b.rank = 4;
    b.energyMev = -1.0;
    b.matterRadiusFm = 9.0;
    Interaction force;
    force.kind = "spin-local";
    force.rangeFm = 2.0;
    force.strengthMev = -30.0;
    force.spinMev = -5.0;
    std::ostringstream out;
    writeLevelTable(out, {a, b}, force);
    std::ostringstream again;
    writeLevelTable(again, {a, b}, force);
    CHECK(out.str() == again.str());
    const auto ls = lines(out.str());
    CHECK(ls.size() == 4);
    if (ls.size() == 4) {
      const auto hdr = columns(ls[0]);
      CHECK(hdr ==
            std::vector<std::string>(
                {"system", "channel", "h0_mev", "index", "shapes", "rank",
                 "energy_mev", "matter_radius_fm", "alpha_energy_mev",
                 "point_proton_radius_fm", "charge_radius_fm"}));
      const auto r0 = columns(ls[1]);
      const auto r1 = columns(ls[2]);
      CHECK(r0.size() == 11 && r1.size() == 11);
      if (r0.size() == 11 && r1.size() == 11) {
        CHECK(r0[0] == "triton" && r0[1] == "0" && r0[2] == "12.000000" &&
              r0[3] == "0" && r0[4] == "4" && r0[5] == "3" &&
              r0[6] == "-8.482000" && r0[7] == "1.600000" &&
              r0[8] == "-7.500000" && r0[9] == "1.590000" &&
              r0[10] == "1.600000");
        CHECK(r1[3] == "1" && r1[5] == "4" && r1[6] == "-1.000000" &&
              r1[8] == "-" && r1[9] == "-" && r1[10] == "-");
      }
      CHECK(ls[3] == "force: kind=spin-local range_fm=2.0 "
                     "strength_mev=-30.0 spin_mev=-5.0");
    }
    // Without optional fields the optional columns are omitted entirely.
    std::ostringstream plain;
    writeLevelTable(plain, {b}, force);
    const auto plainLines = lines(plain.str());
    CHECK(!plainLines.empty() && columns(plainLines[0]).size() == 8);
  }

  // 2. Perturbative renderer: force-set provenance, optional SVM column.
  {
    PerturbativeRow r;
    r.system = "deuteron";
    r.channel = "1S0";
    r.h0Mev = 0.5;
    r.index = 0;
    r.shapes = 4;
    r.referenceRank = 2;
    r.totalRank = 4;
    r.responseDimension = 2;
    r.e0Mev = -10.0;
    r.e1Mev = -2.0;
    r.e2DirectMev = 0.25;
    r.e2IterMev = -0.5;
    r.e2Mev = -0.25;
    r.cumulativeMev = -12.25;
    r.matterRadiusFm = 1.4;
    r.deltaMatterRadiusFm = 0.01;
    r.forceSet = "0";
    r.h0Model = "su4-common";
    r.parameterSet = "set0-cli";
    r.threeNf = "none";
    r.pairH0 = "common:-30.0,range:2.0";
    r.pairW1 = "singlet:-12.0,triplet:-6.0,range:1.7";
    r.iteration = "none";
    r.tensorMode = "none";
    r.hasW2 = true;
    r.h0TableSha256 = "0123456789abcdef0123456789abcdef";
    PerturbativeRow r2 = r;
    r2.channel = "3S1";
    r2.e1Mev = -1.5;
    r2.responseSvm = "converged";
    r2.responseSvmKets = 5;
    r2.pointProtonRadiusFm = 1.58;
    r2.deltaPointProtonRadiusFm = -0.02;
    std::ostringstream out;
    writePerturbativeTable(out, {r, r2});
    const auto ls = lines(out.str());
    CHECK(ls.size() == 6);
    if (ls.size() == 6) {
      const auto hdr = columns(ls[0]);
      CHECK(std::find(hdr.begin(), hdr.end(), "e0_mev") != hdr.end());
      CHECK(std::find(hdr.begin(), hdr.end(), "cumulative_mev") != hdr.end());
      CHECK(std::find(hdr.begin(), hdr.end(), "point_proton_radius_fm") !=
            hdr.end());
      CHECK(std::find(hdr.begin(), hdr.end(), "charge_radius_fm") == hdr.end());
      CHECK(std::find(hdr.begin(), hdr.end(), "response_svm") != hdr.end());
      const auto r0 = columns(ls[1]);
      const auto r1 = columns(ls[2]);
      CHECK(r0.size() == hdr.size() && r1.size() == hdr.size());
      if (r0.size() == hdr.size() && r1.size() == hdr.size()) {
        const int e0 = columnIndex(hdr, "e0_mev");
        const int e2 = columnIndex(hdr, "e2_mev");
        const int pp = columnIndex(hdr, "point_proton_radius_fm");
        const int svm = columnIndex(hdr, "response_svm");
        CHECK(r0[e0] == "-10.000000" && r0[e2] == "-0.250000");
        CHECK(r0[pp] == "-" && r1[pp] == "1.580000");
        CHECK(r0[svm] == "off");
        CHECK(r1[svm] == "converged");
      }
      CHECK(ls[3] == "provenance: force_set=0 h0_model=su4-common "
                     "parameter_set=set0-cli three_nf=none "
                     "pair_h0=common:-30.0,range:2.0 "
                     "pair_w1=singlet:-12.0,triplet:-6.0,range:1.7");
      CHECK(ls[4] == "provenance: iteration=none tensor_mode=none pieces=- "
                     "h0_table=0123456789ab.. w1_table=- w2_table=-");
      CHECK(ls[5] == "provenance: d_wave_probability=0.000000 has_w2=true "
                     "w2_deferred_terms=0 reference_blocks=1");
    }
    // R236 cgv2 summary: compact per-channel blocks, pair formatting,
    // optional fields, Set-2 observables and provenance separation.
    {
      PerturbativeRow s;
      s.system = "deuteron";
      s.channel = "1S0";
      s.h0Mev = 0.5;
      s.e0Mev = -10.0;
      s.e1Mev = -2.0;
      s.e2Mev = -0.25;
      s.cumulativeMev = -12.25;
      s.matterRadiusFm = 1.4;
      s.deltaMatterRadiusFm = 0.01;
      s.pointProtonRadiusFm = 1.58;
      s.deltaPointProtonRadiusFm = -0.02;
      s.chargeRadiusFm = 1.6;
      s.deltaChargeRadiusFm = 0.03;
      s.forceSet = "0";
      s.h0Model = "su4-common";
      s.parameterSet = "set0-cli";
      s.threeNf = "none";
      s.pairH0 = "common:-30.0,range:2.0";
      s.pairW1 = "singlet:-12.0,triplet:-6.0,range_s:1.6,range_t:1.8";
      s.iteration = "none";
      s.tensorMode = "none";
      s.hasW2 = true;
      s.responseSvm = "converged";
      s.responseSvmKets = 5;
      PerturbativeRow s2 = s;
      s2.channel = "3S1";
      s2.pointProtonRadiusFm.reset();
      s2.deltaPointProtonRadiusFm.reset();
      s2.chargeRadiusFm.reset();
      s2.deltaChargeRadiusFm.reset();
      PerturbativeSummaryContext ctx;
      ctx.stopLevel = "W2";
      ctx.pairObservables =
          "h0:singlet:a=-18.9,re=2.75;triplet:a=5.42,re=1.753";
      PerturbativeSummaryManyBody h0Term;
      h0Term.placement = "H0";
      h0Term.bodyRank = 3;
      h0Term.label = "3nf-h0";
      h0Term.kappaFm2 = 1.0;
      h0Term.strengthMev = 12.1012896718457;
      h0Term.source = "fit-B3H-8.4818MeV";
      ctx.manyBody.push_back(h0Term);
      PerturbativeSummaryManyBody w1Term;
      w1Term.placement = "W1";
      w1Term.bodyRank = 4;
      w1Term.label = "4nf-w1";
      w1Term.kappaFm2 = 1.2;
      w1Term.strengthMev = 1.5;
      w1Term.source = "example";
      ctx.manyBody.push_back(w1Term);
      std::ostringstream summary;
      writePerturbativeSummary(summary, {s, s2}, ctx);
      const std::string text = summary.str();
      CHECK(text.find("system: deuteron\n") != std::string::npos);
      CHECK(text.find("force set: 0 (su4-common, set0-cli)\n") !=
            std::string::npos);
      CHECK(text.find("trap hbar*omega0: 0.5 MeV\n") != std::string::npos);
      CHECK(text.find("stop level: W2\n") != std::string::npos);
      CHECK(text.find("many-body inventory:\n") != std::string::npos);
      CHECK(text.find("  H0  3NF  3nf-h0  kappa=1.0 fm^-2  "
                      "g=12.1012896718457 MeV\n") != std::string::npos);
      CHECK(text.find("           source=fit-B3H-8.4818MeV\n") !=
            std::string::npos);
      CHECK(text.find("  W1  4NF  4nf-w1  kappa=1.2 fm^-2  "
                      "g=1.5 MeV\n") != std::string::npos);
      CHECK(text.find("           source=example\n") != std::string::npos);
      CHECK(text.find("channel: 1S0\n") != std::string::npos);
      CHECK(text.find("channel: 3S1\n") != std::string::npos);
      CHECK(text.find("g_s = g_t = -30.0 MeV, R = 2.0 fm\n") !=
            std::string::npos);
      CHECK(text.find("g_s = -12.0 MeV, R_s = 1.6 fm; "
                      "g_t = -6.0 MeV, R_t = 1.8 fm\n") != std::string::npos);
      CHECK(text.find("1S0 a = -18.9 fm, r_e = 2.75 fm\n") !=
            std::string::npos);
      CHECK(text.find("3S1 a = 5.42 fm, r_e = 1.753 fm\n") !=
            std::string::npos);
      CHECK(text.find("response SVM") != std::string::npos);
      CHECK(text.find("converged (5 kets)\n") != std::string::npos);
      CHECK(text.find("provenance: force_set=0 h0_model=su4-common\n") !=
            std::string::npos);
      CHECK(text.find("provenance: parameter_set=set0-cli three_nf=none\n") !=
            std::string::npos);
      CHECK(text.find("provenance: iteration=none tensor_mode=none "
                      "has_w2=true\n") != std::string::npos);
      CHECK(text.find("r_p") != std::string::npos);
      CHECK(text.find("dr_p") != std::string::npos);
      // Optional radii are omitted from the second row.
      const size_t second = text.find("channel: 3S1");
      CHECK(second != std::string::npos &&
            text.find("r_p", second) == std::string::npos);
      CHECK(text.find("e0_mev") == std::string::npos);
      size_t maxWidth = 0;
      for (const std::string &line : lines(text))
        maxWidth = std::max(maxWidth, line.size());
      CHECK(maxWidth <= 100);
      // Small negative values that round to zero must not print -0.000000.
      PerturbativeRow tiny;
      tiny.system = "a6";
      tiny.channel = "A=6 cluster L=0";
      tiny.e2Mev = -1e-8;
      std::ostringstream tinyOut;
      writePerturbativeSummary(tinyOut, {tiny}, PerturbativeSummaryContext{});
      const std::string tinyText = tinyOut.str();
      CHECK(tinyText.find("-0.000000") == std::string::npos);
      CHECK(tinyText.find("0.000000 MeV\n") != std::string::npos);
      size_t tinyWidth = 0;
      for (const std::string &line : lines(tinyText))
        tinyWidth = std::max(tinyWidth, line.size());
      CHECK(tinyWidth <= 100);
      // Malformed pair records are shown verbatim (no silent data loss).
      PerturbativeRow bad;
      bad.system = "deuteron";
      bad.channel = "1S0";
      bad.forceSet = "0";
      bad.pairH0 = "mystery";
      std::ostringstream badOut;
      writePerturbativeSummary(badOut, {bad}, PerturbativeSummaryContext{});
      CHECK(badOut.str().find("  pair H0        mystery\n") !=
            std::string::npos);
      std::ostringstream emptyOut;
      writePerturbativeSummary(emptyOut, {}, PerturbativeSummaryContext{});
      CHECK(emptyOut.str().empty());
    }
    // Legacy prescription provenance line.
    PerturbativeRow legacy = r;
    legacy.forceSet.clear();
    legacy.h0Model.clear();
    legacy.parameterSet.clear();
    legacy.threeNf.clear();
    legacy.pairH0.clear();
    legacy.pairW1.clear();
    legacy.prescription = "su4-study";
    legacy.fourNf = "H0:3NF";
    legacy.hasW2 = false;
    std::ostringstream lout;
    writePerturbativeTable(lout, {legacy});
    const auto lls = lines(lout.str());
    CHECK(lls.size() == 5);
    if (lls.size() == 5)
      CHECK(lls[2] == "provenance: prescription=su4-study four_nf=H0:3NF");
    std::ostringstream legacySummary;
    writePerturbativeSummary(legacySummary, {legacy},
                             PerturbativeSummaryContext{});
    const std::string legacyText = legacySummary.str();
    CHECK(legacyText.find("prescription: su4-study\n") != std::string::npos);
    CHECK(legacyText.find("four_nf: H0:3NF\n") != std::string::npos);
    CHECK(legacyText.find("force set:") == std::string::npos);
    CHECK(legacyText.find(
              "provenance: prescription=su4-study four_nf=H0:3NF\n") !=
          std::string::npos);
    size_t legacyWidth = 0;
    for (const std::string &line : lines(legacyText))
      legacyWidth = std::max(legacyWidth, line.size());
    CHECK(legacyWidth <= 100);
  }

  // 3. CLI: default CSV byte-identical, table/CSV file behavior, job key.
  const fs::path dir =
      fs::temp_directory_path() /
      ("gausscode_report_" + std::to_string((long long)getpid()));
  fs::remove_all(dir);
  fs::create_directories(dir);
  const std::string bin = std::string("\"") + GAUSSCODE_BINARY + "\"";
  const fs::path fixture =
      fs::path(GAUSSCODE_FIXTURE_DIR) / "deuteron_small_separable.txt";
  const fs::path baseCsv = dir / "base.csv";
  const fs::path csvOut = dir / "stdout_csv.txt";
  const fs::path tableOut = dir / "table.txt";
  const fs::path tableOut2 = dir / "table2.txt";
  const fs::path bothCsv = dir / "both.csv";
  const fs::path baseBothCsv = dir / "base_both.csv";
  const fs::path err = dir / "err.txt";
  CHECK(std::system((bin + " deuteron --basis \"" + fixture.string() +
                     "\" --csv \"" + baseCsv.string() + "\"" + " 2>/dev/null")
                        .c_str()) == 0);
  CHECK(runCapture(bin,
                   "deuteron --basis \"" + fixture.string() + "\" --format csv",
                   csvOut, err) == "0");
  CHECK(readAll(csvOut) == readAll(baseCsv));
  CHECK(runCapture(
            bin, "deuteron --basis \"" + fixture.string() + "\" --format table",
            tableOut, err) == "0");
  CHECK(runCapture(bin,
                   "deuteron --basis \"" + fixture.string() +
                       "\" --format table --csv \"" + bothCsv.string() + "\"",
                   tableOut2, err) == "0");
  CHECK(readAll(tableOut) == readAll(tableOut2));
  CHECK(readAll(bothCsv) == readAll(baseCsv));
  {
    const auto csv = readCsv(baseCsv);
    const auto ls = lines(readAll(tableOut));
    CHECK(csv.size() >= 2 && ls.size() == (size_t)csv.size() + 1);
    if (csv.size() >= 2 && ls.size() == (size_t)csv.size() + 1) {
      std::vector<std::string> expectedHeader = {
          "system", "channel", "h0_mev",     "index",
          "shapes", "rank",    "energy_mev", "matter_radius_fm"};
      for (const char *optional :
           {"alpha_energy_mev", "relative_energy_mev", "point_proton_radius_fm",
            "charge_radius_fm"}) {
        const int idx = columnIndex(csv[0], optional);
        bool present = false;
        for (size_t r = 1; idx >= 0 && r < csv.size(); ++r)
          present = present || !csv[r][idx].empty();
        if (present)
          expectedHeader.emplace_back(optional);
      }
      const auto hdr = columns(ls[0]);
      CHECK(hdr == expectedHeader);
      const auto r0 = columns(ls[1]);
      CHECK(r0.size() == expectedHeader.size());
      if (r0.size() == expectedHeader.size()) {
        for (size_t c = 0; c < expectedHeader.size(); ++c) {
          const int idx = columnIndex(csv[0], expectedHeader[c]);
          CHECK(idx >= 0);
          if (idx < 0)
            continue;
          if (expectedHeader[c] == "system" || expectedHeader[c] == "channel" ||
              expectedHeader[c] == "index" || expectedHeader[c] == "shapes" ||
              expectedHeader[c] == "rank")
            CHECK(r0[c] == csv[1][idx]);
          else if (csv[1][idx].empty())
            CHECK(r0[c] == "-");
          else
            CHECK(r0[c] == fixed6(std::stod(csv[1][idx])));
        }
      }
      CHECK(ls.back().find("force: kind=") == 0);
    }
  }

  // Job key format = table matches the flag output; bad format fails.
  {
    const fs::path job = dir / "table.job";
    writeFile(job, "system = deuteron\nbasis = " + fixture.string() +
                       "\nformat = table\n");
    const fs::path jobOut = dir / "job_table.txt";
    CHECK(runCapture(bin, "job \"" + job.string() + "\"", jobOut, err) == "0");
    CHECK(readAll(jobOut) == readAll(tableOut));
    // --format is accepted in job mode and overrides the job key.
    const fs::path csvKeyJob = dir / "csvformat.job";
    writeFile(csvKeyJob, "system = deuteron\nbasis = " + fixture.string() +
                             "\nformat = csv\n");
    const fs::path flagOut = dir / "job_flag_table.txt";
    CHECK(runCapture(bin, "job \"" + csvKeyJob.string() + "\" --format table",
                     flagOut, err) == "0");
    CHECK(readAll(flagOut) == readAll(tableOut));
    const fs::path eqOut = dir / "job_flag_eq_table.txt";
    CHECK(runCapture(bin, "job \"" + csvKeyJob.string() + "\" --format=table",
                     eqOut, err) == "0");
    CHECK(readAll(eqOut) == readAll(tableOut));
    CHECK(runCapture(bin, "job \"" + csvKeyJob.string() + "\" --format xml",
                     flagOut, err) != "0");
    CHECK(readAll(err).find("--format expects csv or table") !=
          std::string::npos);
    const fs::path badJob = dir / "bad.job";
    writeFile(badJob, "system = deuteron\nbasis = " + fixture.string() +
                          "\nformat = xml\n");
    const fs::path badOut = dir / "bad_out.txt";
    CHECK(runCapture(bin, "job \"" + badJob.string() + "\"", badOut, err) !=
          "0");
    CHECK(readAll(err).find("format expects csv or table") !=
          std::string::npos);
    CHECK(runCapture(
              bin, "deuteron --basis \"" + fixture.string() + "\" --format xml",
              badOut, err) != "0");
    CHECK(readAll(err).find("--format expects csv or table") !=
          std::string::npos);
  }

  // 4. Perturbative CLI table: values match CSV, provenance footer present.
  {
    const fs::path pfixture = dir / "deuteron.txt";
    const fs::path contact = dir / "contact.txt";
    const fs::path inv = dir / "set0.inv";
    writeDeuteronFixture(pfixture);
    writeContactTable(contact);
    writeFile(inv, set0InventoryText());
    const fs::path ptCsv = dir / "pt.csv";
    const fs::path ptTable = dir / "pt_table.txt";
    const std::string args =
        "deuteron --basis \"" + pfixture.string() + "\" --inventory \"" +
        inv.string() + "\" --force-set 0 --no-w1-3nf --no-w1-4nf --csv \"" +
        ptCsv.string() + "\" --format table";
    CHECK(runCapture(bin, args, ptTable, err) == "0");
    const auto csv = readCsv(ptCsv);
    const auto ls = lines(readAll(ptTable));
    CHECK(csv.size() == 3 && ls.size() == 6);
    if (csv.size() == 3 && ls.size() == 6) {
      const auto hdr = columns(ls[0]);
      const auto r0 = columns(ls[1]);
      const auto r1 = columns(ls[2]);
      CHECK(r0.size() == hdr.size() && r1.size() == hdr.size());
      CHECK(std::find(hdr.begin(), hdr.end(), "e0_mev") != hdr.end());
      CHECK(std::find(hdr.begin(), hdr.end(), "delta_matter_radius_fm") !=
            hdr.end());
      if (r0.size() == hdr.size() && r1.size() == hdr.size()) {
        const int ch = columnIndex(hdr, "channel");
        const int e0 = columnIndex(hdr, "e0_mev");
        const int e1 = columnIndex(hdr, "e1_mev");
        const int e2 = columnIndex(hdr, "e2_mev");
        const int cum = columnIndex(hdr, "cumulative_mev");
        CHECK(r0[ch] == "1S0" && r1[ch] == "3S1");
        CHECK(r0[e0] == fixed6(std::stod(csv[1][8])));
        CHECK(r0[e1] == fixed6(std::stod(csv[1][9])));
        CHECK(r0[e2] == fixed6(std::stod(csv[1][12])));
        CHECK(r0[cum] == fixed6(std::stod(csv[1][13])));
        CHECK(r1[e1] == fixed6(std::stod(csv[2][9])));
      }
      CHECK(ls[3] == "provenance: force_set=0 h0_model=su4-common "
                     "parameter_set=set0-cli three_nf=none "
                     "pair_h0=common:-30.0,range:2.0 "
                     "pair_w1=singlet:-12.0,triplet:-6.0,range:1.7");
      CHECK(ls[4].find("provenance: iteration=") == 0);
      CHECK(ls[5].find("provenance: d_wave_probability=") == 0);
    }
  }
  fs::remove_all(dir);
  return gausscode_test::finish("TestReport");
}
