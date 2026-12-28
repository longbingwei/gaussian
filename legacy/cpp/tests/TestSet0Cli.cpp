// O44 split 4: fast Set-0 force-set CLI gate (A=2 two-channel CSV/record and
// schema/capability error exits).
#include "TestHarness.h"

#include <cmath>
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

using namespace gausscode;
namespace fs = std::filesystem;

namespace {

void writeFile(const fs::path &path, const std::string &text) {
  std::ofstream out(path);
  out << text;
}

std::vector<std::vector<std::string>> readCsv(const fs::path &path) {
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

std::string readFirstLine(const fs::path &path) {
  std::ifstream in(path);
  std::string line;
  std::getline(in, line);
  return line;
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

void writeTritonFixture(const fs::path &path) {
  writeFile(path, "# fewbody-cg basis fixture v4\n"
                  "system triton\n"
                  "A 3\n"
                  "channel 0\n"
                  "sector 0 1 1 1 1\n"
                  "force spin-local 2.0 0.0 0.0\n"
                  "kernel_force spin-local 2.0 0.0 0.0\n"
                  "physconst hbarC=197.3269804 mN=939.0 mpi=138.03 gA=1.29 "
                  "fpi=92.4 massP=938.27208943 r_proton=0.84075 "
                  "r2_neutron=-0.1155\n"
                  "overlap_tolerance 1e-8\n"
                  "diagonal_floor 0.0\n"
                  "traps 0.0\n"
                  "levels 1\n"
                  "shapes 2\n"
                  "widths\n"
                  "1.1 0.4 0.4 0.9\n"
                  "0.7 -0.25 -0.25 1.3\n"
                  "directions\n"
                  "1.0 0.0\n"
                  "0.6 0.8\n");
}

void writeNalphaFixture(const fs::path &path) {
  writeFile(path, "# fewbody-cg basis fixture v4\n"
                  "system n-alpha\n"
                  "A 5\n"
                  "channel S\n"
                  "force spin-local 2.0 0.0 0.0\n"
                  "kernel_force spin-local 2.0 0.0 0.0\n"
                  "physconst hbarC=197.3269804 mN=939.0 mpi=138.03 gA=1.29 "
                  "fpi=92.4 massP=938.27208943 r_proton=0.84075 "
                  "r2_neutron=-0.1155\n"
                  "overlap_tolerance 1e-8\n"
                  "diagonal_floor 0.0\n"
                  "traps 20.0\n"
                  "levels 1\n"
                  "shapes 2\n"
                  "widths\n"
                  "0.5 0.01 0.0 0.0 0.01 0.7 0.01 0.0 0.0 0.01 0.6 0.01 0.0 "
                  "0.0 0.01 0.8\n"
                  "0.012 -0.001 0.0 0.0 -0.001 0.016 0.0 0.0 0.0 0.0 0.014 "
                  "0.0 0.0 0.0 0.0 0.018\n"
                  "directions\n"
                  "0.1 0.2 0.3 0.4\n"
                  "0.2 0.1 0.4 0.3\n");
}

void writeContactTable(const fs::path &path) {
  const EftRegulator reg{600.0, 2, 197.3269804};
  const RadialGrid grid = glTailGrid(16, 8, reg.lambdaFm());
  EftContactCoefficients cc;
  cc.c2sMevFm5 = 1.0;
  cc.c2tMevFm5 = 1.0;
  writeNNTable(path.string(), eftContactTable(grid, cc, reg));
}

std::string set0TritonInventoryText(bool withManyBody) {
  std::string text =
      "gausscode operator inventory v1\n"
      "force_set = 0\n"
      "parameter_set = set0-cli-triton\n"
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
  if (withManyBody)
    text += "term label=3nf-w1 kind=Scalar3NF placement=W1 kappa_fm2=2.0 "
            "strength=-4.0 regulator=none source=test\n"
            "term label=4nf-w1 kind=Model4NF placement=W1 kappa_fm2=1.2 "
            "strength=1.5 regulator=none source=test\n";
  return text;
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
  const fs::path dir =
      fs::temp_directory_path() /
      ("gausscode_set0_cli_" + std::to_string((long long)getpid()));
  fs::remove_all(dir);
  fs::create_directories(dir);
  const fs::path fixture = dir / "deuteron.txt";
  const fs::path contact = dir / "contact.txt";
  const fs::path inv = dir / "set0.inv";
  writeDeuteronFixture(fixture);
  writeContactTable(contact);
  writeFile(inv, set0InventoryText());

  const std::string quiet = " 2>/dev/null";
  const std::string bin = std::string("\"") + GAUSSCODE_BINARY + "\"";
  {
    const fs::path csv = dir / "out.csv";
    const fs::path rec = dir / "out.record";
    const std::string cmd =
        bin + " deuteron --basis \"" + fixture.string() + "\" --inventory \"" +
        inv.string() + "\" --force-set 0 --no-w1-3nf --no-w1-4nf --csv \"" +
        csv.string() + "\" --record \"" + rec.string() + "\"" + quiet;
    CHECK(std::system(cmd.c_str()) == 0);
    const auto rows = readCsv(csv);
    CHECK(rows.size() == 3);
    if (rows.size() == 3) {
      CHECK(rows[0].size() == 47 && rows[1].size() == 47 &&
            rows[2].size() == 47);
      CHECK(rows[0][41] == "force_set" && rows[0][42] == "h0_model" &&
            rows[0][43] == "parameter_set" && rows[0][44] == "three_nf" &&
            rows[0][45] == "pair_h0" && rows[0][46] == "pair_w1");
      CHECK(rows[1][0] == "deuteron" && rows[1][1] == "1S0");
      CHECK(rows[2][0] == "deuteron" && rows[2][1] == "3S1");
      CHECK_CLOSE(std::stod(rows[1][8]), -10.270601638, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][9]), -7.689006584, 2e-5);
      CHECK_CLOSE(std::stod(rows[2][8]), -10.270601638, 2e-5);
      CHECK_CLOSE(std::stod(rows[2][9]), -3.977210471, 2e-5);
      CHECK_CLOSE(std::stod(rows[1][14]), 1.413573366, 2e-5);
      CHECK(rows[1][22].empty() && rows[1][23] == "none");
      CHECK(rows[1][41] == "0" && rows[1][42] == "su4-common" &&
            rows[1][43] == "set0-cli" && rows[1][44] == "none");
      CHECK(rows[1][45] == "common:-30.0,range:2.0");
      CHECK(rows[1][46] == "singlet:-12.0,triplet:-6.0,range:1.7");
      CHECK(rows[2][41] == "0" && rows[2][43] == "set0-cli");
    }
    const std::string r = readFirstLine(rec);
    CHECK(r.find(" mode=perturbative ") != std::string::npos);
    CHECK(r.find(" force_set=0 ") != std::string::npos);
    CHECK(r.find(" h0_model=su4-common ") != std::string::npos);
    CHECK(r.find(" parameter_set=set0-cli ") != std::string::npos);
    CHECK(r.find(" three_nf=none four_nf=none ") != std::string::npos);
    CHECK(r.find(" pair_h0=common:-30.0,range:2.0 ") != std::string::npos);
    CHECK(r.find(" pair_w1=singlet:-12.0,triplet:-6.0,range:1.7 ") !=
          std::string::npos);
    CHECK(r.find(" inventory_tables=none inventory_tables_sha256=") !=
          std::string::npos);
    CHECK(r.find(" prescription=") == std::string::npos);
    CHECK(r.find(" status=ok") != std::string::npos);
  }
  // Force-set --term (H0) / --term-w1 (W1) overrides and job key term_w1.
  {
    const fs::path tfixture = dir / "triton.txt";
    const fs::path invFull = dir / "set0_triton.inv";
    const fs::path invNoMany = dir / "set0_triton_no_many.inv";
    writeTritonFixture(tfixture);
    writeFile(invFull, set0TritonInventoryText(true));
    writeFile(invNoMany, set0TritonInventoryText(false));
    auto runTriton = [&](const std::string &invPath, const std::string &extra,
                         const fs::path &csv, const fs::path &rec) {
      const std::string cmd =
          bin + " triton --basis \"" + tfixture.string() + "\" --inventory \"" +
          invPath + "\" --force-set 0 " + extra + " --csv \"" + csv.string() +
          "\" --record \"" + rec.string() + "\"" + quiet;
      return std::system(cmd.c_str());
    };
    auto readRow = [&](const fs::path &csv) {
      const auto rows = readCsv(csv);
      CHECK(rows.size() == 2 && rows[1].size() == 47);
      if (rows.size() == 2 && rows[1].size() == 47)
        return rows[1];
      return std::vector<std::string>();
    };

    const fs::path baseCsv = dir / "triton_base.csv";
    const fs::path baseRec = dir / "triton_base.rec";
    CHECK(runTriton(invFull.string(), "", baseCsv, baseRec) == 0);
    const auto baseRow = readRow(baseCsv);
    const std::string baseRecord = readFirstLine(baseRec);
    CHECK(baseRecord.find(" w1=3nf-w1,4nf-w1,") != std::string::npos);
    CHECK(baseRecord.find(" three_nf=W1 four_nf=W1 ") != std::string::npos);

    const std::string w1Override = "--term-w1 3,2.0,-8.0 --term-w1 4,1.2,3.0";
    const fs::path w1Csv = dir / "triton_w1.csv";
    const fs::path w1Rec = dir / "triton_w1.rec";
    CHECK(runTriton(invFull.string(), w1Override, w1Csv, w1Rec) == 0);
    const auto w1Row = readRow(w1Csv);
    const std::string w1Record = readFirstLine(w1Rec);
    CHECK(w1Record.find(" w1=3nf-w1,4nf-w1,") != std::string::npos);
    if (!baseRow.empty() && !w1Row.empty()) {
      CHECK_CLOSE(std::stod(w1Row[8]), std::stod(baseRow[8]), 1e-9);
      CHECK(std::fabs(std::stod(w1Row[9]) - std::stod(baseRow[9])) > 1e-4);
    }

    // The same override supplies missing W1 many-body terms.
    const fs::path supplyCsv = dir / "triton_supply.csv";
    const fs::path supplyRec = dir / "triton_supply.rec";
    CHECK(runTriton(invNoMany.string(), w1Override, supplyCsv, supplyRec) == 0);
    const auto supplyRow = readRow(supplyCsv);
    if (!w1Row.empty() && !supplyRow.empty()) {
      CHECK_CLOSE(std::stod(supplyRow[8]), std::stod(w1Row[8]), 1e-9);
      CHECK_CLOSE(std::stod(supplyRow[9]), std::stod(w1Row[9]), 1e-9);
    }

    // --term overrides/adds the H0 many-body terms and shows up in the
    // ordering record.
    const fs::path h0Csv = dir / "triton_h0.csv";
    const fs::path h0Rec = dir / "triton_h0.rec";
    CHECK(runTriton(invFull.string(), "--term 3,2.0,-5.0", h0Csv, h0Rec) == 0);
    const auto h0Row = readRow(h0Csv);
    const std::string h0Record = readFirstLine(h0Rec);
    CHECK(h0Record.find(" three_nf=H0,W1 four_nf=W1 ") != std::string::npos);
    CHECK(h0Record.find(" iterated=3nf-h0,nn-h0 ") != std::string::npos);
    if (!baseRow.empty() && !h0Row.empty()) {
      CHECK(std::fabs(std::stod(h0Row[8]) - std::stod(baseRow[8])) > 1e-4);
    }

    // Stage B is legacy table-driven only and is rejected up front for
    // force-set inventories.
    {
      const fs::path sbCsv = dir / "triton_stageb.csv";
      const fs::path sbRec = dir / "triton_stageb.rec";
      CHECK(runTriton(invFull.string(), "--iterate-tensor", sbCsv, sbRec) != 0);
    }

    // Job key term_w1 uses the same W1 override.
    const fs::path job = dir / "triton.job";
    const fs::path jobCsv = dir / "triton_job.csv";
    const fs::path jobRec = dir / "triton_job.rec";
    writeFile(job, "system = triton\n"
                   "basis = " +
                       tfixture.string() + "\ninventory = " + invFull.string() +
                       "\nforce_set = 0\n"
                       "term_w1 = 3,2.0,-8.0 4,1.2,3.0\n"
                       "csv = " +
                       jobCsv.string() + "\nrecord = " + jobRec.string() +
                       "\n");
    const std::string jobCmd = bin + " job \"" + job.string() + "\"" + quiet;
    CHECK(std::system(jobCmd.c_str()) == 0);
    const auto jobRow = readRow(jobCsv);
    if (!w1Row.empty() && !jobRow.empty()) {
      CHECK_CLOSE(std::stod(jobRow[8]), std::stod(w1Row[8]), 1e-9);
      CHECK_CLOSE(std::stod(jobRow[9]), std::stod(w1Row[9]), 1e-9);
    }

    // R178: --two-mt 1 exposes the physical A=3 helion (Z=2, N=1)
    // proton/charge radii; charge symmetry relates it to the triton row.
    {
      const fs::path heCsv = dir / "triton_he.csv";
      const fs::path heRec = dir / "triton_he.rec";
      CHECK(runTriton(invFull.string(), "--two-mt 1", heCsv, heRec) == 0);
      const auto heRow = readRow(heCsv);
      CHECK(readFirstLine(heRec).find(" two_mt=1 ") != std::string::npos);
      if (!baseRow.empty() && !heRow.empty()) {
        const double rmH = std::stod(baseRow[14]);
        const double rpH = std::stod(baseRow[16]);
        const double rchH = std::stod(baseRow[18]);
        const double rmHe = std::stod(heRow[14]);
        const double rpHe = std::stod(heRow[16]);
        const double rchHe = std::stod(heRow[18]);
        CHECK_CLOSE(rmHe, rmH, 1e-8);
        CHECK_CLOSE(rpHe * rpHe, 0.5 * (3.0 * rmH * rmH - rpH * rpH), 1e-7);
        CHECK(std::fabs(rchHe - rchH) > 1e-3);
      }
      const fs::path badCsv = dir / "triton_bad_mt.csv";
      const fs::path badRec = dir / "triton_bad_mt.rec";
      CHECK(runTriton(invFull.string(), "--two-mt 0", badCsv, badRec) != 0);
      CHECK(runTriton(invFull.string(), "--two-mt 1 --iterate-tensor", badCsv,
                      badRec) != 0);
      // Job key two_mt mirrors the flag.
      const fs::path mtJob = dir / "triton_mt.job";
      const fs::path mtJobCsv = dir / "triton_mt_job.csv";
      const fs::path mtJobRec = dir / "triton_mt_job.rec";
      writeFile(mtJob, "system = triton\n"
                       "basis = " +
                           tfixture.string() +
                           "\ninventory = " + invFull.string() +
                           "\nforce_set = 0\n"
                           "two_mt = 1\n"
                           "csv = " +
                           mtJobCsv.string() +
                           "\nrecord = " + mtJobRec.string() + "\n");
      const std::string mtCmd = bin + " job \"" + mtJob.string() + "\"" + quiet;
      CHECK(std::system(mtCmd.c_str()) == 0);
      const auto mtRow = readRow(mtJobCsv);
      CHECK(readFirstLine(mtJobRec).find(" two_mt=1 ") != std::string::npos);
      if (!heRow.empty() && !mtRow.empty()) {
        CHECK_CLOSE(std::stod(mtRow[14]), std::stod(heRow[14]), 1e-9);
        CHECK_CLOSE(std::stod(mtRow[16]), std::stod(heRow[16]), 1e-9);
      }
      // R189: --stop-at H0/W1 and job key stop_at.
      {
        const fs::path h0Csv = dir / "triton_stop_h0.csv";
        const fs::path h0Rec = dir / "triton_stop_h0.rec";
        CHECK(runTriton(invFull.string(), "--stop-at H0", h0Csv, h0Rec) == 0);
        const auto h0 = readRow(h0Csv);
        CHECK(readFirstLine(h0Rec).find(" stop_at=H0 ") != std::string::npos);
        const fs::path w1Csv = dir / "triton_stop_w1.csv";
        const fs::path w1Rec = dir / "triton_stop_w1.rec";
        CHECK(runTriton(invFull.string(), "--stop-at W1", w1Csv, w1Rec) == 0);
        const auto w1 = readRow(w1Csv);
        CHECK(readFirstLine(w1Rec).find(" stop_at=W1 ") != std::string::npos);
        if (!baseRow.empty() && !h0.empty() && !w1.empty()) {
          CHECK_CLOSE(std::stod(h0[8]), std::stod(baseRow[8]), 1e-12);
          CHECK(std::stod(h0[9]) == 0.0 && std::stod(h0[12]) == 0.0);
          CHECK(h0[7] == "0");
          CHECK_CLOSE(std::stod(w1[9]), std::stod(baseRow[9]), 1e-12);
          CHECK(std::stod(w1[12]) == 0.0);
          CHECK_CLOSE(std::stod(w1[13]),
                      std::stod(baseRow[8]) + std::stod(baseRow[9]), 1e-9);
        }
        const fs::path stopJob = dir / "triton_stop.job";
        const fs::path stopJobCsv = dir / "triton_stop_job.csv";
        const fs::path stopJobRec = dir / "triton_stop_job.rec";
        writeFile(
            stopJob,
            "system = triton\n"
            "basis = " +
                tfixture.string() + "\ninventory = " + invFull.string() +
                "\nforce_set = 0\nstop_at = H0\ncsv = " + stopJobCsv.string() +
                "\nrecord = " + stopJobRec.string() + "\n");
        const std::string stopCmd =
            bin + " job \"" + stopJob.string() + "\"" + quiet;
        CHECK(std::system(stopCmd.c_str()) == 0);
        CHECK(readFirstLine(stopJobRec).find(" stop_at=H0 ") !=
              std::string::npos);
        const auto stopRow = readRow(stopJobCsv);
        if (!h0.empty() && !stopRow.empty())
          CHECK_CLOSE(std::stod(stopRow[8]), std::stod(h0[8]), 1e-12);
      }
    }
  }
  // Error exits: force-set mismatch, missing W1-only disable flags, SD
  // contact capability rejection, and legacy inventory on deuteron.
  {
    const std::string base = bin + " deuteron --basis \"" + fixture.string() +
                             "\" --inventory \"" + inv.string() + "\" ";
    CHECK(std::system((base + "--force-set 1 --no-w1-3nf --no-w1-4nf" + quiet)
                          .c_str()) != 0);
    CHECK(std::system((base + "--force-set 0" + quiet).c_str()) != 0);
    // R189: --stop-at is perturbative-only and requires W2 with response SVM.
    CHECK(std::system((bin + " deuteron --basis \"" + fixture.string() +
                       "\" --stop-at H0" + quiet)
                          .c_str()) != 0);
    CHECK(std::system((base +
                       "--force-set 0 --no-w1-3nf --no-w1-4nf "
                       "--stop-at H0 --response-svm" +
                       quiet)
                          .c_str()) != 0);

    std::string withSD = set0InventoryText();
    withSD += "term label=csd-w1 kind=DerivativeContact channel=SD "
              "placement=W1 strength=0.2 regulator=gaussian2:Lambda=600MeV "
              "source=analytic-contacts table=contact.txt\n";
    const fs::path sdInv = dir / "set0_sd.inv";
    writeFile(sdInv, withSD);
    const std::string sdCmd =
        bin + " deuteron --basis \"" + fixture.string() + "\" --inventory \"" +
        sdInv.string() + "\" --force-set 0 --no-w1-3nf --no-w1-4nf " + quiet;
    CHECK(std::system(sdCmd.c_str()) != 0);

    // R186: perturbative A=5/6 cluster runs reject an explicit --sector
    // (previously silently ignored); a fixture sector line stays SU(4)
    // metadata only.
    {
      const fs::path nalpha = dir / "nalpha.txt";
      writeNalphaFixture(nalpha);
      const fs::path secErr = dir / "sector.err";
      const std::string sectorCmd =
          bin + " n-alpha --basis \"" + nalpha.string() + "\" --inventory \"" +
          inv.string() + "\" --force-set 0 --sector " + "0,1,1,1,1 2> \"" +
          secErr.string() + "\"";
      CHECK(std::system(sectorCmd.c_str()) != 0);
      std::ifstream in(secErr);
      std::ostringstream errText;
      errText << in.rdbuf();
      CHECK(errText.str().find("do not take --sector") != std::string::npos);
    }

    const fs::path legacy = dir / "legacy.inv";
    writeFile(legacy,
              "gausscode operator inventory v1\n"
              "prescription = su4-study\n"
              "term label=nn-h0 kind=NNCommon strength=-30.0 range_fm=2.0 "
              "regulator=none source=test\n"
              "term label=c1s0-w1 kind=DerivativeContact channel=1S0 "
              "strength=-0.5 regulator=gaussian2:Lambda=600MeV "
              "source=analytic-contacts table=contact.txt\n");
    const std::string legacyBase = bin + " deuteron --basis \"" +
                                   fixture.string() + "\" --inventory \"" +
                                   legacy.string() + "\" ";
    CHECK(std::system((legacyBase + quiet).c_str()) != 0);
    // Legacy inventories reject --term-w1; force-set H0 overrides must be
    // 3NF/4NF projector terms (body rank 3 or 4).
    CHECK(std::system((legacyBase +
                       "--no-w1-3nf --no-w1-4nf --term-w1 "
                       "3,2.0,-4.0" +
                       quiet)
                          .c_str()) != 0);
    CHECK(std::system((base +
                       "--force-set 0 --no-w1-3nf --no-w1-4nf "
                       "--term 2,2.0,-4.0" +
                       quiet)
                          .c_str()) != 0);
  }

  fs::remove_all(dir);
  return gausscode_test::finish("TestSet0Cli");
}
