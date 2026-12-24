// Job files (JobFile.h) and the `gausscode job` subcommand: fdv2 parsing
// conventions, the physical-constant keys, byte-identical output to the
// flag invocation, key=value overrides, stdin and the record additions.
#include "TestHarness.h"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

#include "gausscode/JobFile.h"
#include "gausscode/PhysConst.h"

using namespace gausscode;
namespace fs = std::filesystem;

namespace {

fs::path tempPath(const std::string &tag) {
  return fs::temp_directory_path() / ("gausscode_job_" + tag);
}

std::string readAll(const fs::path &path) {
  std::ifstream in(path, std::ios::binary);
  std::ostringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

int run(const std::string &arguments) {
  const std::string command =
      std::string("\"") + GAUSSCODE_BINARY + "\" " + arguments;
  return std::system(command.c_str());
}

bool throwsInvalid(const std::function<void()> &fn) {
  try {
    fn();
  } catch (const std::invalid_argument &) {
    return true;
  }
  return false;
}

} // namespace

int main() {
  // 1. Parse vectors: comments, continuation, last wins, malformed lines.
  {
    std::istringstream in("# leading comment\n"
                          "\n"
                          "system = triton   # trailing comment\n"
                          "levels = 2\n"
                          "levels = 3\n"
                          "not a key value line\n"
                          "empty =\n"
                          "= value\n"
                          "joined = 1.5 &\n"
                          "  2.5\n"
                          "flag_on = yes\n"
                          "flag_off = off\n"
                          "unknown_key = kept\n");
    JobFile job;
    job.loadStream(in, "test");
    CHECK(job.get("system", "") == "triton");
    CHECK(job.getInt("levels", 0) == 3);
    CHECK(job.get("joined", "") == "1.5 2.5");
    CHECK(job.flag("flag_on", false));
    CHECK(!job.flag("flag_off", true));
    CHECK(job.flag("missing", true) && !job.flag("missing", false));
    CHECK(job.get("unknown_key", "") == "kept");
    CHECK(!job.has("not a key value line") && !job.has("empty"));
    CHECK(!job.has(""));
    CHECK(throwsInvalid([&] { (void)job.getDouble("system", 0.0); }));
    CHECK_CLOSE(job.getDouble("levels", 0.0), 3.0, 0.0);
  }
  // 2. Number lists (same helper as fdv2).
  {
    const std::vector<double> values = parseNumList("0.5 1 2.0");
    CHECK(values.size() == 3 && values[0] == 0.5 && values[1] == 1.0 &&
          values[2] == 2.0);
    CHECK(throwsInvalid([] { (void)parseNumList("  "); }));
  }
  // 3. Physical-constant keys, aliases, conflict and validation.
  {
    JobFile job;
    std::istringstream in("mN = 940.0\nmpi = 139.57\ngA = 1.27\nfpi = 92.2\n"
                          "hbarC = 197.3\nmassP = 938.27\nr_proton = 0.84\n"
                          "r2_neutron = -0.116\n");
    job.loadStream(in, "test");
    const PhysConst pc = physConstFromJob(job);
    CHECK(pc.massN == 940.0 && pc.massPi == 139.57 && pc.gA == 1.27 &&
          pc.fpi == 92.2 && pc.hbarC == 197.3 && pc.massP == 938.27 &&
          pc.protonChargeRadiusFm == 0.84 &&
          pc.neutronChargeRadiusSqFm2 == -0.116);
    JobFile alias;
    std::istringstream in2("massN = 940.0\nmassPi = 139.57\n");
    alias.loadStream(in2, "test");
    const PhysConst pc2 = physConstFromJob(alias);
    CHECK(pc2.massN == 940.0 && pc2.massPi == 139.57);
    JobFile conflict;
    std::istringstream in3("mN = 940.0\nmassN = 941.0\n");
    conflict.loadStream(in3, "test");
    CHECK(throwsInvalid([&] { (void)physConstFromJob(conflict); }));
    JobFile bad;
    std::istringstream in4("mN = -1\n");
    bad.loadStream(in4, "test");
    CHECK(throwsInvalid([&] { (void)physConstFromJob(bad); }));
  }
  // 4. Baseline values equal fdv2's constants and the record text format.
  {
    const PhysConst pc;
    CHECK(pc.hbarC == 197.3269804 && pc.massN == 939.0 && pc.massPi == 138.03 &&
          pc.gA == 1.29 && pc.fpi == 92.4 && pc.massP == 938.27208943 &&
          pc.protonChargeRadiusFm == 0.84075 &&
          pc.neutronChargeRadiusSqFm2 == -0.1155);
    CHECK_CLOSE(pc.K(), 41.46745175056654, 1e-12);
    CHECK_CLOSE(pc.darwinFoldyFm2(),
                0.75 * (197.3269804 / 938.27208943) *
                    (197.3269804 / 938.27208943),
                1e-18);
    std::ostringstream out;
    pc.dump(out);
    CHECK(out.str() ==
          "hbarC:197.3269804,mN:939.0,mpi:138.03,gA:1.29,fpi:92.4,"
          "massP:938.27208943,r_proton:0.84075,r2_neutron:-0.1155");
  }

  // 5. CLI: `gausscode job FILE` is byte-identical to the flag invocation.
  const fs::path fixture =
      fs::path(GAUSSCODE_FIXTURE_DIR) / "deuteron_small_separable.txt";
  const fs::path flagCsv = tempPath("flags.csv");
  const fs::path jobCsv = tempPath("job.csv");
  const fs::path jobFile = tempPath("deuteron.job");
  const fs::path recFile = tempPath("record.txt");
  {
    CHECK(run("deuteron --basis \"" + fixture.string() + "\" --csv \"" +
              flagCsv.string() + "\"") == 0);
    std::ofstream out(jobFile);
    out << "# deuteron job\n"
        << "system = deuteron\n"
        << "basis = " << fixture.string() << "\n"
        << "omega0 = 0.0\n"
        << "levels = 1\n"
        << "overlap_tolerance = 1e-8\n"
        << "csv = " << jobCsv.string() << "\n"
        << "record = " << recFile.string() << "\n";
  }
  CHECK(run("job \"" + jobFile.string() + "\"") == 0);
  CHECK(readAll(flagCsv) == readAll(jobCsv));
  {
    const std::string rec = readAll(recFile);
    CHECK(rec.find(" physconst=hbarC:197.3269804,mN:939.0,mpi:138.03,gA:1.29,"
                   "fpi:92.4,massP:938.27208943,r_proton:0.84075,"
                   "r2_neutron:-0.1155") != std::string::npos);
    CHECK(rec.find(" job=" + jobFile.string() + " status=ok") !=
          std::string::npos);
    CHECK(rec.find(" overlap_tolerance=1e-08 ") != std::string::npos);
  }

  // 6. key=value overrides beat the job file; stdin reads the file body.
  {
    std::ofstream out(jobFile);
    out << "system = deuteron\n"
        << "basis = " << fixture.string() << "\n"
        << "levels = 2\n"
        << "csv = " << jobCsv.string() << "\n";
  }
  CHECK(run("job \"" + jobFile.string() + "\" levels=1") == 0);
  CHECK(readAll(flagCsv) == readAll(jobCsv));
  {
    const fs::path stdinCsv = tempPath("stdin.csv");
    {
      std::ofstream out(jobFile);
      out << "system = deuteron\n"
          << "basis = " << fixture.string() << "\n"
          << "csv = " << stdinCsv.string() << "\n";
    }
    CHECK(run("job < \"" + jobFile.string() + "\"") == 0);
    CHECK(readAll(flagCsv) == readAll(stdinCsv));
    fs::remove(stdinCsv);
  }

  // 7. Unknown keys warn on stderr but do not fail; missing system fails.
  {
    const fs::path errFile = tempPath("stderr.txt");
    const fs::path outCsv = tempPath("unknown.csv");
    {
      std::ofstream out(jobFile);
      out << "system = deuteron\n"
          << "basis = " << fixture.string() << "\n"
          << "csv = " << outCsv.string() << "\n"
          << "unknown_key = 1\n"
          << "shapes = 160\n";
    }
    CHECK(run("job \"" + jobFile.string() + "\" 2> \"" + errFile.string() +
              "\"") == 0);
    const std::string err = readAll(errFile);
    CHECK(err.find("unknown job key 'unknown_key'") != std::string::npos);
    CHECK(err.find("job key 'shapes' is not used by the native front-end") !=
          std::string::npos);
    CHECK(readAll(flagCsv) == readAll(outCsv));
    {
      std::ofstream bad(jobFile);
      bad << "basis = " << fixture.string() << "\n";
    }
    CHECK(run("job \"" + jobFile.string() + "\"") != 0);
    {
      std::ofstream conflict(jobFile);
      conflict << "system = deuteron\nbasis = " << fixture.string()
               << "\nmN = 940\nmassN = 941\n";
    }
    CHECK(run("job \"" + jobFile.string() + "\"") != 0);
    {
      const fs::path bogusErr = tempPath("bogus_err.txt");
      const fs::path bogusCsv = tempPath("bogus.csv");
      CHECK(run("job \"" + jobFile.string() + "\" --bogus csv=\"" +
                bogusCsv.string() + "\" 2> \"" + bogusErr.string() + "\"") !=
            0);
      CHECK(readAll(bogusErr).find("unrecognized option '--bogus'") !=
            std::string::npos);
      CHECK(!fs::exists(bogusCsv));
      CHECK(run("job --help > \"" + bogusErr.string() + "\"") == 0);
      CHECK(readAll(bogusErr).find("gausscode job FILE") != std::string::npos);
      fs::remove(bogusErr);
    }
    fs::remove(errFile);
    fs::remove(outCsv);
  }

  // 8. A constant override changes the energy and appears in the record.
  if (const char *dir = std::getenv("GAUSSCODE_FIXTURES")) {
    const fs::path triton = fs::path(dir) / "triton_separable.txt";
    if (fs::exists(triton)) {
      const fs::path tritonCsv = tempPath("triton.csv");
      const fs::path tritonRec = tempPath("triton_rec.txt");
      {
        std::ofstream out(jobFile);
        out << "system = triton\n"
            << "basis = " << triton.string() << "\n"
            << "csv = " << tritonCsv.string() << "\n"
            << "record = " << tritonRec.string() << "\n"
            << "mN = 940.0\n";
      }
      CHECK(run("job \"" + jobFile.string() + "\"") == 0);
      const std::string rec = readAll(tritonRec);
      CHECK(rec.find(",mN:940.0,") != std::string::npos);
      const std::string csv = readAll(tritonCsv);
      CHECK(csv.find("triton,0,0.0,0,") != std::string::npos);
      fs::remove(tritonCsv);
      fs::remove(tritonRec);
    }
  }
  fs::remove(flagCsv);
  fs::remove(jobCsv);
  fs::remove(recFile);
  fs::remove(jobFile);
  return gausscode_test::finish("TestJobFile");
}
