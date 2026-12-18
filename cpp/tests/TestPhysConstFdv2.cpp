// Consistency with fdv2's PhysConst and JobFile (opt-in CMake option
// GAUSSCODE_NN2B_DIR with a built nn2b/obj/libnn2b.a): compiled-in
// baselines, parsing of the same constants block and of fdv2's example job.
#include "TestHarness.h"

#include <sstream>
#include <string>

#include "gausscode/JobFile.h"
#include "gausscode/PhysConst.h"
#include "nn2b/inc/JobFile.h"
#include "nn2b/inc/PhysConst.h"

using namespace gausscode;

int main() {
  // 1. Compiled-in baselines equal fdv2's constants field by field.
  CHECK(kHbarC == nn2b::kHbarC);
  CHECK(kMassN == nn2b::kMassN);
  CHECK(kMassPi == nn2b::kMassPi);
  CHECK(kGA == nn2b::kGA);
  CHECK(kFpi == nn2b::kFpi);
  {
    const PhysConst ours;
    const nn2b::PhysConst theirs;
    CHECK(ours.hbarC == theirs.hbarC);
    CHECK(ours.massN == theirs.massN);
    CHECK(ours.massPi == theirs.massPi);
    CHECK(ours.gA == theirs.gA);
    CHECK(ours.fpi == theirs.fpi);
  }
  // 2. Both loaders parse the same constants block identically.
  {
    const std::string block = "hbarC = 197.31\nmassN = 940.0  # comment\n"
                              "massPi = 139.57\ngA = 1.27\nfpi = 92.2\n";
    nn2b::PhysConst theirs;
    std::istringstream inTheirs(block);
    inTheirs >> theirs;
    JobFile job;
    std::istringstream inOurs(block);
    job.loadStream(inOurs, "block");
    const PhysConst ours = physConstFromJob(job);
    CHECK(ours.hbarC == theirs.hbarC);
    CHECK(ours.massN == theirs.massN);
    CHECK(ours.massPi == theirs.massPi);
    CHECK(ours.gA == theirs.gA);
    CHECK(ours.fpi == theirs.fpi);
  }
  // 3. Both JobFile implementations parse fdv2's example job to the same
  //    map and their physConstFromJob agree on its keys.
  {
    const std::string path = std::string(GAUSSCODE_NN2B_DIR) +
                             "/nn2b/examples/nnphase_physconst.job";
    JobFile ours;
    nn2b::JobFile theirs;
    CHECK(ours.loadFile(path));
    CHECK(theirs.loadFile(path));
    CHECK(ours.all() == theirs.all());
    const PhysConst pcOurs = physConstFromJob(ours);
    const nn2b::PhysConst pcTheirs = nn2b::physConstFromJob(theirs);
    CHECK(pcOurs.massN == pcTheirs.massN);
    CHECK(pcOurs.massPi == pcTheirs.massPi);
    CHECK(pcOurs.gA == pcTheirs.gA);
    CHECK(pcOurs.fpi == pcTheirs.fpi);
    CHECK(pcOurs.hbarC == pcTheirs.hbarC);
    // The example overrides mN, mpi, gA and fpi away from the baseline.
    CHECK(pcOurs.massN == 940.0);
    CHECK(pcOurs.gA == 1.27);
  }
  return gausscode_test::finish("TestPhysConstFdv2");
}
