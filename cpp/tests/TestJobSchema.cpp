// Shared job-key metadata, per-front-end key policies and shared CLI
// parsers (R227).
#include "TestHarness.h"

#include <algorithm>
#include <chrono>
#include <set>
#include <string>
#include <vector>

#include "gausscode/Cli.h"
#include "gausscode/JobSchema.h"

using namespace gausscode;

namespace {

template <typename Fn> bool throwsRuntime(Fn fn) {
  try {
    fn();
  } catch (const std::exception &) {
    return true;
  }
  return false;
}

} // namespace

int main() {
  // 1. cgv2 metadata seed: unique names, non-empty value/help, known keys.
  {
    const auto &infos = cgv2JobKeyInfos();
    CHECK(!infos.empty());
    std::set<std::string> names;
    for (const JobKeyInfo &info : infos) {
      CHECK(info.name && info.value && info.help);
      CHECK(std::string(info.name).size() > 0);
      CHECK(std::string(info.value).size() > 0);
      CHECK(std::string(info.help).size() > 0);
      CHECK(names.insert(info.name).second);
      CHECK(isCgv2KnownJobKey(info.name));
    }
    CHECK(isCgv2KnownJobKey("system"));
    CHECK(isCgv2KnownJobKey("pair_h0_triplet_range_fm"));
    CHECK(!isCgv2KnownJobKey("mN"));
    CHECK(!isCgv2KnownJobKey("two_t"));
    CHECK(!isCgv2KnownJobKey("force"));
    const std::string text = cgv2JobKeyNamesText();
    CHECK(text.find("system") != std::string::npos);
    CHECK(text.find("pair_h0_a_fm") != std::string::npos);
  }
  // 2. Per-front-end policies remain distinct.
  {
    CHECK(isPhysConstJobKey("mN"));
    CHECK(isPhysConstJobKey("massPi"));
    CHECK(!isPhysConstJobKey("inventory"));
    CHECK(isCgv1NativeJobKey("system"));
    CHECK(isCgv1NativeJobKey("inventory"));
    CHECK(isCgv1NativeJobKey("iterate_tensor"));
    CHECK(!isCgv1NativeJobKey("force"));
    CHECK(!isCgv1NativeJobKey("pair_h0_a_fm"));
    CHECK(isCgv1PythonOnlyJobKey("force"));
    CHECK(isCgv1PythonOnlyJobKey("shapes"));
    CHECK(!isCgv1PythonOnlyJobKey("sector"));
  }
  // 3. Suggestions: explicit aliases, edit distance and no match.
  {
    const auto &infos = cgv2JobKeyInfos();
    CHECK(suggestJobKey("trap", infos) == "omega0");
    CHECK(suggestJobKey("stop", infos) == "stop_at");
    CHECK(suggestJobKey("protons", infos) == "two_mt");
    CHECK(suggestJobKey("omeg0", infos) == "omega0");
    CHECK(suggestJobKey("pair_h0_triplet_range_fmx", infos).size() > 0);
    CHECK(suggestJobKey("bogus", infos).empty());
  }
  // 4. Template text: force-set-only defaults and A=3/4 sector examples.
  {
    const std::string triton = cgv2JobTemplate("triton", 0);
    CHECK(triton.find("system = triton\n") != std::string::npos);
    CHECK(triton.find("inventory = examples/force-sets/set0/set0.inv\n") !=
          std::string::npos);
    CHECK(triton.find("force_set = 0\n") != std::string::npos);
    CHECK(triton.find("sector = L=0, S=1/2, J=1/2, T=1/2, parity=+\n") !=
          std::string::npos);
    const std::string alpha = cgv2JobTemplate("alpha", 2);
    CHECK(alpha.find("inventory = examples/force-sets/set2/set2.inv\n") !=
          std::string::npos);
    CHECK(alpha.find("sector = L=0, S=0, J=0, T=0, parity=+\n") !=
          std::string::npos);
    const std::string deuteron = cgv2JobTemplate("deuteron", 1);
    CHECK(deuteron.find("no_w1_3nf = yes\n") != std::string::npos);
    CHECK(deuteron.find("no_w1_4nf = yes\n") != std::string::npos);
    const std::string nalpha = cgv2JobTemplate("n-alpha", 0);
    CHECK(nalpha.find("component = 0\n") != std::string::npos);
    CHECK(throwsRuntime([] { (void)cgv2JobTemplate("helium", 0); }));
    CHECK(throwsRuntime([] { (void)cgv2JobTemplate("triton", 3); }));
  }
  // 5. Shared scalar parsers preserve cgv1 diagnostics and values.
  {
    CHECK_CLOSE(parseDouble("1.25", "x"), 1.25, 0.0);
    CHECK(throwsRuntime([] { (void)parseDouble("1.25x", "x"); }));
    CHECK(parseInt("-2", "x") == -2);
    CHECK(throwsRuntime([] { (void)parseInt("2x", "x"); }));
    CHECK(particleCount("alpha") == 4);
    CHECK(throwsRuntime([] { (void)particleCount("helium"); }));
    const ForceTerm term = parseTerm("3,2.5,-5.5", "term");
    CHECK(term.bodyRank == 3 && term.kappa == 2.5 && term.strengthMev == -5.5);
    const Sector sector = parseSector("1,1,3,3,-1", 3, "sector");
    CHECK(sector.particles == 3 && sector.L == 1 && sector.twoS == 1 &&
          sector.twoJ == 3 && sector.twoT == 3 && sector.parity == -1);
    const Sector named =
        parseSector("L=0, S=1/2, J=1/2, T=1/2, parity=+", 3, "sector");
    CHECK(named.particles == 3 && named.L == 0 && named.twoS == 1 &&
          named.twoJ == 1 && named.twoT == 1 && named.parity == 1);
    const Sector namedReordered =
        parseSector("J=3/2, T=3/2, L=1, S=1/2, parity=-", 3, "sector");
    CHECK(namedReordered.L == 1 && namedReordered.twoS == 1 &&
          namedReordered.twoJ == 3 && namedReordered.twoT == 3 &&
          namedReordered.parity == -1);
    const Sector namedInteger =
        parseSector("L=0,S=0,J=0,T=0,parity=1", 4, "sector");
    CHECK(namedInteger.particles == 4 && namedInteger.twoS == 0 &&
          namedInteger.twoJ == 0 && namedInteger.twoT == 0 &&
          namedInteger.parity == 1);
    CHECK(sectorNamedText(named) == "L=0, S=1/2, J=1/2, T=1/2, parity=+");
    CHECK(sectorNamedText(namedReordered) ==
          "L=1, S=1/2, J=3/2, T=3/2, parity=-");
    CHECK(throwsRuntime([] {
      (void)parseSector("L=0, S=1/2, J=1/2, T=1/2, parity=-", 3, "sector");
    }));
    CHECK(throwsRuntime(
        [] { (void)parseSector("L=0, S=1/2, J=1/2, T=1/2", 3, "sector"); }));
    CHECK(throwsRuntime([] {
      (void)parseSector("L=0, S=1/2, J=1/2, T=1/2, parity=+, L=1", 3, "sector");
    }));
    CHECK(throwsRuntime([] {
      (void)parseSector("L=0, S=1/2, J=1/2, T=1/2, parity=+, X=1", 3, "sector");
    }));
    CHECK(throwsRuntime([] {
      (void)parseSector("L=0, S=1/3, J=1/2, T=1/2, parity=+", 3, "sector");
    }));
  }
  return gausscode_test::finish("TestJobSchema");
}
