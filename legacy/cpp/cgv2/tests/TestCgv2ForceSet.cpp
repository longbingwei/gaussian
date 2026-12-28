// CG-v2 F1: force-set parser, canonicalization, schema validation,
// override semantics and record/manifest provenance.
#include "cgv2/ForceSet.h"

#include "gausscode/SeparableScattering.h"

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
using namespace cgv2;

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

template <typename Fn> void expectThrow(const Fn &fn, const char *fragment) {
  bool threw = false;
  std::string message;
  try {
    fn();
  } catch (const std::exception &e) {
    threw = true;
    message = e.what();
  }
  check(threw, "expected exception", __LINE__);
  if (threw && message.find(fragment) == std::string::npos) {
    std::printf("FAIL %s:%d: message '%s' does not contain '%s'\n", __FILE__,
                __LINE__, message.c_str(), fragment);
    ++failures;
  }
}

void writeFile(const fs::path &path, const std::string &text) {
  std::ofstream out(path);
  out << text;
}

fs::path tempDir() {
  const fs::path dir =
      fs::temp_directory_path() /
      ("cgv2_force_set_" + std::to_string((long long)getpid()));
  fs::remove_all(dir);
  fs::create_directories(dir);
  return dir;
}

// Record form: compact (no spaces after ';'); the display form keeps `"; "`.
const std::string kSet0Record =
    "force_set=0;h0_model=su4-common;iterated=3nf-h0,nn-h0;"
    "w1=3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,pair-w1;"
    "w2=none;3nf=H0,W1;4nf=W1;iteration=W1-only";
const std::string kSet1Record =
    "force_set=1;h0_model=su4-common;iterated=3nf-h0,nn-h0;"
    "w1=3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,pair-w1,table-w1;"
    "w2=none;3nf=H0,W1;4nf=W1;iteration=W1-only";
const std::string kSet2Record =
    "force_set=2;h0_model=separable-singlet-triplet;iterated=pair-h0;"
    "w1=3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,pair-w1;"
    "w2=none;3nf=W1;4nf=W1;iteration=W1-only";
const std::string kSet0Display =
    "force_set=0; h0_model=su4-common; iterated=3nf-h0,nn-h0; "
    "w1=3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,pair-w1; "
    "w2=none; 3nf=H0,W1; 4nf=W1; iteration=W1-only";

} // namespace

int main() {
  const fs::path source = fs::path(CGV2_SOURCE_DIR);
  const fs::path examples = source / "examples" / "force-sets";

  // 1. Parse the committed Set 0/1/2 examples.
  const ResolvedForceSet set0 =
      readForceSetInventory((examples / "set0" / "set0.inv").string());
  CHECK(set0.set == ForceSet::Set0);
  CHECK(set0.h0Model == H0Model::Su4Common);
  CHECK(set0.parameterSet == "example-set0-triton");
  CHECK_CLOSE(set0.h0Pair.value.singlet, -17.0, 1e-14);
  CHECK_CLOSE(set0.h0Pair.value.triplet, -17.0, 1e-14);
  CHECK_CLOSE(set0.h0Pair.value.singletRangeFm, 2.0, 1e-14);
  CHECK_CLOSE(set0.h0Pair.value.tripletRangeFm, 2.0, 1e-14);
  CHECK_CLOSE(set0.w1Pair.value.singlet, -12.0, 1e-14);
  CHECK_CLOSE(set0.w1Pair.value.triplet, -6.0, 1e-14);
  CHECK_CLOSE(set0.w1Pair.value.singletRangeFm, 1.7, 1e-14);
  CHECK_CLOSE(set0.w1Pair.value.tripletRangeFm, 1.7, 1e-14);
  CHECK(set0.h0ThreeNf && set0.h0ThreeNf->label == "3nf-h0");
  CHECK_CLOSE(set0.h0ThreeNf->kappaFm2, 1.0, 1e-14);
  CHECK_CLOSE(set0.h0ThreeNf->strength, 12.1012896718457, 1e-12);
  CHECK(set0.h0ThreeNf->source == "fit-B3H-8.4818MeV");
  CHECK(!set0.h0FourNf);
  CHECK(set0.w1ThreeNf && set0.w1FourNf);
  CHECK(set0.contacts.size() == 2);
  CHECK(!set0.w1Table);
  CHECK(orderingRecord(set0) == kSet0Record);
  CHECK(orderingSummary(set0).str() == kSet0Display);
  CHECK(orderingRecord(set0).find(' ') == std::string::npos);
  CHECK(pairForceRecord(set0, Placement::H0) == "common:-17.0,range:2.0");
  CHECK(pairForceRecord(set0, Placement::W1) ==
        "singlet:-12.0,triplet:-6.0,range:1.7");
  CHECK(inventoryTableManifest(set0) == "none");

  const ResolvedForceSet set1 =
      readForceSetInventory((examples / "set1" / "set1.inv").string());
  CHECK(set1.set == ForceSet::Set1);
  CHECK(set1.h0ThreeNf && set1.h0ThreeNf->label == "3nf-h0");
  CHECK_CLOSE(set1.h0ThreeNf->kappaFm2, 1.0, 1e-14);
  CHECK_CLOSE(set1.h0ThreeNf->strength, 12.1012896718457, 1e-12);
  CHECK(set1.w1Table && set1.w1Table->table);
  CHECK(set1.w1Table->label == "table-w1");
  const std::string manifest1 = inventoryTableManifest(set1);
  CHECK(manifest1.rfind("table-w1:", 0) == 0);
  CHECK(manifest1.find(',') == std::string::npos);
  CHECK(inventoryTableHash(set1).size() == 64);
  CHECK(w1TableFingerprint(set1).size() == 64);
  CHECK(manifest1 == "table-w1:" + w1TableFingerprint(set1));
  CHECK(w1TableFingerprint(set0).empty());
  CHECK(orderingRecord(set1) == kSet1Record);

  const ResolvedForceSet set2 =
      readForceSetInventory((examples / "set2" / "set2.inv").string());
  CHECK(set2.set == ForceSet::Set2);
  CHECK(set2.h0Model == H0Model::SeparableSingletTriplet);
  CHECK_CLOSE(set2.h0Pair.value.singlet, -20.0, 1e-14);
  CHECK_CLOSE(set2.h0Pair.value.triplet, -11.0, 1e-14);
  CHECK_CLOSE(set2.h0Pair.value.singletRangeFm, 2.0, 1e-14);
  CHECK_CLOSE(set2.h0Pair.value.tripletRangeFm, 2.0, 1e-14);
  CHECK_CLOSE(set2.w1Pair.value.singlet, -15.0, 1e-14);
  CHECK_CLOSE(set2.w1Pair.value.triplet, -7.0, 1e-14);
  CHECK(set2.w1Table == std::nullopt);
  CHECK(orderingRecord(set2) == kSet2Record);
  CHECK(pairForceRecord(set2, Placement::H0) ==
        "singlet:-20.0,triplet:-11.0,range:2.0");

  // 2. Overrides: H0/W1 many-body replacement, disable flags, Set-1 path.
  {
    ReadOptions opt;
    opt.h0ManyBodyOverride = std::vector<ManyBodyInput>{{3, 2.5, -5.5}};
    opt.w1ManyBodyOverride =
        std::vector<ManyBodyInput>{{3, 2.2, -7.0}, {4, 1.3, 2.5}};
    const ResolvedForceSet over =
        readForceSetInventory((examples / "set0" / "set0.inv").string(), opt);
    CHECK(over.h0ThreeNf && over.h0ThreeNf->label == "3nf-h0");
    CHECK_CLOSE(over.h0ThreeNf->kappaFm2, 2.5, 1e-14);
    CHECK_CLOSE(over.h0ThreeNf->strength, -5.5, 1e-14);
    CHECK(over.h0ThreeNf->source == "cli");
    CHECK(over.w1ThreeNf && over.w1ThreeNf->label == "3nf-w1");
    CHECK_CLOSE(over.w1ThreeNf->kappaFm2, 2.2, 1e-14);
    CHECK_CLOSE(over.w1ThreeNf->strength, -7.0, 1e-14);
    CHECK(over.w1FourNf && over.w1FourNf->label == "4nf-w1");
    CHECK_CLOSE(over.w1FourNf->kappaFm2, 1.3, 1e-14);
    CHECK_CLOSE(over.w1FourNf->strength, 2.5, 1e-14);
    const OrderingSummary summary = orderingSummary(over);
    CHECK(summary.threeNf == "H0,W1");
    CHECK(summary.fourNf == "W1");
    CHECK(summary.iterated == "3nf-h0,nn-h0");
  }
  {
    ReadOptions opt;
    opt.disableW1ThreeNf = true;
    const ResolvedForceSet dis =
        readForceSetInventory((examples / "set0" / "set0.inv").string(), opt);
    CHECK(!dis.w1ThreeNf && dis.noW1ThreeNf);
    CHECK(dis.h0ThreeNf.has_value());
    CHECK(orderingSummary(dis).threeNf == "H0");
    CHECK(orderingRecord(dis).find("w1=4nf-w1,") != std::string::npos);
  }
  {
    ReadOptions opt;
    opt.h0ManyBodyOverride =
        std::vector<ManyBodyInput>{{3, 2.5, -5.5}, {4, 1.3, 2.5}};
    opt.disableH0ThreeNf = true;
    const ResolvedForceSet dis =
        readForceSetInventory((examples / "set0" / "set0.inv").string(), opt);
    CHECK(!dis.h0ThreeNf && dis.h0FourNf);
    CHECK_CLOSE(dis.h0FourNf->strength, 2.5, 1e-14);
    CHECK(orderingSummary(dis).threeNf == "W1");
    CHECK(orderingSummary(dis).fourNf == "H0,W1");
    ReadOptions four;
    four.h0ManyBodyOverride = opt.h0ManyBodyOverride;
    four.disableH0FourNf = true;
    const ResolvedForceSet dis4 =
        readForceSetInventory((examples / "set0" / "set0.inv").string(), four);
    CHECK(dis4.h0ThreeNf && !dis4.h0FourNf);
    CHECK(orderingSummary(dis4).threeNf == "H0,W1");
    CHECK(orderingSummary(dis4).fourNf == "W1");
    ReadOptions both;
    both.h0ManyBodyOverride = opt.h0ManyBodyOverride;
    both.disableH0ThreeNf = true;
    both.disableH0FourNf = true;
    const ResolvedForceSet disBoth =
        readForceSetInventory((examples / "set0" / "set0.inv").string(), both);
    CHECK(!disBoth.h0ThreeNf && !disBoth.h0FourNf);
    CHECK(orderingSummary(disBoth).threeNf == "W1");
    CHECK(orderingSummary(disBoth).fourNf == "W1");
  }
  {
    ReadOptions opt;
    opt.w1TablePath = (examples / "set1" / "nn_w1.txt").string();
    const ResolvedForceSet s =
        readForceSetInventory((examples / "set1" / "set1.inv").string(), opt);
    CHECK(s.w1Table && s.w1Table->label == "table-w1");
    CHECK(inventoryTableManifest(s) == manifest1);
  }
  {
    ReadOptions opt;
    opt.expectedSet = ForceSet::Set0;
    expectThrow(
        [&] {
          (void)readForceSetInventory((examples / "set1" / "set1.inv").string(),
                                      opt);
        },
        "expected force_set 0");
  }
  {
    ReadOptions opt;
    opt.h0ManyBodyOverride = std::vector<ManyBodyInput>{{2, 2.0, -1.0}};
    expectThrow(
        [&] {
          (void)readForceSetInventory((examples / "set0" / "set0.inv").string(),
                                      opt);
        },
        "body rank 3 or 4");
  }
  {
    ReadOptions opt;
    opt.w1ManyBodyOverride =
        std::vector<ManyBodyInput>{{3, 2.0, -1.0}, {3, 3.0, -2.0}};
    expectThrow(
        [&] {
          (void)readForceSetInventory((examples / "set0" / "set0.inv").string(),
                                      opt);
        },
        "duplicate body rank 3");
  }

  // 3. vc/vsigma conversion at the parser boundary.
  const fs::path dir = tempDir();
  {
    const std::string contact = (examples / "tables" / "contact.txt").string();
    const std::string text =
        "gausscode operator inventory v1\n"
        "force_set = 0\n"
        "parameter_set = conv\n"
        "h0_model = su4-common\n"
        "term label=nn-h0 kind=NNCommon placement=H0 strength=-10.0 "
        "range_fm=2.0 regulator=none source=test\n"
        "term label=pair-w1 kind=SeparablePair placement=W1 vc=2.5 "
        "vsigma=-0.5 range_fm=1.7 regulator=separable source=test\n"
        "term label=c1s0-w1 kind=DerivativeContact channel=1S0 "
        "placement=W1 strength=-0.5 regulator=none source=test table=" +
        contact +
        "\n"
        "term label=c3s1-w1 kind=DerivativeContact channel=3S1 "
        "placement=W1 strength=-0.5 regulator=none source=test table=" +
        contact +
        "\n"
        "term label=3nf-w1 kind=Scalar3NF placement=W1 kappa_fm2=2.0 "
        "strength=-4.0 regulator=none source=test\n"
        "term label=4nf-w1 kind=Model4NF placement=W1 kappa_fm2=1.2 "
        "strength=1.5 regulator=none source=test\n";
    writeFile(dir / "vc.inv", text);
    const ResolvedForceSet s = readForceSetInventory((dir / "vc.inv").string());
    CHECK_CLOSE(s.w1Pair.value.singlet, 4.0, 1e-14);
    CHECK_CLOSE(s.w1Pair.value.triplet, 2.0, 1e-14);
  }

  // 4. Parser rejections.
  {
    auto badText = [&](const std::string &text, const char *fragment) {
      writeFile(dir / "bad.inv", text);
      expectThrow(
          [&] { (void)readForceSetInventory((dir / "bad.inv").string()); },
          fragment);
    };
    badText("gausscode operator inventory v1\n"
            "force_set = 0\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n"
            "prescription = su4-study\n",
            "legacy prescription");
    badText("gausscode operator inventory v1\n"
            "force_set = 0\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n"
            "pieces = cumulative\n",
            "pieces = incremental");
    badText("gausscode operator inventory v1\n"
            "force_set = 0\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n"
            "term label=nn-h0 kind=NNCommon placement=W2 strength=-10 "
            "range_fm=2.0 regulator=none source=x\n",
            "placement W2");
    badText("gausscode operator inventory v1\n"
            "force_set = 0\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n"
            "term label=x kind=FittedShift placement=W1 regulator=none "
            "source=x\n",
            "not supported in the cgv2 Set 0/1/2 schema");
    badText("gausscode operator inventory v1\n"
            "force_set = 0\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n"
            "term label=nn-h0 kind=NNCommon placement=H0 strength=-10 "
            "range_fm=2.0 fitted=yes regulator=none source=x\n",
            "legacy field 'fitted'");
    badText("gausscode operator inventory v1\n"
            "force_set = 1\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n"
            "term label=t kind=NNTablePotential placement=H0 strength=1 "
            "regulator=none source=x\n",
            "NNTablePotential must be in W1");
    badText("gausscode operator inventory v1\n"
            "force_set = 0\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n"
            "term label=pair-w1 kind=SeparablePair placement=W1 "
            "strength=-1.0 range_fm=1.7 singlet_strength=-1 "
            "triplet_strength=-1 regulator=none source=x\n",
            "does not take strength");
    badText("gausscode operator inventory v1\n"
            "force_set = 0\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n"
            "term label=pair-w1 kind=SeparablePair placement=W1 "
            "vc=-1.0 singlet_strength=-1 triplet_strength=-1 range_fm=1.7 "
            "regulator=none source=x\n",
            "mixes singlet/triplet and vc/vsigma");
    badText("gausscode operator inventory v1\n"
            "force_set = 0\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n"
            "term label=csd-w1 kind=DerivativeContact channel=SD "
            "placement=W1 strength=0.3 regulator=none source=x "
            "table=" +
                (examples / "tables" / "contact.txt").string() + "\n",
            "unknown contact channel 'SD'");
  }

  // 5. R183 strict reader: explicit strength=, kind-by-set/placement and
  // channel restrictions, explicit zero strength as a present value.
  {
    auto badText = [&](const std::string &text, const char *fragment) {
      writeFile(dir / "strict.inv", text);
      expectThrow(
          [&] { (void)readForceSetInventory((dir / "strict.inv").string()); },
          fragment);
    };
    const std::string contact = (examples / "tables" / "contact.txt").string();
    const std::string validH0 =
        "term label=nn-h0 kind=NNCommon placement=H0 strength=-10.0 "
        "range_fm=2.0 regulator=none source=x\n";
    // Missing strength= is rejected (no silent 1.0 default).
    badText("gausscode operator inventory v1\n"
            "force_set = 0\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n"
            "term label=nn-h0 kind=NNCommon placement=H0 range_fm=2.0 "
            "regulator=none source=x\n",
            "NNCommon needs strength=");
    badText("gausscode operator inventory v1\n"
            "force_set = 0\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n" +
                validH0 +
                "term label=c1s0-w1 kind=DerivativeContact channel=1S0 "
                "placement=W1 regulator=none source=x table=" +
                contact + "\n",
            "DerivativeContact needs strength=");
    badText("gausscode operator inventory v1\n"
            "force_set = 0\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n" +
                validH0 +
                "term label=3nf-w1 kind=Scalar3NF placement=W1 "
                "kappa_fm2=2.0 regulator=none source=x\n",
            "many-body term needs strength=");
    badText("gausscode operator inventory v1\n"
            "force_set = 0\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n" +
                validH0 +
                "term label=4nf-w1 kind=Model4NF placement=W1 "
                "kappa_fm2=1.2 regulator=none source=x\n",
            "many-body term needs strength=");
    // Kind-by-set/placement: NNCommon only Set 0/1 H0, H0 SeparablePair only
    // Set 2.
    badText("gausscode operator inventory v1\n"
            "force_set = 0\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n"
            "term label=pair-h0 kind=SeparablePair placement=H0 "
            "singlet_strength=-17.0 triplet_strength=-17.0 range_fm=2.0 "
            "regulator=separable source=x\n",
            "only valid for Set 2");
    badText("gausscode operator inventory v1\n"
            "force_set = 2\n"
            "parameter_set = s\n"
            "h0_model = separable-singlet-triplet\n"
            "term label=nn-h0 kind=NNCommon placement=H0 strength=-17.0 "
            "range_fm=2.0 regulator=none source=x\n",
            "NNCommon is only valid for Set 0/1");
    // channel= is only accepted on DerivativeContact.
    badText("gausscode operator inventory v1\n"
            "force_set = 0\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n" +
                validH0 +
                "term label=pair-w1 kind=SeparablePair placement=W1 "
                "channel=1S0 singlet_strength=-12.0 triplet_strength=-6.0 "
                "range_fm=1.7 regulator=separable source=x\n",
            "SeparablePair takes no channel");
    badText("gausscode operator inventory v1\n"
            "force_set = 0\n"
            "parameter_set = s\n"
            "h0_model = su4-common\n" +
                validH0 +
                "term label=3nf-w1 kind=Scalar3NF placement=W1 channel=1S0 "
                "kappa_fm2=2.0 strength=-4.0 regulator=none source=x\n",
            "many-body term takes no channel");
    // Explicit zero strength is a present value (not absence).
    {
      const std::string text =
          "gausscode operator inventory v1\n"
          "force_set = 0\n"
          "parameter_set = zero\n"
          "h0_model = su4-common\n"
          "term label=nn-h0 kind=NNCommon placement=H0 strength=0.0 "
          "range_fm=2.0 regulator=none source=x\n"
          "term label=pair-w1 kind=SeparablePair placement=W1 "
          "singlet_strength=0.0 triplet_strength=0.0 range_fm=1.7 "
          "regulator=separable source=x\n"
          "term label=c1s0-w1 kind=DerivativeContact channel=1S0 "
          "placement=W1 strength=0.0 regulator=none source=x table=" +
          contact +
          "\n"
          "term label=c3s1-w1 kind=DerivativeContact channel=3S1 "
          "placement=W1 strength=0.0 regulator=none source=x table=" +
          contact +
          "\n"
          "term label=3nf-w1 kind=Scalar3NF placement=W1 kappa_fm2=2.0 "
          "strength=0.0 regulator=none source=x\n"
          "term label=4nf-w1 kind=Model4NF placement=W1 kappa_fm2=1.2 "
          "strength=0.0 regulator=none source=x\n";
      writeFile(dir / "zero.inv", text);
      const ResolvedForceSet z =
          readForceSetInventory((dir / "zero.inv").string());
      CHECK_CLOSE(z.h0Pair.value.singlet, 0.0, 1e-14);
      CHECK_CLOSE(z.w1Pair.value.triplet, 0.0, 1e-14);
      CHECK(z.contacts.size() == 2);
      if (z.contacts.size() == 2) {
        CHECK(z.contacts[0].strength == 0.0);
        CHECK(z.contacts[1].strength == 0.0);
      }
      CHECK(z.w1ThreeNf && z.w1ThreeNf->strength == 0.0);
      CHECK(z.w1FourNf && z.w1FourNf->strength == 0.0);
      ReadOptions dis;
      dis.disableW1ThreeNf = true;
      const ResolvedForceSet removed =
          readForceSetInventory((dir / "zero.inv").string(), dis);
      CHECK(!removed.w1ThreeNf && removed.noW1ThreeNf);
      CHECK(removed.w1FourNf && removed.w1FourNf->strength == 0.0);
    }
  }

  // 5b. R199: H0 pair scattering-length/effective-range targets and
  // independent singlet/triplet ranges.
  {
    auto readText = [](const fs::path &path) {
      std::ifstream in(path);
      std::ostringstream ss;
      ss << in.rdbuf();
      return ss.str();
    };
    auto writeInventory = [&](const std::string &name, const char *setName,
                              const std::string &linePrefix,
                              const std::string &newLine) {
      std::string text =
          readText(examples / setName / (std::string(setName) + ".inv"));
      const std::string rel = "../tables/contact.txt";
      const std::string abs = (examples / "tables" / "contact.txt").string();
      size_t pos = 0;
      while ((pos = text.find(rel, pos)) != std::string::npos) {
        text.replace(pos, rel.size(), abs);
        pos += abs.size();
      }
      std::istringstream lines(text);
      std::ostringstream out;
      std::string line;
      bool replaced = false;
      while (std::getline(lines, line)) {
        if (!replaced && line.rfind(linePrefix, 0) == 0) {
          out << newLine << "\n";
          replaced = true;
        } else {
          out << line << "\n";
        }
      }
      CHECK(replaced);
      writeFile(dir / name, out.str());
      return (dir / name).string();
    };

    // Set 0 NNCommon common targets (a, r_e) resolve to the committed
    // g = -17, R = 2 pair.
    const std::string t0 = writeInventory(
        "target0.inv", "set0", "term label=nn-h0",
        "term label=nn-h0 kind=NNCommon placement=H0 "
        "a_fm=6.424212294744347 re_fm=2.568893813594401 regulator=none "
        "source=example");
    const ResolvedForceSet target0 = readForceSetInventory(t0);
    CHECK_CLOSE(target0.h0Pair.value.singlet, -17.0, 1e-9);
    CHECK_CLOSE(target0.h0Pair.value.triplet, -17.0, 1e-9);
    CHECK_CLOSE(target0.h0Pair.value.singletRangeFm, 2.0, 1e-9);
    CHECK_CLOSE(target0.h0Pair.value.tripletRangeFm, 2.0, 1e-9);
    CHECK(target0.h0Pair.targets.active && target0.h0Pair.targets.common);
    CHECK(pairTargetsRecord(target0, Placement::H0) ==
          "common:a=6.424212294744347,re=2.568893813594401");
    CHECK(pairTargetsRecord(target0, Placement::W1).empty());
    const std::string obs0 =
        pairObservablesRecord(target0, gausscode::PhysConst{});
    CHECK(obs0.rfind("h0:common:a=6.424212294744347,re=2.568893813594401", 0) ==
          0);
    // Same targets with fixed range_fm = 2.0 and with alternate constants.
    const std::string t0r = writeInventory(
        "target0r.inv", "set0", "term label=nn-h0",
        "term label=nn-h0 kind=NNCommon placement=H0 "
        "a_fm=6.424212294744347 range_fm=2.0 regulator=none source=example");
    const ResolvedForceSet target0r = readForceSetInventory(t0r);
    CHECK_CLOSE(target0r.h0Pair.value.singlet, -17.0, 1e-9);
    CHECK(pairTargetsRecord(target0r, Placement::H0) ==
          "common:a=6.424212294744347,R=2.0");
    ReadOptions alt;
    alt.physConst.hbarC = 197.3;
    alt.physConst.massN = 940.0;
    const ResolvedForceSet target0alt = readForceSetInventory(t0, alt);
    CHECK(pairForceRecord(target0alt, Placement::H0) !=
          pairForceRecord(target0, Placement::H0));
    CHECK_CLOSE(gausscode::separableScatteringLength(
                    target0alt.h0Pair.value.singlet,
                    target0alt.h0Pair.value.singletRangeFm,
                    gausscode::separableK(alt.physConst)),
                6.424212294744347, 1e-9);

    // Set 2 independent per-channel (a, r_e) targets resolve to separate
    // singlet/triplet ranges.
    const std::string t2 = writeInventory(
        "target2.inv", "set2", "term label=pair-h0",
        "term label=pair-h0 kind=SeparablePair placement=H0 "
        "singlet_a_fm=-18.9 singlet_re_fm=2.75 triplet_a_fm=5.42 "
        "triplet_re_fm=1.753 regulator=separable source=example");
    const ResolvedForceSet target2 = readForceSetInventory(t2);
    CHECK_CLOSE(target2.h0Pair.value.singlet, -14.000115604428974, 1e-9);
    CHECK_CLOSE(target2.h0Pair.value.singletRangeFm, 1.634704319833562, 1e-9);
    CHECK_CLOSE(target2.h0Pair.value.triplet, -35.454494915992925, 1e-9);
    CHECK_CLOSE(target2.h0Pair.value.tripletRangeFm, 1.2913285762859965, 1e-9);
    CHECK(pairTargetsRecord(target2, Placement::H0) ==
          "singlet:a=-18.9,re=2.75;triplet:a=5.42,re=1.753");
    const std::string rec2 = pairForceRecord(target2, Placement::H0);
    CHECK(rec2.find("range_s:") != std::string::npos);
    CHECK(rec2.find("range_t:") != std::string::npos);
    const std::string obs2 =
        pairObservablesRecord(target2, gausscode::PhysConst{});
    CHECK(obs2.rfind("h0:singlet:a=-18.9,re=2.7", 0) == 0);
    CHECK(obs2.find(";triplet:a=5.42,re=1.75") != std::string::npos);

    // Set 2 independent ranges with strengths directly (no targets).
    const std::string ts2 = writeInventory(
        "ranges2.inv", "set2", "term label=pair-h0",
        "term label=pair-h0 kind=SeparablePair placement=H0 "
        "singlet_strength=-20.0 triplet_strength=-11.0 "
        "singlet_range_fm=1.6 triplet_range_fm=1.3 regulator=separable "
        "source=example");
    const ResolvedForceSet ranges2 = readForceSetInventory(ts2);
    CHECK_CLOSE(ranges2.h0Pair.value.singletRangeFm, 1.6, 1e-14);
    CHECK_CLOSE(ranges2.h0Pair.value.tripletRangeFm, 1.3, 1e-14);
    CHECK(!ranges2.h0Pair.targets.active);
    CHECK(pairForceRecord(ranges2, Placement::H0) ==
          "singlet:-20.0,triplet:-11.0,range_s:1.6,range_t:1.3");

    // Set 2 targets with a common range_fm (a + R per channel): the raw
    // common range is preserved in pair_targets.
    const std::string t2r =
        writeInventory("target2r.inv", "set2", "term label=pair-h0",
                       "term label=pair-h0 kind=SeparablePair placement=H0 "
                       "singlet_a_fm=-18.9 triplet_a_fm=5.42 range_fm=2.0 "
                       "regulator=separable source=example");
    const ResolvedForceSet target2r = readForceSetInventory(t2r);
    CHECK(pairTargetsRecord(target2r, Placement::H0) ==
          "R=2.0;singlet:a=-18.9;triplet:a=5.42");
    CHECK_CLOSE(target2r.h0Pair.value.singletRangeFm, 2.0, 1e-12);
    CHECK_CLOSE(target2r.h0Pair.value.tripletRangeFm, 2.0, 1e-12);

    // Forward observables clamp tiny round-off values to 0.0.
    {
      const gausscode::PhysConst pc;
      const double K = gausscode::separableK(pc);
      ResolvedForceSet r0 = set0;
      r0.h0Pair.value.singlet = K / 4.0;
      r0.h0Pair.value.triplet = K / 4.0;
      r0.h0Pair.value.singletRangeFm = 2.0;
      r0.h0Pair.value.tripletRangeFm = 2.0;
      const std::string obs0 = pairObservablesRecord(r0, pc);
      CHECK(obs0.find("re=0.0") != std::string::npos);
    }

    // Job-style H0 target overrides (replace the inventory pair).
    ReadOptions ov0;
    ov0.h0PairTargets = PairTargetOverrides{};
    ov0.h0PairTargets->aFm = -10.886322436605914;
    ov0.h0PairTargets->rangeFm = 1.7;
    const ResolvedForceSet over0 =
        readForceSetInventory((examples / "set0" / "set0.inv").string(), ov0);
    CHECK_CLOSE(over0.h0Pair.value.singlet, -12.0, 1e-9);
    CHECK_CLOSE(over0.h0Pair.value.singletRangeFm, 1.7, 1e-9);
    CHECK(pairTargetsRecord(over0, Placement::H0) ==
          "common:a=-10.886322436605914,R=1.7");
    ReadOptions ov2;
    ov2.h0PairTargets = PairTargetOverrides{};
    ov2.h0PairTargets->singletA = -18.9;
    ov2.h0PairTargets->singletRe = 2.75;
    ov2.h0PairTargets->tripletA = 5.42;
    ov2.h0PairTargets->tripletRe = 1.753;
    const ResolvedForceSet over2 =
        readForceSetInventory((examples / "set2" / "set2.inv").string(), ov2);
    CHECK_CLOSE(over2.h0Pair.value.singlet, target2.h0Pair.value.singlet, 1e-9);
    CHECK_CLOSE(over2.h0Pair.value.triplet, target2.h0Pair.value.triplet, 1e-9);
    CHECK(pairTargetsRecord(over2, Placement::H0) ==
          "singlet:a=-18.9,re=2.75;triplet:a=5.42,re=1.753");
    // Strength-based Set-0 H0 pair exposes forward a/r_e (R201).
    {
      const std::string obsStrength =
          pairObservablesRecord(set0, gausscode::PhysConst{});
      CHECK(obsStrength ==
            "h0:common:a=6.424212294744346,re=2.5688938135944013");
    }
    // Job target overrides replace inventory targets too (R201).
    const ResolvedForceSet overTarget0 = readForceSetInventory(t0, ov0);
    CHECK_CLOSE(overTarget0.h0Pair.value.singlet, -12.0, 1e-9);
    CHECK_CLOSE(overTarget0.h0Pair.value.singletRangeFm, 1.7, 1e-9);
    CHECK(pairTargetsRecord(overTarget0, Placement::H0) ==
          "common:a=-10.886322436605914,R=1.7");
    ReadOptions dist2;
    dist2.h0PairTargets = PairTargetOverrides{};
    dist2.h0PairTargets->singletA = -20.0;
    dist2.h0PairTargets->singletRe = 2.5;
    dist2.h0PairTargets->tripletA = 6.0;
    dist2.h0PairTargets->tripletRe = 1.8;
    const ResolvedForceSet overTarget2 = readForceSetInventory(t2, dist2);
    CHECK(pairTargetsRecord(overTarget2, Placement::H0) ==
          "singlet:a=-20.0,re=2.5;triplet:a=6.0,re=1.8");
    const std::string obsOver2 =
        pairObservablesRecord(overTarget2, gausscode::PhysConst{});
    CHECK(obsOver2.rfind("h0:singlet:a=-20.0,re=2.5", 0) == 0);
    CHECK(obsOver2.find(";triplet:a=6.0,re=1.8") != std::string::npos);
    CHECK(obsOver2.find("h0:singlet:a=-18.9") == std::string::npos);
    CHECK(overTarget2.h0Pair.value.singlet != target2.h0Pair.value.singlet);
    CHECK(overTarget2.h0Pair.value.triplet != target2.h0Pair.value.triplet);
    // Partial job targets never merge with inventory strengths/ranges.
    ReadOptions partial0;
    partial0.h0PairTargets = PairTargetOverrides{};
    partial0.h0PairTargets->aFm = 6.4;
    expectThrow(
        [&] {
          (void)readForceSetInventory((examples / "set0" / "set0.inv").string(),
                                      partial0);
        },
        "needs exactly two of a_fm, re_fm, range_fm");
    expectThrow([&] { (void)readForceSetInventory(t0, partial0); },
                "needs exactly two of a_fm, re_fm, range_fm");
    ReadOptions partial2;
    partial2.h0PairTargets = PairTargetOverrides{};
    partial2.h0PairTargets->singletA = -18.9;
    partial2.h0PairTargets->tripletA = 5.42;
    expectThrow(
        [&] {
          (void)readForceSetInventory((examples / "set2" / "set2.inv").string(),
                                      partial2);
        },
        "needs exactly two of a_fm, re_fm, range_fm");
    expectThrow([&] { (void)readForceSetInventory(t2, partial2); },
                "needs exactly two of a_fm, re_fm, range_fm");
    ReadOptions partial2b;
    partial2b.h0PairTargets = PairTargetOverrides{};
    partial2b.h0PairTargets->singletA = -18.9;
    partial2b.h0PairTargets->singletRe = 2.75;
    expectThrow(
        [&] {
          (void)readForceSetInventory((examples / "set2" / "set2.inv").string(),
                                      partial2b);
        },
        "needs exactly two of a_fm, re_fm, range_fm");

    // Rejections: targets on W1, mixing targets with strengths, common
    // targets on Set 2, per-channel targets on NNCommon, incomplete targets,
    // and W1 per-channel ranges.
    const std::string w1Target =
        writeInventory("w1target.inv", "set0", "term label=pair-w1",
                       "term label=pair-w1 kind=SeparablePair placement=W1 "
                       "singlet_a_fm=-2.0 singlet_re_fm=2.0 triplet_a_fm=5.0 "
                       "triplet_re_fm=1.7 regulator=separable source=example");
    expectThrow([&] { (void)readForceSetInventory(w1Target); },
                "W1 SeparablePair does not take scattering targets");
    const std::string mixed = writeInventory(
        "mixed.inv", "set0", "term label=nn-h0",
        "term label=nn-h0 kind=NNCommon placement=H0 a_fm=6.4 "
        "strength=-17.0 range_fm=2.0 regulator=none source=example");
    expectThrow([&] { (void)readForceSetInventory(mixed); },
                "NNCommon mixes targets with strength=");
    const std::string none =
        writeInventory("none.inv", "set0", "term label=nn-h0",
                       "term label=nn-h0 kind=NNCommon placement=H0 a_fm=6.4 "
                       "regulator=none source=example");
    expectThrow([&] { (void)readForceSetInventory(none); },
                "needs exactly two of a_fm, re_fm, range_fm");
    const std::string repOnly = writeInventory(
        "reponly.inv", "set0", "term label=nn-h0",
        "term label=nn-h0 kind=NNCommon placement=H0 a_fm=1.0 re_fm=-1.0 "
        "regulator=none source=example");
    expectThrow([&] { (void)readForceSetInventory(repOnly); },
                "repulsive-branch solution (g > 0)");
    const std::string reZero = writeInventory(
        "rezero.inv", "set0", "term label=nn-h0",
        "term label=nn-h0 kind=NNCommon placement=H0 a_fm=1.0 re_fm=0.0 "
        "regulator=none source=example");
    expectThrow([&] { (void)readForceSetInventory(reZero); },
                "repulsive-branch solution (g > 0)");
    const std::string zeroA = writeInventory(
        "zeroa.inv", "set0", "term label=nn-h0",
        "term label=nn-h0 kind=NNCommon placement=H0 a_fm=0.0 range_fm=2.0 "
        "regulator=none source=example");
    expectThrow([&] { (void)readForceSetInventory(zeroA); },
                "a_fm = 0 gives a free pair");
    const std::string perCommon = writeInventory(
        "percommon.inv", "set0", "term label=nn-h0",
        "term label=nn-h0 kind=NNCommon placement=H0 singlet_a_fm=1.0 "
        "singlet_re_fm=2.0 regulator=none source=example");
    expectThrow([&] { (void)readForceSetInventory(perCommon); },
                "NNCommon targets use a_fm/re_fm");
    const std::string w1Range = writeInventory(
        "w1range.inv", "set0", "term label=pair-w1",
        "term label=pair-w1 kind=SeparablePair placement=W1 "
        "singlet_strength=-12.0 triplet_strength=-6.0 "
        "singlet_range_fm=1.7 triplet_range_fm=1.8 regulator=separable "
        "source=example");
    expectThrow([&] { (void)readForceSetInventory(w1Range); },
                "W1 SeparablePair uses a common range_fm");
    ReadOptions badOv;
    badOv.h0PairTargets = PairTargetOverrides{};
    badOv.h0PairTargets->aFm = 1.0;
    badOv.h0PairTargets->reFm = 2.0;
    expectThrow(
        [&] {
          (void)readForceSetInventory((examples / "set2" / "set2.inv").string(),
                                      badOv);
        },
        "Set 2 H0 target overrides use");
    ReadOptions badOv2;
    badOv2.h0PairTargets = PairTargetOverrides{};
    badOv2.h0PairTargets->singletA = 1.0;
    badOv2.h0PairTargets->singletRe = 2.0;
    badOv2.h0PairTargets->tripletA = 1.0;
    badOv2.h0PairTargets->tripletRe = 2.0;
    expectThrow(
        [&] {
          (void)readForceSetInventory((examples / "set0" / "set0.inv").string(),
                                      badOv2);
        },
        "Set 0/1 H0 target overrides use");
  }

  // 5b. Native H0 pair default targets (R202).
  {
    const gausscode::PhysConst pc;
    const double K = gausscode::separableK(pc);
    const H0PairDefaultTargets d0 = defaultH0PairTargets(ForceSet::Set0);
    const H0PairDefaultTargets d1 = defaultH0PairTargets(ForceSet::Set1);
    CHECK(!d0.perChannel && !d1.perChannel);
    CHECK_CLOSE(d0.aFm, 14.04720563349528, 1e-12);
    CHECK_CLOSE(d0.reFm, 2.2165, 1e-14);
    CHECK(d0.aFm == d1.aFm && d0.reFm == d1.reFm);
    CHECK(pairDefaultTargetsRecord(ForceSet::Set0) ==
          "common:a=14.04720563349528,re=2.2165");
    CHECK(pairDefaultTargetsRecord(ForceSet::Set1) ==
          "common:a=14.04720563349528,re=2.2165");
    gausscode::SeparableScatteringTarget t0;
    t0.aFm = d0.aFm;
    t0.reFm = d0.reFm;
    const gausscode::SeparablePairSolution s0 =
        gausscode::resolveSeparableTargets(t0, K);
    CHECK_CLOSE(s0.strengthMev, -21.6029055448, 1e-9);
    CHECK_CLOSE(s0.rangeFm, 1.48772340853, 1e-9);
    const H0PairDefaultTargets d2 = defaultH0PairTargets(ForceSet::Set2);
    CHECK(d2.perChannel);
    CHECK_CLOSE(d2.singletAFm, -23.739, 0.0);
    CHECK_CLOSE(d2.singletReFm, 2.680, 0.0);
    CHECK_CLOSE(d2.tripletAFm, 5.420, 0.0);
    CHECK_CLOSE(d2.tripletReFm, 1.753, 0.0);
    CHECK(pairDefaultTargetsRecord(ForceSet::Set2) ==
          "singlet:a=-23.739,re=2.68;triplet:a=5.42,re=1.753");
    gausscode::SeparableScatteringTarget ts;
    ts.aFm = d2.singletAFm;
    ts.reFm = d2.singletReFm;
    const gausscode::SeparablePairSolution ss =
        gausscode::resolveSeparableTargets(ts, K);
    CHECK_CLOSE(ss.strengthMev, -14.7265522952, 1e-9);
    CHECK_CLOSE(ss.rangeFm, 1.610935683, 1e-9);
    gausscode::SeparableScatteringTarget tt;
    tt.aFm = d2.tripletAFm;
    tt.reFm = d2.tripletReFm;
    const gausscode::SeparablePairSolution st =
        gausscode::resolveSeparableTargets(tt, K);
    CHECK_CLOSE(st.strengthMev, -35.454494916, 1e-9);
    CHECK_CLOSE(st.rangeFm, 1.291328576, 1e-9);
  }

  // 6. Programmatic schema checks.
  {
    // R184: a DerivativeContact table must carry the contact's channel block.
    ResolvedForceSet bad = set0;
    CHECK(bad.contacts.size() == 2);
    if (bad.contacts.size() == 2) {
      auto no1s0 = std::make_shared<gausscode::NNTable>(*bad.contacts[0].table);
      no1s0->s1s0.clear();
      bad.contacts[0].table = no1s0;
      expectThrow([&] { validateForceSetSchema(bad); },
                  "table has no 1S0 block");
      ResolvedForceSet bad3 = set0;
      auto no3s1 =
          std::make_shared<gausscode::NNTable>(*bad3.contacts[1].table);
      no3s1->s3s1.clear();
      bad3.contacts[1].table = no3s1;
      expectThrow([&] { validateForceSetSchema(bad3); },
                  "table has no 3S1 block");
    }
  }
  {
    ResolvedForceSet bad = set0;
    bad.h0Model = H0Model::SeparableSingletTriplet;
    expectThrow([&] { validateForceSetSchema(bad); },
                "h0_model does not match");
  }
  {
    ResolvedForceSet bad = set0;
    bad.w1ThreeNf.reset();
    expectThrow([&] { validateForceSetSchema(bad); }, "needs one W1 Scalar3NF");
  }
  {
    ResolvedForceSet bad = set0;
    bad.w1FourNf.reset();
    bad.noW1FourNf = true;
    validateForceSetSchema(bad);
    CHECK(orderingSummary(bad).fourNf == "none");
  }
  {
    ResolvedForceSet bad = set0;
    bad.contacts.push_back(bad.contacts[0]);
    expectThrow([&] { validateForceSetSchema(bad); }, "duplicate label");
    bad.contacts.back().label = "c1s0-dup";
    expectThrow([&] { validateForceSetSchema(bad); },
                "duplicate DerivativeContact channel");
  }
  {
    ResolvedForceSet bad = set0;
    bad.contacts.pop_back();
    expectThrow([&] { validateForceSetSchema(bad); },
                "exactly one 1S0 and one 3S1");
  }
  {
    ResolvedForceSet zero = set0;
    zero.w1ThreeNf->strength = 0.0;
    zero.w1FourNf->strength = 0.0;
    validateForceSetSchema(zero);
    CHECK(orderingSummary(zero).threeNf == "H0,W1");
  }
  {
    // R251: contact-free core profile for the thin two-runner slice.
    const ResolvedForceSet core =
        readForceSetInventory((examples / "set0" / "set0-core.inv").string());
    CHECK(core.coreProfile);
    CHECK(core.set == ForceSet::Set0);
    CHECK(core.contacts.empty());
    CHECK(!core.w1Table);
    CHECK(core.h0ThreeNf && core.w1ThreeNf && core.w1FourNf);
    ResolvedForceSet standard = core;
    standard.coreProfile = false;
    expectThrow([&] { validateForceSetSchema(standard); },
                "exactly one 1S0 and one 3S1");
    ResolvedForceSet set1 = core;
    set1.set = ForceSet::Set1;
    expectThrow([&] { validateForceSetSchema(set1); },
                "profile=core supports Set 0 only");
    ResolvedForceSet withContact = core;
    withContact.contacts.push_back(set0.contacts[0]);
    expectThrow([&] { validateForceSetSchema(withContact); },
                "profile=core does not support DerivativeContact");
  }

  fs::remove_all(dir);
  if (failures == 0)
    std::printf("TestCgv2ForceSet: ok (0 failures)\n");
  else
    std::printf("TestCgv2ForceSet: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
