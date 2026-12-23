// CG-v2 F1: force-set parser, canonicalization, schema validation,
// override semantics and record/manifest provenance.
#include "cgv2/ForceSet.h"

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
    "force_set=0;h0_model=su4-common;iterated=nn-h0;"
    "w1=3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,pair-w1;"
    "w2=none;3nf=W1;4nf=W1;iteration=W1-only";
const std::string kSet1Record =
    "force_set=1;h0_model=su4-common;iterated=nn-h0;"
    "w1=3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,pair-w1,table-w1;"
    "w2=none;3nf=W1;4nf=W1;iteration=W1-only";
const std::string kSet2Record =
    "force_set=2;h0_model=separable-singlet-triplet;iterated=pair-h0;"
    "w1=3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,pair-w1;"
    "w2=none;3nf=W1;4nf=W1;iteration=W1-only";
const std::string kSet0Display =
    "force_set=0; h0_model=su4-common; iterated=nn-h0; "
    "w1=3nf-w1,4nf-w1,c1s0-w1,c3s1-w1,pair-w1; "
    "w2=none; 3nf=W1; 4nf=W1; iteration=W1-only";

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
  CHECK_CLOSE(set0.h0Pair.value.rangeFm, 2.0, 1e-14);
  CHECK_CLOSE(set0.w1Pair.value.singlet, -12.0, 1e-14);
  CHECK_CLOSE(set0.w1Pair.value.triplet, -6.0, 1e-14);
  CHECK_CLOSE(set0.w1Pair.value.rangeFm, 1.7, 1e-14);
  CHECK(!set0.h0ThreeNf && !set0.h0FourNf);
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
  CHECK_CLOSE(set2.h0Pair.value.rangeFm, 2.0, 1e-14);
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
    CHECK(orderingSummary(dis).threeNf == "none");
    CHECK(orderingRecord(dis).find("w1=4nf-w1,") != std::string::npos);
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
    CHECK(orderingSummary(zero).threeNf == "W1");
  }

  fs::remove_all(dir);
  if (failures == 0)
    std::printf("TestCgv2ForceSet: ok (0 failures)\n");
  else
    std::printf("TestCgv2ForceSet: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
