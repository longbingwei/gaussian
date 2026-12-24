// CG-v2 F2: per-system/mode capability validation tests.
#include "cgv2/Capabilities.h"
#include "cgv2/ForceSet.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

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

#define CHECK(expr) check((expr), #expr, __LINE__)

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

SystemContext context(int particles, int orbitalL = 0,
                      std::string clusterChannel = {}) {
  return SystemContext{particles, orbitalL, std::move(clusterChannel)};
}

void validateAll(const ResolvedForceSet &spec, const SystemContext &ctx) {
  validateForceSetCapabilities(spec, ctx);
}

std::shared_ptr<gausscode::NNTable> tableCopy(const ResolvedForceSet &spec) {
  return std::make_shared<gausscode::NNTable>(*spec.w1Table->table);
}

ResolvedForceSet withTable(const ResolvedForceSet &base,
                           const std::shared_ptr<gausscode::NNTable> &table) {
  ResolvedForceSet out = base;
  out.w1Table->table = table;
  return out;
}

} // namespace

int main() {
  const fs::path examples =
      fs::path(CGV2_SOURCE_DIR) / "examples" / "force-sets";
  const ResolvedForceSet set0 =
      readForceSetInventory((examples / "set0" / "set0.inv").string());
  const ResolvedForceSet set1 =
      readForceSetInventory((examples / "set1" / "set1.inv").string());
  const ResolvedForceSet set2 =
      readForceSetInventory((examples / "set2" / "set2.inv").string());

  // A=2 needs the W1 many-body terms disabled; the examples include them
  // for triton, so use explicit disables for the valid A=2 cases.
  ReadOptions disableMany;
  disableMany.disableW1ThreeNf = true;
  disableMany.disableW1FourNf = true;
  const ResolvedForceSet set0A2 = readForceSetInventory(
      (examples / "set0" / "set0.inv").string(), disableMany);
  const ResolvedForceSet set1A2 = readForceSetInventory(
      (examples / "set1" / "set1.inv").string(), disableMany);
  const ResolvedForceSet set2A2 = readForceSetInventory(
      (examples / "set2" / "set2.inv").string(), disableMany);

  // R182: every schema-valid Set 0/1/2 force contribution is isospin-scalar,
  // the precondition for the explicit twoMT highest-weight combination.
  for (const ResolvedForceSet *spec : {&set0, &set1, &set2})
    CHECK(forceSetCharacter(*spec).isospin == IsospinCharacter::Scalar);

  // 1. Valid current modes for every set.
  for (const ResolvedForceSet *spec : {&set0, &set1, &set2}) {
    for (int particles = 2; particles <= 6; ++particles) {
      if (particles == 2) {
        const ResolvedForceSet &a2 =
            spec->set == ForceSet::Set0
                ? set0A2
                : (spec->set == ForceSet::Set1 ? set1A2 : set2A2);
        validateAll(a2, context(2));
      } else if (particles == 5) {
        validateAll(*spec, context(5, 0));
        validateAll(*spec, context(5, 1));
        validateAll(*spec, context(5, 0, "SD"));
      } else if (particles == 6) {
        validateAll(*spec, context(6, 0));
        validateAll(*spec, context(6, 0, "SD"));
      } else {
        validateAll(*spec, context(particles));
      }
    }
  }

  // 2. Invalid system/mode combinations.
  expectThrow([&] { validateForceSetCapabilities(set0, context(1)); },
              "A=2..6");
  expectThrow([&] { validateForceSetCapabilities(set0, context(7)); },
              "A=2..6");
  expectThrow([&] { validateForceSetCapabilities(set0, context(5, 0, "D")); },
              "cluster channel must be SD or empty");
  expectThrow([&] { validateForceSetCapabilities(set0, context(5, 2)); },
              "orbitalL 0 (S) or 1 (P)");
  expectThrow([&] { validateForceSetCapabilities(set0, context(6, 1)); },
              "supports L=0");
  expectThrow([&] { validateForceSetCapabilities(set0, context(6, 0, "P")); },
              "cluster channel must be SD or empty");
  // A=2 keeps L=0; A=3,4 explicit sectors accept L=1,2.
  expectThrow([&] { validateForceSetCapabilities(set0, context(2, 1)); },
              "deuteron channel path uses orbitalL=0");
  validateForceSetCapabilities(set0, context(3, 1));
  validateForceSetCapabilities(set0, context(3, 2));
  validateForceSetCapabilities(set0, context(4, 1));
  validateForceSetCapabilities(set0, context(4, 2));
  expectThrow([&] { validateForceSetCapabilities(set0, context(3, 3)); },
              "orbitalL 0, 1 or 2");
  expectThrow([&] { validateForceSetCapabilities(set0, context(4, -1)); },
              "orbitalL 0, 1 or 2");
  expectThrow([&] { validateForceSetCapabilities(set0, context(3, 0, "SD")); },
              "no cluster channel");
  expectThrow([&] { validateForceSetCapabilities(set0, context(4, 0, "P")); },
              "no cluster channel");
  expectThrow([&] { validateForceSetCapabilities(set0, context(3, 1, "SD")); },
              "no cluster channel");

  // 3. A=2 many-body rejects and required contacts.
  expectThrow([&] { validateForceSetCapabilities(set0, context(2)); },
              "A=2 has no 3NF/4NF");
  expectThrow([&] { validateForceSetCapabilities(set1, context(2)); },
              "A=2 has no 3NF/4NF");
  expectThrow([&] { validateForceSetCapabilities(set2, context(2)); },
              "A=2 has no 3NF/4NF");
  {
    ResolvedForceSet bad = set0A2;
    bad.contacts.clear();
    expectThrow([&] { validateForceSetCapabilities(bad, context(2)); },
                "one 1S0 and one 3S1");
    bad = set0;
    bad.contacts.pop_back();
    expectThrow([&] { validateForceSetCapabilities(bad, context(3)); },
                "one 1S0 and one 3S1");
  }
  {
    ResolvedForceSet bad = set0A2;
    ManyBodyTerm term;
    term.label = "3nf-h0";
    term.bodyRank = 3;
    term.kappaFm2 = 2.0;
    term.strength = -4.0;
    term.regulator = "none";
    term.source = "test";
    bad.h0ThreeNf = term;
    expectThrow([&] { validateForceSetCapabilities(bad, context(2)); },
                "A=2 has no 3NF/4NF");
  }

  // 4. Set-1 W1 table block capability matrix.
  {
    ResolvedForceSet missingTable = set1;
    missingTable.w1Table.reset();
    expectThrow([&] { validateForceSetCapabilities(missingTable, context(3)); },
                "Set 1 needs exactly one W1 NNTablePotential table");
  }
  {
    ResolvedForceSet bad = set0;
    bad.w1Table = set1.w1Table;
    expectThrow([&] { validateForceSetCapabilities(bad, context(3)); },
                "Set 0/2 does not use NNTablePotential");
  }
  {
    // A=5 SD ignores orbitalL in capability validation; A=6 still requires
    // orbitalL=0; the SD response itself uses the L=0 reference.
    validateForceSetCapabilities(set1, context(5, 1, "SD"));
    validateForceSetCapabilities(set1, context(6, 0, "SD"));
  }
  {
    auto table = tableCopy(set1);
    table->sd = table->s1s0;
    const ResolvedForceSet withSD = withTable(set1A2, table);
    validateForceSetCapabilities(withSD, context(3));
    validateForceSetCapabilities(withSD, context(4));
    validateForceSetCapabilities(withSD, context(5, 1));
    validateForceSetCapabilities(withSD, context(5, 0, "SD"));
    validateForceSetCapabilities(withSD, context(6, 0, "SD"));
    expectThrow([&] { validateForceSetCapabilities(withSD, context(2)); },
                "W1 table block 'SD'");
    expectThrow([&] { validateForceSetCapabilities(withSD, context(3, 1)); },
                "W1 table block 'SD'");
    expectThrow([&] { validateForceSetCapabilities(withSD, context(4, 2)); },
                "W1 table block 'SD'");
    expectThrow([&] { validateForceSetCapabilities(withSD, context(5, 0)); },
                "W1 table block 'SD'");
    expectThrow([&] { validateForceSetCapabilities(withSD, context(6, 0)); },
                "W1 table block 'SD'");
  }
  {
    auto table = tableCopy(set1);
    table->ds = table->s1s0;
    table->d3d1 = table->s1s0;
    const ResolvedForceSet withD = withTable(set1A2, table);
    validateForceSetCapabilities(withD, context(3));
    validateForceSetCapabilities(withD, context(4));
    validateForceSetCapabilities(withD, context(5, 1));
    validateForceSetCapabilities(withD, context(5, 0, "SD"));
    validateForceSetCapabilities(withD, context(6, 0, "SD"));
    expectThrow([&] { validateForceSetCapabilities(withD, context(2)); },
                "W1 table block 'DS'");
    expectThrow([&] { validateForceSetCapabilities(withD, context(3, 1)); },
                "W1 table block 'DS'");
    expectThrow([&] { validateForceSetCapabilities(withD, context(4, 1)); },
                "W1 table block 'DS'");
    expectThrow([&] { validateForceSetCapabilities(withD, context(5, 0)); },
                "W1 table block 'DS'");
    expectThrow([&] { validateForceSetCapabilities(withD, context(6, 0)); },
                "W1 table block 'DS'");
  }
  {
    auto table = tableCopy(set1);
    table->p30 = table->s1s0;
    const ResolvedForceSet withP30 = withTable(set1A2, table);
    validateForceSetCapabilities(withP30, context(3));
    validateForceSetCapabilities(withP30, context(5, 1));
    expectThrow([&] { validateForceSetCapabilities(withP30, context(2)); },
                "W1 table block '3P0'");
    expectThrow([&] { validateForceSetCapabilities(withP30, context(3, 1)); },
                "W1 table block '3P0'");
    expectThrow([&] { validateForceSetCapabilities(withP30, context(4, 2)); },
                "W1 table block '3P0'");
    expectThrow(
        [&] { validateForceSetCapabilities(withP30, context(5, 0, "SD")); },
        "W1 table block '3P0'");
    expectThrow(
        [&] { validateForceSetCapabilities(withP30, context(6, 0, "SD")); },
        "W1 table block '3P0'");
  }
  {
    auto table = tableCopy(set1);
    table->scalar.assign(8, table->s1s0);
    const ResolvedForceSet withScalar = withTable(set1A2, table);
    expectThrow([&] { validateForceSetCapabilities(withScalar, context(2)); },
                "W1 table block 'scalar:");
    expectThrow([&] { validateForceSetCapabilities(withScalar, context(3)); },
                "W1 table block 'scalar:7'");
    expectThrow(
        [&] { validateForceSetCapabilities(withScalar, context(3, 1)); },
        "W1 table block 'scalar:0'");
    expectThrow(
        [&] { validateForceSetCapabilities(withScalar, context(5, 0, "SD")); },
        "W1 table block 'scalar:1'");
  }
  {
    auto table = tableCopy(set1);
    table->scalar.resize(3);
    table->scalar[0] = table->s1s0;
    table->scalar[2] = table->s1s0;
    const ResolvedForceSet withScalar = withTable(set1A2, table);
    validateForceSetCapabilities(withScalar, context(3));
    expectThrow(
        [&] { validateForceSetCapabilities(withScalar, context(4, 2)); },
        "W1 table block 'scalar:0'");
    validateForceSetCapabilities(withScalar, context(5, 0, "SD"));
    validateForceSetCapabilities(withScalar, context(6, 0, "SD"));
  }
  {
    auto table = tableCopy(set1);
    gausscode::PWBlock block;
    block.lp = 0;
    block.l = 2;
    block.s = 1;
    block.j = 1;
    block.t = 0;
    block.values = table->s1s0;
    table->pw.push_back(block);
    const ResolvedForceSet withPW = withTable(set1A2, table);
    validateForceSetCapabilities(withPW, context(3));
    validateForceSetCapabilities(withPW, context(5, 0, "SD"));
    validateForceSetCapabilities(withPW, context(6, 0, "SD"));
    expectThrow([&] { validateForceSetCapabilities(withPW, context(2)); },
                "W1 table block 'pw:");
    expectThrow([&] { validateForceSetCapabilities(withPW, context(5, 0)); },
                "W1 table block 'pw:");
  }
  {
    auto table = tableCopy(set1);
    gausscode::PWBlock block;
    block.lp = 1;
    block.l = 1;
    block.s = 0;
    block.j = 1;
    block.t = 0;
    block.values = table->s1s0;
    table->pw.push_back(block);
    const ResolvedForceSet withP = withTable(set1A2, table);
    validateForceSetCapabilities(withP, context(3));
    validateForceSetCapabilities(withP, context(5, 1));
    expectThrow(
        [&] { validateForceSetCapabilities(withP, context(5, 0, "SD")); },
        "W1 table block 'pw:1,1,0,1,0'");
  }
  {
    auto table = tableCopy(set1);
    gausscode::PWBlock block;
    block.lp = 0;
    block.l = 0;
    block.s = 0;
    block.j = 0;
    block.t = 0; // parity invalid: (0+0+0)%2 != 1
    block.values = table->s1s0;
    table->pw.push_back(block);
    const ResolvedForceSet bad = withTable(set1A2, table);
    expectThrow([&] { validateForceSetCapabilities(bad, context(3)); },
                "W1 table block 'pw:0,0,0,0,0'");
  }
  {
    // The committed S-wave table is valid in every current mode.
    for (int particles = 2; particles <= 6; ++particles) {
      if (particles == 2) {
        validateForceSetCapabilities(set1A2, context(2));
      } else if (particles == 5) {
        validateForceSetCapabilities(set1, context(5, 0));
        validateForceSetCapabilities(set1, context(5, 1));
        validateForceSetCapabilities(set1, context(5, 0, "SD"));
      } else if (particles == 6) {
        validateForceSetCapabilities(set1, context(6, 0));
        validateForceSetCapabilities(set1, context(6, 0, "SD"));
      } else {
        validateForceSetCapabilities(set1, context(particles));
      }
    }
  }

  // 5. R181 table provenance (row/record pieces, fingerprint, coverage).
  {
    const std::string fingerprint = w1TableFingerprint(set1);
    CHECK(fingerprint.size() == 64);
    for (const ResolvedForceSet *spec : {&set0, &set2}) {
      const TableProvenance p = tableProvenance(*spec, context(3));
      CHECK(p.pieces.empty());
      CHECK(p.w1TableSha256.empty());
      CHECK(p.consumedBlocks == "none");
      CHECK(p.ignoredBlocks == "none");
    }
    for (const SystemContext &ctx :
         {context(2), context(3), context(4), context(5, 0), context(5, 1),
          context(5, 0, "SD"), context(6, 0), context(6, 0, "SD")}) {
      const ResolvedForceSet &spec = ctx.particles == 2 ? set1A2 : set1;
      const TableProvenance p = tableProvenance(spec, ctx);
      CHECK(p.pieces == "incremental");
      CHECK(p.w1TableSha256 == fingerprint);
      CHECK(p.consumedBlocks == "1S0,3S1");
      CHECK(p.ignoredBlocks == "none");
    }
    // Mode-dependent coverage: the committed table has no D-wave blocks, so
    // add an SD block to see the S-wave-only modes ignore it.
    auto table = tableCopy(set1);
    table->sd = table->s1s0;
    const ResolvedForceSet withSD = withTable(set1A2, table);
    const TableProvenance a2 = tableProvenance(withSD, context(2));
    CHECK(a2.consumedBlocks == "1S0,3S1");
    CHECK(a2.ignoredBlocks == "SD");
    const TableProvenance a5s = tableProvenance(withSD, context(5, 0));
    CHECK(a5s.consumedBlocks == "1S0,3S1");
    CHECK(a5s.ignoredBlocks == "SD");
    for (const SystemContext &ctx :
         {context(3), context(4), context(5, 1), context(5, 0, "SD"),
          context(6, 0, "SD")}) {
      const TableProvenance p = tableProvenance(withSD, ctx);
      CHECK(p.consumedBlocks == "1S0,3S1,SD");
      CHECK(p.ignoredBlocks == "none");
    }
  }

  if (failures == 0)
    std::printf("TestCgv2Capabilities: ok (0 failures)\n");
  else
    std::printf("TestCgv2Capabilities: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
