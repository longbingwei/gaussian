// CG-v2 F3: neutral materialization seam, conservative capability
// contract, and oracle parity against the cgv1 force-set path.
#include "cgv2/SectorAdapter.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/Interaction.h"
#include "gausscode/Momentum.h"
#include "gausscode/OperatorInventory.h"
#include "gausscode/PerturbativeSector.h"
#include "gausscode/PhysConst.h"
#include "gausscode/TablePotential.h"

namespace fs = std::filesystem;
using namespace cgv2;
namespace gs = gausscode;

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
  // tol is relative to max(1, |want|); callers pass the relative tolerance,
  // not a pre-scaled value.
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

gs::Basis radialBasis(const std::vector<double> &widths) {
  gs::Basis b;
  b.particles = 2;
  b.dim = 1;
  b.shapes = (int)widths.size();
  b.widths = widths;
  b.directions.assign(widths.size(), 0.0);
  return b;
}

gs::Basis makeBasis(int A, const std::vector<std::vector<double>> &W,
                    const std::vector<double> &directions) {
  gs::Basis b;
  b.particles = A;
  b.dim = A - 1;
  b.shapes = (int)W.size();
  for (const auto &m : W)
    b.widths.insert(b.widths.end(), m.begin(), m.end());
  b.directions = directions;
  return b;
}

gs::Basis anis(int A) {
  gs::Basis b;
  b.particles = A;
  b.dim = A - 1;
  b.shapes = 1;
  b.widths.assign((size_t)b.dim * b.dim, 0.0);
  for (int a = 0; a < b.dim; ++a)
    for (int c = 0; c < b.dim; ++c)
      b.widths[(size_t)a * b.dim + c] =
          (a == c) ? 1.0 + 0.13 * a : 0.015 * (a + c + 1);
  b.directions.assign((size_t)b.dim, 0.0);
  for (int a = 0; a < b.dim; ++a)
    b.directions[(size_t)a] = 0.11 * (a + 1);
  return b;
}

std::vector<std::string> sourceNames(const gs::PerturbativeLevel &lv) {
  return lv.sourceNames;
}

void compareLevel(const gs::PerturbativeLevel &got,
                  const gs::PerturbativeLevel &want, const char *what) {
  CHECK(sourceNames(got) == sourceNames(want));
  CHECK_CLOSE(got.e0, want.e0, 1e-9);
  CHECK_CLOSE(got.e1, want.e1, 1e-8);
  CHECK_CLOSE(got.e2, want.e2, 1e-8);
  CHECK_CLOSE(got.matterRadius.r, want.matterRadius.r, 1e-8);
  CHECK_CLOSE(got.matterRadius.delta, want.matterRadius.delta, 1e-8);
  CHECK(got.pointProtonRadius.has_value() ==
        want.pointProtonRadius.has_value());
  if (got.pointProtonRadius && want.pointProtonRadius) {
    CHECK_CLOSE(got.pointProtonRadius->r, want.pointProtonRadius->r, 1e-8);
    CHECK_CLOSE(got.pointProtonRadius->delta, want.pointProtonRadius->delta,
                1e-8);
  }
  CHECK(got.chargeRadius.has_value() == want.chargeRadius.has_value());
  if (got.chargeRadius && want.chargeRadius) {
    CHECK_CLOSE(got.chargeRadius->r, want.chargeRadius->r, 1e-8);
    CHECK_CLOSE(got.chargeRadius->delta, want.chargeRadius->delta, 1e-8);
  }
  std::printf("  %s: E0 %.6f E1 %.6f E2 %.6f sources %zu\n", what, got.e0,
              got.e1, got.e2, got.sourceNames.size());
}

void compareForceSetFields(const gs::PerturbativeSectorSpec &got,
                           const gs::PerturbativeSectorSpec &want,
                           const char *what) {
  CHECK(got.twoMT == want.twoMT);
  CHECK(got.stop == want.stop);
  CHECK(got.separableH0.has_value() == want.separableH0.has_value());
  if (got.separableH0 && want.separableH0) {
    CHECK_CLOSE(got.separableH0->singletMev, want.separableH0->singletMev,
                1e-12);
    CHECK_CLOSE(got.separableH0->tripletMev, want.separableH0->tripletMev,
                1e-12);
    CHECK_CLOSE(got.separableH0->singletRangeFm,
                want.separableH0->singletRangeFm, 1e-12);
    CHECK_CLOSE(got.separableH0->tripletRangeFm,
                want.separableH0->tripletRangeFm, 1e-12);
  }
  CHECK(got.w1.size() == want.w1.size());
  for (size_t i = 0; i < std::min(got.w1.size(), want.w1.size()); ++i) {
    CHECK(got.w1[i].name == want.w1[i].name);
    CHECK(got.w1[i].operatorId == want.w1[i].operatorId);
    CHECK(got.w1[i].pairTerms.size() == want.w1[i].pairTerms.size());
    CHECK(got.w1[i].manyBodyTerms.size() == want.w1[i].manyBodyTerms.size());
    CHECK(got.w1[i].separablePair.has_value() ==
          want.w1[i].separablePair.has_value());
  }
  CHECK((got.tableW1 != nullptr) == (want.tableW1 != nullptr));
  if (got.tableW1 && want.tableW1) {
    CHECK(got.tableW1->label == want.tableW1->label);
    CHECK(got.tableW1->pieces == want.tableW1->pieces);
    CHECK(got.tableW1->coverage.consumedText() ==
          want.tableW1->coverage.consumedText());
  }
  std::printf("  %s: %zu W1 groups, tableW1 %s\n", what, got.w1.size(),
              got.tableW1 ? "yes" : "no");
}

} // namespace

int main() {
  const fs::path examples =
      fs::path(CGV2_SOURCE_DIR) / "examples" / "force-sets";
  const gs::PhysConst pc;
  const double tol = 1e-8;

  // 1. Inquiry contract on current Set 0/1/2 examples.
  {
    const ResolvedForceSet set0 =
        readForceSetInventory((examples / "set0" / "set0.inv").string());
    const ResolvedForceSet set1 =
        readForceSetInventory((examples / "set1" / "set1.inv").string());
    const ResolvedForceSet set2 =
        readForceSetInventory((examples / "set2" / "set2.inv").string());
    CHECK(forceSetCharacter(set0).separatesLS);
    CHECK(forceSetCharacter(set2).separatesLS);
    CHECK(forceSetCharacter(set1).separatesLS);
    CHECK(operatorCharacter(set0.h0Pair).rotation ==
          RotationalCharacter::Scalar);
    CHECK(operatorCharacter(set0.h0Pair).parity == ParityCharacter::Even);
    CHECK(operatorCharacter(set0.h0Pair).isospin == IsospinCharacter::Scalar);
    const ObservableCharacter proton =
        observableCharacter(ObservableKind::Proton);
    const ObservableCharacter neutron =
        observableCharacter(ObservableKind::Neutron);
    CHECK(proton.kind == ObservableKind::Proton &&
          proton.isospin == IsospinCharacter::TzConserving &&
          proton.conservesTz);
    CHECK(neutron.kind == ObservableKind::Neutron &&
          neutron.isospin == IsospinCharacter::TzConserving &&
          neutron.conservesTz);

    gs::NNTable sWave;
    sWave.s1s0 = {1.0};
    sWave.s3s1 = {1.0};
    TableTerm sWaveTerm;
    sWaveTerm.label = "s";
    sWaveTerm.table = std::make_shared<gs::NNTable>(sWave);
    CHECK(operatorCharacter(sWaveTerm).separatesLS);
    gs::NNTable tensor = sWave;
    tensor.sd = {1.0};
    TableTerm tensorTerm;
    tensorTerm.label = "sd";
    tensorTerm.table = std::make_shared<gs::NNTable>(tensor);
    CHECK(!operatorCharacter(tensorTerm).separatesLS);
    CHECK(operatorCharacter(tensorTerm).parity == ParityCharacter::Even);
    ResolvedForceSet setTensor = set0;
    setTensor.w1Table = tensorTerm;
    CHECK(!forceSetCharacter(setTensor).separatesLS);

    gs::NNTable pOnly;
    pOnly.p30 = {1.0};
    TableTerm pOnlyTerm;
    pOnlyTerm.label = "p30";
    pOnlyTerm.table = std::make_shared<gs::NNTable>(pOnly);
    CHECK(operatorCharacter(pOnlyTerm).parity == ParityCharacter::Odd);
    gs::NNTable mixedTable = sWave;
    mixedTable.p30 = {1.0};
    TableTerm mixedTerm;
    mixedTerm.label = "mixed";
    mixedTerm.table = std::make_shared<gs::NNTable>(mixedTable);
    CHECK(operatorCharacter(mixedTerm).parity == ParityCharacter::Mixed);
    gs::NNTable oddScalar;
    oddScalar.scalar.resize(2);
    oddScalar.scalar[1] = {1.0};
    TableTerm oddScalarTerm;
    oddScalarTerm.label = "scalar1";
    oddScalarTerm.table = std::make_shared<gs::NNTable>(oddScalar);
    CHECK(operatorCharacter(oddScalarTerm).parity == ParityCharacter::Odd);
    gs::NNTable oddPW;
    gs::PWBlock pWaveBlock;
    pWaveBlock.lp = 1;
    pWaveBlock.l = 1;
    pWaveBlock.s = 0;
    pWaveBlock.j = 1;
    pWaveBlock.t = 0;
    pWaveBlock.values = {1.0};
    oddPW.pw.push_back(pWaveBlock);
    TableTerm oddPWTerm;
    oddPWTerm.label = "pw1";
    oddPWTerm.table = std::make_shared<gs::NNTable>(oddPW);
    CHECK(operatorCharacter(oddPWTerm).parity == ParityCharacter::Odd);
    CHECK(forceSetCharacter(set1).parity == ParityCharacter::Even);
    ResolvedForceSet setP30 = set1;
    setP30.w1Table = pOnlyTerm;
    CHECK(forceSetCharacter(setP30).parity == ParityCharacter::Mixed);

    QuantumContext ctx;
    ctx.particles = 3;
    ctx.twoMT = 1;
    QuantumContext badCtx = ctx;
    badCtx.twoMT = -99;
    CHECK(!checkForceSetContext(set0, badCtx, 1).ok);
    // R178: the cgv1 backend advertises explicit A=3/4 twoMT.
    const CapabilityResult twoMt =
        checkForceSetContext(set0, ctx, 1, cgv1BackendCapabilities());
    CHECK(twoMt.ok);
    BackendCapabilities noMt = cgv1BackendCapabilities();
    noMt.supportsExplicitMT = false;
    CHECK(!checkForceSetContext(set0, ctx, 1, noMt).ok);
    BackendCapabilities withMt = cgv1BackendCapabilities();
    withMt.supportsExplicitMT = true;
    CHECK(checkForceSetContext(set0, ctx, 1, withMt).ok);
    badCtx.particles = 2;
    CHECK(!checkForceSetContext(set0, badCtx, 1, withMt).ok);
    badCtx.particles = 5;
    badCtx.twoMT = 1;
    CHECK(!checkForceSetContext(set0, badCtx, 1, withMt).ok);

    QuantumContext validMt;
    validMt.particles = 3;
    validMt.twoMT = 1;
    CHECK(checkForceSetContext(set0, validMt, 1, withMt).ok);
    validMt.twoMT = 3;
    CHECK(!checkForceSetContext(set0, validMt, 1, withMt).ok);
    CHECK(
        checkForceSetContext(set0, validMt, 1, cgv1BackendCapabilities()).ok ==
        false);
    validMt.twoMT = 1;
    CHECK(checkForceSetContext(set0, validMt, 1, cgv1BackendCapabilities()).ok);
    QuantumContext alphaMt;
    alphaMt.particles = 4;
    alphaMt.twoMT = 0;
    CHECK(checkForceSetContext(set0, alphaMt, 0, cgv1BackendCapabilities()).ok);

    QuantumContext clusterCtx;
    clusterCtx.particles = 5;
    clusterCtx.clusterComponent = 3;
    CHECK(checkForceSetContext(set0, clusterCtx, 0).ok);
    clusterCtx.clusterComponent = 4;
    CHECK(!checkForceSetContext(set0, clusterCtx, 0).ok);
    clusterCtx.clusterComponent.reset();
    CHECK(!checkForceSetContext(set0, clusterCtx, 0).ok);
    clusterCtx.particles = 6;
    clusterCtx.clusterComponent = 5;
    CHECK(checkForceSetContext(set0, clusterCtx, 0).ok);
    clusterCtx.clusterComponent = 6;
    CHECK(!checkForceSetContext(set0, clusterCtx, 0).ok);
    clusterCtx.clusterComponent = 0;
    clusterCtx.particles = 3;
    CHECK(!checkForceSetContext(set0, clusterCtx, 1).ok);

    BackendCapabilities noCluster = cgv1BackendCapabilities();
    noCluster.supportsClusterComponent = false;
    QuantumContext clusterCap;
    clusterCap.particles = 5;
    clusterCap.clusterComponent = 0;
    CHECK(!checkForceSetContext(set0, clusterCap, 0, noCluster).ok);

    const std::string record =
        quantumContextRecord(QuantumContext{5, 0, "SD", std::nullopt, 2});
    CHECK(record.find("particles=5") != std::string::npos);
    CHECK(record.find("clusterChannel=SD") != std::string::npos);
    CHECK(record.find("twoMT=none") != std::string::npos);
    CHECK(record.find("clusterComponent=2") != std::string::npos);
  }

  // 1b. Adapter rejects table-contaminated base run configuration.
  {
    const ResolvedForceSet set0 =
        readForceSetInventory((examples / "set0" / "set0.inv").string());
    gs::PerturbativeSectorSpec base;
    base.particles = 3;
    base.tables = std::make_shared<gs::TablePotentialSet>();
    QuantumContext ctx;
    ctx.particles = 3;
    const CapabilityResult tableCap = checkAdapterCapability(set0, ctx, base);
    CHECK(!tableCap.ok);
    CHECK(tableCap.message.find("base run tables") != std::string::npos);
    expectThrow([&] { adaptForceSet(set0, ctx, base); }, "base run tables");

    base.tables.reset();
    base.force =
        gs::makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
    base.force.nn = std::make_shared<gs::NNTable>();
    expectThrow([&] { adaptForceSet(set0, ctx, base); }, "base run NN table");

    base.force.nn.reset();
    base.force.separablePair = gs::SeparablePairForce{1.0, 1.0, 1.0, 1.0};
    expectThrow([&] { adaptForceSet(set0, ctx, base); },
                "base run separable pair");
    base.force.separablePair.reset();
    base.iterateTensor = true;
    expectThrow([&] { adaptForceSet(set0, ctx, base); }, "iterateTensor");
    base.iterateTensor = false;

    // The neutral seam also rejects contaminated base configuration for
    // the cgv1 force-set translator.
    const gs::ForceSetMaterialization material = forceSetMaterialization(set0);
    base.tables = std::make_shared<gs::TablePotentialSet>();
    expectThrow([&] { gs::materializeForceSet(material, base); },
                "base run tables");
    base.tables.reset();
    base.iterateTensor = true;
    expectThrow([&] { gs::materializeForceSet(material, base); },
                "iterateTensor");
    base.iterateTensor = false;
    base.force.nn = std::make_shared<gs::NNTable>();
    expectThrow([&] { gs::materializeForceSet(material, base); },
                "base run NN table");
    base.force.nn.reset();
    base.force.separablePair = gs::SeparablePairForce{1.0, 1.0, 1.0, 1.0};
    expectThrow([&] { gs::materializeForceSet(material, base); },
                "base run separable pair");
  }

  // 2. Oracle parity: A=2 Set 0/1/2 with tiny radial basis.
  {
    const gs::Basis b = radialBasis({0.6, 1.0, 1.7, 3.0});
    for (ForceSet set : {ForceSet::Set0, ForceSet::Set1, ForceSet::Set2}) {
      const std::string name = set == ForceSet::Set0
                                   ? "set0"
                                   : (set == ForceSet::Set1 ? "set1" : "set2");
      ReadOptions opts;
      opts.disableW1ThreeNf = true;
      opts.disableW1FourNf = true;
      const ResolvedForceSet cgv2Spec = readForceSetInventory(
          (examples / name / "deuteron.inv").string(), opts);
      gs::InventoryReadOptions oracleOpts;
      oracleOpts.noW1ThreeNf = true;
      oracleOpts.noW1FourNf = true;
      const gs::OperatorInventory oracleInv = gs::readOperatorInventory(
          (examples / name / "deuteron.inv").string(), oracleOpts);
      for (int channel = 0; channel < 2; ++channel) {
        gs::PerturbativeSectorSpec base;
        base.particles = 2;
        base.basis0 = b;
        base.basis2 = b;
        base.force =
            gs::makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
        base.twoS = channel == 0 ? 0 : 2;
        base.twoT = channel == 0 ? 2 : 0;
        base.h0Mev = 0.5;
        base.overlapTolerance = tol;
        base.physConst = pc;
        const gs::PerturbativeSectorSpec want =
            gs::sectorSpecFromInventory(oracleInv, base);
        QuantumContext ctx;
        ctx.particles = 2;
        const gs::PerturbativeSectorSpec got =
            adaptForceSet(cgv2Spec, ctx, base);
        const std::string label = name + (channel == 0 ? " 1S0" : " 3S1");
        compareForceSetFields(got, want, label.c_str());
        compareLevel(gs::perturbSector(got), gs::perturbSector(want),
                     label.c_str());
      }
    }
  }

  // 3. Oracle parity: A=3 explicit Set 0/1/2 with tiny basis.
  {
    const std::vector<std::vector<double>> W3 = {{1.1, 0.4, 0.4, 0.9},
                                                 {0.7, -0.25, -0.25, 1.3}};
    const gs::Basis tri0 = makeBasis(3, W3, {0, 0, 0, 0});
    const gs::Basis tri2 = makeBasis(3, W3, {1.0, 0.0, 0.6, 0.8});
    for (ForceSet set : {ForceSet::Set0, ForceSet::Set1, ForceSet::Set2}) {
      const std::string name = set == ForceSet::Set0
                                   ? "set0"
                                   : (set == ForceSet::Set1 ? "set1" : "set2");
      const ResolvedForceSet cgv2Spec =
          readForceSetInventory((examples / name / (name + ".inv")).string());
      const gs::OperatorInventory oracleInv = gs::readOperatorInventory(
          (examples / name / (name + ".inv")).string());
      gs::PerturbativeSectorSpec base;
      base.particles = 3;
      base.basis0 = tri0;
      base.basis2 = tri2;
      base.force = gs::makeInteraction("spin-local", 1.77479439, 0.0, 0.0, true,
                                       true, true);
      if (set != ForceSet::Set2)
        base.force.terms.push_back({3, 1.0, 12.1012896718457});
      base.twoS = 1;
      base.twoT = 1;
      base.h0Mev = 0.0;
      base.overlapTolerance = tol;
      base.physConst = pc;
      const gs::PerturbativeSectorSpec want =
          gs::sectorSpecFromInventory(oracleInv, base);
      QuantumContext ctx;
      ctx.particles = 3;
      const gs::PerturbativeSectorSpec got = adaptForceSet(cgv2Spec, ctx, base);
      compareForceSetFields(got, want, name.c_str());
      compareLevel(gs::perturbSector(got), gs::perturbSector(want),
                   name.c_str());
      // R178: A=3 physical M_T passes through the adapter and the cgv1
      // oracle gives identical energies, radii and charge radii.
      for (const std::optional<int> &mt :
           {std::optional<int>{}, std::optional<int>{-1},
            std::optional<int>{1}}) {
        base.twoMT = mt;
        ctx.twoMT = mt;
        const gs::PerturbativeSectorSpec wantMt =
            gs::sectorSpecFromInventory(oracleInv, base);
        const gs::PerturbativeSectorSpec gotMt =
            adaptForceSet(cgv2Spec, ctx, base);
        CHECK(gotMt.twoMT == mt);
        compareForceSetFields(gotMt, wantMt, name.c_str());
        const std::string label =
            std::string(name) + (mt ? " MT=" + std::to_string(*mt) : "");
        compareLevel(gs::perturbSector(gotMt), gs::perturbSector(wantMt),
                     label.c_str());
      }
      // R184: the adapter is authoritative over a preseeded base.twoMT; an
      // unset context clears it so the capability check and the recorded
      // context cannot be bypassed.
      {
        gs::PerturbativeSectorSpec staleBase = base;
        staleBase.twoMT = 1;
        QuantumContext ctxNoMt;
        ctxNoMt.particles = 3;
        const gs::PerturbativeSectorSpec clean =
            adaptForceSet(cgv2Spec, ctxNoMt, staleBase);
        CHECK(!clean.twoMT.has_value());
        compareForceSetFields(clean, want,
                              (std::string(name) + " stale").c_str());
        compareLevel(gs::perturbSector(clean), gs::perturbSector(want),
                     (std::string(name) + " stale").c_str());
        // An invalid preseed (twoMT=0 is not admissible for A=3 T=1/2) is
        // cleared as well instead of leaking past the capability boundary.
        staleBase.twoMT = 0;
        const gs::PerturbativeSectorSpec cleanInvalid =
            adaptForceSet(cgv2Spec, ctxNoMt, staleBase);
        CHECK(!cleanInvalid.twoMT.has_value());
      }
      // R189: the perturbation stop level passes through the adapter.
      {
        gs::PerturbativeSectorSpec stopBase = base;
        stopBase.twoMT.reset();
        stopBase.stop = gs::PerturbationStop::W1;
        const gs::PerturbativeSectorSpec wantStop =
            gs::sectorSpecFromInventory(oracleInv, stopBase);
        QuantumContext ctxStop;
        ctxStop.particles = 3;
        const gs::PerturbativeSectorSpec gotStop =
            adaptForceSet(cgv2Spec, ctxStop, stopBase);
        CHECK(gotStop.stop == gs::PerturbationStop::W1);
        compareForceSetFields(gotStop, wantStop,
                              (std::string(name) + " stop").c_str());
      }
    }
  }

  // 3b. A=3/4 L=1/2 central-force-set adapter parity and direction guard.
  {
    const std::vector<std::vector<double>> W3 = {{1.1, 0.4, 0.4, 0.9},
                                                 {0.7, -0.25, -0.25, 1.3}};
    const std::vector<std::vector<double>> W4 = {
        {0.9, 0.25, 0.1, 0.25, 1.1, 0.15, 0.1, 0.15, 0.8},
        {0.6, -0.15, 0.05, -0.15, 1.3, 0.1, 0.05, 0.1, 1.0}};
    const gs::Basis tri1 = makeBasis(3, W3, {1.0, 0.0, 0.6, 0.8});
    const gs::Basis tri0 = makeBasis(3, W3, {0, 0, 0, 0});
    const gs::Basis alp = makeBasis(4, W4, {1, 0, 0, 0, 1, 0});
    const ResolvedForceSet cgv2Spec =
        readForceSetInventory((examples / "set0" / "set0.inv").string());
    const gs::OperatorInventory oracleInv =
        gs::readOperatorInventory((examples / "set0" / "set0.inv").string());
    for (int A : {3, 4}) {
      const gs::Basis &basis = A == 3 ? tri1 : alp;
      for (int L : {1, 2}) {
        gs::PerturbativeSectorSpec base;
        base.particles = A;
        base.basis0 = basis;
        base.basis2 = basis;
        base.orbitalL = L;
        base.force =
            gs::makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
        base.force.terms.push_back({3, 1.0, 12.1012896718457});
        base.twoS = A == 3 ? 1 : 0;
        base.twoT = A == 3 ? 1 : 0;
        base.h0Mev = 0.0;
        base.overlapTolerance = tol;
        base.physConst = pc;
        QuantumContext ctx;
        ctx.particles = A;
        ctx.orbitalL = L;
        const gs::PerturbativeSectorSpec got =
            adaptForceSet(cgv2Spec, ctx, base);
        CHECK(got.orbitalL == L);
        const gs::PerturbativeSectorSpec want =
            gs::sectorSpecFromInventory(oracleInv, base);
        const std::string label =
            "A=" + std::to_string(A) + " L=" + std::to_string(L);
        compareForceSetFields(got, want, label.c_str());
        compareLevel(gs::perturbSector(got), gs::perturbSector(want),
                     label.c_str());
      }
    }
    gs::PerturbativeSectorSpec base;
    base.particles = 3;
    base.basis0 = tri0;
    base.basis2 = tri0;
    base.orbitalL = 1;
    base.force =
        gs::makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
    base.force.terms.push_back({3, 1.0, 12.1012896718457});
    base.twoS = 1;
    base.twoT = 1;
    base.h0Mev = 0.0;
    base.overlapTolerance = tol;
    base.physConst = pc;
    QuantumContext ctx;
    ctx.particles = 3;
    ctx.orbitalL = 1;
    expectThrow([&] { (void)adaptForceSet(cgv2Spec, ctx, base); },
                "nonzero directions");
  }

  // 4. Oracle parity: A=5/6 selected-component and SD cluster smoke.
  {
    for (int A : {5, 6}) {
      const std::string invName = A == 5 ? "nalpha.inv" : "a6.inv";
      const ResolvedForceSet cgv2Spec =
          readForceSetInventory((examples / "set0" / invName).string());
      const gs::OperatorInventory oracleInv =
          gs::readOperatorInventory((examples / "set0" / invName).string());
      const int comp = A == 5 ? 1 : 0;
      for (bool sd : {false, true}) {
        const gs::Basis b = anis(A);
        gs::PerturbativeSectorSpec base;
        base.particles = A;
        base.basis0 = b;
        base.basis2 = b;
        base.force =
            gs::makeInteraction("spin-local", 2.0, 0.0, 0.0, true, true, true);
        base.h0Mev = 20.0;
        base.overlapTolerance = tol;
        base.physConst = pc;
        base.clusterComponent = comp;
        base.clusterChannel = sd ? "SD" : "";
        const gs::PerturbativeSectorSpec want =
            gs::sectorSpecFromInventory(oracleInv, base);
        QuantumContext ctx;
        ctx.particles = A;
        ctx.orbitalL = 0;
        ctx.clusterChannel = sd ? "SD" : "";
        ctx.clusterComponent = comp;
        const gs::PerturbativeSectorSpec got =
            adaptForceSet(cgv2Spec, ctx, base);
        CHECK(got.clusterComponent == comp);
        const std::string label =
            std::string("A=") + std::to_string(A) + (sd ? " SD" : " L0");
        compareForceSetFields(got, want, label.c_str());
        compareLevel(gs::perturbSector(got), gs::perturbSector(want),
                     label.c_str());
      }
    }
  }

  if (failures == 0)
    std::printf("TestCgv2Adapter: ok (0 failures)\n");
  else
    std::printf("TestCgv2Adapter: FAILED (%d failures)\n", failures);
  return failures == 0 ? 0 : 1;
}
