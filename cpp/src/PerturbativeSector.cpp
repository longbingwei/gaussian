// Explicit-sector perturbation driver (P6c-1): retained L=0 reference plus
// rank-2 L=2 channels, first-order sources from pair and tensor operator
// groups, radii and first-order corrections ([eq:pt-expansion],
// [eq:point-proton], [eq:charge]).
#include "gausscode/PerturbativeSector.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Blocks.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Observables.h"

namespace gausscode {

namespace {

bool sameGrid(const NNTable &a, const NNTable &b) {
  return a.p.size() == b.p.size() && a.w.size() == b.w.size() && a.p == b.p &&
         a.w == b.w;
}

void validatePairTerms(const std::vector<ExplicitPairTerm> &terms,
                       const char *what) {
  if (terms.empty())
    return;
  if (terms.front().block == nullptr || terms.front().table == nullptr)
    throw std::invalid_argument(std::string(what) +
                                ": pair term needs a block and table");
  const NNTable &table = *terms.front().table;
  for (const ExplicitPairTerm &term : terms) {
    if (term.block == nullptr || term.table == nullptr)
      throw std::invalid_argument(std::string(what) +
                                  ": pair term needs a block and table");
    if (!sameGrid(*term.table, table))
      throw std::invalid_argument(std::string(what) +
                                  ": pair terms must share one table grid");
  }
}

void validateTensorTerms(const std::vector<ExplicitTensorTerm> &terms,
                         const char *what) {
  if (terms.empty())
    return;
  if (terms.front().block == nullptr || terms.front().table == nullptr)
    throw std::invalid_argument(std::string(what) +
                                ": tensor term needs a block and table");
  const NNTable &table = *terms.front().table;
  for (const ExplicitTensorTerm &term : terms) {
    if (term.block == nullptr || term.table == nullptr)
      throw std::invalid_argument(std::string(what) +
                                  ": tensor term needs a block and table");
    if (!sameGrid(*term.table, table))
      throw std::invalid_argument(std::string(what) +
                                  ": tensor terms must share one table grid");
  }
}

// Spin rank-2 selection: |twoS - 4| <= twoSp <= twoS + 4 with twoSp in
// {A mod 2, ..., A}.
std::vector<int> allowedRank2Spins(int particles, int twoS) {
  std::vector<int> out;
  for (int twoSp = particles % 2; twoSp <= particles; twoSp += 2)
    if (std::abs(twoS - 4) <= twoSp && twoSp <= twoS + 4)
      out.push_back(twoSp);
  return out;
}

double dotProd(const std::vector<double> &a, const std::vector<double> &b) {
  double s = 0.0;
  for (size_t i = 0; i < a.size(); ++i)
    s += a[i] * b[i];
  return s;
}

double quadForm(const std::vector<double> &m, int n,
                const std::vector<double> &a, const std::vector<double> &b) {
  double s = 0.0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      s += a[(size_t)i] * m[(size_t)i * n + (size_t)j] * b[(size_t)j];
  return s;
}

bool nearValue(double a, double b) {
  return std::fabs(a - b) <=
         1e-10 * std::max({1.0, std::fabs(a), std::fabs(b)});
}

bool hasNonzeroBlock(const std::vector<double> &block) {
  for (double v : block)
    if (v != 0.0)
      return true;
  return false;
}

// P6d-2: one table block becomes one named source group. Pair blocks use
// the 1S0 (l=0,s=0,t=1) and 3S1 (l=0,s=1,t=0) mappings; tensor blocks use
// the SD (0<-2), DS (2<-0) and D3D1 (2<-2) transitions.
void appendTableBlock(const NNTable &table, const std::string &label, int order,
                      const char *blockName, const char *kind,
                      std::vector<SectorOperatorGroup> &groups) {
  SectorOperatorGroup group;
  group.name = label + ":" + blockName;
  group.operatorId =
      "table|" + label + "|" + blockName + "|order=" + std::to_string(order) +
      "|sha=" + (table.sha256.empty() ? "-" : table.sha256) + "|params=" +
      (table.parametersSha256.empty() ? "-" : table.parametersSha256);
  const std::string k(kind);
  if (k == "1S0")
    group.pairTerms = {{&table.s1s0, 0, 0, 1, 1.0, &table}};
  else if (k == "3S1")
    group.pairTerms = {{&table.s3s1, 0, 1, 0, 1.0, &table}};
  else if (k == "SD")
    group.tensorTerms = {{&table.sd, 0, 2, 1, 1, 0, 1.0, &table}};
  else if (k == "DS")
    group.tensorTerms = {{&table.ds, 2, 0, 1, 1, 0, 1.0, &table}};
  else
    group.tensorTerms = {{&table.d3d1, 2, 2, 1, 1, 0, 1.0, &table}};
  groups.push_back(std::move(group));
}

void appendTableGroups(const NNTable &table, const std::string &label,
                       int order, bool withPair, bool withTensor,
                       std::vector<SectorOperatorGroup> &groups,
                       bool &anyTensor) {
  if (withPair) {
    if (hasNonzeroBlock(table.s1s0))
      appendTableBlock(table, label, order, "1S0", "1S0", groups);
    if (hasNonzeroBlock(table.s3s1))
      appendTableBlock(table, label, order, "3S1", "3S1", groups);
  }
  if (withTensor) {
    if (hasNonzeroBlock(table.sd)) {
      appendTableBlock(table, label, order, "SD", "SD", groups);
      anyTensor = true;
    }
    if (hasNonzeroBlock(table.ds)) {
      appendTableBlock(table, label, order, "DS", "DS", groups);
      anyTensor = true;
    }
    if (hasNonzeroBlock(table.d3d1)) {
      appendTableBlock(table, label, order, "D3D1", "D3D1", groups);
      anyTensor = true;
    }
  }
}

// P6d-2: table H0 validation shared by buildReferenceSpace and the
// perturbative driver (LO table present, zero-strength basis force,
// exclusive with separableH0, table constants matching the run).
void validateTableH0(const PerturbativeSectorSpec &spec) {
  const TablePotentialSet &ts = *spec.tables;
  if (!ts.table[0])
    throw std::invalid_argument("table H0 needs the LO (order 0) table");
  if (spec.separableH0)
    throw std::invalid_argument("table H0 does not use separableH0");
  if (spec.force.kind != "spin-local")
    throw std::invalid_argument(
        "table H0 needs the spin-local convention force");
  if (spec.force.strengthMev != 0.0 || spec.force.spinMev != 0.0)
    throw std::invalid_argument(
        "table H0 needs the zero-strength spin-local basis force "
        "(strengthMev = spinMev = 0)");
  for (int k = 0; k < 3; ++k) {
    if (!ts.table[k])
      continue;
    const NNTable &t = *ts.table[k];
    if (!nearValue(t.hbarC, spec.physConst.hbarC) ||
        !nearValue(t.massN, spec.physConst.massN))
      throw std::invalid_argument(
          "table H0: table physconst differs from the run constants "
          "(hbarC/massN)");
  }
}

} // namespace

ExplicitSectorStates buildReferenceSpace(const PerturbativeSectorSpec &spec) {
  const int A = spec.particles;
  if (A != 3 && A != 4)
    throw std::invalid_argument("buildReferenceSpace supports A=3,4");
  if (spec.force.kind != "spin-local")
    throw std::invalid_argument(
        "buildReferenceSpace: explicit sectors require the spin-local "
        "convention force");
  if (!std::isfinite(spec.force.rangeFm) || !(spec.force.rangeFm > 0.0) ||
      !std::isfinite(spec.force.strengthMev) ||
      !std::isfinite(spec.force.spinMev))
    throw std::invalid_argument("buildReferenceSpace: invalid force");
  if (spec.tables) {
    validateTableH0(spec);
    return explicitSectorStates(A, spec.basis0, spec.force, *spec.tables,
                                spec.twoS, spec.twoT, spec.h0Mev,
                                spec.overlapTolerance, spec.physConst, 0);
  }
  if (spec.separableH0)
    return explicitSectorStates(A, spec.basis0, spec.force, *spec.separableH0,
                                spec.twoS, spec.twoT, spec.h0Mev,
                                spec.overlapTolerance, spec.physConst, 0);
  return explicitSectorStates(A, spec.basis0, spec.force, spec.twoS, spec.twoT,
                              spec.h0Mev, spec.overlapTolerance, spec.physConst,
                              0);
}

PerturbativeSystem buildPerturbativeSystem(const PerturbativeSectorSpec &spec) {
  const int A = spec.particles;
  if (A != 3 && A != 4)
    throw std::invalid_argument("buildPerturbativeSystem: supports A=3,4");
  if (spec.force.kind != "spin-local")
    throw std::invalid_argument(
        "buildPerturbativeSystem: explicit sectors require the spin-local "
        "convention force");
  if (!std::isfinite(spec.force.rangeFm) || !(spec.force.rangeFm > 0.0) ||
      !std::isfinite(spec.force.strengthMev) ||
      !std::isfinite(spec.force.spinMev))
    throw std::invalid_argument("buildPerturbativeSystem: invalid force");
  if (!(spec.overlapTolerance > 0.0 && spec.overlapTolerance < 1.0))
    throw std::invalid_argument(
        "buildPerturbativeSystem: invalid overlap tolerance");
  const int d = A - 1;
  for (const Basis *b : {&spec.basis0, &spec.basis2}) {
    if (b->particles != A || b->dim != d || b->shapes < 1 ||
        (int)b->widths.size() != b->shapes * d * d)
      throw std::invalid_argument(
          "buildPerturbativeSystem: basis does not match the sector");
  }
  if ((int)spec.basis2.directions.size() != spec.basis2.shapes * d)
    throw std::invalid_argument(
        "buildPerturbativeSystem: L=2 basis requires directions");
  const bool tableDriven = spec.tables != nullptr;
  if (tableDriven)
    validateTableH0(spec);

  PerturbativeSystem out;
  out.particles = A;
  out.twoS = spec.twoS;
  out.twoT = spec.twoT;
  out.rangeFm = spec.force.rangeFm;
  out.h0Mev = spec.h0Mev;
  out.overlapTolerance = spec.overlapTolerance;
  out.physConst = spec.physConst;
  out.ptOptions = spec.ptOptions;
  out.tables = spec.tables;
  const PhysConst &pc = out.physConst;
  const double R2 = spec.force.rangeFm * spec.force.rangeFm;

  auto sectorStates = [&](const Basis &basis, int twoS,
                          int orbitalL) -> ExplicitSectorStates {
    if (tableDriven)
      return explicitSectorStates(A, basis, spec.force, *spec.tables, twoS,
                                  spec.twoT, spec.h0Mev, spec.overlapTolerance,
                                  pc, orbitalL);
    if (spec.separableH0)
      return explicitSectorStates(A, basis, spec.force, *spec.separableH0, twoS,
                                  spec.twoT, spec.h0Mev, spec.overlapTolerance,
                                  pc, orbitalL);
    return explicitSectorStates(A, basis, spec.force, twoS, spec.twoT,
                                spec.h0Mev, spec.overlapTolerance, pc,
                                orbitalL);
  };

  // Reference L=0 sector and its insertion matrices (shared builder).
  out.referenceStates = buildReferenceSpace(spec);
  const int rank0 = out.referenceStates.rank;
  {
    const ExplicitSectorMatrices m0 =
        buildExplicitSectorMatrices(A, spec.basis0, spec.twoS, spec.twoT, 0);
    const bool haveProton = A == 3 && spec.twoT == 1;
    std::vector<std::vector<double>> ops = {m0.rho};
    if (haveProton)
      ops.push_back(m0.proton);
    const CanonicalResult can =
        canonicalize(m0.overlap, ops, spec.overlapTolerance, 0.0);
    if (can.map.rank != rank0)
      throw std::logic_error(
          "buildPerturbativeSystem: insertion map rank mismatch");
    out.rhoRetained = can.operators[0];
    if (haveProton)
      out.protonRetained = can.operators[1];
  }

  // Physical widths for the momentum-space pair/tensor operators:
  // explicit-sector matrices use X/R widths B, so B_phys = B / R^2. The
  // normalized primitive overlaps are scale invariant, so the retained maps
  // are unchanged, but the maps and SourceTerms are tagged with the physical
  // basis fingerprints the operators are actually built on.
  Basis basis0Phys = spec.basis0;
  Basis basis2Phys = spec.basis2;
  for (double &v : basis0Phys.widths)
    v /= R2;
  for (double &v : basis2Phys.widths)
    v /= R2;
  const std::uint64_t hBasis0 = basisFingerprint(basis0Phys);
  const std::uint64_t hBasis2 = basisFingerprint(basis2Phys);
  out.referenceStates.map.basisHash = hBasis0;

  // Enlarged retained space: reference block then the L=2 channels.
  std::vector<RetainedBlock> blocks;
  RetainedBlock refBlock;
  refBlock.label = "L=0";
  refBlock.map = out.referenceStates.map;
  refBlock.h0 = out.referenceStates.h0;
  blocks.push_back(refBlock);
  const SpinIsospinSpace l0Space = spinIsospinSpace(A, spec.twoS, spec.twoT);
  const int rowsL0 = l0Space.dim * spec.basis0.shapes;

  // P6d-2: table groups. The NLO/N2LO pieces (tables->w1/w2, already
  // NLO-LO / N2LO-NLO differences for cumulative sets) contribute pair and
  // tensor groups; in Stage A the LO table's tensor blocks are perturbative
  // W1 sources (H0 carries only the S-wave LO operator).
  std::vector<SectorOperatorGroup> w1Groups = spec.w1;
  std::vector<SectorOperatorGroup> w2Groups = spec.w2;
  bool anyTensor = false;
  if (tableDriven) {
    const TablePotentialSet &ts = *spec.tables;
    const std::string loLabel = ts.label[0].empty() ? "nn-lo" : ts.label[0];
    const std::string nloLabel = ts.label[1].empty() ? "nn-nlo" : ts.label[1];
    const std::string n2loLabel = ts.label[2].empty() ? "nn-n2lo" : ts.label[2];
    appendTableGroups(*ts.table[0], loLabel, 0, false, true, w1Groups,
                      anyTensor);
    if (ts.w1)
      appendTableGroups(*ts.w1, nloLabel, 1, true, true, w1Groups, anyTensor);
    if (ts.w2)
      appendTableGroups(*ts.w2, n2loLabel, 2, true, true, w2Groups, anyTensor);
  }
  out.tensorMode = anyTensor ? "perturbative" : "none";
  out.dWaveProbability = 0.0; // Stage A reference is pure L=0
  out.referenceBlocks = 1;

  // Validate every group of W1 and W2 up front; W2 tensor terms are counted
  // and deferred (no direct second-order piece, third-order contribution).
  auto validateGroups = [&](const std::vector<SectorOperatorGroup> &groups,
                            const char *what) {
    for (const SectorOperatorGroup &group : groups) {
      if (group.name.empty())
        throw std::invalid_argument(std::string(what) +
                                    ": operator group needs a name");
      validatePairTerms(group.pairTerms, what);
      validateTensorTerms(group.tensorTerms, what);
    }
  };
  validateGroups(w1Groups, "buildPerturbativeSystem W1");
  validateGroups(w2Groups, "buildPerturbativeSystem W2");
  for (const SectorOperatorGroup &group : w2Groups)
    out.w2DeferredTerms += (int)group.tensorTerms.size();

  // One shared set of rank-2 L=2 channel blocks: every W1 tensor group
  // attaches its sources to these blocks so groups interfere.
  bool needTensor = false;
  for (const SectorOperatorGroup &group : w1Groups)
    if (!group.tensorTerms.empty())
      needTensor = true;
  std::vector<int> allowedSpins = allowedRank2Spins(A, spec.twoS);
  struct L2Channel {
    int twoSp;
    int twoMSp;
    int c;
    int block;
    int colsL2;
  };
  std::vector<L2Channel> channels;
  if (needTensor) {
    if (allowedSpins.empty())
      throw std::invalid_argument(
          "buildPerturbativeSystem: reference spin has no rank-2 partner");
    std::vector<ExplicitSectorStates> ketStates;
    for (int twoSp : allowedSpins)
      ketStates.push_back(sectorStates(spec.basis2, twoSp, 2));
    for (size_t si = 0; si < allowedSpins.size(); ++si) {
      const int twoSp = allowedSpins[si];
      ketStates[si].map.basisHash = hBasis2;
      const ExplicitSectorStates &st = ketStates[si];
      for (int twoMSp = -twoSp; twoMSp <= twoSp; twoMSp += 2) {
        const SpinIsospinSpace ketSpace =
            spinIsospinSpace(A, twoSp, spec.twoT, twoMSp, spec.twoT);
        const int colsL2 = ketSpace.dim * spec.basis2.shapes;
        for (int c = 0; c < 5; ++c) {
          RetainedBlock blk;
          blk.label = "L=2,S'=" + std::to_string(twoSp) +
                      "/2,M'=" + std::to_string(twoMSp) +
                      "/2,c=" + std::to_string(c);
          blk.map = st.map;
          blk.h0 = st.h0;
          blocks.push_back(blk);
          channels.push_back(
              {twoSp, twoMSp, c, (int)blocks.size() - 1, colsL2});
        }
      }
    }
  }

  std::vector<SourceTerm> w1Terms, w2Terms;
  auto addPairTerms = [&](const std::vector<SectorOperatorGroup> &groups,
                          std::vector<SourceTerm> &terms) {
    for (const SectorOperatorGroup &group : groups) {
      if (group.pairTerms.empty())
        continue;
      const NNTable &table = *group.pairTerms.front().table;
      const PrimitiveApply op =
          explicitPairApply(A, basis0Phys, l0Space, table, group.pairTerms);
      terms.push_back(
          {group.name, 0, 0, op, group.operatorId, hBasis0, hBasis0});
    }
  };
  auto addTensorTerms = [&](const std::vector<SectorOperatorGroup> &groups,
                            std::vector<SourceTerm> &terms) {
    for (const SectorOperatorGroup &group : groups) {
      if (group.tensorTerms.empty())
        continue;
      const NNTable &table = *group.tensorTerms.front().table;
      const ExplicitTensorKernel kernel = buildExplicitTensorKernel(
          A, basis0Phys, basis2Phys, table, group.tensorTerms);
      // The kernel/apply transition is oriented L=0 bra <- L=2 ket; the
      // source builder needs ket=L=0 -> bra=L=2, hence the transpose.
      for (const L2Channel &ch : channels) {
        const SpinIsospinSpace ketSpace =
            spinIsospinSpace(A, ch.twoSp, spec.twoT, ch.twoMSp, spec.twoT);
        const PrimitiveApply apply = explicitTensorApply(
            kernel, basis0Phys, l0Space, basis2Phys, ketSpace, ch.c);
        terms.push_back({group.name, ch.block, 0,
                         transposedPrimitiveApply(apply, rowsL0, ch.colsL2),
                         group.operatorId, hBasis2, hBasis0});
      }
    }
  };
  addPairTerms(w1Groups, w1Terms);
  addPairTerms(w2Groups, w2Terms);
  addTensorTerms(w1Groups, w1Terms);

  out.space = directSumRetained(blocks);
  const int dim = out.space.dim;
  out.referenceBlock = 0;
  out.reference = out.space.embed(0, out.referenceStates.vectors[0]);

  // Full retained orthogonal complement of the reference.
  const RetainedEigenSystem eig = retainedEigenSystem(out.space.h0, dim);
  double refOverlap = 0.0;
  for (int i = 0; i < dim; ++i)
    refOverlap += eig.vectors[0][(size_t)i] * out.reference[(size_t)i];
  if (std::fabs(std::fabs(refOverlap) - 1.0) > 1e-8)
    throw std::runtime_error(
        "buildPerturbativeSystem: reference is not the lowest retained state");
  out.responseKets = dim - 1;
  out.response.assign((size_t)dim * (size_t)out.responseKets, 0.0);
  for (int k = 1; k < dim; ++k)
    for (int i = 0; i < dim; ++i)
      out.response[(size_t)i * out.responseKets + (size_t)(k - 1)] =
          eig.vectors[(size_t)k][(size_t)i];

  out.w1 = buildSources(out.space, out.reference, w1Terms);
  if (!w2Terms.empty()) {
    const SourceSet w2 = buildSources(out.space, out.reference, w2Terms);
    double direct = 0.0;
    for (const PerturbationSource &src : w2.sources) {
      const double value = dotProd(out.reference, src.values);
      direct += value;
      out.w2SourceNames.push_back(src.name);
      out.w2DirectSplit.push_back(value);
    }
    out.w2Direct = direct;
  } else if (!w2Groups.empty()) {
    // Pair-less W2 (tensor terms only, deferred to third order).
    out.w2Direct = 0.0;
  }
  return out;
}

PerturbativeLevel
solvePerturbativeSystemWithResponse(const PerturbativeSystem &system,
                                    const std::vector<double> &response,
                                    int responseKets) {
  if (system.particles != 3 && system.particles != 4)
    throw std::invalid_argument("solvePerturbativeSystem: supports A=3,4");
  if (system.referenceStates.rank < 1 ||
      (int)system.reference.size() != system.space.dim ||
      (int)system.rhoRetained.size() !=
          system.referenceStates.rank * system.referenceStates.rank)
    throw std::invalid_argument(
        "solvePerturbativeSystem: malformed perturbative system");
  if (responseKets < 0 ||
      (int)response.size() != system.space.dim * responseKets)
    throw std::invalid_argument(
        "solvePerturbativeSystemWithResponse: response size mismatch");
  PerturbationResult pt = perturbSecondOrder(
      system.space, system.reference, system.w1.sources, response, responseKets,
      system.w2Direct, system.ptOptions);
  PerturbativeLevel lv;
  lv.e0 = pt.e0;
  lv.e1 = pt.e1;
  lv.e2Direct = pt.e2Direct;
  lv.e2Iter = pt.e2Iter;
  lv.e2 = pt.e2;
  lv.cumulative = pt.cumulative;
  lv.hasW2 = pt.hasW2;
  lv.w2DeferredTerms = system.w2DeferredTerms;
  lv.referenceResidual = pt.referenceResidual;
  lv.responseDimension = pt.responseDimension;
  lv.solveResidual = pt.solveResidual;
  lv.minGap = pt.minGap;
  lv.certifiedGap = pt.certifiedGap;
  lv.sourceNames = pt.sourceNames;
  lv.sourceSplit = pt.sourceSplit;
  lv.dWaveProbability = system.dWaveProbability;
  lv.referenceBlocks = system.referenceBlocks;
  lv.w2SourceNames = system.w2SourceNames;
  lv.w2DirectSplit = system.w2DirectSplit;

  // Radii: r_m = sqrt(<rho^2>/A), delta r = delta <r^2> / (2 r); the
  // reference block starts at offset 0 of the enlarged space.
  const int rank0 = system.referenceStates.rank;
  std::vector<double> z((size_t)rank0), psi0((size_t)rank0);
  for (int i = 0; i < rank0; ++i) {
    z[(size_t)i] = system.reference[(size_t)i];
    psi0[(size_t)i] = pt.psi1[(size_t)i];
  }
  const double A = (double)system.particles;
  const double R2 = system.rangeFm * system.rangeFm;
  const double rho0 = quadForm(system.rhoRetained, rank0, z, z);
  const double rho1 = 2.0 * quadForm(system.rhoRetained, rank0, z, psi0);
  lv.matterRadius = radiusCorrection(R2 * rho0 / A, R2 * rho1 / A);
  const bool haveProton = system.particles == 3 && system.twoT == 1;
  const bool protonFromMatter = system.particles == 4 && system.twoT == 0;
  if (haveProton) {
    if ((int)system.protonRetained.size() != rank0 * rank0)
      throw std::invalid_argument(
          "solvePerturbativeSystem: missing proton insertion");
    const double p0 = quadForm(system.protonRetained, rank0, z, z);
    const double p1 = 2.0 * quadForm(system.protonRetained, rank0, z, psi0);
    lv.pointProtonRadius = radiusCorrection(R2 * p0, R2 * p1);
  } else if (protonFromMatter) {
    lv.pointProtonRadius = lv.matterRadius;
  }
  if (lv.pointProtonRadius) {
    const int protons = system.particles == 3 ? 1 : 2;
    const int neutrons = system.particles - protons;
    const double rpp0 = lv.pointProtonRadius->r;
    const double rch0 =
        oneBodyChargeRadius(rpp0, protons, neutrons, system.physConst);
    lv.chargeRadius =
        RadiusValue{rch0, (rpp0 / rch0) * lv.pointProtonRadius->delta};
  }
  lv.pt = pt;
  return lv;
}

PerturbativeLevel solvePerturbativeSystem(const PerturbativeSystem &system) {
  return solvePerturbativeSystemWithResponse(system, system.response,
                                             system.responseKets);
}

PerturbativeLevel perturbSector(const PerturbativeSectorSpec &spec) {
  return solvePerturbativeSystem(buildPerturbativeSystem(spec));
}

} // namespace gausscode
