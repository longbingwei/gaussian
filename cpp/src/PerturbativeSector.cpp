// Explicit-sector perturbation driver (P6c-1): retained L=0 reference plus
// rank-2 L=2 channels, first-order sources from pair and tensor operator
// groups, radii and first-order corrections ([eq:pt-expansion],
// [eq:point-proton], [eq:charge]).
#include "gausscode/PerturbativeSector.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Angular.h"
#include "gausscode/Blocks.h"
#include "gausscode/Cluster.h"
#include "gausscode/ClusterSpin.h"
#include "gausscode/L2Coupled.h"
#include "gausscode/MetricMap.h"
#include "gausscode/Observables.h"
#include "gausscode/Orbital.h"
#include "gausscode/Solver.h"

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

void validateManyBodyTerms(const std::vector<ForceTerm> &terms,
                           const char *what) {
  for (const ForceTerm &term : terms) {
    validateForceTerm(term);
    if (term.bodyRank < 3)
      throw std::invalid_argument(std::string(what) +
                                  ": many-body perturbation terms require "
                                  "body rank 3 or 4");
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
void appendTableBlock(const NNTable &table, const std::string &label,
                      const std::string &placement, const char *blockName,
                      const char *kind,
                      std::vector<SectorOperatorGroup> &groups) {
  SectorOperatorGroup group;
  group.name = label + ":" + blockName;
  group.operatorId =
      "table|" + label + "|" + blockName + "|placement=" + placement +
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
  else if (k == "D3D1")
    group.tensorTerms = {{&table.d3d1, 2, 2, 1, 1, 0, 1.0, &table}};
  else if (k == "3P0")
    group.pairWaveTerms = {{&table.p30, 1, 1, 1, 0, 1, 1.0, &table}};
  groups.push_back(std::move(group));
}

void appendTableStageCGroups(const NNTable &table, const std::string &label,
                             const std::string &placement,
                             std::vector<SectorOperatorGroup> &groups,
                             bool &anyTensor) {
  if (hasNonzeroBlock(table.p30)) {
    appendTableBlock(table, label, placement, "3P0", "3P0", groups);
    anyTensor = true;
  }
  // Stage C (O40): generic partial-wave blocks (P/F/G, diagonal and
  // coupled off-diagonal channels) enter the L=2 response as general
  // pair-wave sources through the scalar-to-quadratic kernel.
  for (const PWBlock &b : table.pw) {
    const bool pwOk = b.lp >= 0 && b.l >= 0 && b.lp <= 6 && b.l <= 6 &&
                      b.s >= 0 && b.s <= 1 && b.j >= 0 && b.t >= 0 &&
                      b.t <= 1 && b.j >= std::abs(b.lp - b.s) &&
                      b.j <= b.lp + b.s && b.j >= std::abs(b.l - b.s) &&
                      b.j <= b.l + b.s && ((b.lp + b.s + b.t) % 2) == 1 &&
                      ((b.l + b.s + b.t) % 2) == 1;
    if (!pwOk || !hasNonzeroBlock(b.values))
      continue;
    SectorOperatorGroup group;
    const std::string name = "pw:" + std::to_string(b.lp) + "," +
                             std::to_string(b.l) + "," + std::to_string(b.s) +
                             "," + std::to_string(b.j) + "," +
                             std::to_string(b.t);
    group.name = label + ":" + name;
    group.operatorId =
        "table|" + label + "|" + name + "|placement=" + placement +
        "|sha=" + (table.sha256.empty() ? "-" : table.sha256) + "|params=" +
        (table.parametersSha256.empty() ? "-" : table.parametersSha256);
    group.pairWaveTerms = {{&b.values, b.lp, b.l, b.s, b.j, b.t, 1.0, &table}};
    groups.push_back(std::move(group));
    anyTensor = true;
  }
  // Spin-independent scalar:<l> blocks: decompose the identity on the
  // physical pair spin-isospin subspace into the antisymmetry-allowed
  // channels (s=0,j=l) plus the complete j=l-1,l,l+1 spin-triplet sum.
  for (size_t l = 0; l < table.scalar.size() && l <= 6; ++l) {
    if (!hasNonzeroBlock(table.scalar[l]))
      continue;
    const int L = (int)l;
    const std::vector<double> &block = table.scalar[l];
    std::vector<ExplicitTensorTerm> terms;
    terms.push_back({&block, L, L, 0, L, (L + 1) % 2, 1.0, &table});
    for (int j = std::abs(L - 1); j <= L + 1; ++j)
      terms.push_back({&block, L, L, 1, j, L % 2, 1.0, &table});
    SectorOperatorGroup group;
    const std::string name = "scalar:" + std::to_string(L);
    group.name = label + ":" + name;
    group.operatorId =
        "table|" + label + "|" + name + "|placement=" + placement +
        "|sha=" + (table.sha256.empty() ? "-" : table.sha256) + "|params=" +
        (table.parametersSha256.empty() ? "-" : table.parametersSha256);
    group.pairWaveTerms = std::move(terms);
    groups.push_back(std::move(group));
    anyTensor = true;
  }
}

void appendTableGroups(const NNTable &table, const std::string &label,
                       const std::string &placement, bool withPair,
                       bool withTensor,
                       std::vector<SectorOperatorGroup> &groups,
                       bool &anyTensor) {
  if (withPair) {
    if (hasNonzeroBlock(table.s1s0))
      appendTableBlock(table, label, placement, "1S0", "1S0", groups);
    if (hasNonzeroBlock(table.s3s1))
      appendTableBlock(table, label, placement, "3S1", "3S1", groups);
  }
  if (withTensor) {
    if (hasNonzeroBlock(table.sd)) {
      appendTableBlock(table, label, placement, "SD", "SD", groups);
      anyTensor = true;
    }
    if (hasNonzeroBlock(table.ds)) {
      appendTableBlock(table, label, placement, "DS", "DS", groups);
      anyTensor = true;
    }
    if (hasNonzeroBlock(table.d3d1)) {
      appendTableBlock(table, label, placement, "D3D1", "D3D1", groups);
      anyTensor = true;
    }
    appendTableStageCGroups(table, label, placement, groups, anyTensor);
  }
}

// P6d-2: table H0 validation shared by buildReferenceSpace and the
// perturbative driver (H0 table present, zero-strength basis force,
// exclusive with separableH0, table constants matching the run).
void validateTableH0(const PerturbativeSectorSpec &spec) {
  const TablePotentialSet &ts = *spec.tables;
  validateTablePotentialSet(ts);
  if (spec.separableH0 || spec.force.separablePair)
    throw std::invalid_argument(
        "table H0 does not use separableH0/separablePair");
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

namespace {

// P6d-3 (R61b): Stage B helpers.

// Retained congruence C^T M C for a primitive matrix M in the layout of
// map.inputShapes x map.inputShapes.
std::vector<double> retainedCongruence(const MetricMap &map,
                                       const std::vector<double> &prim) {
  const int n = map.inputShapes;
  const int rank = map.rank;
  if (n < 1 || rank < 1 || (int)prim.size() != n * n ||
      (int)map.C.size() != n * rank)
    throw std::invalid_argument("retainedCongruence: malformed map/matrix");
  std::vector<double> temp((size_t)n * rank, 0.0);
  for (int a = 0; a < n; ++a)
    for (int b = 0; b < n; ++b) {
      const double v = prim[(size_t)a * n + b];
      if (v == 0.0)
        continue;
      for (int r = 0; r < rank; ++r)
        temp[(size_t)a * rank + r] += v * map.C[(size_t)b * rank + r];
    }
  std::vector<double> out((size_t)rank * rank, 0.0);
  for (int r = 0; r < rank; ++r)
    for (int c = 0; c < rank; ++c) {
      double sum = 0.0;
      for (int a = 0; a < n; ++a)
        sum += map.C[(size_t)a * rank + r] * temp[(size_t)a * rank + c];
      out[(size_t)r * rank + c] = sum;
    }
  for (int r = 0; r < rank; ++r)
    for (int c = r + 1; c < rank; ++c) {
      const double v =
          0.5 * (out[(size_t)r * rank + c] + out[(size_t)c * rank + r]);
      out[(size_t)r * rank + c] = v;
      out[(size_t)c * rank + r] = v;
    }
  return out;
}

void addBlockMatrix(std::vector<double> &dense, int dim, int offset, int rank,
                    const std::vector<double> &local) {
  if ((int)local.size() != rank * rank)
    throw std::invalid_argument("addBlockMatrix: local matrix size mismatch");
  for (int r = 0; r < rank; ++r)
    for (int c = 0; c < rank; ++c)
      dense[(size_t)(offset + r) * dim + (offset + c)] +=
          local[(size_t)r * rank + c];
}

std::array<std::complex<double>, 9> sphericalQuadraticWeight(int m,
                                                             bool conjugate) {
  std::array<std::complex<double>, 9> out{};
  for (int c = 0; c < 5; ++c) {
    std::complex<double> coeff = l2HarmonicOverlap(c, m);
    if (conjugate)
      coeff = std::conj(coeff);
    const CartesianWeight w = solidHarmonicWeight(c);
    for (int z = 0; z < 9; ++z)
      out[(size_t)z] += coeff * w[(size_t)z];
  }
  return out;
}

bool anyNonzeroTerm(const std::vector<ExplicitPairTerm> &terms) {
  for (const ExplicitPairTerm &term : terms) {
    if (!term.block)
      continue;
    for (double v : *term.block)
      if (v != 0.0)
        return true;
  }
  return false;
}

bool anyNonzeroTensor(const std::vector<ExplicitTensorTerm> &terms) {
  for (const ExplicitTensorTerm &term : terms) {
    if (!term.block)
      continue;
    for (double v : *term.block)
      if (v != 0.0)
        return true;
  }
  return false;
}

// J-coupled D3D1 retained matrices (rank2 x rank2 per transform) for the
// maximal partner spin S'=A/2 at fixed M_J = twoMJ. The bilinear kernel is
// evaluated once per pair of spin magnetic projections (M'_bra, M'_ket)
// using complex spherical-harmonic quadratic weights; the CG factors map
// the product-channel kernels to each total-J' transform. The primitive
// matrices are mapped with the L=2 sector canonical map.
std::vector<std::vector<double>>
coupledD3D1Retained(int particles, const Basis &basis2Phys,
                    const MetricMap &map2, int twoSp, int twoT, int twoMJ,
                    const NNTable &table,
                    const std::vector<ExplicitPairTerm> &terms,
                    const std::vector<L2CoupledTransform> &transforms) {
  const int nT = (int)transforms.size();
  const int rank2 = map2.rank;
  std::vector<std::vector<double>> out(
      (size_t)nT, std::vector<double>((size_t)rank2 * rank2, 0.0));
  if (terms.empty() || !anyNonzeroTerm(terms))
    return out;
  const int nShapes = basis2Phys.shapes;
  struct MSite {
    int twoMSp{0};
    int m{0};
    SpinIsospinSpace space;
    std::array<std::complex<double>, 9> braWeight{};
    std::array<std::complex<double>, 9> ketWeight{};
  };
  std::vector<MSite> sites;
  for (int twoMSp = -twoSp; twoMSp <= twoSp; twoMSp += 2) {
    const int numer = twoMJ - twoMSp;
    if (numer % 2 != 0)
      continue; // 2 m + twoMSp = twoMJ, m = (twoMJ - twoMSp) / 2
    const int m = numer / 2;
    if (m < -2 || m > 2)
      continue;
    MSite site;
    site.twoMSp = twoMSp;
    site.m = m;
    site.space = spinIsospinSpace(particles, twoSp, twoT, twoMSp, twoT);
    if (site.space.dim * nShapes != map2.inputShapes)
      throw std::runtime_error(
          "coupledD3D1Retained: spin-isospin dimension does not match the "
          "L=2 retained map");
    site.braWeight = sphericalQuadraticWeight(m, false);
    site.ketWeight = sphericalQuadraticWeight(m, true);
    sites.push_back(std::move(site));
  }
  if (sites.empty())
    throw std::runtime_error("coupledD3D1Retained: no magnetic channels");
  const int ns = (int)sites.size();
  std::vector<std::vector<std::complex<double>>> kernel((size_t)ns * ns);
  for (int ib = 0; ib < ns; ++ib)
    for (int ik = 0; ik < ns; ++ik)
      kernel[(size_t)ib * ns + ik] =
          momentumExplicitQuadraticD3D1WeightedPrimitive(
              particles, basis2Phys, sites[(size_t)ib].space,
              sites[(size_t)ib].braWeight, basis2Phys, sites[(size_t)ik].space,
              sites[(size_t)ik].ketWeight, table, terms);
  const int N2 = map2.inputShapes;
  for (int t = 0; t < nT; ++t) {
    std::vector<std::complex<double>> acc((size_t)N2 * N2,
                                          std::complex<double>(0.0, 0.0));
    for (int ib = 0; ib < ns; ++ib) {
      const int twoMSpb = sites[(size_t)ib].twoMSp;
      const double cgb =
          clebschGordan(4, twoSp, 2 * sites[(size_t)ib].m, twoMSpb,
                        transforms[(size_t)t].twoJ, twoMJ);
      if (cgb == 0.0)
        continue;
      for (int ik = 0; ik < ns; ++ik) {
        const int twoMSpk = sites[(size_t)ik].twoMSp;
        const double cgk =
            clebschGordan(4, twoSp, 2 * sites[(size_t)ik].m, twoMSpk,
                          transforms[(size_t)t].twoJ, twoMJ);
        if (cgk == 0.0)
          continue;
        const double fac = cgb * cgk;
        const std::vector<std::complex<double>> &op =
            kernel[(size_t)ib * ns + ik];
        for (size_t z = 0; z < acc.size(); ++z)
          acc[z] += fac * op[z];
      }
    }
    std::vector<double> realPrim((size_t)N2 * N2, 0.0);
    for (size_t z = 0; z < acc.size(); ++z)
      realPrim[z] = acc[z].real();
    out[(size_t)t] = retainedCongruence(map2, realPrim);
  }
  return out;
}

// L=0<->L=2 W_T(H0 SD/DS) retained cross matrix (rank0 x rank2) in the
// J'=J_ref coupled sector, using the stored phased L=2 tensor kernel and
// l2ComponentPhase.
std::vector<double> coupledTensorCrossRetained(
    int particles, const Basis &basis0Phys, const Basis &basis2Phys,
    const SpinIsospinSpace &l0Space, const MetricMap &map0,
    const MetricMap &map2, int twoSp, int twoT, int twoMJ,
    const L2CoupledTransform &transform, const NNTable &table,
    const std::vector<ExplicitTensorTerm> &terms) {
  (void)twoMJ;
  const int rank0 = map0.rank, rank2 = map2.rank;
  std::vector<double> out((size_t)rank0 * rank2, 0.0);
  if (terms.empty() || !anyNonzeroTensor(terms))
    return out;
  const ExplicitTensorKernel kernel = buildExplicitTensorKernel(
      particles, basis0Phys, basis2Phys, table, terms);
  const int N0 = map0.inputShapes, N2 = map2.inputShapes;
  const int nShapes2 = basis2Phys.shapes;
  std::vector<std::complex<double>> acc((size_t)N0 * N2,
                                        std::complex<double>(0.0, 0.0));
  for (size_t ch = 0; ch < transform.channels.size(); ++ch) {
    const std::complex<double> u(transform.re[ch], transform.im[ch]);
    const double absu = std::abs(u);
    if (absu <= 1e-14)
      continue;
    const L2ProductChannel &pc = transform.channels[ch];
    const SpinIsospinSpace ketSpace =
        spinIsospinSpace(particles, twoSp, twoT, pc.twoMSp, twoT);
    if (ketSpace.dim * nShapes2 != N2)
      throw std::runtime_error(
          "coupledTensorCrossRetained: spin-isospin dimension does not "
          "match the L=2 retained map");
    const std::vector<double> stored = explicitTensorPrimitive(
        kernel, basis0Phys, l0Space, basis2Phys, ketSpace, pc.c);
    const std::complex<double> fac = std::conj(l2ComponentPhase(pc.c)) * u;
    for (size_t z = 0; z < acc.size(); ++z)
      acc[z] += fac * stored[z];
  }
  for (int i = 0; i < N0; ++i)
    for (int j = 0; j < N2; ++j) {
      const double w = acc[(size_t)i * N2 + j].real();
      if (w == 0.0)
        continue;
      for (int r0 = 0; r0 < rank0; ++r0) {
        const double c0 = map0.C[(size_t)i * rank0 + r0];
        if (c0 == 0.0)
          continue;
        for (int r2 = 0; r2 < rank2; ++r2)
          out[(size_t)r0 * rank2 + r2] +=
              c0 * w * map2.C[(size_t)j * rank2 + r2];
      }
    }
  return out;
}

// R64f: general pair-wave transition projected onto the J_ref L=2 block
// for Stage B. The stored primitive matrices carry the L=2 component phase;
// combine the product channels with the J-coupled transform coefficients as
// in coupledTensorCrossRetained, then retain the L=0/L=2 congruence.
std::vector<double> coupledPairWaveCrossRetained(
    int particles, const Basis &basis0Phys, const Basis &basis2Phys,
    const SpinIsospinSpace &l0Space, const MetricMap &map0,
    const MetricMap &map2, int twoSp, int twoT,
    const L2CoupledTransform &transform, const NNTable &table,
    const std::vector<ExplicitTensorTerm> &terms) {
  const int rank0 = map0.rank, rank2 = map2.rank;
  std::vector<double> out((size_t)rank0 * rank2, 0.0);
  if (terms.empty())
    return out;
  const int N0 = map0.inputShapes, N2 = map2.inputShapes;
  const int nShapes2 = basis2Phys.shapes;
  std::vector<std::complex<double>> acc((size_t)N0 * N2,
                                        std::complex<double>(0.0, 0.0));
  for (size_t ch = 0; ch < transform.channels.size(); ++ch) {
    const std::complex<double> u(transform.re[ch], transform.im[ch]);
    if (std::abs(u) <= 1e-14)
      continue;
    const L2ProductChannel &pc = transform.channels[ch];
    const SpinIsospinSpace ketSpace =
        spinIsospinSpace(particles, twoSp, twoT, pc.twoMSp, twoT);
    if (ketSpace.dim * nShapes2 != N2)
      throw std::runtime_error(
          "coupledPairWaveCrossRetained: spin-isospin dimension does not "
          "match the L=2 retained map");
    const std::vector<double> M = explicitPairWavePrimitiveQuadratic(
        particles, basis0Phys, l0Space, basis2Phys, ketSpace, table, terms,
        pc.c);
    if ((int)M.size() != N0 * N2)
      throw std::runtime_error(
          "coupledPairWaveCrossRetained: transition matrix size mismatch");
    const std::complex<double> fac = std::conj(l2ComponentPhase(pc.c)) * u;
    for (size_t z = 0; z < acc.size(); ++z)
      acc[z] += fac * M[z];
  }
  for (int i = 0; i < N0; ++i)
    for (int j = 0; j < N2; ++j) {
      const double w = acc[(size_t)i * N2 + j].real();
      if (w == 0.0)
        continue;
      for (int r0 = 0; r0 < rank0; ++r0) {
        const double c0 = map0.C[(size_t)i * rank0 + r0];
        if (c0 == 0.0)
          continue;
        for (int r2 = 0; r2 < rank2; ++r2)
          out[(size_t)r0 * rank2 + r2] +=
              c0 * w * map2.C[(size_t)j * rank2 + r2];
      }
    }
  return out;
}

// O43: general quadratic-quadratic pair-wave retained matrices for each
// J'-coupled L=2 transform, using complex spherical weights per magnetic
// channel (the same product-channel expansion as coupledD3D1Retained).
std::vector<std::vector<double>>
coupledPairWaveRetained(int particles, const Basis &basis2Phys,
                        const MetricMap &map2, int twoSp, int twoT, int twoMJ,
                        const NNTable &table,
                        const std::vector<ExplicitTensorTerm> &terms,
                        const std::vector<L2CoupledTransform> &transforms) {
  const int nT = (int)transforms.size();
  const int rank2 = map2.rank;
  std::vector<std::vector<double>> out(
      (size_t)nT, std::vector<double>((size_t)rank2 * rank2, 0.0));
  if (terms.empty() || !anyNonzeroTensor(terms))
    return out;
  const int nShapes = basis2Phys.shapes;
  struct MSite {
    int twoMSp{0};
    int m{0};
    SpinIsospinSpace space;
    std::array<std::complex<double>, 9> braWeight{};
    std::array<std::complex<double>, 9> ketWeight{};
  };
  std::vector<MSite> sites;
  for (int twoMSp = -twoSp; twoMSp <= twoSp; twoMSp += 2) {
    const int numer = twoMJ - twoMSp;
    if (numer % 2 != 0)
      continue;
    const int m = numer / 2;
    if (m < -2 || m > 2)
      continue;
    MSite site;
    site.twoMSp = twoMSp;
    site.m = m;
    site.space = spinIsospinSpace(particles, twoSp, twoT, twoMSp, twoT);
    if (site.space.dim * nShapes != map2.inputShapes)
      throw std::runtime_error(
          "coupledPairWaveRetained: spin-isospin dimension does not match "
          "the L=2 retained map");
    site.braWeight = sphericalQuadraticWeight(m, false);
    site.ketWeight = sphericalQuadraticWeight(m, true);
    sites.push_back(std::move(site));
  }
  if (sites.empty())
    throw std::runtime_error("coupledPairWaveRetained: no magnetic channels");
  const int ns = (int)sites.size();
  std::vector<std::vector<std::complex<double>>> kernel((size_t)ns * ns);
  for (int ib = 0; ib < ns; ++ib)
    for (int ik = 0; ik < ns; ++ik) {
      kernel[(size_t)ib * ns + ik] =
          explicitPairWavePrimitiveQuadraticQuadratic(
              particles, basis2Phys, sites[(size_t)ib].space,
              sites[(size_t)ib].braWeight, basis2Phys, sites[(size_t)ik].space,
              sites[(size_t)ik].ketWeight, table, terms);
      if ((int)kernel[(size_t)ib * ns + ik].size() !=
          map2.inputShapes * map2.inputShapes)
        throw std::runtime_error(
            "coupledPairWaveRetained: transition matrix size mismatch");
    }
  const int N2 = map2.inputShapes;
  for (int t = 0; t < nT; ++t) {
    std::vector<std::complex<double>> acc((size_t)N2 * N2,
                                          std::complex<double>(0.0, 0.0));
    for (int ib = 0; ib < ns; ++ib) {
      const int twoMSpb = sites[(size_t)ib].twoMSp;
      const double cgb =
          clebschGordan(4, twoSp, 2 * sites[(size_t)ib].m, twoMSpb,
                        transforms[(size_t)t].twoJ, twoMJ);
      if (cgb == 0.0)
        continue;
      for (int ik = 0; ik < ns; ++ik) {
        const int twoMSpk = sites[(size_t)ik].twoMSp;
        const double cgk =
            clebschGordan(4, twoSp, 2 * sites[(size_t)ik].m, twoMSpk,
                          transforms[(size_t)t].twoJ, twoMJ);
        if (cgk == 0.0)
          continue;
        const double fac = cgb * cgk;
        const std::vector<std::complex<double>> &op =
            kernel[(size_t)ib * ns + ik];
        for (size_t z = 0; z < acc.size(); ++z)
          acc[z] += fac * op[z];
      }
    }
    // A scalar pair-wave operator between time-reversal-invariant J-coupled
    // states is real; guard the real-part projection against a phase slip.
    double maxReal = 0.0, maxImag = 0.0;
    for (const std::complex<double> &v : acc) {
      maxReal = std::max(maxReal, std::fabs(v.real()));
      maxImag = std::max(maxImag, std::fabs(v.imag()));
    }
    if (maxImag > 1e-9 * std::max(1.0, maxReal))
      throw std::runtime_error(
          "coupledPairWaveRetained: non-real J-coupled pair-wave matrix "
          "element");
    std::vector<double> realPrim((size_t)N2 * N2, 0.0);
    for (size_t z = 0; z < acc.size(); ++z)
      realPrim[z] = acc[z].real();
    out[(size_t)t] = retainedCongruence(map2, realPrim);
  }
  return out;
}

struct StageBReferenceData {
  PerturbativeSystem out;
  std::vector<SectorOperatorGroup> w1Groups;
  std::vector<SectorOperatorGroup> w2Groups;
  Basis basis0Phys;
  Basis basis2Phys;
  std::uint64_t hBasis0{0};
  std::uint64_t hBasis2{0};
  MetricMap map0;
  MetricMap map2;
  SpinIsospinSpace l0Space;
  SpinIsospinSpace sp2Hi;
  int twoSp{0};
  int rank0{0};
  int rank2{0};
  int jRefBlock{-1}; // global block index of the J'=J_ref L=2 block
  int twoJRef{0};
  std::vector<L2CoupledTransform> transforms;
  std::vector<double> eigenvalues;
  double matterRadiusFm{0.0};
};

StageBReferenceData
buildStageBReferenceData(const PerturbativeSectorSpec &spec) {
  const int A = spec.particles;
  const int d = A - 1;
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
  if (!spec.tables)
    throw std::invalid_argument(
        "buildPerturbativeSystem: iterateTensor Stage B requires tables");
  validateTableH0(spec);
  for (const Basis *b : {&spec.basis0, &spec.basis2}) {
    if (b->particles != A || b->dim != d || b->shapes < 1 ||
        (int)b->widths.size() != b->shapes * d * d)
      throw std::invalid_argument(
          "buildPerturbativeSystem: basis does not match the sector");
  }
  if ((int)spec.basis2.directions.size() != spec.basis2.shapes * d)
    throw std::invalid_argument(
        "buildPerturbativeSystem: L=2 basis requires directions");

  StageBReferenceData data;
  PerturbativeSystem &out = data.out;
  out.particles = A;
  out.twoS = spec.twoS;
  out.twoT = spec.twoT;
  out.rangeFm = spec.force.rangeFm;
  out.h0Mev = spec.h0Mev;
  out.overlapTolerance = spec.overlapTolerance;
  out.physConst = spec.physConst;
  out.ptOptions = spec.ptOptions;
  out.tables = spec.tables;
  out.stop = spec.stop;
  const PhysConst &pc = out.physConst;
  const double R2 = spec.force.rangeFm * spec.force.rangeFm;

  // Reference L=0 sector and its insertion matrices.
  out.referenceStates = buildReferenceSpace(spec);
  data.rank0 = out.referenceStates.rank;
  data.l0Space = spinIsospinSpace(A, spec.twoS, spec.twoT);
  data.map0 = out.referenceStates.map;
  data.basis0Phys = spec.basis0;
  data.basis2Phys = spec.basis2;
  for (double &w : data.basis0Phys.widths)
    w /= R2;
  for (double &w : data.basis2Phys.widths)
    w /= R2;
  data.hBasis0 = basisFingerprint(data.basis0Phys);
  data.hBasis2 = basisFingerprint(data.basis2Phys);
  out.referenceStates.map.basisHash = data.hBasis0;
  data.map0 = out.referenceStates.map;
  {
    const ExplicitSectorMatrices m0 =
        buildExplicitSectorMatrices(A, spec.basis0, spec.twoS, spec.twoT, 0);
    const bool haveProton = A == 3 && spec.twoT == 1;
    std::vector<std::vector<double>> ops = {m0.rho};
    if (haveProton)
      ops.push_back(m0.proton);
    const CanonicalResult can =
        canonicalize(m0.overlap, ops, spec.overlapTolerance, 0.0);
    if (can.map.rank != data.rank0)
      throw std::logic_error(
          "buildPerturbativeSystem: insertion map rank mismatch");
    out.rhoRetained = can.operators[0];
    if (haveProton)
      out.protonRetained = can.operators[1];
  }

  // W1/W2 groups: Stage B keeps the named H0 tensor in H0, so the W1/W2
  // table pieces are added as perturbations.
  data.w1Groups = spec.w1;
  data.w2Groups = spec.w2;
  bool anyTensor = false;
  {
    const TablePotentialSet &ts = *spec.tables;
    const std::string h0Label = ts.label[0].empty() ? "nn-h0" : ts.label[0];
    const std::string w1Label = ts.label[1].empty() ? "nn-w1" : ts.label[1];
    const std::string w2Label = ts.label[2].empty() ? "nn-w2" : ts.label[2];
    // Stage B keeps the named H0 SD/DS/D3D1 tensor in H0, but generic
    // H0 Stage C blocks still enter W1 just as in Stage A.
    appendTableStageCGroups(*ts.table[0], h0Label, "H0", data.w1Groups,
                            anyTensor);
    if (ts.w1)
      appendTableGroups(*ts.w1, w1Label, "W1", true, true, data.w1Groups,
                        anyTensor);
    if (ts.w2)
      appendTableGroups(*ts.w2, w2Label, "W2", true, true, data.w2Groups,
                        anyTensor);
  }
  (void)anyTensor;
  auto validateGroups = [&](const std::vector<SectorOperatorGroup> &groups,
                            const char *what) {
    for (const SectorOperatorGroup &group : groups) {
      if (group.name.empty())
        throw std::invalid_argument(std::string(what) +
                                    ": operator group needs a name");
      validatePairTerms(group.pairTerms, what);
      validateTensorTerms(group.tensorTerms, what);
      validateTensorTerms(group.pairWaveTerms, what);
      validateManyBodyTerms(group.manyBodyTerms, what);
      if (group.separablePair)
        validateSeparablePairForce(*group.separablePair);
    }
  };
  validateGroups(data.w1Groups, "buildPerturbativeSystem W1");
  validateGroups(data.w2Groups, "buildPerturbativeSystem W2");
  for (const SectorOperatorGroup &group : data.w2Groups)
    if (group.separablePair)
      throw std::invalid_argument(
          "buildPerturbativeSystem: separablePair source supports W1 only");

  // Maximal partner spin S'=A/2 (the R61a coupled transform domain).
  const std::vector<int> allowedSpins = allowedRank2Spins(A, spec.twoS);
  if (allowedSpins.empty())
    throw std::invalid_argument(
        "buildPerturbativeSystem: reference spin has no rank-2 partner");
  if (allowedSpins.size() != 1 || allowedSpins[0] != A)
    throw std::invalid_argument(
        "buildPerturbativeSystem: Stage B J-coupled L=2 reference requires "
        "the maximal partner spin S'=A/2");
  data.twoSp = A;
  data.sp2Hi = spinIsospinSpace(A, data.twoSp, spec.twoT);

  // L=2 sector states and retained insertion matrices.
  const ExplicitSectorStates st =
      explicitSectorStates(A, spec.basis2, spec.force, *spec.tables, data.twoSp,
                           spec.twoT, spec.h0Mev, spec.overlapTolerance, pc, 2);
  data.map2 = st.map;
  data.map2.basisHash = data.hBasis2;
  data.rank2 = st.rank;
  if (data.map2.inputShapes != data.sp2Hi.dim * spec.basis2.shapes)
    throw std::logic_error(
        "buildPerturbativeSystem: L=2 retained map dimension mismatch");
  std::vector<double> rho2Ret;
  std::vector<double> proton2Ret;
  {
    const ExplicitSectorMatrices m2 =
        buildExplicitSectorMatrices(A, spec.basis2, data.twoSp, spec.twoT, 2);
    rho2Ret = retainedCongruence(data.map2, m2.rho);
    if (A == 3 && spec.twoT == 1) {
      if ((int)m2.proton.size() !=
          data.map2.inputShapes * data.map2.inputShapes)
        throw std::logic_error(
            "buildPerturbativeSystem: L=2 proton insertion size mismatch");
      proton2Ret = retainedCongruence(data.map2, m2.proton);
    }
  }

  data.transforms = l2CoupledTransforms(A, data.twoSp, spec.twoS);
  const int nJ = (int)data.transforms.size();
  data.twoJRef = spec.twoS;
  for (int j = 0; j < nJ; ++j)
    if (data.transforms[(size_t)j].twoJ == data.twoJRef)
      data.jRefBlock = 1 + j;

  const TablePotentialSet &ts = *spec.tables;
  const NNTable &h0Table = *ts.table[0];
  std::vector<ExplicitPairTerm> h0D3Terms;
  if (hasNonzeroBlock(h0Table.d3d1))
    h0D3Terms.push_back({&h0Table.d3d1, 2, 1, 0, 1.0, &h0Table});
  std::vector<std::vector<double>> h0D3Ret;
  if (!h0D3Terms.empty())
    h0D3Ret = coupledD3D1Retained(A, data.basis2Phys, data.map2, data.twoSp,
                                  spec.twoT, spec.twoS, h0Table, h0D3Terms,
                                  data.transforms);

  std::vector<std::vector<double>> l2H0((size_t)nJ);
  for (int j = 0; j < nJ; ++j) {
    l2H0[(size_t)j] = st.h0;
    if (!h0D3Ret.empty())
      for (size_t z = 0; z < l2H0[(size_t)j].size(); ++z)
        l2H0[(size_t)j][z] += h0D3Ret[(size_t)j][z];
  }

  std::vector<ExplicitTensorTerm> h0CrossTerms;
  if (hasNonzeroBlock(h0Table.sd))
    h0CrossTerms.push_back({&h0Table.sd, 0, 2, 1, 1, 0, 1.0, &h0Table});
  if (hasNonzeroBlock(h0Table.ds))
    h0CrossTerms.push_back({&h0Table.ds, 2, 0, 1, 1, 0, 1.0, &h0Table});
  std::vector<double> crossT;
  if (data.jRefBlock >= 0 && !h0CrossTerms.empty())
    crossT = coupledTensorCrossRetained(
        A, data.basis0Phys, data.basis2Phys, data.l0Space, data.map0, data.map2,
        data.twoSp, spec.twoT, spec.twoS,
        data.transforms[(size_t)(data.jRefBlock - 1)], h0Table, h0CrossTerms);

  std::vector<RetainedBlock> blocks;
  RetainedBlock refBlock;
  refBlock.label = "L=0";
  refBlock.map = out.referenceStates.map;
  refBlock.h0 = out.referenceStates.h0;
  blocks.push_back(refBlock);
  for (int j = 0; j < nJ; ++j) {
    RetainedBlock blk;
    blk.label = "L=2,J'=" + std::to_string(data.transforms[(size_t)j].twoJ) +
                "/2,M_J=" + std::to_string(spec.twoS) + "/2";
    blk.map = data.map2;
    blk.h0 = l2H0[(size_t)j];
    blocks.push_back(std::move(blk));
  }
  out.space = directSumRetained(blocks);
  const int dim = out.space.dim;
  if (data.jRefBlock >= 0 && !crossT.empty()) {
    const int offJ = out.space.offsets[(size_t)data.jRefBlock];
    for (int r0 = 0; r0 < data.rank0; ++r0)
      for (int r2 = 0; r2 < data.rank2; ++r2) {
        const double val = crossT[(size_t)r0 * data.rank2 + r2];
        out.space.h0[(size_t)r0 * dim + (size_t)(offJ + r2)] = val;
        out.space.h0[(size_t)(offJ + r2) * dim + (size_t)r0] = val;
      }
  }
  const RetainedEigenSystem eig = retainedEigenSystem(out.space.h0, dim);
  if (dim < 2)
    throw std::runtime_error(
        "buildPerturbativeSystem: coupled reference group has no response");
  const double gap = eig.values[1] - eig.values[0];
  if (!(gap > 1e-10 * std::max(1.0, std::fabs(eig.values[0]))))
    throw std::runtime_error(
        "buildPerturbativeSystem: coupled reference ground state is "
        "degenerate");
  // The coupled Stage B reference lives on block 0 (L=0) and the J_ref
  // L=2 block, so no single block owns it; -1 marks the coupled reference.
  out.referenceBlock = -1;
  out.reference = eig.vectors[0];
  out.responseKets = dim - 1;
  out.response.assign((size_t)dim * (size_t)out.responseKets, 0.0);
  for (int k = 1; k < dim; ++k)
    for (int i = 0; i < dim; ++i)
      out.response[(size_t)i * out.responseKets + (size_t)(k - 1)] =
          eig.vectors[(size_t)k][(size_t)i];
  double dWave = 0.0;
  for (int b = 1; b < out.space.blockCount; ++b)
    for (int i = out.space.offsets[(size_t)b];
         i < out.space.offsets[(size_t)b + 1]; ++i)
      dWave += out.reference[(size_t)i] * out.reference[(size_t)i];
  out.dWaveProbability = dWave;
  // With zero H0 tensor blocks the L=2 blocks are uncoupled copies; the
  // Stage A reduction assumes the L=0 block remains lowest (dWave == 0).
  if (h0D3Terms.empty() && h0CrossTerms.empty() && dWave > 1e-10)
    throw std::runtime_error(
        "buildPerturbativeSystem: zero-tensor Stage B reference has non-zero "
        "L=2 weight (L=0 block is not the lowest coupled state)");
  out.referenceBlocks = 1 + nJ;
  out.tensorMode = "iterated";
  out.w2DeferredTerms = 0;
  out.rhoBlocks.assign((size_t)blocks.size(), {});
  out.rhoBlocks[0] = out.rhoRetained;
  for (int j = 0; j < nJ; ++j)
    out.rhoBlocks[(size_t)(1 + j)] = rho2Ret;
  if (A == 3 && spec.twoT == 1) {
    out.protonBlocks.assign((size_t)blocks.size(), {});
    out.protonBlocks[0] = out.protonRetained;
    for (int j = 0; j < nJ; ++j)
      out.protonBlocks[(size_t)(1 + j)] = proton2Ret;
  }
  data.eigenvalues = eig.values;
  {
    double rho0 = 0.0;
    for (int b = 0; b < out.space.blockCount; ++b) {
      const int begin = out.space.offsets[(size_t)b];
      const int rank = out.space.offsets[(size_t)b + 1] - begin;
      std::vector<double> z((size_t)rank);
      for (int i = 0; i < rank; ++i)
        z[(size_t)i] = out.reference[(size_t)(begin + i)];
      rho0 += quadForm(out.rhoBlocks[(size_t)b], rank, z, z);
    }
    data.matterRadiusFm =
        std::sqrt(std::max(0.0, R2 * rho0 / static_cast<double>(A)));
  }
  return data;
}

} // namespace

ExplicitSectorStates buildReferenceSpace(const PerturbativeSectorSpec &spec,
                                         int orbitalL) {
  const int A = spec.particles;
  if (A < 2 || A > 4)
    throw std::invalid_argument("buildReferenceSpace supports A=2..4");
  if (A == 2 && orbitalL != 0)
    throw std::invalid_argument(
        "A=2 explicit channel path supports L=0 only in the first cut");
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
    return explicitSectorStates(
        A, spec.basis0, spec.force, *spec.tables, spec.twoS, spec.twoT,
        spec.h0Mev, spec.overlapTolerance, spec.physConst, orbitalL);
  }
  if (spec.separableH0)
    return explicitSectorStates(
        A, spec.basis0, spec.force, *spec.separableH0, spec.twoS, spec.twoT,
        spec.h0Mev, spec.overlapTolerance, spec.physConst, orbitalL);
  return explicitSectorStates(A, spec.basis0, spec.force, spec.twoS, spec.twoT,
                              spec.h0Mev, spec.overlapTolerance, spec.physConst,
                              orbitalL);
}

namespace {

PerturbativeSystem buildIteratedSystem(const PerturbativeSectorSpec &spec) {
  StageBReferenceData data = buildStageBReferenceData(spec);
  PerturbativeSystem &out = data.out;
  const int A = out.particles;
  const int dim = out.space.dim;
  const int rank0 = data.rank0;
  const int rank2 = data.rank2;

  auto makeGroupDense = [&](const SectorOperatorGroup &group) {
    std::vector<double> dense((size_t)dim * dim, 0.0);
    if (!group.pairTerms.empty()) {
      for (const ExplicitPairTerm &term : group.pairTerms)
        if (term.l != 0)
          throw std::invalid_argument(
              "buildPerturbativeSystem: Stage B pair terms require l=0");
      const NNTable &table = *group.pairTerms.front().table;
      const std::vector<double> prim0 = momentumExplicitPairOperator(
          A, data.basis0Phys, data.l0Space, table, group.pairTerms);
      const std::vector<double> loc0 = retainedCongruence(data.map0, prim0);
      addBlockMatrix(dense, dim, 0, rank0, loc0);
      const std::vector<double> prim2 = momentumExplicitQuadraticPairOperator(
          A, data.basis2Phys, data.sp2Hi, table, group.pairTerms);
      const std::vector<double> loc2 = retainedCongruence(data.map2, prim2);
      for (int b = 1; b < out.space.blockCount; ++b)
        addBlockMatrix(dense, dim, out.space.offsets[(size_t)b], rank2, loc2);
    }
    if (!group.tensorTerms.empty()) {
      std::vector<ExplicitPairTerm> d3Terms;
      std::vector<ExplicitTensorTerm> crossTerms;
      for (const ExplicitTensorTerm &term : group.tensorTerms) {
        if (term.lp == 2 && term.l == 2) {
          if (term.s != 1 || term.j != 1 || term.t != 0)
            throw std::invalid_argument(
                "buildPerturbativeSystem: Stage B D3D1 tensor terms require "
                "(l'=l=2, s=j=1, t=0)");
          d3Terms.push_back(
              {term.block, 2, term.s, term.t, term.strength, term.table});
        } else {
          crossTerms.push_back(term);
        }
      }
      if (!d3Terms.empty()) {
        const NNTable &table = *group.tensorTerms.front().table;
        const std::vector<std::vector<double>> mats = coupledD3D1Retained(
            A, data.basis2Phys, data.map2, data.twoSp, out.twoT, out.twoS,
            table, d3Terms, data.transforms);
        for (int j = 0; j < (int)data.transforms.size(); ++j)
          addBlockMatrix(dense, dim, out.space.offsets[(size_t)(1 + j)], rank2,
                         mats[(size_t)j]);
      }
      if (!crossTerms.empty() && data.jRefBlock >= 0) {
        const NNTable &table = *crossTerms.front().table;
        const std::vector<double> T = coupledTensorCrossRetained(
            A, data.basis0Phys, data.basis2Phys, data.l0Space, data.map0,
            data.map2, data.twoSp, out.twoT, out.twoS,
            data.transforms[(size_t)(data.jRefBlock - 1)], table, crossTerms);
        const int offJ = out.space.offsets[(size_t)data.jRefBlock];
        for (int r0 = 0; r0 < rank0; ++r0)
          for (int r2 = 0; r2 < rank2; ++r2) {
            const double val = T[(size_t)r0 * rank2 + r2];
            dense[(size_t)r0 * dim + (size_t)(offJ + r2)] += val;
            dense[(size_t)(offJ + r2) * dim + (size_t)r0] += val;
          }
      }
    }
    if (!group.pairWaveTerms.empty()) {
      const NNTable &table = *group.pairWaveTerms.front().table;
      const std::vector<std::vector<double>> diag = coupledPairWaveRetained(
          A, data.basis2Phys, data.map2, data.twoSp, out.twoT, out.twoS, table,
          group.pairWaveTerms, data.transforms);
      for (int j = 0; j < (int)data.transforms.size(); ++j)
        addBlockMatrix(dense, dim, out.space.offsets[(size_t)(1 + j)], rank2,
                       diag[(size_t)j]);
      if (data.jRefBlock >= 0) {
        const std::vector<double> T = coupledPairWaveCrossRetained(
            A, data.basis0Phys, data.basis2Phys, data.l0Space, data.map0,
            data.map2, data.twoSp, out.twoT,
            data.transforms[(size_t)(data.jRefBlock - 1)], table,
            group.pairWaveTerms);
        const int offJ = out.space.offsets[(size_t)data.jRefBlock];
        for (int r0 = 0; r0 < rank0; ++r0)
          for (int r2 = 0; r2 < rank2; ++r2) {
            const double val = T[(size_t)r0 * rank2 + r2];
            dense[(size_t)r0 * dim + (size_t)(offJ + r2)] += val;
            dense[(size_t)(offJ + r2) * dim + (size_t)r0] += val;
          }
      }
    }
    if (!group.manyBodyTerms.empty()) {
      const std::vector<double> prim0 =
          explicitSectorManyBodyOperator(A, spec.basis0, group.manyBodyTerms,
                                         out.rangeFm, out.twoS, out.twoT, 0);
      const std::vector<double> loc0 = retainedCongruence(data.map0, prim0);
      addBlockMatrix(dense, dim, 0, rank0, loc0);
      const std::vector<double> prim2 =
          explicitSectorManyBodyOperator(A, spec.basis2, group.manyBodyTerms,
                                         out.rangeFm, data.twoSp, out.twoT, 2);
      const std::vector<double> loc2 = retainedCongruence(data.map2, prim2);
      for (int b = 1; b < out.space.blockCount; ++b)
        addBlockMatrix(dense, dim, out.space.offsets[(size_t)b], rank2, loc2);
    }
    if (group.separablePair) {
      const std::vector<double> prim0 =
          explicitSeparablePairPotential(A, spec.basis0, out.rangeFm, out.twoS,
                                         out.twoT, 0, *group.separablePair);
      const std::vector<double> loc0 = retainedCongruence(data.map0, prim0);
      addBlockMatrix(dense, dim, 0, rank0, loc0);
      const std::vector<double> prim2 = explicitSeparablePairPotential(
          A, spec.basis2, out.rangeFm, data.twoSp, out.twoT, 2,
          *group.separablePair);
      const std::vector<double> loc2 = retainedCongruence(data.map2, prim2);
      for (int b = 1; b < out.space.blockCount; ++b)
        addBlockMatrix(dense, dim, out.space.offsets[(size_t)b], rank2, loc2);
    }
    return dense;
  };

  auto buildDenseTerms = [&](const std::vector<SectorOperatorGroup> &groups) {
    std::vector<DenseSourceTerm> terms;
    for (int pass = 0; pass < 2; ++pass) {
      for (const SectorOperatorGroup &group : groups) {
        const bool hasPair = !group.pairTerms.empty();
        const bool hasTensor = !group.tensorTerms.empty();
        const bool hasPairWave = !group.pairWaveTerms.empty();
        const bool hasManyBody = !group.manyBodyTerms.empty();
        const bool hasSeparable = group.separablePair.has_value();
        if (!hasPair && !hasTensor && !hasPairWave && !hasManyBody &&
            !hasSeparable)
          continue;
        if ((pass == 0 && !hasPair) || (pass == 1 && hasPair))
          continue;
        DenseSourceTerm term;
        term.name = group.name;
        term.operatorId = group.operatorId;
        term.matrix = makeGroupDense(group);
        terms.push_back(std::move(term));
      }
    }
    return terms;
  };

  if (spec.stop == PerturbationStop::H0)
    return out;
  const std::vector<DenseSourceTerm> w1Dense = buildDenseTerms(data.w1Groups);
  const std::vector<DenseSourceTerm> w2Dense = buildDenseTerms(data.w2Groups);
  out.w1 = buildSources(out.space, out.reference, w1Dense);
  if (!w2Dense.empty()) {
    const SourceSet w2 = buildSources(out.space, out.reference, w2Dense);
    double direct = 0.0;
    for (const PerturbationSource &src : w2.sources) {
      const double value = dotProd(out.reference, src.values);
      direct += value;
      out.w2SourceNames.push_back(src.name);
      out.w2DirectSplit.push_back(value);
    }
    out.w2Direct = direct;
  } else if (!data.w2Groups.empty()) {
    out.w2Direct = 0.0;
  }
  return out;
}

void appendClusterTableGroups(const NNTable &table, const std::string &label,
                              const std::string &placement, int particles,
                              int orbitalL, bool coupledL2,
                              std::vector<SectorOperatorGroup> &groups) {
  const bool linearL1 = particles == 5 && orbitalL == 1;
  if (!linearL1 && !coupledL2) {
    bool unsupported = hasNonzeroBlock(table.sd) || hasNonzeroBlock(table.ds) ||
                       hasNonzeroBlock(table.d3d1) ||
                       hasNonzeroBlock(table.p30);
    for (const std::vector<double> &b : table.scalar)
      unsupported = unsupported || hasNonzeroBlock(b);
    for (const PWBlock &b : table.pw)
      unsupported = unsupported || hasNonzeroBlock(b.values);
    if (unsupported)
      throw std::invalid_argument(
          "A=5,6 cluster perturbative driver: L>0/3P0/S-D table blocks "
          "require the A=5 P channel (orbitalL=1) or the A=5,6 L=2 cluster "
          "channel (D/SD)");
  }
  auto tableId = [&](const std::string &name) {
    return "cluster-table|" + label + "|" + name + "|placement=" + placement +
           "|sha=" + (table.sha256.empty() ? "-" : table.sha256) + "|params=" +
           (table.parametersSha256.empty() ? "-" : table.parametersSha256);
  };
  auto addPair = [&](const std::vector<double> &block, const std::string &name,
                     int s, int t) {
    if (block.empty() || !hasNonzeroBlock(block))
      return;
    SectorOperatorGroup g;
    g.name = label + ":" + name;
    g.operatorId = tableId(name);
    g.pairTerms.push_back({&block, 0, s, t, 1.0, &table});
    groups.push_back(std::move(g));
  };
  auto addWave = [&](const std::vector<double> &block, const std::string &name,
                     int lp, int l, int s, int j, int t) {
    if (block.empty() || !hasNonzeroBlock(block))
      return;
    SectorOperatorGroup g;
    g.name = label + ":" + name;
    g.operatorId = tableId(name);
    g.pairWaveTerms.push_back({&block, lp, l, s, j, t, 1.0, &table});
    groups.push_back(std::move(g));
  };
  addPair(table.s1s0, "1S0", 0, 1);
  addPair(table.s3s1, "3S1", 1, 0);
  if (!linearL1 && !coupledL2)
    return;
  addWave(table.p30, "3P0", 1, 1, 1, 0, 1);
  addWave(table.sd, "SD", 0, 2, 1, 1, 0);
  addWave(table.ds, "DS", 2, 0, 1, 1, 0);
  addWave(table.d3d1, "D3D1", 2, 2, 1, 1, 0);
  for (const PWBlock &b : table.pw) {
    const bool pwOk = b.lp >= 0 && b.l >= 0 && b.lp <= 6 && b.l <= 6 &&
                      b.s >= 0 && b.s <= 1 && b.j >= 0 && b.t >= 0 &&
                      b.t <= 1 && b.j >= std::abs(b.lp - b.s) &&
                      b.j <= b.lp + b.s && b.j >= std::abs(b.l - b.s) &&
                      b.j <= b.l + b.s && ((b.lp + b.s + b.t) % 2) == 1 &&
                      ((b.l + b.s + b.t) % 2) == 1;
    if (!pwOk || !hasNonzeroBlock(b.values))
      continue;
    const std::string name = "pw:" + std::to_string(b.lp) + "," +
                             std::to_string(b.l) + "," + std::to_string(b.s) +
                             "," + std::to_string(b.j) + "," +
                             std::to_string(b.t);
    addWave(b.values, name, b.lp, b.l, b.s, b.j, b.t);
  }
  for (size_t l = 0; l < table.scalar.size() && l <= 6; ++l) {
    const std::vector<double> &block = table.scalar[l];
    if (!hasNonzeroBlock(block))
      continue;
    const int L = (int)l;
    const std::string base = "scalar:" + std::to_string(L);
    addWave(block, base + ",s0", L, L, 0, L, (L + 1) % 2);
  }
  for (size_t l = 0; l < table.scalar.size() && l <= 6; ++l) {
    const std::vector<double> &block = table.scalar[l];
    if (!hasNonzeroBlock(block))
      continue;
    const int L = (int)l;
    for (int j = std::abs(L - 1); j <= L + 1; ++j) {
      const std::string name =
          "scalar:" + std::to_string(L) + ",s1j" + std::to_string(j);
      addWave(block, name, L, L, 1, j, L % 2);
    }
  }
}

void validateClusterGroups(const std::vector<SectorOperatorGroup> &groups,
                           const char *what, int particles, int orbitalL,
                           bool coupledL2 = false) {
  const bool linearL1 = particles == 5 && orbitalL == 1;
  for (const SectorOperatorGroup &group : groups) {
    if (group.name.empty())
      throw std::invalid_argument(std::string(what) +
                                  ": operator group needs a name");
    validatePairTerms(group.pairTerms, what);
    validateTensorTerms(group.tensorTerms, what);
    validateTensorTerms(group.pairWaveTerms, what);
    validateManyBodyTerms(group.manyBodyTerms, what);
    if (group.separablePair)
      validateSeparablePairForce(*group.separablePair);
    if (!coupledL2 && !group.tensorTerms.empty())
      throw std::invalid_argument(
          std::string(what) +
          ": A=5,6 cluster perturbative driver supports the A=5 P-channel "
          "pairWaveTerms but not tensorTerms/L=2 channels (O30)");
    if (!coupledL2 && !group.pairWaveTerms.empty() && !linearL1)
      throw std::invalid_argument(
          std::string(what) +
          ": higher partial-wave table terms require the A=5 P channel "
          "(orbitalL=1) or the A=5,6 L=2 cluster channel (D/SD)");
    for (const ExplicitPairTerm &term : group.pairTerms) {
      if (term.l != 0)
        throw std::invalid_argument(
            std::string(what) +
            ": A=5,6 cluster pair terms require l=0 (use pairWaveTerms for "
            "higher partial waves)");
      if (!((term.s == 0 && term.t == 1) || (term.s == 1 && term.t == 0)))
        throw std::invalid_argument(
            std::string(what) +
            ": A=5,6 cluster pair terms require the 1S0 (s=0,t=1) or 3S1 "
            "(s=1,t=0) channel");
    }
  }
}

// O44: W1 separable-pair source matrix on one selected internal cluster
// component. The full primitive matrix is built with the same
// buildClusterSeparablePairPotential kernel as the direct H0 paths; any
// nonzero off-diagonal internal-component block is rejected (the
// central+spin-spin separable pair is expected to be component-diagonal,
// and selected-component mode cannot consume cross-component sources).
std::vector<double> clusterSeparablePairComponentMatrix(
    int particles, const Basis &basis, const SeparablePairForce &separable,
    int orbitalL, int component, const char *what) {
  validateSeparablePairForce(separable);
  const auto states = clusterInternalStates(particles);
  const int nint = (int)states.size();
  if (component < 0 || component >= nint)
    throw std::invalid_argument(std::string(what) +
                                ": invalid cluster component");
  const int n = basis.shapes;
  const int Nfull = nint * n;
  const std::vector<double> full =
      buildClusterSeparablePairPotential(particles, basis, separable, orbitalL);
  if ((int)full.size() != Nfull * Nfull)
    throw std::logic_error(std::string(what) +
                           ": separable pair primitive size mismatch");
  double scale = 0.0;
  for (double v : full)
    scale = std::max(scale, std::fabs(v));
  for (int a = 0; a < nint; ++a)
    for (int b = 0; b < nint; ++b)
      if (a != b)
        for (int i = 0; i < n; ++i)
          for (int j = 0; j < n; ++j)
            if (std::fabs(
                    full[(size_t)(a * n + i) * Nfull + (size_t)(b * n + j)]) >
                1e-9 * std::max(1.0, scale))
              throw std::invalid_argument(
                  std::string(what) +
                  ": W1 separable pair source mixes internal cluster "
                  "components; selected-component mode requires "
                  "component-diagonal W1 sources");
  std::vector<double> out((size_t)n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      out[(size_t)i * n + j] = full[(size_t)(component * n + i) * Nfull +
                                    (size_t)(component * n + j)];
  return out;
}

// O30 R96: A=5,6 cluster Stage B coupled reference. The coupled group
// consists of the single-component L=0 reference block and the retained
// five-component quadratic L=2 block from the R92 orbital problem, coupled
// by the H0 table scalar-quadratic blocks (and carrying the H0 L2 table
// quadratic-quadratic blocks in H0). W1/W2 act through dense retained
// matrices on all blocks and cross blocks.
PerturbativeSystem
buildClusterStageBSystem(const PerturbativeSectorSpec &spec) {
  const int A = spec.particles;
  if (A != 5 && A != 6)
    throw std::invalid_argument(
        "buildClusterStageBSystem: supports A=5,6 only");
  if (!spec.iterateTensor)
    throw std::invalid_argument(
        "buildClusterStageBSystem: requires iterateTensor=true");
  if (!spec.tables)
    throw std::invalid_argument("A=5,6 cluster Stage B requires tables");
  if (spec.clusterChannel != "SD" && !spec.clusterChannel.empty())
    throw std::invalid_argument(
        "A=5,6 cluster Stage B requires clusterChannel SD");
  validateTableH0(spec);
  if (!spec.tables->table[0])
    throw std::invalid_argument("A=5,6 cluster Stage B needs the H0 table");
  if (spec.orbitalL != 0)
    throw std::invalid_argument("A=5,6 cluster Stage B uses orbitalL = 0");
  if (spec.force.kind != "spin-local")
    throw std::invalid_argument(
        "A=5,6 cluster Stage B requires the spin-local force");
  if (!std::isfinite(spec.force.rangeFm) || !(spec.force.rangeFm > 0.0) ||
      !std::isfinite(spec.force.strengthMev) ||
      !std::isfinite(spec.force.spinMev))
    throw std::invalid_argument("buildPerturbativeSystem: invalid force");
  if (!(std::isfinite(spec.h0Mev) && spec.h0Mev > 0.0))
    throw std::invalid_argument(
        "A=5,6 cluster Stage B requires a positive trap");
  if (!(spec.overlapTolerance > 0.0 && spec.overlapTolerance < 1.0))
    throw std::invalid_argument(
        "buildPerturbativeSystem: invalid overlap tolerance");
  const int d = A - 1;
  const Basis &basis = spec.basis0;
  const Basis &basis2 = spec.basis2;
  const int n = basis.shapes;
  const int n2 = basis2.shapes;
  if (basis.particles != A || basis.dim != d || n < 1 ||
      (int)basis.widths.size() != n * d * d)
    throw std::invalid_argument(
        "buildPerturbativeSystem: cluster basis does not match particles");
  if (basis2.particles != A || basis2.dim != d || n2 < 1 ||
      (int)basis2.widths.size() != n2 * d * d ||
      (int)basis2.directions.size() != n2 * d)
    throw std::invalid_argument(
        "buildPerturbativeSystem: cluster L=2 basis does not match particles");
  for (int i = 0; i < n2; ++i) {
    double n2d = 0.0;
    for (int k = 0; k < d; ++k) {
      const double v = basis2.directions[(size_t)i * d + k];
      if (!std::isfinite(v))
        throw std::invalid_argument(
            "buildPerturbativeSystem: non-finite cluster L=2 direction");
      n2d += v * v;
    }
    if (!(n2d > 0.0))
      throw std::invalid_argument(
          "buildPerturbativeSystem: cluster L=2 directions must be nonzero");
  }
  const auto clusterStates = clusterInternalStates(A);
  const int nint = (int)clusterStates.size();
  if (spec.clusterComponent < 0 || spec.clusterComponent >= nint)
    throw std::invalid_argument(
        "buildPerturbativeSystem: invalid A=5,6 cluster component");
  const int comp = spec.clusterComponent;
  const int Nfull = nint * n;
  const int N2 = nint * n2;
  const int N2full = 5 * N2;
  const double R2 = spec.force.rangeFm * spec.force.rangeFm;
  const double cTrap = spec.h0Mev * spec.h0Mev / (2.0 * spec.physConst.K());

  // L0 selected-component block (same H0 construction as the Stage A
  // cluster reference: spin-local zero-strength basis force, scalar
  // many-body H0 terms and the H0 S-wave pair table).
  const ClusterSpinMatrices m =
      buildClusterSpinMatrices(A, basis, spec.force.rangeFm, spec.physConst, 0);
  std::vector<double> primH((size_t)Nfull * Nfull, 0.0);
  for (size_t z = 0; z < primH.size(); ++z)
    primH[z] = m.kinetic[z] + spec.force.strengthMev * m.central[z] +
               spec.force.spinMev * m.spin[z] + cTrap * m.rho[z];
  if (!spec.force.terms.empty()) {
    const std::vector<double> mb =
        buildClusterManyBodyPotential(A, basis, spec.force, 0);
    for (size_t z = 0; z < primH.size(); ++z)
      primH[z] += mb[z];
  }
  const NNTable &h0Table = *spec.tables->table[0];
  {
    const std::vector<double> pv =
        buildClusterPairWavePotential(A, basis, h0Table);
    for (size_t z = 0; z < primH.size(); ++z)
      primH[z] += pv[z];
  }
  auto sliceComponent = [&](const std::vector<double> &full, const char *what) {
    if ((int)full.size() != Nfull * Nfull)
      throw std::logic_error(
          "A=5,6 cluster Stage B primitive matrix size mismatch");
    double scale = 0.0;
    for (double v : full)
      scale = std::max(scale, std::fabs(v));
    for (int a = 0; a < nint; ++a)
      for (int b = 0; b < nint; ++b)
        if (a != b)
          for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
              if (std::fabs(
                      full[(size_t)(a * n + i) * Nfull + (size_t)(b * n + j)]) >
                  1e-9 * std::max(1.0, scale))
                throw std::invalid_argument(
                    std::string("A=5,6 cluster Stage B: ") + what +
                    " mixes internal cluster components in the L=0 reference");
    std::vector<double> out((size_t)n * n, 0.0);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        out[(size_t)i * n + j] =
            full[(size_t)(comp * n + i) * Nfull + (size_t)(comp * n + j)];
    return out;
  };
  const std::vector<double> ov = sliceComponent(m.overlap, "overlap");
  const std::vector<double> hPrim =
      sliceComponent(primH, "H0 potential/kinetic");
  const std::vector<double> rhoPrim = sliceComponent(m.rho, "rho");
  std::vector<double> scale;
  if (A == 6) {
    scale.resize((size_t)n);
    for (int j = 0; j < n; ++j)
      scale[(size_t)j] =
          primitiveNormalization(&basis.widths[(size_t)j * d * d], d);
  }
  const CanonicalResult can =
      canonicalize(ov, {hPrim, rhoPrim}, spec.overlapTolerance,
                   A == 6 ? 1e-8 : 0.0, A == 6 ? &scale : nullptr);
  ExplicitSectorStates st;
  st.map = can.map;
  st.map.basisHash = basisFingerprint(basis);
  st.rank = can.map.rank;
  if (st.rank < 1)
    throw std::runtime_error(
        "A=5,6 cluster Stage B: empty L=0 reference space");
  st.h0 = can.operators[0];
  st.rho = can.operators[1];
  const RetainedEigenSystem stEig = retainedEigenSystem(st.h0, st.rank);
  st.values = stEig.values;
  st.vectors = stEig.vectors;

  // L2 five-component quadratic block (R92 orbital H0 with the H0 table).
  Interaction orbitalForce = spec.force;
  orbitalForce.nn = spec.tables->table[0];
  const ExplicitSectorStates st2 = clusterOrbitalReferenceStates(
      A, basis, basis2, orbitalForce, false, spec.h0Mev, spec.overlapTolerance,
      spec.physConst, nullptr);
  if (st2.rank < 1)
    throw std::runtime_error(
        "A=5,6 cluster Stage B: empty L=2 reference space");
  if (st2.map.inputShapes != N2full)
    throw std::logic_error(
        "A=5,6 cluster Stage B: L=2 retained map dimension mismatch");

  // H0 table L=0 <-> L=2 cross blocks (scalar-quadratic cluster kernel,
  // all named/pw/scalar table terms).
  auto crossFull = [&](const NNTable &tab,
                       const std::vector<ExplicitTensorTerm> &terms) {
    std::vector<double> cross((size_t)n * N2full, 0.0);
    if (terms.empty())
      return cross;
    for (int c = 0; c < 5; ++c) {
      const std::vector<double> M =
          buildClusterScalarQuadraticPairWavePotential(A, basis, basis2, tab,
                                                       terms, c);
      if ((int)M.size() != (size_t)nint * n * N2)
        throw std::logic_error(
            "A=5,6 cluster Stage B: cross primitive size mismatch");
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < N2; ++j)
          cross[(size_t)i * N2full + (size_t)(c * N2 + j)] +=
              M[(size_t)(comp * n + i) * N2 + (size_t)j];
    }
    return cross;
  };
  auto retainedCross = [&](const std::vector<double> &cross) {
    std::vector<double> Tr((size_t)st.rank * st2.rank, 0.0);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < N2full; ++j) {
        const double v = cross[(size_t)i * N2full + (size_t)j];
        if (v == 0.0)
          continue;
        for (int r0 = 0; r0 < st.rank; ++r0) {
          const double c0 = st.map.C[(size_t)i * st.rank + (size_t)r0];
          if (c0 == 0.0)
            continue;
          for (int r2 = 0; r2 < st2.rank; ++r2)
            Tr[(size_t)r0 * st2.rank + (size_t)r2] +=
                c0 * v * st2.map.C[(size_t)j * st2.rank + (size_t)r2];
        }
      }
    return Tr;
  };
  const std::vector<ExplicitTensorTerm> h0Terms = clusterNNTableTerms(h0Table);
  const std::vector<double> h0Cross = crossFull(h0Table, h0Terms);
  const std::vector<double> h0CrossRet = retainedCross(h0Cross);

  PerturbativeSystem out;
  out.particles = A;
  out.twoS = 0;
  out.twoT = 0;
  out.rangeFm = spec.force.rangeFm;
  out.h0Mev = spec.h0Mev;
  out.overlapTolerance = spec.overlapTolerance;
  out.physConst = spec.physConst;
  out.ptOptions = spec.ptOptions;
  out.tables = spec.tables;
  out.referenceStates = st;
  out.rhoRetained = out.referenceStates.rho;
  for (double &v : out.rhoRetained)
    v /= R2;
  const int rank0 = out.referenceStates.rank;
  const int rank2 = st2.rank;

  std::vector<RetainedBlock> blocks;
  RetainedBlock refBlock;
  refBlock.label =
      "A=" + std::to_string(A) + " cluster L=0 c=" + std::to_string(comp);
  refBlock.map = out.referenceStates.map;
  refBlock.h0 = out.referenceStates.h0;
  blocks.push_back(std::move(refBlock));
  RetainedBlock l2Block;
  l2Block.label = "A=" + std::to_string(A) + " cluster L=2 coupled";
  l2Block.map = st2.map;
  l2Block.h0 = st2.h0;
  blocks.push_back(std::move(l2Block));
  out.space = directSumRetained(blocks);
  const int dim = out.space.dim;
  const int off1 = out.space.offsets[1];
  for (int r0 = 0; r0 < rank0; ++r0)
    for (int r2 = 0; r2 < rank2; ++r2) {
      const double v = h0CrossRet[(size_t)r0 * rank2 + (size_t)r2];
      if (v == 0.0)
        continue;
      out.space.h0[(size_t)r0 * dim + (size_t)(off1 + r2)] += v;
      out.space.h0[(size_t)(off1 + r2) * dim + (size_t)r0] += v;
    }
  const RetainedEigenSystem eig = retainedEigenSystem(out.space.h0, dim);
  if (dim < 2)
    throw std::runtime_error(
        "A=5,6 cluster Stage B coupled reference has no response");
  const double gap = eig.values[1] - eig.values[0];
  if (!(gap > 1e-10 * std::max(1.0, std::fabs(eig.values[0]))))
    throw std::runtime_error(
        "A=5,6 cluster Stage B coupled reference ground state is "
        "degenerate");
  out.referenceBlock = -1;
  out.reference = eig.vectors[0];
  out.responseKets = dim - 1;
  out.response.assign((size_t)dim * (size_t)out.responseKets, 0.0);
  for (int k = 1; k < dim; ++k)
    for (int i = 0; i < dim; ++i)
      out.response[(size_t)i * out.responseKets + (size_t)(k - 1)] =
          eig.vectors[(size_t)k][(size_t)i];
  double dWave = 0.0;
  for (int i = off1; i < dim; ++i)
    dWave += out.reference[(size_t)i] * out.reference[(size_t)i];
  out.dWaveProbability = dWave;
  out.referenceBlocks = 2;
  out.tensorMode = "iterated";
  out.w2DeferredTerms = 0;
  out.rhoBlocks.assign(2, {});
  out.rhoBlocks[0] = out.rhoRetained;
  out.rhoBlocks[1] = st2.rho;
  for (double &v : out.rhoBlocks[1])
    v /= R2;

  std::vector<SectorOperatorGroup> w1Groups = spec.w1;
  std::vector<SectorOperatorGroup> w2Groups = spec.w2;
  {
    const TablePotentialSet &ts = *spec.tables;
    const std::string w1Label = ts.label[1].empty() ? "nn-w1" : ts.label[1];
    const std::string w2Label = ts.label[2].empty() ? "nn-w2" : ts.label[2];
    if (ts.w1)
      appendClusterTableGroups(*ts.w1, w1Label, "W1", A, 0, true, w1Groups);
    if (ts.w2)
      appendClusterTableGroups(*ts.w2, w2Label, "W2", A, 0, true, w2Groups);
  }
  if (spec.tableW1) {
    if (!spec.tableW1->table ||
        spec.tableW1->pieces != TablePieces::Incremental)
      throw std::invalid_argument(
          "buildPerturbativeSystem: cluster W1 table source requires an "
          "incremental table");
    const std::string label =
        spec.tableW1->label.empty() ? "table-w1" : spec.tableW1->label;
    appendClusterTableGroups(*spec.tableW1->table, label, "W1", A, 0, true,
                             w1Groups);
  }
  validateClusterGroups(w1Groups, "buildPerturbativeSystem cluster W1", A, 0,
                        true);
  validateClusterGroups(w2Groups, "buildPerturbativeSystem cluster W2", A, 0,
                        true);
  for (const SectorOperatorGroup &group : w2Groups)
    if (group.separablePair)
      throw std::invalid_argument(
          "buildPerturbativeSystem: separablePair source supports W1 only");

  auto quadraticFull = [&](const NNTable &tab,
                           const std::vector<ExplicitTensorTerm> &terms) {
    std::vector<double> prim((size_t)N2full * N2full, 0.0);
    if (terms.empty())
      return prim;
    static constexpr int kPhase[5] = {1, 1, 2, 1, 2};
    for (int cb = 0; cb < 5; ++cb) {
      const CartesianWeight wb = solidHarmonicWeight(cb);
      std::array<std::complex<double>, 9> awb{};
      for (int z = 0; z < 9; ++z)
        awb[(size_t)z] = std::complex<double>(wb[(size_t)z], 0.0);
      for (int ck = 0; ck < 5; ++ck) {
        const CartesianWeight wk = solidHarmonicWeight(ck);
        std::array<std::complex<double>, 9> awk{};
        for (int z = 0; z < 9; ++z)
          awk[(size_t)z] = std::complex<double>(wk[(size_t)z], 0.0);
        const std::vector<std::complex<double>> raw =
            buildClusterQuadraticQuadraticPairWavePotential(
                A, basis2, awb, basis2, awk, tab, terms);
        if ((int)raw.size() != N2 * N2)
          throw std::logic_error(
              "A=5,6 cluster Stage B: L2 quadratic primitive size mismatch");
        const std::complex<double> pb = kPhase[cb] == 1
                                            ? std::complex<double>(1.0, 0.0)
                                            : std::complex<double>(0.0, 1.0);
        const std::complex<double> pk = kPhase[ck] == 1
                                            ? std::complex<double>(1.0, 0.0)
                                            : std::complex<double>(0.0, 1.0);
        const std::complex<double> fac = std::conj(pb) * pk;
        for (int r = 0; r < N2; ++r)
          for (int col = 0; col < N2; ++col)
            prim[(size_t)(cb * N2 + r) * N2full + (size_t)(ck * N2 + col)] +=
                std::real(fac * raw[(size_t)r * N2 + (size_t)col]);
      }
    }
    for (int r = 0; r < N2full; ++r)
      for (int col = r + 1; col < N2full; ++col) {
        const double v = 0.5 * (prim[(size_t)r * N2full + (size_t)col] +
                                prim[(size_t)col * N2full + (size_t)r]);
        prim[(size_t)r * N2full + (size_t)col] = v;
        prim[(size_t)col * N2full + (size_t)r] = v;
      }
    return prim;
  };
  auto makeGroupDense = [&](const SectorOperatorGroup &group) {
    std::vector<double> dense((size_t)dim * dim, 0.0);
    auto addBlock = [&](int offset, int rank,
                        const std::vector<double> &local) {
      if ((int)local.size() != rank * rank)
        throw std::logic_error(
            "A=5,6 cluster Stage B: block matrix size mismatch");
      for (int r = 0; r < rank; ++r)
        for (int col = 0; col < rank; ++col)
          dense[(size_t)(offset + r) * dim + (size_t)(offset + col)] +=
              local[(size_t)r * rank + (size_t)col];
    };
    auto addCrossRet = [&](const std::vector<double> &Tr) {
      for (int r0 = 0; r0 < rank0; ++r0)
        for (int r2 = 0; r2 < rank2; ++r2) {
          const double v = Tr[(size_t)r0 * rank2 + (size_t)r2];
          if (v == 0.0)
            continue;
          dense[(size_t)r0 * dim + (size_t)(off1 + r2)] += v;
          dense[(size_t)(off1 + r2) * dim + (size_t)r0] += v;
        }
    };
    auto pairTable = [&](const std::vector<ExplicitPairTerm> &terms,
                         NNTable &tmp) -> const NNTable * {
      const NNTable *grid = terms.front().table;
      if (!grid)
        throw std::invalid_argument(
            "A=5,6 cluster Stage B: pair term needs a table grid");
      const int np = grid->size();
      tmp.p = grid->p;
      tmp.w = grid->w;
      tmp.s1s0.assign((size_t)np * np, 0.0);
      tmp.s3s1.assign((size_t)np * np, 0.0);
      for (const ExplicitPairTerm &term : terms) {
        if (!term.block || !term.table || !sameGrid(*term.table, *grid) ||
            (int)term.block->size() != np * np)
          throw std::invalid_argument(
              "A=5,6 cluster Stage B: pair term block/table mismatch");
        std::vector<double> &dest =
            (term.s == 0 && term.t == 1) ? tmp.s1s0 : tmp.s3s1;
        for (size_t z = 0; z < dest.size(); ++z)
          dest[z] += term.strength * (*term.block)[z];
      }
      return grid;
    };
    if (!group.pairTerms.empty()) {
      NNTable tmp;
      (void)pairTable(group.pairTerms, tmp);
      const std::vector<double> prim0 =
          buildClusterPairWavePotential(A, basis, tmp);
      std::vector<double> s0((size_t)n * n, 0.0);
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          s0[(size_t)i * n + j] =
              prim0[(size_t)(comp * n + i) * Nfull + (size_t)(comp * n + j)];
      addBlock(0, rank0, retainedCongruence(out.referenceStates.map, s0));
      const std::vector<ExplicitTensorTerm> terms = clusterNNTableTerms(tmp);
      if (!terms.empty()) {
        const std::vector<double> prim2 = quadraticFull(tmp, terms);
        addBlock(off1, rank2, retainedCongruence(st2.map, prim2));
        addCrossRet(retainedCross(crossFull(tmp, terms)));
      }
    }
    auto tensorGrid = [&](const std::vector<ExplicitTensorTerm> &terms) {
      if (terms.empty())
        return static_cast<const NNTable *>(nullptr);
      const NNTable *grid = nullptr;
      for (const ExplicitTensorTerm &t : terms) {
        if (!t.block || !t.table || t.table->size() < 1 ||
            (int)t.block->size() != t.table->size() * t.table->size())
          throw std::invalid_argument(
              "A=5,6 cluster Stage B: invalid tensor table term");
        if (!grid)
          grid = t.table;
        else if (!sameGrid(*grid, *t.table))
          throw std::invalid_argument(
              "A=5,6 cluster Stage B: tensor terms must share one grid");
      }
      return grid;
    };
    std::vector<ExplicitTensorTerm> waveTerms = group.pairWaveTerms;
    waveTerms.insert(waveTerms.end(), group.tensorTerms.begin(),
                     group.tensorTerms.end());
    if (!waveTerms.empty()) {
      const NNTable *grid = tensorGrid(waveTerms);
      const std::vector<double> prim2 = quadraticFull(*grid, waveTerms);
      addBlock(off1, rank2, retainedCongruence(st2.map, prim2));
      addCrossRet(retainedCross(crossFull(*grid, waveTerms)));
    }
    if (!group.manyBodyTerms.empty()) {
      Interaction gf = spec.force;
      gf.terms = group.manyBodyTerms;
      gf.nn.reset();
      gf.nnTable.clear();
      const std::vector<double> prim0 =
          buildClusterManyBodyPotential(A, basis, gf, 0);
      std::vector<double> s0((size_t)n * n, 0.0);
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          s0[(size_t)i * n + j] =
              prim0[(size_t)(comp * n + i) * Nfull + (size_t)(comp * n + j)];
      addBlock(0, rank0, retainedCongruence(out.referenceStates.map, s0));
    }
    if (group.separablePair) {
      const std::vector<double> s0 = clusterSeparablePairComponentMatrix(
          A, basis, *group.separablePair, 0, comp, "A=5,6 cluster Stage B");
      addBlock(0, rank0, retainedCongruence(out.referenceStates.map, s0));
      std::vector<double> prim2((size_t)N2full * N2full, 0.0);
      for (int ic = 0; ic < nint; ++ic) {
        const std::vector<double> slice = clusterSeparablePairComponentMatrix(
            A, basis2, *group.separablePair, 2, ic, "A=5,6 cluster Stage B");
        for (int c = 0; c < 5; ++c)
          for (int i = 0; i < n2; ++i)
            for (int j = 0; j < n2; ++j)
              prim2[(size_t)(c * N2 + ic * n2 + i) * N2full +
                    (size_t)(c * N2 + ic * n2 + j)] = slice[(size_t)i * n2 + j];
      }
      addBlock(off1, rank2, retainedCongruence(st2.map, prim2));
    }
    for (int r = 0; r < dim; ++r)
      for (int col = r + 1; col < dim; ++col) {
        const double v = 0.5 * (dense[(size_t)r * dim + (size_t)col] +
                                dense[(size_t)col * dim + (size_t)r]);
        dense[(size_t)r * dim + (size_t)col] = v;
        dense[(size_t)col * dim + (size_t)r] = v;
      }
    return dense;
  };
  auto buildDenseTerms = [&](const std::vector<SectorOperatorGroup> &groups) {
    std::vector<DenseSourceTerm> terms;
    for (const SectorOperatorGroup &group : groups) {
      if (group.pairTerms.empty() && group.pairWaveTerms.empty() &&
          group.tensorTerms.empty() && group.manyBodyTerms.empty() &&
          !group.separablePair)
        continue;
      DenseSourceTerm term;
      term.name = group.name;
      term.operatorId = group.operatorId;
      term.matrix = makeGroupDense(group);
      terms.push_back(std::move(term));
    }
    return terms;
  };
  if (spec.stop == PerturbationStop::H0)
    return out;
  const std::vector<DenseSourceTerm> w1Dense = buildDenseTerms(w1Groups);
  const std::vector<DenseSourceTerm> w2Dense = buildDenseTerms(w2Groups);
  out.w1 = buildSources(out.space, out.reference, w1Dense);
  if (!w2Dense.empty()) {
    const SourceSet w2 = buildSources(out.space, out.reference, w2Dense);
    double direct = 0.0;
    for (const PerturbationSource &src : w2.sources) {
      const double value = dotProd(out.reference, src.values);
      direct += value;
      out.w2SourceNames.push_back(src.name);
      out.w2DirectSplit.push_back(value);
    }
    out.w2Direct = direct;
  } else if (!w2Groups.empty()) {
    out.w2Direct = 0.0;
  }
  return out;
}

PerturbativeSystem
buildClusterCoupledL2PerturbativeSystem(const PerturbativeSectorSpec &spec) {
  const int A = spec.particles;
  if (A != 5 && A != 6)
    throw std::invalid_argument(
        "buildPerturbativeSystem: cluster branch supports A=5,6");
  if (spec.clusterChannel != "SD")
    throw std::invalid_argument(
        "A=5,6 cluster perturbative L=2 response requires clusterChannel SD");
  if (spec.iterateTensor)
    throw std::invalid_argument(
        "A=5,6 cluster perturbation has no Stage B coupled reference (O30)");
  if (spec.force.kind != "spin-local")
    throw std::invalid_argument(
        "A=5,6 cluster perturbation requires the spin-local force");
  if (!std::isfinite(spec.force.rangeFm) || !(spec.force.rangeFm > 0.0) ||
      !std::isfinite(spec.force.strengthMev) ||
      !std::isfinite(spec.force.spinMev))
    throw std::invalid_argument(
        "buildPerturbativeSystem: invalid cluster spin-local force");
  if (!(std::isfinite(spec.h0Mev) && spec.h0Mev > 0.0))
    throw std::invalid_argument(
        "A=5,6 cluster perturbation requires a positive trap");
  if (!(spec.overlapTolerance > 0.0 && spec.overlapTolerance < 1.0))
    throw std::invalid_argument(
        "buildPerturbativeSystem: invalid overlap tolerance");
  if (spec.orbitalL != 0)
    throw std::invalid_argument(
        "A=5,6 cluster perturbative SD response uses orbitalL = 0");
  const int d = A - 1;
  const Basis &basis = spec.basis0;
  const Basis &basis2 = spec.basis2;
  if (basis.particles != A || basis.dim != d || basis.shapes < 1 ||
      (int)basis.widths.size() != basis.shapes * d * d)
    throw std::invalid_argument(
        "buildPerturbativeSystem: cluster basis does not match particles");
  if (basis2.particles != A || basis2.dim != d || basis2.shapes < 1 ||
      (int)basis2.widths.size() != basis2.shapes * d * d ||
      (int)basis2.directions.size() != basis2.shapes * d)
    throw std::invalid_argument(
        "buildPerturbativeSystem: cluster L=2 response basis does not match "
        "particles");
  const bool tableDriven = spec.tables != nullptr;
  if (tableDriven) {
    validateTableH0(spec);
    if (!spec.tables->table[0])
      throw std::invalid_argument(
          "buildPerturbativeSystem: cluster table H0 needs the H0 table");
  }
  std::shared_ptr<const NNTable> refNN = spec.force.nn;
  if (!refNN && !spec.force.nnTable.empty())
    refNN = std::make_shared<NNTable>(readNNTable(spec.force.nnTable));
  const SeparablePairForce *sepForce =
      spec.separableH0
          ? &*spec.separableH0
          : (spec.force.separablePair ? &*spec.force.separablePair : nullptr);
  if (sepForce && (tableDriven || refNN))
    throw std::invalid_argument(
        "A=5,6 cluster perturbation: separableH0 and table H0 are exclusive");
  const auto clusterStates = clusterInternalStates(A);
  const int nint = (int)clusterStates.size();
  if (spec.clusterComponent < 0 || spec.clusterComponent >= nint)
    throw std::invalid_argument(
        "buildPerturbativeSystem: invalid A=5,6 cluster component");
  const int comp = spec.clusterComponent;
  const int n = basis.shapes;
  const int Nfull = nint * n;
  const double R2 = spec.force.rangeFm * spec.force.rangeFm;
  const double cTrap = spec.h0Mev * spec.h0Mev / (2.0 * spec.physConst.K());
  const ClusterSpinMatrices m =
      buildClusterSpinMatrices(A, basis, spec.force.rangeFm, spec.physConst, 0);
  std::vector<double> primH((size_t)Nfull * Nfull, 0.0);
  for (size_t z = 0; z < primH.size(); ++z)
    primH[z] = m.kinetic[z] + spec.force.strengthMev * m.central[z] +
               spec.force.spinMev * m.spin[z] + cTrap * m.rho[z];
  if (!spec.force.terms.empty()) {
    const std::vector<double> mb =
        buildClusterManyBodyPotential(A, basis, spec.force, 0);
    for (size_t z = 0; z < primH.size(); ++z)
      primH[z] += mb[z];
  }
  if (sepForce) {
    const std::vector<double> pv =
        buildClusterSeparablePairPotential(A, basis, *sepForce, 0);
    for (size_t z = 0; z < primH.size(); ++z)
      primH[z] += pv[z];
  }
  auto addRefTable = [&](const NNTable &table) {
    const std::vector<double> pv =
        buildClusterPairWavePotential(A, basis, table);
    for (size_t z = 0; z < primH.size(); ++z)
      primH[z] += pv[z];
  };
  if (tableDriven)
    addRefTable(*spec.tables->table[0]);
  else if (refNN)
    addRefTable(*refNN);
  Interaction orbitalForce = spec.force;
  if (tableDriven)
    orbitalForce.nn = spec.tables->table[0];
  auto sliceComponent = [&](const std::vector<double> &full, const char *what) {
    if ((int)full.size() != Nfull * Nfull)
      throw std::logic_error(
          "buildPerturbativeSystem: cluster primitive matrix size mismatch");
    double scale = 0.0;
    for (double v : full)
      scale = std::max(scale, std::fabs(v));
    for (int a = 0; a < nint; ++a)
      for (int b = 0; b < nint; ++b)
        if (a != b)
          for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
              if (std::fabs(
                      full[(size_t)(a * n + i) * Nfull + (size_t)(b * n + j)]) >
                  1e-9 * std::max(1.0, scale))
                throw std::invalid_argument(
                    std::string("A=5,6 cluster perturbative driver: ") + what +
                    " mixes internal cluster components in the L=0 reference; "
                    "select a diagonal component channel");
    std::vector<double> out((size_t)n * n, 0.0);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        out[(size_t)i * n + j] =
            full[(size_t)(comp * n + i) * Nfull + (size_t)(comp * n + j)];
    return out;
  };
  const std::vector<double> ov = sliceComponent(m.overlap, "overlap");
  const std::vector<double> hPrim =
      sliceComponent(primH, "H0 potential/kinetic");
  const std::vector<double> rhoPrim = sliceComponent(m.rho, "rho");
  std::vector<double> scale;
  if (A == 6) {
    scale.resize((size_t)n);
    for (int j = 0; j < n; ++j)
      scale[(size_t)j] =
          primitiveNormalization(&basis.widths[(size_t)j * d * d], d);
  }
  const CanonicalResult can =
      canonicalize(ov, {hPrim, rhoPrim}, spec.overlapTolerance,
                   A == 6 ? 1e-8 : 0.0, A == 6 ? &scale : nullptr);
  ExplicitSectorStates st;
  st.map = can.map;
  st.map.basisHash = basisFingerprint(basis);
  st.rank = can.map.rank;
  if (st.rank < 1)
    throw std::runtime_error(
        "buildPerturbativeSystem: empty cluster reference space");
  st.h0 = can.operators[0];
  st.rho = can.operators[1];
  const RetainedEigenSystem stEig = retainedEigenSystem(st.h0, st.rank);
  st.values = stEig.values;
  st.vectors = stEig.vectors;
  if (st.rank >= 2 && !(st.values[1] - st.values[0] >
                        1e-10 * std::max(1.0, std::fabs(st.values[0]))))
    throw std::runtime_error(
        "buildPerturbativeSystem: cluster reference is degenerate within "
        "the selected internal channel");

  ExplicitSectorStates st2 = clusterOrbitalReferenceStates(
      A, basis, basis2, orbitalForce, false, spec.h0Mev, spec.overlapTolerance,
      spec.physConst, sepForce);
  if (st2.rank < 1)
    throw std::runtime_error(
        "buildPerturbativeSystem: empty cluster L=2 response space");

  PerturbativeSystem out;
  out.particles = A;
  out.rangeFm = spec.force.rangeFm;
  out.h0Mev = spec.h0Mev;
  out.overlapTolerance = spec.overlapTolerance;
  out.physConst = spec.physConst;
  out.ptOptions = spec.ptOptions;
  out.tables = spec.tables;
  out.referenceStates = std::move(st);
  out.rhoRetained.assign(out.referenceStates.rho.begin(),
                         out.referenceStates.rho.end());
  for (double &v : out.rhoRetained)
    v /= R2; // solvePerturbativeSystem multiplies the stored rho by R^2
  const uint64_t hRefBasis = out.referenceStates.map.basisHash;
  const uint64_t hL2Basis = st2.map.basisHash;
  const int Nref = out.referenceStates.map.inputShapes;
  const int N2full = st2.map.inputShapes;
  const int N2 = nint * basis2.shapes;
  std::vector<double> l2Rho = st2.rho;
  std::vector<RetainedBlock> blocks;
  RetainedBlock refBlock;
  refBlock.label =
      "A=" + std::to_string(A) + " spin-local L=0 c=" + std::to_string(comp);
  refBlock.map = out.referenceStates.map;
  refBlock.h0 = out.referenceStates.h0;
  blocks.push_back(std::move(refBlock));
  RetainedBlock l2Block;
  l2Block.label = "A=" + std::to_string(A) + " cluster L=2 response";
  l2Block.map = std::move(st2.map);
  l2Block.h0 = std::move(st2.h0);
  blocks.push_back(std::move(l2Block));
  out.space = directSumRetained(blocks);
  const int dim = out.space.dim;
  out.referenceBlock = 0;
  out.reference = out.space.embed(0, out.referenceStates.vectors[0]);
  const RetainedEigenSystem eig = retainedEigenSystem(out.space.h0, dim);
  double refOverlap = 0.0;
  for (int i = 0; i < dim; ++i)
    refOverlap += eig.vectors[0][(size_t)i] * out.reference[(size_t)i];
  if (std::fabs(std::fabs(refOverlap) - 1.0) > 1e-8)
    throw std::runtime_error(
        "buildPerturbativeSystem: cluster reference is not the lowest "
        "retained state");
  out.responseKets = dim - 1;
  out.response.assign((size_t)dim * (size_t)out.responseKets, 0.0);
  for (int k = 1; k < dim; ++k)
    for (int i = 0; i < dim; ++i)
      out.response[(size_t)i * out.responseKets + (size_t)(k - 1)] =
          eig.vectors[(size_t)k][(size_t)i];
  out.rhoBlocks.resize((size_t)out.space.blockCount);
  out.rhoBlocks[0] = out.rhoRetained;
  out.rhoBlocks[1] = l2Rho;
  for (double &v : out.rhoBlocks[1])
    v /= R2;
  out.tensorMode = "perturbative";
  out.dWaveProbability = 0.0;
  out.referenceBlocks = 1;

  std::vector<SectorOperatorGroup> w1Groups = spec.w1;
  std::vector<SectorOperatorGroup> w2Groups = spec.w2;
  if (tableDriven) {
    const TablePotentialSet &ts = *spec.tables;
    const std::string w1Label = ts.label[1].empty() ? "nn-w1" : ts.label[1];
    const std::string w2Label = ts.label[2].empty() ? "nn-w2" : ts.label[2];
    if (ts.w1)
      appendClusterTableGroups(*ts.w1, w1Label, "W1", A, 0, true, w1Groups);
    if (ts.w2)
      appendClusterTableGroups(*ts.w2, w2Label, "W2", A, 0, true, w2Groups);
  }
  if (spec.tableW1) {
    if (!spec.tableW1->table ||
        spec.tableW1->pieces != TablePieces::Incremental)
      throw std::invalid_argument(
          "buildPerturbativeSystem: cluster W1 table source requires an "
          "incremental table");
    const std::string label =
        spec.tableW1->label.empty() ? "table-w1" : spec.tableW1->label;
    appendClusterTableGroups(*spec.tableW1->table, label, "W1", A, 0, true,
                             w1Groups);
  }
  validateClusterGroups(w1Groups, "buildPerturbativeSystem cluster W1", A, 0,
                        true);
  validateClusterGroups(w2Groups, "buildPerturbativeSystem cluster W2", A, 0,
                        true);
  for (const SectorOperatorGroup &group : w2Groups)
    if (group.separablePair)
      throw std::invalid_argument(
          "buildPerturbativeSystem: separablePair source supports W1 only");
  for (const SectorOperatorGroup &group : w2Groups)
    out.w2DeferredTerms +=
        (int)group.tensorTerms.size() + (int)group.pairWaveTerms.size();

  auto termTableGrid = [&](const std::vector<ExplicitTensorTerm> &terms,
                           const char *what) -> const NNTable * {
    if (terms.empty())
      return nullptr;
    const NNTable *grid = nullptr;
    for (const ExplicitTensorTerm &t : terms) {
      if (!t.block || !t.table || t.table->size() < 1 ||
          (int)t.block->size() != t.table->size() * t.table->size())
        throw std::invalid_argument(std::string("cluster source: invalid ") +
                                    what + " table term");
      if (!grid)
        grid = t.table;
      else if (!sameGrid(*grid, *t.table))
        throw std::invalid_argument(std::string("cluster source: ") + what +
                                    " terms must share one table grid");
    }
    return grid;
  };
  auto makeRefMatrix = [&](const SectorOperatorGroup &group) {
    std::vector<double> Mfull((size_t)Nfull * Nfull, 0.0);
    if (!group.pairTerms.empty()) {
      const NNTable *grid = group.pairTerms.front().table;
      if (!grid)
        throw std::invalid_argument(
            "cluster source: pair term needs a table grid");
      const int np = grid->size();
      NNTable tmp;
      tmp.p = grid->p;
      tmp.w = grid->w;
      tmp.s1s0.assign((size_t)np * np, 0.0);
      tmp.s3s1.assign((size_t)np * np, 0.0);
      for (const ExplicitPairTerm &term : group.pairTerms) {
        if (!term.block || !term.table || !sameGrid(*term.table, *grid))
          throw std::invalid_argument(
              "cluster source: pair term block/table mismatch");
        if ((int)term.block->size() != np * np)
          throw std::invalid_argument(
              "cluster source: pair block grid mismatch");
        std::vector<double> &dest =
            (term.s == 0 && term.t == 1) ? tmp.s1s0 : tmp.s3s1;
        for (size_t z = 0; z < dest.size(); ++z)
          dest[z] += term.strength * (*term.block)[z];
      }
      const std::vector<double> pv =
          buildClusterPairWavePotential(A, basis, tmp);
      for (size_t z = 0; z < Mfull.size(); ++z)
        Mfull[z] += pv[z];
    }
    if (!group.manyBodyTerms.empty()) {
      Interaction gf = spec.force;
      gf.terms = group.manyBodyTerms;
      gf.nn.reset();
      gf.nnTable.clear();
      const std::vector<double> pv =
          buildClusterManyBodyPotential(A, basis, gf, 0);
      for (size_t z = 0; z < Mfull.size(); ++z)
        Mfull[z] += pv[z];
    }
    if (group.separablePair) {
      const std::vector<double> sel = clusterSeparablePairComponentMatrix(
          A, basis, *group.separablePair, 0, comp, "A=5,6 cluster SD response");
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          Mfull[(size_t)(comp * n + i) * Nfull + (size_t)(comp * n + j)] +=
              sel[(size_t)i * n + j];
    }
    return sliceComponent(Mfull, "perturbation operator");
  };
  auto addRefTerms = [&](const std::vector<SectorOperatorGroup> &groups,
                         std::vector<SourceTerm> &terms) {
    for (const SectorOperatorGroup &group : groups) {
      if (group.pairTerms.empty() && group.manyBodyTerms.empty() &&
          !group.separablePair)
        continue;
      std::vector<double> M = makeRefMatrix(group);
      PrimitiveApply apply = [M, Nref](const std::vector<double> &c) {
        if ((int)c.size() != Nref)
          throw std::invalid_argument(
              "cluster source: ket coefficient size mismatch");
        std::vector<double> outv((size_t)Nref, 0.0);
        for (int r = 0; r < Nref; ++r) {
          double sum = 0.0;
          for (int col = 0; col < Nref; ++col)
            sum += M[(size_t)r * Nref + (size_t)col] * c[(size_t)col];
          outv[(size_t)r] = sum;
        }
        return outv;
      };
      terms.push_back(
          {group.name, 0, 0, apply, group.operatorId, hRefBasis, hRefBasis});
    }
  };
  auto addCrossTerms = [&](const std::vector<SectorOperatorGroup> &groups,
                           std::vector<SourceTerm> &terms) {
    for (const SectorOperatorGroup &group : groups) {
      std::vector<ExplicitTensorTerm> allTerms = group.pairWaveTerms;
      allTerms.insert(allTerms.end(), group.tensorTerms.begin(),
                      group.tensorTerms.end());
      if (allTerms.empty())
        continue;
      const NNTable *grid = termTableGrid(allTerms, "cross");
      std::vector<double> M10((size_t)N2full * (size_t)Nref, 0.0);
      for (int c = 0; c < 5; ++c) {
        const std::vector<double> M0c =
            buildClusterScalarQuadraticPairWavePotential(A, basis, basis2,
                                                         *grid, allTerms, c);
        for (int i = 0; i < Nref; ++i)
          for (int j = 0; j < N2; ++j)
            M10[(size_t)(c * N2 + j) * Nref + (size_t)i] +=
                M0c[(size_t)(comp * n + i) * N2 + (size_t)j];
      }
      PrimitiveApply apply = [M10, N2full, Nref](const std::vector<double> &c) {
        if ((int)c.size() != Nref)
          throw std::invalid_argument(
              "cluster source: ket coefficient size mismatch");
        std::vector<double> outv((size_t)N2full, 0.0);
        for (int r = 0; r < N2full; ++r) {
          double sum = 0.0;
          for (int col = 0; col < Nref; ++col)
            sum += M10[(size_t)r * Nref + (size_t)col] * c[(size_t)col];
          outv[(size_t)r] = sum;
        }
        return outv;
      };
      terms.push_back(
          {group.name, 1, 0, apply, group.operatorId, hL2Basis, hRefBasis});
    }
  };
  if (spec.stop == PerturbationStop::H0)
    return out;
  std::vector<SourceTerm> w1Terms, w2Terms;
  addRefTerms(w1Groups, w1Terms);
  addCrossTerms(w1Groups, w1Terms);
  addRefTerms(w2Groups, w2Terms);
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
    out.w2Direct = 0.0;
  }
  return out;
}

PerturbativeSystem
buildClusterSpinPerturbativeSystem(const PerturbativeSectorSpec &spec) {
  if (spec.iterateTensor)
    return buildClusterStageBSystem(spec);
  if (spec.clusterChannel == "SD")
    return buildClusterCoupledL2PerturbativeSystem(spec);
  if (!spec.clusterChannel.empty())
    throw std::invalid_argument(
        "A=5,6 cluster perturbative channel must be SD or empty");
  const int A = spec.particles;
  if (A != 5 && A != 6)
    throw std::invalid_argument(
        "buildPerturbativeSystem: cluster branch supports A=5,6");
  if (spec.force.kind != "spin-local")
    throw std::invalid_argument(
        "A=5,6 cluster perturbation requires the spin-local force");
  if (!std::isfinite(spec.force.rangeFm) || !(spec.force.rangeFm > 0.0) ||
      !std::isfinite(spec.force.strengthMev) ||
      !std::isfinite(spec.force.spinMev))
    throw std::invalid_argument(
        "buildPerturbativeSystem: invalid cluster spin-local force");
  if (!(std::isfinite(spec.h0Mev) && spec.h0Mev > 0.0))
    throw std::invalid_argument(
        "A=5,6 cluster perturbation requires a positive trap");
  if (!(spec.overlapTolerance > 0.0 && spec.overlapTolerance < 1.0))
    throw std::invalid_argument(
        "buildPerturbativeSystem: invalid overlap tolerance");
  const int d = A - 1;
  const Basis &basis = spec.basis0;
  if (basis.particles != A || basis.dim != d || basis.shapes < 1 ||
      (int)basis.widths.size() != basis.shapes * d * d)
    throw std::invalid_argument(
        "buildPerturbativeSystem: cluster basis does not match particles");
  if (spec.orbitalL < 0 || spec.orbitalL > 1 || (spec.orbitalL == 1 && A != 5))
    throw std::invalid_argument(
        "A=5,6 cluster perturbation supports L=0 (and L=1 at A=5)");
  if (spec.orbitalL == 1 && (int)basis.directions.size() != basis.shapes * d)
    throw std::invalid_argument(
        "buildPerturbativeSystem: A=5 L=1 cluster basis needs directions");
  const bool tableDriven = spec.tables != nullptr;
  if (tableDriven) {
    validateTableH0(spec);
    if (!spec.tables->table[0])
      throw std::invalid_argument(
          "buildPerturbativeSystem: cluster table H0 needs the H0 table");
  }
  std::shared_ptr<const NNTable> refNN = spec.force.nn;
  if (!refNN && !spec.force.nnTable.empty())
    refNN = std::make_shared<NNTable>(readNNTable(spec.force.nnTable));
  const SeparablePairForce *sepForce =
      spec.separableH0
          ? &*spec.separableH0
          : (spec.force.separablePair ? &*spec.force.separablePair : nullptr);
  if (sepForce && (tableDriven || refNN))
    throw std::invalid_argument(
        "A=5,6 cluster perturbation: separableH0 and table H0 are exclusive");
  const auto clusterStates = clusterInternalStates(A);
  const int nint = (int)clusterStates.size();
  if (spec.clusterComponent < 0 || spec.clusterComponent >= nint)
    throw std::invalid_argument(
        "buildPerturbativeSystem: invalid A=5,6 cluster component");
  const int comp = spec.clusterComponent;
  const int n = basis.shapes;
  const int Nfull = nint * n;
  const double R2 = spec.force.rangeFm * spec.force.rangeFm;
  const ClusterSpinMatrices m = buildClusterSpinMatrices(
      A, basis, spec.force.rangeFm, spec.physConst, spec.orbitalL);
  std::vector<double> primH((size_t)Nfull * Nfull, 0.0);
  const double cTrap = spec.h0Mev * spec.h0Mev / (2.0 * spec.physConst.K());
  for (size_t z = 0; z < primH.size(); ++z)
    primH[z] = m.kinetic[z] + spec.force.strengthMev * m.central[z] +
               spec.force.spinMev * m.spin[z] + cTrap * m.rho[z];
  if (!spec.force.terms.empty()) {
    const std::vector<double> mb =
        buildClusterManyBodyPotential(A, basis, spec.force, spec.orbitalL);
    for (size_t z = 0; z < primH.size(); ++z)
      primH[z] += mb[z];
  }
  if (sepForce) {
    const std::vector<double> pv =
        buildClusterSeparablePairPotential(A, basis, *sepForce, spec.orbitalL);
    for (size_t z = 0; z < primH.size(); ++z)
      primH[z] += pv[z];
  }
  auto addTableToH0 = [&](const NNTable &table) {
    const std::vector<double> pv =
        spec.orbitalL == 0
            ? buildClusterPairWavePotential(A, basis, table)
            : buildClusterLinearPairWavePotential(A, basis, table);
    for (size_t z = 0; z < primH.size(); ++z)
      primH[z] += pv[z];
  };
  if (tableDriven) {
    addTableToH0(*spec.tables->table[0]);
  } else if (refNN) {
    addTableToH0(*refNN);
  }
  auto sliceComponent = [&](const std::vector<double> &full, const char *what) {
    if ((int)full.size() != Nfull * Nfull)
      throw std::logic_error(
          "buildPerturbativeSystem: cluster primitive matrix size mismatch");
    double scale = 0.0;
    for (double v : full)
      scale = std::max(scale, std::fabs(v));
    for (int a = 0; a < nint; ++a)
      for (int b = 0; b < nint; ++b)
        if (a != b)
          for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
              if (std::fabs(
                      full[(size_t)(a * n + i) * Nfull + (size_t)(b * n + j)]) >
                  1e-9 * std::max(1.0, scale))
                throw std::invalid_argument(
                    std::string("A=5,6 cluster perturbative driver: ") + what +
                    " mixes internal cluster components; select a diagonal "
                    "component channel (O30)");
    std::vector<double> out((size_t)n * n, 0.0);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j)
        out[(size_t)i * n + j] =
            full[(size_t)(comp * n + i) * Nfull + (size_t)(comp * n + j)];
    return out;
  };
  const std::vector<double> ov = sliceComponent(m.overlap, "overlap");
  const std::vector<double> hPrim =
      sliceComponent(primH, "H0 potential/kinetic");
  const std::vector<double> rhoPrim = sliceComponent(m.rho, "rho");
  std::vector<double> scale;
  if (A == 6) {
    scale.resize((size_t)n);
    for (int j = 0; j < n; ++j)
      scale[(size_t)j] =
          primitiveNormalization(&basis.widths[(size_t)j * d * d], d);
  }
  const CanonicalResult can =
      canonicalize(ov, {hPrim, rhoPrim}, spec.overlapTolerance,
                   A == 6 ? 1e-8 : 0.0, A == 6 ? &scale : nullptr);
  ExplicitSectorStates st;
  st.map = can.map;
  st.map.basisHash = basisFingerprint(basis);
  st.rank = can.map.rank;
  if (st.rank < 1)
    throw std::runtime_error(
        "buildPerturbativeSystem: empty cluster reference space");
  st.h0 = can.operators[0];
  st.rho = can.operators[1];
  const RetainedEigenSystem stEig = retainedEigenSystem(st.h0, st.rank);
  st.values = stEig.values;
  st.vectors = stEig.vectors;
  if (st.rank >= 2 && !(st.values[1] - st.values[0] >
                        1e-10 * std::max(1.0, std::fabs(st.values[0]))))
    throw std::runtime_error(
        "buildPerturbativeSystem: cluster reference is degenerate within "
        "the selected internal channel");

  PerturbativeSystem out;
  out.particles = A;
  out.rangeFm = spec.force.rangeFm;
  out.h0Mev = spec.h0Mev;
  out.overlapTolerance = spec.overlapTolerance;
  out.physConst = spec.physConst;
  out.ptOptions = spec.ptOptions;
  out.tables = spec.tables;
  out.referenceStates = std::move(st);
  out.rhoRetained.assign(out.referenceStates.rho.begin(),
                         out.referenceStates.rho.end());
  for (double &v : out.rhoRetained)
    v /= R2; // solvePerturbativeSystem multiplies the stored rho by R^2
  std::vector<RetainedBlock> blocks;
  RetainedBlock refBlock;
  refBlock.label = "A=" + std::to_string(A) +
                   " spin-local L=" + std::to_string(spec.orbitalL) +
                   " c=" + std::to_string(comp);
  refBlock.map = out.referenceStates.map;
  refBlock.h0 = out.referenceStates.h0;
  blocks.push_back(std::move(refBlock));
  out.space = directSumRetained(blocks);
  const int dim = out.space.dim;
  out.referenceBlock = 0;
  out.reference = out.space.embed(0, out.referenceStates.vectors[0]);
  const RetainedEigenSystem eig = retainedEigenSystem(out.space.h0, dim);
  double refOverlap = 0.0;
  for (int i = 0; i < dim; ++i)
    refOverlap += eig.vectors[0][(size_t)i] * out.reference[(size_t)i];
  if (std::fabs(std::fabs(refOverlap) - 1.0) > 1e-8)
    throw std::runtime_error(
        "buildPerturbativeSystem: cluster reference is not the lowest "
        "retained state");
  out.responseKets = dim - 1;
  out.response.assign((size_t)dim * (size_t)out.responseKets, 0.0);
  for (int k = 1; k < dim; ++k)
    for (int i = 0; i < dim; ++i)
      out.response[(size_t)i * out.responseKets + (size_t)(k - 1)] =
          eig.vectors[(size_t)k][(size_t)i];
  out.tensorMode = "none";
  out.dWaveProbability = 0.0;
  out.referenceBlocks = 1;

  std::vector<SectorOperatorGroup> w1Groups = spec.w1;
  std::vector<SectorOperatorGroup> w2Groups = spec.w2;
  if (tableDriven) {
    const TablePotentialSet &ts = *spec.tables;
    const std::string w1Label = ts.label[1].empty() ? "nn-w1" : ts.label[1];
    const std::string w2Label = ts.label[2].empty() ? "nn-w2" : ts.label[2];
    if (ts.w1)
      appendClusterTableGroups(*ts.w1, w1Label, "W1", A, spec.orbitalL, false,
                               w1Groups);
    if (ts.w2)
      appendClusterTableGroups(*ts.w2, w2Label, "W2", A, spec.orbitalL, false,
                               w2Groups);
  }
  if (spec.tableW1) {
    if (!spec.tableW1->table ||
        spec.tableW1->pieces != TablePieces::Incremental)
      throw std::invalid_argument(
          "buildPerturbativeSystem: cluster W1 table source requires an "
          "incremental table");
    const std::string label =
        spec.tableW1->label.empty() ? "table-w1" : spec.tableW1->label;
    appendClusterTableGroups(*spec.tableW1->table, label, "W1", A,
                             spec.orbitalL, false, w1Groups);
  }
  validateClusterGroups(w1Groups, "buildPerturbativeSystem cluster W1", A,
                        spec.orbitalL);
  validateClusterGroups(w2Groups, "buildPerturbativeSystem cluster W2", A,
                        spec.orbitalL);
  for (const SectorOperatorGroup &group : w2Groups)
    if (group.separablePair)
      throw std::invalid_argument(
          "buildPerturbativeSystem: separablePair source supports W1 only");

  if (spec.stop == PerturbationStop::H0)
    return out;
  const int N = out.referenceStates.map.inputShapes;
  const std::uint64_t hBasis = basisFingerprint(basis);
  auto makePrimitiveMatrix = [&](const SectorOperatorGroup &group) {
    std::vector<double> Mfull((size_t)Nfull * Nfull, 0.0);
    if (!group.pairTerms.empty()) {
      const NNTable *grid = group.pairTerms.front().table;
      if (!grid)
        throw std::invalid_argument(
            "cluster source: pair term needs a table grid");
      const int np = grid->size();
      NNTable tmp;
      tmp.p = grid->p;
      tmp.w = grid->w;
      tmp.s1s0.assign((size_t)np * np, 0.0);
      tmp.s3s1.assign((size_t)np * np, 0.0);
      for (const ExplicitPairTerm &term : group.pairTerms) {
        if (!term.block || !term.table || !sameGrid(*term.table, *grid))
          throw std::invalid_argument(
              "cluster source: pair term block/table mismatch");
        if ((int)term.block->size() != np * np)
          throw std::invalid_argument(
              "cluster source: pair block grid mismatch");
        std::vector<double> &dest =
            (term.s == 0 && term.t == 1) ? tmp.s1s0 : tmp.s3s1;
        for (size_t z = 0; z < dest.size(); ++z)
          dest[z] += term.strength * (*term.block)[z];
      }
      const std::vector<double> pv =
          spec.orbitalL == 0
              ? buildClusterPairWavePotential(A, basis, tmp)
              : buildClusterLinearPairWavePotential(A, basis, tmp);
      for (size_t z = 0; z < Mfull.size(); ++z)
        Mfull[z] += pv[z];
    }
    if (!group.pairWaveTerms.empty()) {
      const NNTable &table = *group.pairWaveTerms.front().table;
      const std::vector<double> pv = buildClusterLinearPairWavePotential(
          A, basis, table, group.pairWaveTerms, 0);
      for (size_t z = 0; z < Mfull.size(); ++z)
        Mfull[z] += pv[z];
    }
    if (!group.manyBodyTerms.empty()) {
      Interaction gf = spec.force;
      gf.terms = group.manyBodyTerms;
      gf.nn.reset();
      gf.nnTable.clear();
      const std::vector<double> pv =
          buildClusterManyBodyPotential(A, basis, gf, spec.orbitalL);
      for (size_t z = 0; z < Mfull.size(); ++z)
        Mfull[z] += pv[z];
    }
    if (group.separablePair) {
      const std::vector<double> sel = clusterSeparablePairComponentMatrix(
          A, basis, *group.separablePair, spec.orbitalL, comp,
          "A=5,6 cluster perturbative driver");
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
          Mfull[(size_t)(comp * n + i) * Nfull + (size_t)(comp * n + j)] +=
              sel[(size_t)i * n + j];
    }
    return sliceComponent(Mfull, "perturbation operator");
  };
  auto addClusterTerms = [&](const std::vector<SectorOperatorGroup> &groups,
                             std::vector<SourceTerm> &terms) {
    for (const SectorOperatorGroup &group : groups) {
      if (group.pairTerms.empty() && group.pairWaveTerms.empty() &&
          group.manyBodyTerms.empty() && !group.separablePair)
        continue;
      std::vector<double> M = makePrimitiveMatrix(group);
      PrimitiveApply apply = [M, N](const std::vector<double> &c) {
        if ((int)c.size() != N)
          throw std::invalid_argument(
              "cluster source: ket coefficient size mismatch");
        std::vector<double> outv((size_t)N, 0.0);
        for (int r = 0; r < N; ++r) {
          double sum = 0.0;
          for (int col = 0; col < N; ++col)
            sum += M[(size_t)r * N + col] * c[(size_t)col];
          outv[(size_t)r] = sum;
        }
        return outv;
      };
      terms.push_back(
          {group.name, 0, 0, apply, group.operatorId, hBasis, hBasis});
    }
  };
  if (spec.stop == PerturbationStop::H0)
    return out;
  std::vector<SourceTerm> w1Terms, w2Terms;
  addClusterTerms(w1Groups, w1Terms);
  addClusterTerms(w2Groups, w2Terms);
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
    out.w2Direct = 0.0;
  }
  return out;
}

} // namespace

std::string perturbationStopName(PerturbationStop stop) {
  switch (stop) {
  case PerturbationStop::H0:
    return "H0";
  case PerturbationStop::W1:
    return "W1";
  case PerturbationStop::W2:
    return "W2";
  }
  throw std::logic_error("gausscode: unknown perturbation stop level");
}

PerturbationStop parsePerturbationStop(const std::string &text) {
  if (text == "H0" || text == "h0" || text == "0")
    return PerturbationStop::H0;
  if (text == "W1" || text == "w1" || text == "1")
    return PerturbationStop::W1;
  if (text == "W2" || text == "w2" || text == "2")
    return PerturbationStop::W2;
  throw std::invalid_argument(
      "perturbation stop level must be H0, W1 or W2, got '" + text + "'");
}

PerturbativeSystem buildPerturbativeSystem(const PerturbativeSectorSpec &spec) {
  if (spec.twoMT) {
    if (spec.particles != 3 && spec.particles != 4)
      throw std::invalid_argument(
          "buildPerturbativeSystem: twoMT is only supported for A=3,4");
    if (std::abs(*spec.twoMT) > spec.twoT ||
        ((spec.twoT - *spec.twoMT) % 2) != 0)
      throw std::invalid_argument(
          "buildPerturbativeSystem: invalid twoMT magnetic quantum number");
    if (spec.iterateTensor || spec.tables)
      throw std::invalid_argument(
          "buildPerturbativeSystem: twoMT supports the Stage A explicit path "
          "only");
  }
  if (spec.particles == 5 || spec.particles == 6) {
    PerturbativeSystem out = buildClusterSpinPerturbativeSystem(spec);
    out.stop = spec.stop;
    return out;
  }
  if (spec.iterateTensor) {
    PerturbativeSystem out = buildIteratedSystem(spec);
    out.stop = spec.stop;
    return out;
  }
  const int A = spec.particles;
  if (A < 2 || A > 4)
    throw std::invalid_argument("buildPerturbativeSystem: supports A=2..4");
  const int refL = (A == 3 || A == 4) ? spec.orbitalL : 0;
  if (refL < 0 || refL > 2)
    throw std::invalid_argument(
        "buildPerturbativeSystem: A=3,4 reference orbitalL must be 0, 1 or 2");
  if (A == 2 && spec.orbitalL != 0)
    throw std::invalid_argument(
        "buildPerturbativeSystem: A=2 channel path supports orbitalL=0 only");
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
  if (A != 2 && (int)spec.basis2.directions.size() != spec.basis2.shapes * d)
    throw std::invalid_argument(
        "buildPerturbativeSystem: L=2 basis requires directions");
  if (A == 2 && !spec.basis2.directions.empty() &&
      (int)spec.basis2.directions.size() != spec.basis2.shapes * d)
    throw std::invalid_argument(
        "buildPerturbativeSystem: A=2 basis directions size mismatch");
  if (A == 2 && !spec.force.terms.empty())
    throw std::invalid_argument(
        "buildPerturbativeSystem: A=2 has no 3NF/4NF terms in the force-set "
        "schema");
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
  out.stop = spec.stop;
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

  // Reference orbital sector and its insertion matrices (shared builder).
  // A=3,4 support L=0,1,2; A=2 keeps the S-wave channel path.
  out.referenceStates = buildReferenceSpace(spec, refL);
  out.twoMT = spec.twoMT;
  const int rank0 = out.referenceStates.rank;
  {
    const bool directMT = spec.twoMT.has_value();
    // The reference map lives in the highest-weight spin-isospin space;
    // direct M_T observables are linear combinations of the proton and
    // neutron projectors evaluated in that same space (Wigner-Eckart /
    // isospin symmetry), so the map and H0 stay untouched.
    const ExplicitSectorMatrices m0 =
        directMT
            ? buildExplicitSectorMatrices(A, spec.basis0, spec.twoS, spec.twoT,
                                          refL, spec.twoS, spec.twoT, true)
            : buildExplicitSectorMatrices(A, spec.basis0, spec.twoS, spec.twoT,
                                          refL);
    int protons = 0;
    if (directMT)
      protons = (A + *spec.twoMT) / 2;
    const bool haveLegacyProton = A == 3 && spec.twoT == 1;
    const bool haveDirectProton = directMT && protons >= 1;
    const bool haveProton = directMT ? haveDirectProton : haveLegacyProton;
    std::vector<std::vector<double>> ops = {m0.rho};
    if (haveDirectProton) {
      const int twoT = spec.twoT;
      const int twoMT = *spec.twoMT;
      double cPlus = 0.0, cMinus = 0.0;
      if (twoT == 0) {
        cPlus = 1.0 / (double)protons;
      } else {
        const double denom = (double)twoT * (double)(A + twoMT);
        cPlus = (double)(twoT + twoMT) / denom;
        cMinus = (double)(twoT - twoMT) / denom;
      }
      std::vector<double> protonPrim(m0.protonProjector.size(), 0.0);
      for (size_t k = 0; k < protonPrim.size(); ++k)
        protonPrim[k] =
            cPlus * m0.protonProjector[k] + cMinus * m0.neutronProjector[k];
      ops.push_back(std::move(protonPrim));
    } else if (!directMT && haveLegacyProton) {
      ops.push_back(m0.proton);
    }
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

  // Enlarged retained space: reference block then (for an L=0 reference
  // with tensor/pair-wave sources) the L=2 response channels.
  std::vector<RetainedBlock> blocks;
  RetainedBlock refBlock;
  refBlock.label = "L=" + std::to_string(refL);
  refBlock.map = out.referenceStates.map;
  refBlock.h0 = out.referenceStates.h0;
  blocks.push_back(refBlock);
  const SpinIsospinSpace refSpace = spinIsospinSpace(A, spec.twoS, spec.twoT);
  const int rowsRef = refSpace.dim * spec.basis0.shapes;

  // P6d-2: table groups. The W1/W2 pieces (tables->w1/w2, already the
  // W1-H0 / W2-W1 differences for cumulative sets) contribute pair and
  // tensor groups; in Stage A the H0 table's tensor blocks are perturbative
  // W1 sources (H0 carries only the S-wave H0 operator).
  std::vector<SectorOperatorGroup> w1Groups = spec.w1;
  std::vector<SectorOperatorGroup> w2Groups = spec.w2;
  bool anyTensor = false;
  if (tableDriven) {
    const TablePotentialSet &ts = *spec.tables;
    const std::string h0Label = ts.label[0].empty() ? "nn-h0" : ts.label[0];
    const std::string w1Label = ts.label[1].empty() ? "nn-w1" : ts.label[1];
    const std::string w2Label = ts.label[2].empty() ? "nn-w2" : ts.label[2];
    appendTableGroups(*ts.table[0], h0Label, "H0", false, true, w1Groups,
                      anyTensor);
    if (ts.w1)
      appendTableGroups(*ts.w1, w1Label, "W1", true, true, w1Groups, anyTensor);
    if (ts.w2)
      appendTableGroups(*ts.w2, w2Label, "W2", true, true, w2Groups, anyTensor);
  }
  if (spec.tableW1) {
    if (!spec.tableW1->table)
      throw std::invalid_argument(
          "buildPerturbativeSystem: W1 table source needs a table");
    if (spec.tableW1->pieces != TablePieces::Incremental)
      throw std::invalid_argument(
          "buildPerturbativeSystem: W1 table source must be incremental");
    const std::string label =
        spec.tableW1->label.empty() ? "table-w1" : spec.tableW1->label;
    appendTableGroups(*spec.tableW1->table, label, "W1", true, true, w1Groups,
                      anyTensor);
  }
  out.tensorMode = anyTensor ? "perturbative" : "none";
  out.dWaveProbability = refL == 2 ? 1.0 : 0.0;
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
      validateTensorTerms(group.pairWaveTerms, what);
      validateManyBodyTerms(group.manyBodyTerms, what);
      if (group.separablePair)
        validateSeparablePairForce(*group.separablePair);
      if (refL > 0) {
        if (!group.tensorTerms.empty() || !group.pairWaveTerms.empty())
          throw std::invalid_argument(
              std::string(what) +
              ": tensor/pair-wave W1 sources are not supported at "
              "reference L>0 (only L'=L central sources)");
        for (const ExplicitPairTerm &term : group.pairTerms)
          if (term.l != 0)
            throw std::invalid_argument(
                std::string(what) +
                ": reference L>0 supports only l=0 S-wave pair terms");
      }
      if (A == 2) {
        if (!group.tensorTerms.empty())
          throw std::invalid_argument(
              "A=2 first-cut capability: SD/tensor W1 contacts and table "
              "blocks are not supported (only 1S0/3S1 S-wave)");
        if (!group.pairWaveTerms.empty())
          throw std::invalid_argument(
              "A=2 first-cut capability: 3P0/1P1 W1 contacts and table "
              "blocks are not supported (only 1S0/3S1 S-wave)");
        if (!group.manyBodyTerms.empty())
          throw std::invalid_argument(
              "A=2 has no 3NF/4NF terms in the force-set schema");
        for (const ExplicitPairTerm &term : group.pairTerms)
          if (term.l != 0 ||
              !((term.s == 0 && term.t == 1) || (term.s == 1 && term.t == 0)))
            throw std::invalid_argument(
                "A=2 first-cut capability: only 1S0 (s=0,t=1) and 3S1 "
                "(s=1,t=0) S-wave pair terms are supported");
      }
    }
  };
  validateGroups(w1Groups, "buildPerturbativeSystem W1");
  validateGroups(w2Groups, "buildPerturbativeSystem W2");
  for (const SectorOperatorGroup &group : w2Groups)
    if (group.separablePair)
      throw std::invalid_argument(
          "buildPerturbativeSystem: separablePair source supports W1 only");
  for (const SectorOperatorGroup &group : w2Groups)
    out.w2DeferredTerms +=
        (int)group.tensorTerms.size() + (int)group.pairWaveTerms.size();

  // Validate the cheap response-space feasibility before the H0 early
  // return so unused W1 tensor terms are still rejected consistently.
  bool needTensor = false;
  for (const SectorOperatorGroup &group : w1Groups)
    if (!group.tensorTerms.empty() || !group.pairWaveTerms.empty())
      needTensor = true;
  std::vector<int> allowedSpins = allowedRank2Spins(A, spec.twoS);
  if (needTensor && allowedSpins.empty())
    throw std::invalid_argument(
        "buildPerturbativeSystem: reference spin has no rank-2 partner");

  // H0-only runs never use W1/W2 sources or response sectors; keep the
  // validated reference block alone instead of assembling unused operators.
  if (spec.stop == PerturbationStop::H0) {
    out.space = directSumRetained(blocks);
    out.referenceBlock = 0;
    out.reference = out.space.embed(0, out.referenceStates.vectors[0]);
    out.responseKets = 0;
    out.response.clear();
    return out;
  }

  // One shared set of rank-2 L=2 channel blocks: every W1 tensor group
  // attaches its sources to these blocks so groups interfere.
  struct L2Channel {
    int twoSp;
    int twoMSp;
    int c;
    int block;
    int colsL2;
  };
  std::vector<L2Channel> channels;
  if (needTensor) {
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
  auto pairApply = [&](const Basis &basis, const SpinIsospinSpace &space,
                       const NNTable &table,
                       const std::vector<ExplicitPairTerm> &terms) {
    std::vector<double> op;
    if (refL == 0)
      op = momentumExplicitPairOperator(A, basis, space, table, terms);
    else if (refL == 1)
      op = momentumExplicitLinearPairOperator(A, basis, space, table, terms, 0);
    else
      op = momentumExplicitQuadraticPairOperator(A, basis, space, table, terms,
                                                 0);
    const int N = space.dim * basis.shapes;
    return PrimitiveApply(
        [op = std::move(op), N](const std::vector<double> &c) {
          if ((int)c.size() != N)
            throw std::invalid_argument(
                "pair source: ket coefficient size mismatch");
          std::vector<double> out((size_t)N, 0.0);
          for (int r = 0; r < N; ++r) {
            double sum = 0.0;
            for (int col = 0; col < N; ++col)
              sum += op[(size_t)r * N + col] * c[(size_t)col];
            out[(size_t)r] = sum;
          }
          return out;
        });
  };
  auto addPairTerms = [&](const std::vector<SectorOperatorGroup> &groups,
                          std::vector<SourceTerm> &terms) {
    for (const SectorOperatorGroup &group : groups) {
      if (group.pairTerms.empty())
        continue;
      const NNTable &table = *group.pairTerms.front().table;
      const PrimitiveApply op =
          pairApply(basis0Phys, refSpace, table, group.pairTerms);
      terms.push_back(
          {group.name, 0, 0, op, group.operatorId, hBasis0, hBasis0});
    }
  };
  auto addSeparablePairTerms =
      [&](const std::vector<SectorOperatorGroup> &groups,
          std::vector<SourceTerm> &terms) {
        for (const SectorOperatorGroup &group : groups) {
          if (!group.separablePair)
            continue;
          const std::vector<double> M = explicitSeparablePairPotential(
              A, spec.basis0, spec.force.rangeFm, spec.twoS, spec.twoT, refL,
              *group.separablePair);
          if ((int)M.size() != rowsRef * rowsRef)
            throw std::logic_error(
                "buildPerturbativeSystem: separable pair source matrix size "
                "mismatch");
          PrimitiveApply apply = [M, rowsRef](const std::vector<double> &c) {
            if ((int)c.size() != rowsRef)
              throw std::invalid_argument(
                  "separable pair source: ket coefficient size mismatch");
            std::vector<double> outv((size_t)rowsRef, 0.0);
            for (int r = 0; r < rowsRef; ++r) {
              double sum = 0.0;
              for (int col = 0; col < rowsRef; ++col)
                sum += M[(size_t)r * rowsRef + col] * c[(size_t)col];
              outv[(size_t)r] = sum;
            }
            return outv;
          };
          terms.push_back(
              {group.name, 0, 0, apply, group.operatorId, hBasis0, hBasis0});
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
            kernel, basis0Phys, refSpace, basis2Phys, ketSpace, ch.c);
        terms.push_back({group.name, ch.block, 0,
                         transposedPrimitiveApply(apply, rowsRef, ch.colsL2),
                         group.operatorId, hBasis2, hBasis0});
      }
    }
  };
  auto addPairWaveTerms = [&](const std::vector<SectorOperatorGroup> &groups,
                              std::vector<SourceTerm> &terms) {
    for (const SectorOperatorGroup &group : groups) {
      if (group.pairWaveTerms.empty())
        continue;
      const NNTable &table = *group.pairWaveTerms.front().table;
      for (const L2Channel &ch : channels) {
        const SpinIsospinSpace ketSpace =
            spinIsospinSpace(A, ch.twoSp, spec.twoT, ch.twoMSp, spec.twoT);
        const std::vector<double> M = explicitPairWavePrimitiveQuadratic(
            A, basis0Phys, refSpace, basis2Phys, ketSpace, table,
            group.pairWaveTerms, ch.c);
        const int rows = rowsRef, cols = ch.colsL2;
        PrimitiveApply apply = [M, rows, cols](const std::vector<double> &c) {
          if ((int)c.size() != cols)
            throw std::invalid_argument(
                "pair-wave source: ket coefficient size mismatch");
          std::vector<double> out((size_t)rows, 0.0);
          for (int r = 0; r < rows; ++r) {
            double sum = 0.0;
            for (int col = 0; col < cols; ++col)
              sum += M[(size_t)r * cols + col] * c[(size_t)col];
            out[(size_t)r] = sum;
          }
          return out;
        };
        terms.push_back({group.name, ch.block, 0,
                         transposedPrimitiveApply(apply, rowsRef, ch.colsL2),
                         group.operatorId, hBasis2, hBasis0});
      }
    }
  };
  auto addManyBodyTerms = [&](const std::vector<SectorOperatorGroup> &groups,
                              std::vector<SourceTerm> &terms) {
    for (const SectorOperatorGroup &group : groups) {
      if (group.manyBodyTerms.empty())
        continue;
      // The scalar projector preserves L and spin, so W1/W2 acting on the
      // pure-L reference has support only on the reference block.
      const std::vector<double> M = explicitSectorManyBodyOperator(
          A, spec.basis0, group.manyBodyTerms, spec.force.rangeFm, spec.twoS,
          spec.twoT, refL);
      if ((int)M.size() != rowsRef * rowsRef)
        throw std::logic_error(
            "buildPerturbativeSystem: many-body source matrix size mismatch");
      PrimitiveApply apply = [M, rowsRef](const std::vector<double> &c) {
        if ((int)c.size() != rowsRef)
          throw std::invalid_argument(
              "many-body source: ket coefficient size mismatch");
        std::vector<double> out((size_t)rowsRef, 0.0);
        for (int r = 0; r < rowsRef; ++r) {
          double sum = 0.0;
          for (int col = 0; col < rowsRef; ++col)
            sum += M[(size_t)r * rowsRef + col] * c[(size_t)col];
          out[(size_t)r] = sum;
        }
        return out;
      };
      terms.push_back(
          {group.name, 0, 0, apply, group.operatorId, hBasis0, hBasis0});
    }
  };
  addPairTerms(w1Groups, w1Terms);
  addPairTerms(w2Groups, w2Terms);
  addSeparablePairTerms(w1Groups, w1Terms);
  addTensorTerms(w1Groups, w1Terms);
  addPairWaveTerms(w1Groups, w1Terms);
  addManyBodyTerms(w1Groups, w1Terms);
  addManyBodyTerms(w2Groups, w2Terms);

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

ReferenceGroup buildReferenceGroup(const PerturbativeSectorSpec &spec) {
  if (!spec.iterateTensor)
    throw std::invalid_argument(
        "buildReferenceGroup: requires iterateTensor=true (Stage B)");
  if (spec.particles == 5 || spec.particles == 6) {
    PerturbativeSystem out = buildClusterStageBSystem(spec);
    ReferenceGroup group;
    group.particles = out.particles;
    const int dim = out.space.dim;
    group.groundEnergy =
        quadForm(out.space.h0, dim, out.reference, out.reference);
    group.gap = certifyDenseGroundState(out.space, out.reference);
    group.dWaveProbability = out.dWaveProbability;
    double rho0 = 0.0;
    for (int b = 0; b < out.space.blockCount; ++b) {
      const int begin = out.space.offsets[(size_t)b];
      const int rank = out.space.offsets[(size_t)b + 1] - begin;
      std::vector<double> z((size_t)rank);
      for (int i = 0; i < rank; ++i)
        z[(size_t)i] = out.reference[(size_t)(begin + i)];
      rho0 += quadForm(out.rhoBlocks[(size_t)b], rank, z, z);
    }
    const double R2 = out.rangeFm * out.rangeFm;
    group.matterRadiusFm = std::sqrt(
        std::max(0.0, R2 * rho0 / static_cast<double>(out.particles)));
    group.referenceBlocks = out.referenceBlocks;
    group.space = out.space;
    group.eigenvalues = retainedEigenSystem(out.space.h0, dim).values;
    group.reference = out.reference;
    group.response = out.response;
    group.responseKets = out.responseKets;
    return group;
  }
  StageBReferenceData data = buildStageBReferenceData(spec);
  ReferenceGroup group;
  group.particles = data.out.particles;
  const int dim = data.out.space.dim;
  group.groundEnergy =
      quadForm(data.out.space.h0, dim, data.out.reference, data.out.reference);
  group.gap = certifyDenseGroundState(data.out.space, data.out.reference);
  group.dWaveProbability = data.out.dWaveProbability;
  group.matterRadiusFm = data.matterRadiusFm;
  group.referenceBlocks = data.out.referenceBlocks;
  group.space = data.out.space;
  group.eigenvalues = data.eigenvalues;
  group.reference = data.out.reference;
  group.response = data.out.response;
  group.responseKets = data.out.responseKets;
  return group;
}

PerturbativeLevel
solvePerturbativeSystemWithResponse(const PerturbativeSystem &system,
                                    const std::vector<double> &response,
                                    int responseKets) {
  if (system.particles < 2 || system.particles > 6)
    throw std::invalid_argument("solvePerturbativeSystem: supports A=2..6");
  const int blockCount = system.space.blockCount;
  if (system.referenceStates.rank < 1 ||
      (int)system.reference.size() != system.space.dim ||
      (int)system.rhoRetained.size() !=
          system.referenceStates.rank * system.referenceStates.rank ||
      (int)system.space.offsets.size() != blockCount + 1)
    throw std::invalid_argument(
        "solvePerturbativeSystem: malformed perturbative system");
  if (!system.rhoBlocks.empty()) {
    if ((int)system.rhoBlocks.size() != blockCount)
      throw std::invalid_argument(
          "solvePerturbativeSystem: rho block count mismatch");
    for (int b = 0; b < blockCount; ++b) {
      const int rank =
          system.space.offsets[(size_t)b + 1] - system.space.offsets[(size_t)b];
      if ((int)system.rhoBlocks[(size_t)b].size() != rank * rank)
        throw std::invalid_argument(
            "solvePerturbativeSystem: rho block matrix size mismatch");
    }
  }
  if (!system.protonBlocks.empty()) {
    if ((int)system.protonBlocks.size() != blockCount)
      throw std::invalid_argument(
          "solvePerturbativeSystem: proton block count mismatch");
    for (int b = 0; b < blockCount; ++b) {
      const int rank =
          system.space.offsets[(size_t)b + 1] - system.space.offsets[(size_t)b];
      if ((int)system.protonBlocks[(size_t)b].size() != rank * rank)
        throw std::invalid_argument(
            "solvePerturbativeSystem: proton block matrix size mismatch");
    }
  }
  if (responseKets < 0 ||
      (int)response.size() != system.space.dim * responseKets)
    throw std::invalid_argument(
        "solvePerturbativeSystemWithResponse: response size mismatch");
  PerturbationResult pt;
  switch (system.stop) {
  case PerturbationStop::H0: {
    // Reference only: E0, reference residual/stationarity and the reference
    // radii; no W1 source evaluation and no response solve. psi1 stays a
    // zero vector so the radius code below yields delta r = 0.
    const int dim = system.space.dim;
    std::vector<double> h0Ref((size_t)dim, 0.0);
    for (int i = 0; i < dim; ++i) {
      double sum = 0.0;
      for (int j = 0; j < dim; ++j)
        sum += system.space.h0[(size_t)i * dim + (size_t)j] *
               system.reference[(size_t)j];
      h0Ref[(size_t)i] = sum;
    }
    for (int i = 0; i < dim; ++i)
      pt.e0 += system.reference[(size_t)i] * h0Ref[(size_t)i];
    double res2 = 0.0;
    for (int i = 0; i < dim; ++i) {
      const double r = h0Ref[(size_t)i] - pt.e0 * system.reference[(size_t)i];
      res2 += r * r;
    }
    pt.referenceResidual = std::sqrt(res2);
    double h0Norm2 = 0.0;
    for (double value : h0Ref)
      h0Norm2 += value * value;
    pt.stationary =
        pt.referenceResidual <= system.ptOptions.stationarityTolerance *
                                    std::max(1.0, std::sqrt(h0Norm2));
    if (!pt.stationary && system.ptOptions.requireStationary)
      throw std::runtime_error(
          "perturbation: reference is not an eigenstate of H0 in the "
          "retained space (residual " +
          std::to_string(pt.referenceResidual) + " MeV)");
    pt.e0PlusE1 = pt.e0;
    pt.cumulative = pt.e0;
    pt.psi1.assign((size_t)dim, 0.0);
    break;
  }
  case PerturbationStop::W1:
  case PerturbationStop::W2:
    pt = perturbSecondOrder(system.space, system.reference, system.w1.sources,
                            response, responseKets, system.w2Direct,
                            system.ptOptions);
    if (system.stop == PerturbationStop::W1) {
      // Stop after the first-order W1 correction: keep E1, psi1, the
      // source overlap split and the first-order radii; zero all
      // second-order terms (direct W2 and iterated W1).
      pt.e2Direct = 0.0;
      pt.e2Iter = 0.0;
      pt.e2 = 0.0;
      pt.cumulative = pt.e0PlusE1;
      pt.hasW2 = false;
      std::fill(pt.sourceSplit.begin(), pt.sourceSplit.end(), 0.0);
    }
    break;
  default:
    throw std::invalid_argument(
        "solvePerturbativeSystem: invalid perturbation stop level");
  }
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
  if (system.referenceBlocks > 1 && lv.certifiedGap == 0.0)
    lv.certifiedGap = certifyDenseGroundState(system.space, system.reference);
  lv.sourceNames = pt.sourceNames;
  lv.sourceSplit = pt.sourceSplit;
  lv.dWaveProbability = system.dWaveProbability;
  lv.referenceBlocks = system.referenceBlocks;
  if (system.stop == PerturbationStop::W2) {
    lv.w2SourceNames = system.w2SourceNames;
    lv.w2DirectSplit = system.w2DirectSplit;
  }

  // Radii: r_m = sqrt(<rho^2>/A), delta r = delta <r^2> / (2 r). Stage A
  // uses block 0 only; Stage B sums the block-local insertion matrices over
  // every reference block.
  const int rank0 = system.referenceStates.rank;
  const double A = (double)system.particles;
  const double R2 = system.rangeFm * system.rangeFm;
  const bool haveProton = !system.protonRetained.empty() ||
                          (system.particles == 3 && system.twoT == 1);
  const bool protonFromMatter =
      (system.particles == 4 && system.twoT == 0) || system.particles == 2;
  double rho0 = 0.0, rho1 = 0.0;
  std::vector<double> z, psi0;
  if (!system.rhoBlocks.empty()) {
    for (int b = 0; b < blockCount; ++b) {
      const int begin = system.space.offsets[(size_t)b];
      const int rank = system.space.offsets[(size_t)b + 1] - begin;
      std::vector<double> zb((size_t)rank), psib((size_t)rank);
      for (int i = 0; i < rank; ++i) {
        zb[(size_t)i] = system.reference[(size_t)(begin + i)];
        psib[(size_t)i] = pt.psi1[(size_t)(begin + i)];
      }
      rho0 += quadForm(system.rhoBlocks[(size_t)b], rank, zb, zb);
      rho1 += 2.0 * quadForm(system.rhoBlocks[(size_t)b], rank, zb, psib);
    }
  } else {
    z.assign((size_t)rank0, 0.0);
    psi0.assign((size_t)rank0, 0.0);
    for (int i = 0; i < rank0; ++i) {
      z[(size_t)i] = system.reference[(size_t)i];
      psi0[(size_t)i] = pt.psi1[(size_t)i];
    }
    rho0 = quadForm(system.rhoRetained, rank0, z, z);
    rho1 = 2.0 * quadForm(system.rhoRetained, rank0, z, psi0);
  }
  if (!(rho0 > 0.0) || !std::isfinite(rho0))
    throw std::invalid_argument(
        "solvePerturbativeSystem: Pauli-forbidden or zero-norm explicit "
        "sector (non-positive matter radius)");
  lv.matterRadius = radiusCorrection(R2 * rho0 / A, R2 * rho1 / A);
  if (haveProton) {
    double p0 = 0.0, p1 = 0.0;
    if (!system.protonBlocks.empty()) {
      for (int b = 0; b < blockCount; ++b) {
        const int begin = system.space.offsets[(size_t)b];
        const int rank = system.space.offsets[(size_t)b + 1] - begin;
        std::vector<double> zb((size_t)rank), psib((size_t)rank);
        for (int i = 0; i < rank; ++i) {
          zb[(size_t)i] = system.reference[(size_t)(begin + i)];
          psib[(size_t)i] = pt.psi1[(size_t)(begin + i)];
        }
        p0 += quadForm(system.protonBlocks[(size_t)b], rank, zb, zb);
        p1 += 2.0 * quadForm(system.protonBlocks[(size_t)b], rank, zb, psib);
      }
    } else {
      if ((int)system.protonRetained.size() != rank0 * rank0)
        throw std::invalid_argument(
            "solvePerturbativeSystem: missing proton insertion");
      p0 = quadForm(system.protonRetained, rank0, z, z);
      p1 = 2.0 * quadForm(system.protonRetained, rank0, z, psi0);
    }
    lv.pointProtonRadius = radiusCorrection(R2 * p0, R2 * p1);
  } else if (protonFromMatter) {
    lv.pointProtonRadius = lv.matterRadius;
  }
  if (lv.pointProtonRadius) {
    const int protons =
        system.twoMT
            ? (system.particles + *system.twoMT) / 2
            : ((system.particles == 2 || system.particles == 3) ? 1 : 2);
    const int neutrons = system.particles - protons;
    if (protons >= 1) {
      const double rpp0 = lv.pointProtonRadius->r;
      const double rch0 =
          oneBodyChargeRadius(rpp0, protons, neutrons, system.physConst);
      lv.chargeRadius =
          RadiusValue{rch0, (rpp0 / rch0) * lv.pointProtonRadius->delta};
    }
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
