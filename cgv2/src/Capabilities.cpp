// CG-v2 F2: per-system/mode force-set capability validation. The operator
// backend remains cgv1; this module only checks whether a schema-valid
// ResolvedForceSet is supported by the current capability snapshot.
#include "cgv2/Capabilities.h"

#include <cstdlib>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Momentum.h"
#include "gausscode/TablePotential.h"

namespace cgv2 {

namespace {

std::string withParticles(int particles, const std::string &message) {
  return "cgv2 capability: A=" + std::to_string(particles) + " " + message;
}

bool present(const std::vector<double> &block) { return !block.empty(); }

void validateW1Table(const gausscode::NNTable &table, int particles,
                     int orbitalL, const std::string &clusterChannel) {
  const bool sdResponse =
      (particles == 5 || particles == 6) && clusterChannel == "SD";
  const bool explicitL0Only =
      (particles == 3 || particles == 4) && orbitalL > 0;
  const bool l0Only =
      particles == 2 || explicitL0Only ||
      ((particles == 5 || particles == 6) && !sdResponse && orbitalL == 0);
  auto reject = [&](const std::string &name) {
    throw std::invalid_argument(withParticles(
        particles, "W1 table block '" + name +
                       "' is not supported in this system/channel mode"));
  };
  auto allowNamed = [&](const std::string &name) {
    if (particles == 2 || l0Only)
      return name == "1S0" || name == "3S1";
    if (sdResponse)
      return name == "1S0" || name == "3S1" || name == "SD" || name == "DS" ||
             name == "D3D1";
    return true; // A=3,4 and A=5 P allow all valid named blocks.
  };
  auto checkNamed = [&](const std::vector<double> &block,
                        const std::string &name) {
    if (present(block) && !allowNamed(name))
      reject(name);
  };
  checkNamed(table.s1s0, "1S0");
  checkNamed(table.s3s1, "3S1");
  checkNamed(table.sd, "SD");
  checkNamed(table.ds, "DS");
  checkNamed(table.d3d1, "D3D1");
  checkNamed(table.p30, "3P0");

  for (size_t l = 0; l < table.scalar.size(); ++l) {
    if (!present(table.scalar[l]))
      continue;
    const std::string name = "scalar:" + std::to_string(l);
    if (particles == 2 || l0Only)
      reject(name);
    if (l > 6)
      reject(name);
    if (sdResponse && l != 0 && l != 2)
      reject(name);
  }

  for (const gausscode::PWBlock &block : table.pw) {
    if (!present(block.values))
      continue;
    const std::string name =
        "pw:" + std::to_string(block.lp) + "," + std::to_string(block.l) + "," +
        std::to_string(block.s) + "," + std::to_string(block.j) + "," +
        std::to_string(block.t);
    if (particles == 2 || l0Only)
      reject(name);
    const bool validQuantumNumbers =
        block.lp >= 0 && block.l >= 0 && block.lp <= 6 && block.l <= 6 &&
        block.s >= 0 && block.s <= 1 && block.j >= 0 && block.t >= 0 &&
        block.t <= 1 && block.j >= std::abs(block.lp - block.s) &&
        block.j <= block.lp + block.s &&
        block.j >= std::abs(block.l - block.s) &&
        block.j <= block.l + block.s &&
        ((block.lp + block.s + block.t) % 2) == 1 &&
        ((block.l + block.s + block.t) % 2) == 1;
    if (!validQuantumNumbers)
      reject(name);
    if (sdResponse) {
      const bool involvesL0OrL2 =
          block.lp == 0 || block.l == 0 || block.lp == 2 || block.l == 2;
      if (!involvesL0OrL2)
        reject(name);
    }
  }
}

} // namespace

void validateForceSetCapabilities(const ResolvedForceSet &spec,
                                  const SystemContext &context) {
  validateForceSetSchema(spec);
  const int particles = context.particles;
  if (particles < 2 || particles > 6)
    throw std::invalid_argument(
        "cgv2 capability: force-set driver supports A=2..6");

  if (particles == 5) {
    if (!context.clusterChannel.empty()) {
      if (context.clusterChannel != "SD")
        throw std::invalid_argument(
            withParticles(particles, "cluster channel must be SD or empty"));
    } else if (context.orbitalL != 0 && context.orbitalL != 1) {
      throw std::invalid_argument(
          withParticles(particles, "supports orbitalL 0 (S) or 1 (P)"));
    }
  } else if (particles == 6) {
    if (context.orbitalL != 0)
      throw std::invalid_argument(
          withParticles(particles, "supports L=0 (default or SD response)"));
    if (!context.clusterChannel.empty() && context.clusterChannel != "SD")
      throw std::invalid_argument(
          withParticles(particles, "cluster channel must be SD or empty"));
  } else if (particles == 2) {
    if (context.orbitalL != 0)
      throw std::invalid_argument(
          withParticles(particles, "deuteron channel path uses orbitalL=0"));
    if (!context.clusterChannel.empty())
      throw std::invalid_argument(
          withParticles(particles, "explicit sectors have no cluster channel"));
  } else {
    // A=3,4 explicit reference sectors support L=0,1 or 2; L>0 is
    // restricted to central S-wave sources (validated in the table and
    // perturbative driver checks).
    if (context.orbitalL < 0 || context.orbitalL > 2)
      throw std::invalid_argument(withParticles(
          particles, "explicit sectors support orbitalL 0, 1 or 2"));
    if (!context.clusterChannel.empty())
      throw std::invalid_argument(
          withParticles(particles, "explicit sectors have no cluster channel"));
  }

  bool haveOneS0 = false;
  bool haveThreeS1 = false;
  for (const ContactTerm &contact : spec.contacts) {
    if (contact.channel == ContactChannel::OneS0)
      haveOneS0 = true;
    else if (contact.channel == ContactChannel::ThreeS1)
      haveThreeS1 = true;
  }
  if (!haveOneS0 || !haveThreeS1)
    throw std::invalid_argument(withParticles(
        particles,
        "requires one 1S0 and one 3S1 W1 DerivativeContact for every mode"));

  if (particles == 2 &&
      (spec.h0ThreeNf || spec.h0FourNf || spec.w1ThreeNf || spec.w1FourNf))
    throw std::invalid_argument(
        "cgv2 capability: A=2 has no 3NF/4NF terms in the current capability");

  if (spec.set == ForceSet::Set1) {
    if (!spec.w1Table || !spec.w1Table->table)
      throw std::invalid_argument(
          "cgv2 capability: Set 1 needs one W1 NNTablePotential table");
    validateW1Table(*spec.w1Table->table, particles, context.orbitalL,
                    context.clusterChannel);
  }
}

OperatorCharacter operatorCharacter(const PairTerm &) {
  return OperatorCharacter{};
}

OperatorCharacter operatorCharacter(const ManyBodyTerm &) {
  return OperatorCharacter{};
}

OperatorCharacter operatorCharacter(const ContactTerm &) {
  return OperatorCharacter{};
}

OperatorCharacter operatorCharacter(const TableTerm &table) {
  OperatorCharacter out;
  if (!table.table)
    return out;
  const gausscode::NNTable &t = *table.table;
  // NN tables contain isospin-conserving t=0/1 channel blocks and no
  // charge-dependent blocks, so the isospin character stays scalar.
  // Parity follows the orbital labels of every present block; an odd-
  // parity block (3P0 or odd-l scalar/pw) must not report Even.
  bool separatesLS = true;
  bool seenParity = false;
  bool mixedParity = false;
  ParityCharacter parity = ParityCharacter::Even;
  auto addBlock = [&](int lp, int l) {
    if ((lp & 1) != (l & 1)) {
      mixedParity = true;
      return;
    }
    const ParityCharacter p =
        (l & 1) ? ParityCharacter::Odd : ParityCharacter::Even;
    if (!seenParity) {
      parity = p;
      seenParity = true;
    } else if (parity != p) {
      mixedParity = true;
    }
  };
  if (present(t.s1s0)) {
    addBlock(0, 0);
  }
  if (present(t.s3s1)) {
    addBlock(0, 0);
  }
  if (present(t.sd) || present(t.ds) || present(t.d3d1)) {
    addBlock(0, 2);
    separatesLS = false;
  }
  if (present(t.p30)) {
    addBlock(1, 1);
    separatesLS = false;
  }
  for (size_t l = 0; l < t.scalar.size(); ++l)
    if (present(t.scalar[l])) {
      addBlock((int)l, (int)l);
      separatesLS = false;
    }
  for (const gausscode::PWBlock &block : t.pw)
    if (present(block.values)) {
      addBlock(block.lp, block.l);
      separatesLS = false;
    }
  if (mixedParity)
    out.parity = ParityCharacter::Mixed;
  else if (seenParity)
    out.parity = parity;
  out.separatesLS = separatesLS;
  return out;
}

OperatorCharacter forceSetCharacter(const ResolvedForceSet &spec) {
  OperatorCharacter out;
  bool seenParity = false;
  auto combine = [&](const OperatorCharacter &c) {
    if (c.rotation != RotationalCharacter::Scalar)
      out.rotation = RotationalCharacter::NonScalar;
    if (!seenParity) {
      out.parity = c.parity;
      seenParity = true;
    } else if (out.parity != c.parity) {
      out.parity = ParityCharacter::Mixed;
    }
    if (c.isospin == IsospinCharacter::Breaking ||
        (c.isospin == IsospinCharacter::TzConserving &&
         out.isospin == IsospinCharacter::Scalar))
      out.isospin = c.isospin;
    out.permutationSymmetric =
        out.permutationSymmetric && c.permutationSymmetric;
    out.separatesLS = out.separatesLS && c.separatesLS;
  };
  combine(operatorCharacter(spec.h0Pair));
  if (spec.h0ThreeNf)
    combine(operatorCharacter(*spec.h0ThreeNf));
  if (spec.h0FourNf)
    combine(operatorCharacter(*spec.h0FourNf));
  combine(operatorCharacter(spec.w1Pair));
  if (spec.w1ThreeNf)
    combine(operatorCharacter(*spec.w1ThreeNf));
  if (spec.w1FourNf)
    combine(operatorCharacter(*spec.w1FourNf));
  for (const ContactTerm &contact : spec.contacts)
    combine(operatorCharacter(contact));
  if (spec.w1Table)
    combine(operatorCharacter(*spec.w1Table));
  return out;
}

ObservableCharacter observableCharacter(ObservableKind kind) {
  return ObservableCharacter{kind, IsospinCharacter::TzConserving, true};
}

TableProvenance tableProvenance(const ResolvedForceSet &spec,
                                const SystemContext &context) {
  validateForceSetSchema(spec);
  TableProvenance out;
  out.consumedBlocks = "none";
  out.ignoredBlocks = "none";
  if (spec.set != ForceSet::Set1 || !spec.w1Table || !spec.w1Table->table)
    return out;
  // Force-set Set 1 is always incremental (no cumulative-table state in the
  // cgv2 schema). Coverage follows the cgv1 force-set rule: A=2, A=5/6 S and
  // the A=5 P reference consume only the S-wave blocks; other modes use the
  // full explicit-sector coverage.
  out.pieces = "incremental";
  out.w1TableSha256 = w1TableFingerprint(spec);
  const bool explicitL0Only =
      (context.particles == 3 || context.particles == 4) &&
      context.orbitalL > 0;
  const bool l0Only = context.particles == 2 || explicitL0Only ||
                      ((context.particles == 5 || context.particles == 6) &&
                       context.clusterChannel.empty() &&
                       !(context.particles == 5 && context.orbitalL == 1));
  const gausscode::TableCoverage coverage =
      gausscode::tableCoverage(*spec.w1Table->table, l0Only ? 1 : 0);
  out.consumedBlocks = coverage.consumedText();
  out.ignoredBlocks = coverage.ignoredText();
  return out;
}

std::string quantumContextRecord(const QuantumContext &context) {
  std::ostringstream os;
  os << "particles=" << context.particles << ";orbitalL=" << context.orbitalL
     << ";clusterChannel="
     << (context.clusterChannel.empty() ? "none" : context.clusterChannel)
     << ";twoMT="
     << (context.twoMT ? std::to_string(*context.twoMT) : std::string("none"))
     << ";clusterComponent="
     << (context.clusterComponent ? std::to_string(*context.clusterComponent)
                                  : std::string("none"));
  return os.str();
}

BackendCapabilities cgv1BackendCapabilities() {
  return BackendCapabilities{true, true, true};
}

SystemContext systemContext(const QuantumContext &context) {
  return SystemContext{context.particles, context.orbitalL,
                       context.clusterChannel};
}

CapabilityResult checkStateExportCapability(const BackendCapabilities &caps) {
  if (!caps.supportsStateExport)
    return CapabilityResult{
        false, "cgv2 capability: backend does not support state export"};
  return CapabilityResult{true, ""};
}

CapabilityResult checkForceSetContext(const ResolvedForceSet &spec,
                                      const QuantumContext &context, int twoT,
                                      const BackendCapabilities &caps) {
  try {
    validateForceSetCapabilities(spec, systemContext(context));
  } catch (const std::invalid_argument &e) {
    return CapabilityResult{false, e.what()};
  }
  if (context.twoMT) {
    // The physical M_T combination assumes an isospin-scalar force set
    // (charge symmetry); every schema-valid Set 0/1/2 contribution is
    // isospin-scalar today (forceSetCharacter(...).isospin == Scalar is
    // asserted by TestCgv2Capabilities). A future Tz-conserving term kind
    // would need an explicit rejection here.
    if (context.particles == 2 || context.particles == 5 ||
        context.particles == 6)
      return CapabilityResult{false,
                              "cgv2 capability: twoMT is not valid for A=" +
                                  std::to_string(context.particles)};
    if (twoT < 0 || std::abs(*context.twoMT) > twoT ||
        ((twoT - *context.twoMT) % 2) != 0)
      return CapabilityResult{
          false, "cgv2 capability: invalid twoMT magnetic quantum number"};
    if (!caps.supportsExplicitMT)
      return CapabilityResult{
          false, "cgv2 capability: cgv1 backend does not support explicit "
                 "twoMT"};
  }
  if (context.particles == 5 || context.particles == 6) {
    if (!context.clusterComponent)
      return CapabilityResult{false,
                              "cgv2 capability: A=5,6 requires an explicit "
                              "clusterComponent"};
    const int nint = context.particles == 5 ? 4 : 6;
    if (*context.clusterComponent < 0 || *context.clusterComponent >= nint)
      return CapabilityResult{
          false, "cgv2 capability: invalid clusterComponent for A=" +
                     std::to_string(context.particles)};
    if (!caps.supportsClusterComponent)
      return CapabilityResult{
          false, "cgv2 capability: backend does not support explicit cluster "
                 "component"};
  } else if (context.clusterComponent) {
    return CapabilityResult{
        false, "cgv2 capability: clusterComponent is only valid for A=5,6"};
  }
  return CapabilityResult{true, ""};
}

} // namespace cgv2
