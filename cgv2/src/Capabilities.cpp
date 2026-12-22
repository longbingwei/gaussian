// CG-v2 F2: per-system/mode force-set capability validation. The operator
// backend remains cgv1; this module only checks whether a schema-valid
// ResolvedForceSet is supported by the current capability snapshot.
#include "cgv2/Capabilities.h"

#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

#include "gausscode/Momentum.h"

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
  const bool l0Only = particles == 2 || ((particles == 5 || particles == 6) &&
                                         !sdResponse && orbitalL == 0);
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

} // namespace cgv2
