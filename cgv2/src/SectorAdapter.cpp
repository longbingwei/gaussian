// CG-v2 F3 adapter: ResolvedForceSet + QuantumContext -> cgv1
// PerturbativeSectorSpec through the neutral ForceSetMaterialize seam.
#include "cgv2/SectorAdapter.h"

#include <stdexcept>
#include <utility>

namespace cgv2 {

gausscode::ForceSetMaterialization
forceSetMaterialization(const ResolvedForceSet &spec) {
  gausscode::ForceSetMaterialization out;
  switch (spec.set) {
  case ForceSet::Set0:
    out.set = gausscode::ForceSetMaterialKind::Set0;
    break;
  case ForceSet::Set1:
    out.set = gausscode::ForceSetMaterialKind::Set1;
    break;
  case ForceSet::Set2:
    out.set = gausscode::ForceSetMaterialKind::Set2;
    break;
  }
  auto pair = [](const PairTerm &p) {
    return gausscode::ForceSetPairMaterial{p.label,
                                           p.value.singlet,
                                           p.value.triplet,
                                           p.value.singletRangeFm,
                                           p.value.tripletRangeFm,
                                           p.regulator,
                                           p.source};
  };
  auto body = [](const ManyBodyTerm &m) {
    return gausscode::ForceSetManyBodyMaterial{
        m.label, m.bodyRank, m.kappaFm2, m.strength, m.regulator, m.source};
  };
  out.h0Pair = pair(spec.h0Pair);
  if (spec.h0ThreeNf)
    out.h0ManyBody.push_back(body(*spec.h0ThreeNf));
  if (spec.h0FourNf)
    out.h0ManyBody.push_back(body(*spec.h0FourNf));
  out.w1Pair = pair(spec.w1Pair);
  if (spec.w1ThreeNf)
    out.w1ManyBody.push_back(body(*spec.w1ThreeNf));
  if (spec.w1FourNf)
    out.w1ManyBody.push_back(body(*spec.w1FourNf));
  for (const ContactTerm &contact : spec.contacts) {
    out.w1Contacts.push_back(
        {contact.label, contactChannelName(contact.channel), contact.strength,
         contact.table, contact.regulator, contact.source});
  }
  if (spec.w1Table) {
    out.w1Table = gausscode::ForceSetTableMaterial{
        spec.w1Table->label, spec.w1Table->table, spec.w1Table->regulator,
        spec.w1Table->source};
  }
  return out;
}

CapabilityResult
checkAdapterCapability(const ResolvedForceSet &spec,
                       const QuantumContext &context,
                       const gausscode::PerturbativeSectorSpec &base,
                       const BackendCapabilities &caps) {
  if (context.particles != base.particles)
    return CapabilityResult{
        false, "cgv2 capability: context particles do not match the base run "
               "configuration"};
  if (base.iterateTensor)
    return CapabilityResult{
        false, "cgv2 capability: Stage B iterateTensor is not supported by "
               "the Set 0/1/2 adapter"};
  // Force-set Set 0/1/2 has no table-driven H0 or base-force NN table;
  // preserving either would contaminate the perturbation assembly.
  if (base.tables)
    return CapabilityResult{
        false, "cgv2 capability: base run tables are not supported by the "
               "Set 0/1/2 adapter"};
  if (base.force.nn || !base.force.nnTable.empty())
    return CapabilityResult{
        false, "cgv2 capability: base run NN table is not supported by the "
               "Set 0/1/2 adapter"};
  if (base.force.separablePair)
    return CapabilityResult{
        false, "cgv2 capability: base run separable pair is not supported by "
               "the Set 0/1/2 adapter"};
  if ((context.particles == 3 || context.particles == 4) &&
      context.orbitalL > 0) {
    const gausscode::Basis &basis = base.basis0;
    if ((int)basis.directions.size() != basis.shapes * basis.dim)
      return CapabilityResult{
          false,
          "cgv2 capability: A=3,4 L>0 reference basis requires directions"};
    for (int i = 0; i < basis.shapes; ++i) {
      double norm2 = 0.0;
      for (int k = 0; k < basis.dim; ++k) {
        const double v = basis.directions[(size_t)i * basis.dim + k];
        norm2 += v * v;
      }
      if (!(norm2 > 0.0))
        return CapabilityResult{
            false,
            "cgv2 capability: A=3,4 L>0 reference basis requires nonzero "
            "directions"};
    }
  }
  return checkForceSetContext(spec, context, base.twoT, caps);
}

gausscode::PerturbativeSectorSpec
adaptForceSet(const ResolvedForceSet &spec, const QuantumContext &context,
              gausscode::PerturbativeSectorSpec base,
              const BackendCapabilities &caps) {
  const CapabilityResult result =
      checkAdapterCapability(spec, context, base, caps);
  if (!result.ok)
    throw std::invalid_argument(result.message);
  gausscode::ForceSetMaterialization material = forceSetMaterialization(spec);
  base.orbitalL = context.orbitalL;
  base.clusterChannel = context.clusterChannel;
  if (context.clusterComponent)
    base.clusterComponent = *context.clusterComponent;
  // The adapter is authoritative over a preseeded base.twoMT: an unset
  // context must clear it, otherwise the capability check and the recorded
  // context would not see the M_T used by the driver (R184).
  base.twoMT = context.twoMT;
  base.force.terms.clear();
  for (const gausscode::ForceSetManyBodyMaterial &body : material.h0ManyBody)
    base.force.terms.push_back(
        {body.bodyRank, body.kappaFm2, body.strengthMev});
  return gausscode::materializeForceSet(material, std::move(base));
}

} // namespace cgv2
