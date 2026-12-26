#ifndef CGV2_FORCESET_H
#define CGV2_FORCESET_H

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "gausscode/Momentum.h"
#include "gausscode/PhysConst.h"

namespace cgv2 {

// Clean force-set model (CG-v2 experiment): Set 0/1/2 only, with no
// legacy prescription, FittedShift, OPE, W2 or cumulative-table state.
// The numerical operator layer remains gausscode; this module owns the
// declarative schema, resolution, validation and provenance records.

enum class ForceSet { Set0, Set1, Set2 };
enum class H0Model { Su4Common, SeparableSingletTriplet };
enum class Placement { H0, W1 };
enum class ContactChannel { OneS0, ThreeS1 };

std::string forceSetName(ForceSet set);
std::string h0ModelName(H0Model model);
std::string contactChannelName(ContactChannel channel);

// Canonical singlet/triplet pair strength with per-channel ranges (fm).
// Physics [eq:sep-pair-transform]: singlet = V_c - 3 V_sigma,
// triplet = V_c + V_sigma (valid for a common range).
struct PairStrength {
  double singlet{0.0};
  double triplet{0.0};
  double singletRangeFm{0.0};
  double tripletRangeFm{0.0};
};

PairStrength pairFromCentralSpin(double vc, double vsigma, double rangeFm);

// Default H0 pair scattering targets for each set (R202), from the
// Nijmegen PWA 1S0/3S1 low-energy parameters: Set 0/1 use the SU(4)
// average 1/a = (1/a_1S0 + 1/a_3S1)/2, r_e = (r_e,1S0 + r_e,3S1)/2;
// Set 2 uses the per-channel experimental values.
struct H0PairDefaultTargets {
  bool perChannel{false};
  double aFm{0.0};
  double reFm{0.0};
  double singletAFm{0.0};
  double singletReFm{0.0};
  double tripletAFm{0.0};
  double tripletReFm{0.0};
};

H0PairDefaultTargets defaultH0PairTargets(ForceSet set);
// `common:a=...,re=...` or `singlet:a=...,re=...;triplet:a=...,re=...`.
std::string pairDefaultTargetsRecord(ForceSet set);

// Raw scattering-length/effective-range inputs for an H0 pair term, kept
// for provenance after resolution to canonical strengths/ranges.
struct PairScatteringTargets {
  bool active{false};
  bool common{false}; // NNCommon (Set 0/1) common targets
  std::optional<double> aFm;
  std::optional<double> reFm;
  std::optional<double> rangeFm;
  std::optional<double> singletA;
  std::optional<double> singletRe;
  std::optional<double> singletRange;
  std::optional<double> tripletA;
  std::optional<double> tripletRe;
  std::optional<double> tripletRange;
};

struct PairTerm {
  std::string label;
  PairStrength value;
  std::string regulator;
  std::string source;
  PairScatteringTargets targets;
};

// Job/CLI overrides for the H0 pair targets (replace the inventory H0 pair
// specification; resolved with the run's PhysConst).
struct PairTargetOverrides {
  std::optional<double> aFm;
  std::optional<double> reFm;
  std::optional<double> rangeFm;
  std::optional<double> singletA;
  std::optional<double> singletRe;
  std::optional<double> singletRange;
  std::optional<double> tripletA;
  std::optional<double> tripletRe;
  std::optional<double> tripletRange;

  bool any() const {
    return aFm || reFm || rangeFm || singletA || singletRe || singletRange ||
           tripletA || tripletRe || tripletRange;
  }
};

// Physics [eq:sep-many-force]: scalar separable 3NF/4NF projector term.
struct ManyBodyTerm {
  std::string label;
  int bodyRank{3};
  double kappaFm2{0.0};
  double strength{0.0};
  std::string regulator;
  std::string source;
};

struct ContactTerm {
  std::string label;
  ContactChannel channel{ContactChannel::OneS0};
  double strength{0.0};
  std::shared_ptr<const gausscode::NNTable> table;
  std::string regulator;
  std::string source;
};

struct TableTerm {
  std::string label;
  std::shared_ptr<const gausscode::NNTable> table;
  std::string regulator;
  std::string source;
};

// Resolved Set 0/1/2 inventory. Pair strengths are canonical singlet and
// triplet; NNCommon in Set 0/1 H0 is represented by equal singlet and
// triplet strengths. H0 many-body terms are optional; W1 3NF/4NF terms
// are required unless the matching disable flag removed them.
struct ResolvedForceSet {
  ForceSet set{ForceSet::Set0};
  H0Model h0Model{H0Model::Su4Common};
  bool coreProfile{false};
  std::string parameterSet;
  bool noW1ThreeNf{false};
  bool noW1FourNf{false};

  PairTerm h0Pair;
  std::optional<ManyBodyTerm> h0ThreeNf;
  std::optional<ManyBodyTerm> h0FourNf;

  PairTerm w1Pair;
  std::optional<ManyBodyTerm> w1ThreeNf;
  std::optional<ManyBodyTerm> w1FourNf;

  std::vector<ContactTerm> contacts;
  std::optional<TableTerm> w1Table;
};

// Input form for CLI/job --term and --term-w1 overrides.
struct ManyBodyInput {
  int bodyRank{3};
  double kappaFm2{0.0};
  double strength{0.0};
};

struct ReadOptions {
  std::optional<ForceSet> expectedSet;
  bool disableH0ThreeNf{false};
  bool disableH0FourNf{false};
  bool disableW1ThreeNf{false};
  bool disableW1FourNf{false};
  std::optional<std::string> w1TablePath;
  std::optional<std::vector<ManyBodyInput>> h0ManyBodyOverride;
  std::optional<std::vector<ManyBodyInput>> w1ManyBodyOverride;
  // Physical constants for resolving scattering-length/effective-range
  // targets (defaults when no fixture is supplied).
  gausscode::PhysConst physConst{};
  std::optional<PairTargetOverrides> h0PairTargets;
};

// Read a force-set-only inventory (`gausscode operator inventory v1` with
// `force_set`/`parameter_set`/`h0_model`). Table paths resolve relative to
// the inventory file. Rejects legacy prescriptions and unsupported kinds.
ResolvedForceSet readForceSetInventory(const std::string &path,
                                       const ReadOptions &options = {});

// Schema-only validation (set structure, labels, provenance, finite values,
// pair/contact/table placement rules and required W1 many-body terms).
void validateForceSetSchema(const ResolvedForceSet &spec);

struct OrderingSummary {
  std::string forceSet;
  std::string h0Model;
  std::string iterated;
  std::string w1;
  std::string w2;
  std::string threeNf;
  std::string fourNf;
  std::string iteration;
  // Human-readable display form (`"; "` separators) and compact record form
  // (`";"` without spaces, so the value stays one token in a space-separated
  // `key=value` record line).
  std::string str() const;
  std::string compact() const;
};

// Canonical force-set ordering record and provenance helpers.
OrderingSummary orderingSummary(const ResolvedForceSet &spec);
// Compact record form of orderingSummary(spec).
std::string orderingRecord(const ResolvedForceSet &spec);
std::string pairForceRecord(const ResolvedForceSet &spec, Placement placement);
// Compact provenance record of the H0 pair scattering targets ("" when the
// H0 pair is specified by strengths).
std::string pairTargetsRecord(const ResolvedForceSet &spec,
                              Placement placement);
// Forward scattering observables of the resolved H0 pair
// (`h0:common:a=...,re=...` or `h0:singlet:...;triplet:...`).
std::string pairObservablesRecord(const ResolvedForceSet &spec,
                                  const gausscode::PhysConst &pc);
std::string inventoryTableManifest(const ResolvedForceSet &spec);
std::string inventoryTableHash(const ResolvedForceSet &spec);
// Content fingerprint of the Set-1 W1 table (`NNTable::sha256`, falling back
// to the content digest); empty for sets without a W1 table.
std::string w1TableFingerprint(const ResolvedForceSet &spec);

} // namespace cgv2

#endif
