#ifndef GAUSSCODE_OPERATORINVENTORY_H
#define GAUSSCODE_OPERATORINVENTORY_H

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "Interaction.h"
#include "Momentum.h"
#include "PerturbativeSector.h"
#include "TablePotential.h"

namespace gausscode {

// P6c-2a operator inventory and ordering prescription (plan sec. 7; audit
// finding 2). The inventory configures the operator content independently
// of the ordering prescription; the prescription fixes where each term
// sits: iterated in H0 (the reference Hamiltonian), first perturbation W1,
// or second perturbation W2. Terms in H0 are iterated and are identified
// in the ordering record (an iterated 4NF changes the reference
// Hamiltonian).
//
// Placement defaults (applyOrdering, plan sec. 7 table):
//   SU(4) study:  H0 = common NN strength (LO) + optional scalar 3NF (LO)
//                 + optional model 4NF; W1/W2 = explicitly selected
//                 corrections (order <= 1 defaults to W1, order 2 to W2).
//   PPI-inspired: H0 = independent singlet and triplet separable NN
//                 strengths (LO) + scalar 3NF (LO); W1 = first perturbation
//                 (OPE, derivative terms, order-specific fitted shifts,
//                 4NF at NLO where applicable); W2 = N2LO.
//   Table-driven: H0 = designated LO NN table (order 0, iterated);
//                 W1/W2 = designated NLO/N2LO NN tables (orders 1/2) plus
//                 optional OPE/contact/shift terms; optional Scalar3NF H0.
enum class OrderingPrescription { SU4Study, PPIInspired, TableDriven };

enum class InventoryPlacement { H0, W1, W2 };

enum class InventoryKind {
  NNCommon,          // SU(4)-study common NN pair strength (LO)
  NNSinglet,         // PPI-inspired singlet separable NN projector (LO)
  NNTriplet,         // PPI-inspired triplet separable NN projector (LO)
  Scalar3NF,         // scalar separable 3-body projector (LO)
  Model4NF,          // model scalar separable 4-body projector
  OPE,               // static OPE, channel "central" or "tensor"
  DerivativeContact, // two-derivative contact, channel
                     // "1S0", "3S1", "3P0" or "SD"
  FittedShift,       // fitted order shift of a lower-order term (`shifts`)
  NNTablePotential   // table-driven designated LO/NLO/N2LO table
                     // (order 0/1/2, `table`; strength 1, no channel)
};

// One inventory entry. Strengths: force/projector kinds are in MeV
// (common NN strength, separable g for the singlet/triplet NN projectors
// and the 3NF/4NF projectors, with rangeFm = R for the NN kinds and
// kappaFm2 = Lambda_b^2 for the 3NF/4NF). Table-coupled pair kinds (OPE,
// DerivativeContact, and FittedShift terms of those) multiply a unit-kernel
// NNTable (`table`, e.g. eftOpeTable or eftContactTable with unit
// coefficient) by `strength`: dimensionless for OPE, MeV fm^5 for the
// two-derivative contacts (MeV fm^3 for leading contacts). `regulator` and
// `source` are provenance strings (e.g. "gaussian2:Lambda=600MeV",
// "analytic-ope", "analytic-contacts", "default-local", "none").
//
// A FittedShift is an order-specific correction to the fitted coupling of
// the lower-order term named by `shifts`; its channel matches the base
// term, its order is larger and it lives in W1/W2 (never H0). Each
// (kind, channel, order) key may appear only once in the inventory, so a
// fitted term has a single placement and cannot be counted twice.
struct InventoryTerm {
  std::string label; // unique name used in the ordering record
  InventoryKind kind{InventoryKind::NNCommon};
  std::string channel; // channel selector (see InventoryKind)
  int order{0};        // EFT order: 0 = LO, 1 = NLO, 2 = N2LO
  std::optional<InventoryPlacement> placement; // set by applyOrdering
  bool fitted{false}; // fitted coupling (vs model/illustrative)
  double strength{1.0};
  double rangeFm{0.0};   // separable range R for the NN kinds
  double kappaFm2{0.0};  // projector kappa = Lambda_b^2 for 3NF/4NF
  std::string regulator; // regulator provenance
  std::string source;    // table/operator source provenance
  std::string shifts;    // FittedShift: label of the shifted term
  std::shared_ptr<const NNTable> table; // unit-kernel table (driver)
};

struct OperatorInventory {
  OrderingPrescription prescription{OrderingPrescription::SU4Study};
  // Order-piece convention of a table-driven inventory (ignored by the
  // other prescriptions; see TablePotential.h).
  TablePieces pieces{TablePieces::Incremental};
  std::vector<InventoryTerm> terms;
};

// Names for records and diagnostics: "su4-study", "ppi-inspired",
// "table-driven"; "H0", "W1", "W2"; "LO", "NLO", "N2LO" (other orders
// throw).
std::string prescriptionName(OrderingPrescription prescription);
std::string placementName(InventoryPlacement placement);
std::string orderName(int order);

// Fill unset placements with the prescription defaults described above.
// Explicitly set placements are kept; validateInventory then checks them.
void applyOrdering(OperatorInventory &inventory);

// Configure the model 4NF placement (H0 = iterated in the reference
// Hamiltonian, W1 or W2 = routed through the perturbation). The inventory
// must contain exactly one Model4NF term and no FittedShift of it; throws
// std::invalid_argument otherwise.
void setFourBodyPlacement(OperatorInventory &inventory,
                          InventoryPlacement placement);

// Validate an ordered inventory (throws std::invalid_argument):
//  - unique non-empty labels; order in 0..2; placement set; non-empty
//    regulator and source; finite strengths, rangeFm >= 0, kappaFm2 >= 0;
//  - kind rules: NN kinds need rangeFm > 0, order 0, placement H0;
//    Scalar3NF needs kappaFm2 > 0, order 0, placement H0; Model4NF needs
//    kappaFm2 > 0 and any placement (order >= 1 in W1/W2; at most one in
//    the inventory); OPE
//    channel "central"/"tensor"/"3P0" and DerivativeContact channel
//    "1S0"/"3S1"/"3P0"/"SD" (order >= 1) live in W1 or W2;
//  - prescription rules: SU4Study requires one NNCommon (order 0, H0) and
//    forbids NNSinglet/NNTriplet; PPIInspired requires one NNSinglet, one
//    NNTriplet and one Scalar3NF (all order 0, H0) and forbids NNCommon;
//    TableDriven requires exactly one NNTablePotential term of order 0
//    (H0), allows at most one each of order 1 (W1) and 2 (W2), forbids
//    NNCommon/NNSinglet/NNTriplet and Model4NF (optional Scalar3NF), and
//    checks each table's `order` header against its term order;
//  - NNTablePotential terms need an attached table, strength 1 and no
//    channel, and must sit in the placement matching their order
//    (LO -> H0, NLO -> W1, N2LO -> W2);
//  - no double counting: duplicate (kind, channel, order) keys (or
//    duplicate FittedShift targets per (shifts, channel, order)) throw;
//  - FittedShift: `shifts` names an existing lower-order fitted non-shift
//    term with the same channel, order >= 1, placement W1 or W2; for a
//    Scalar3NF/Model4NF base a zero kappaFm2 inherits the base kappa and a
//    nonzero value must match it.
void validateInventory(const OperatorInventory &inventory);

// True for terms iterated in the reference Hamiltonian (placement H0).
bool isIterated(const InventoryTerm &term);

// Canonical ordering summary fields (for the run record and CSV):
// prescription, iterated (H0) terms, W1 and W2 terms (labels with order
// names, sorted by label), model 4NF placement ("none" when absent) and
// the iteration marker ("W1-only" when W2 is empty, else "W1+W2").
struct OrderingSummary {
  std::string prescription;
  std::string iterated;
  std::string w1;
  std::string w2;
  std::string fourNf;
  std::string iteration;
  // Canonical one-line ordering record:
  //   "prescription=...; iterated=...; w1=...; w2=...; 4nf=...;
  //    iteration=..."
  std::string str() const;
  // Token-safe form of str() with ';' separators and no spaces, for the
  // run record's `ordering=` field.
  std::string compact() const;
};

// Build the ordering summary of a validated and ordered inventory. Example:
// "prescription=su4-study; iterated=nn-common(LO);
// w1=c2s(NLO),c2sd(NLO),c2t(NLO),ope-central(LO),ope-tensor(LO); w2=none;
// 4nf=none; iteration=W1-only".
OrderingSummary orderingSummary(const OperatorInventory &inventory);
std::string orderingRecord(const OperatorInventory &inventory);

// Manifest and combined SHA-256 of all NN tables attached to the inventory
// terms. Entries are sorted by term label as `label:sha256` and joined with
// commas (`none` when no term owns a table); the hash is SHA-256 of that
// manifest. A table with an empty NNTable::sha256 gets a deterministic
// content fingerprint from its grid and blocks.
std::string inventoryTableManifest(const OperatorInventory &inventory);
std::string inventoryTableHash(const OperatorInventory &inventory);

// P6d-1: designated LO/NLO/N2LO table set of a validated table-driven
// inventory (TablePotential.h). Collects the NNTablePotential terms by
// order, fills the term labels and derives the incremental perturbation
// pieces w1/w2 (aliases for incremental sets, NLO-LO and N2LO-NLO for
// cumulative sets). Throws std::invalid_argument for other prescriptions
// or an inconsistent set.
TablePotentialSet
tablePotentialSetFromInventory(const OperatorInventory &inventory);

// P6c-3 inventory text file reader (`gausscode operator inventory v1`).
// Format (one item per line, '#' starts a comment; blank lines ignored):
//
//   gausscode operator inventory v1
//   prescription = su4-study | ppi-inspired | table-driven
//   pieces = incremental | cumulative       (table-driven only; default
//                                            incremental)
//   term label=LABEL kind=KIND [channel=CHANNEL] [order=0|1|2]
//        [placement=auto|H0|W1|W2] [fitted=yes|no] [strength=MEV]
//        [range_fm=FM] [kappa_fm2=FM^-2] [regulator=TEXT] [source=TEXT]
//        [shifts=LABEL] [table=PATH]
//
// KIND is one of NNCommon, NNSinglet, NNTriplet, Scalar3NF, Model4NF, OPE,
// DerivativeContact, FittedShift, NNTablePotential (lowercase kebab
// aliases are also accepted); placement=auto or an omitted placement leaves
// the default for applyOrdering. Table paths are resolved relative to the
// inventory file directory and read with readNNTable (the inventory term
// keeps the unit table scaled by its strength for the operator kinds; an
// NNTablePotential term is the designated whole potential table of its
// order). The reader applies ordering defaults, validates the inventory and,
// for table-driven inventories, validates the designated table set
// (TablePotential.h) before returning; unknown fields, duplicate fields,
// missing files or inconsistent sets throw.
OperatorInventory readOperatorInventory(const std::string &path);

// Spin decomposition of a spin-dependent LO separable/contact strength in
// the paper's convention (plan sec. 7):
//   V = (C_s + C_t sigma_1.sigma_2) P_R,
//   C_0^s = C_s - 3 C_t (singlet, sigma_1.sigma_2 = -3),
//   C_0^t = C_s + C_t   (triplet, sigma_1.sigma_2 = +1).
// Units follow the inputs (MeV for normalized projectors, MeV fm^3 for
// unnormalized contacts). The equal-strength limit C_0^s = C_0^t = g is
// the SU(4) common strength (C_s = g, C_t = 0).
struct SingletTripletStrengths {
  double singlet{0.0}; // C_0^s
  double triplet{0.0}; // C_0^t
};
SingletTripletStrengths singletTripletFromSpin(double cSpinIndependent,
                                               double cSpinSpin);
void spinFromSingletTriplet(double singlet, double triplet,
                            double &cSpinIndependent, double &cSpinSpin);

// Conversion between a normalized separable projector ([eq:separable-force],
// V = g |phi_R><phi_R| with g in MeV and Lambda = 2/R) and an unnormalized
// momentum-space contact in the Y-projected NNTable convention
// (V(p',p) = C_0 f(p') f(p), f(p) = exp(-p^2/Lambda^2), C_0 in MeV fm^3,
// [eq:gaussian-leg-regulator]), [eq:projector-contact]:
//   C_0 = 4 pi (2/(pi Lambda^2))^(3/2) g = sqrt(2/pi) R^3 g.
double contactFromProjector(double projectorMev, double rangeFm);
double projectorFromContact(double contactMevFm3, double rangeFm);

// Translate an ordered inventory into an explicit-sector driver spec. The
// input spec supplies sector, bases, spin-local force, trap, tolerance and
// constants; spec.w1 and spec.w2 are replaced by one SectorOperatorGroup per
// non-H0 term (group name = term label):
//  - OPE "central": pair terms on the table's 1S0 (l=0,s=0,t=1) and 3S1
//    (l=0,s=1,t=0) blocks; OPE "tensor": tensor terms on sd (0<-2), ds
//    (2<-0) and d3d1 (2<-2) with s=1, j=1, t=0; OPE "3P0": one L=1
//    pair-wave term on the table p30 block (l'=l=1, s=1, j=0, t=1);
//  - DerivativeContact "1S0"/"3S1": the corresponding pair term; "SD": the
//    sd and ds tensor terms; "3P0" is rejected (needs L=1 channels);
//  - FittedShift: same mapping as its base OPE/DerivativeContact term on
//    the shift's own table and strength.
// H0 checks:
//  - SU(4) study: NNCommon strength and range against spec.force (spinMev =
//    0); Scalar3NF/Model4NF H0 entries against spec.force.terms (body rank
//    3/4, kappa = kappaFm2, strength = strengthMeV, order = order + 1); the
//    spec must not carry separableH0.
//  - PPI-inspired (P6c-2b): spec.force must be the zero-strength spin-local
//    basis-scale force (strengthMev = spinMev = 0); the independent
//    singlet/triplet separable NN terms become spec.separableH0 (strengths
//    in MeV and ranges in fm); Scalar3NF/Model4NF H0 entries are checked
//    against spec.force.terms as above.
//  - Table-driven (P6d-2): spec.force must be the zero-strength spin-local
//    basis-scale force (spec.separableH0 unset); spec.tables receives the
//    designated table set; the NLO/N2LO table pieces and the LO tensor
//    blocks become driver W1/W2 groups inside buildPerturbativeSystem;
//    optional Scalar3NF H0 entries are checked against spec.force.terms as
//    above; OPE/contact/shift terms keep the mapping below.
// Non-H0 terms become W1/W2 operator groups: OPE, derivative contacts,
// Model4NF (body rank 4, kappaFm2, strength), FittedShift of
// Scalar3NF/Model4NF (same base kappa, delta strength), FittedShift of
// NNSinglet/NNTriplet (a pair term on the shift's attached unit separable
// table in the s1s0/s3s1 block), and FittedShift of OPE/contacts.
// Rejected with std::invalid_argument: H0 separable NN kinds in the
// SU(4) study (validation), OPE/contact terms without an attached table,
// and H0 many-body terms missing from spec.force.terms.
PerturbativeSectorSpec
sectorSpecFromInventory(const OperatorInventory &inventory,
                        PerturbativeSectorSpec spec);

} // namespace gausscode

#endif
