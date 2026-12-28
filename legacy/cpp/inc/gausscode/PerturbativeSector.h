#ifndef GAUSSCODE_PERTURBATIVESECTOR_H
#define GAUSSCODE_PERTURBATIVESECTOR_H

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "gausscode/Basis.h"
#include "gausscode/ExplicitMomentum.h"
#include "gausscode/ExplicitSpin.h"
#include "gausscode/ExplicitTensor.h"
#include "gausscode/Perturbation.h"
#include "gausscode/TablePotential.h"

namespace gausscode {

// P6c-1 explicit-sector perturbation driver (plan sec. 8): retained space
// of the reference sector (L=0 reference plus every allowed L=2 tensor
// channel for L=0; A=3,4 L=1/2 references use the reference block alone
// with central S-wave sources only), first-order sources from pair (L=0)
// and tensor/S-D operator groups, first-order radii and their corrections.
//
// One named operator group. PairL0 terms are diagonal L=0 pair kernels on
// one channel-complete table (the driver evaluates them with the
// ExplicitMomentum convention on the physical widths B/R^2 derived from
// the sector basis); Tensor terms are L=0<->L=2 transition blocks
// (ExplicitTensorTerm) on one table. All terms of a group are summed into
// one source name; each term block keeps its own `strength`.
struct SectorOperatorGroup {
  std::string name;
  std::string operatorId;
  std::vector<ExplicitPairTerm> pairTerms;
  std::vector<ExplicitTensorTerm> tensorTerms;
  // Stage C (O40): general scalar-to-quadratic pair partial-wave
  // transitions (named 3P0, generic pw: blocks and decomposed scalar:<l>
  // blocks). Stage B uses these as L=0<->L=2(J_ref) cross blocks and,
  // through the quadratic-quadratic kernel (O43), as diagonal L=2(J')
  // block matrices for every coupled J' transform.
  std::vector<ExplicitTensorTerm> pairWaveTerms;
  // O33: scalar separable many-body projector terms (3NF/4NF, kappa in
  // fm^-2, strength in MeV) routed through W1/W2. They act diagonally on
  // the L=0 reference and each L=2 channel; the reference source drives E1
  // and E2Iter, and W2 contributes its direct <0|W2|0> expectation.
  std::vector<ForceTerm> manyBodyTerms;
  // O44: standalone separable singlet/triplet pair source in W1 (force-set
  // SeparablePair term). H0 SeparablePair terms map to
  // PerturbativeSectorSpec::separableH0 instead, never here.
  std::optional<SeparablePairForce> separablePair;
};

// Perturbation stop level for the perturbative driver (R189):
//   H0 - reference only: E0 and the reference radii with no W1 source
//        evaluation and no response solve; E1 = E2 = 0, psi1 = 0,
//        responseDimension = 0.
//   W1 - through first order: E0 + E1 with psi1 and the first-order radius
//        corrections; E2 (direct W2 and iterated W1) = 0.
//   W2 - full second order (default): E0 + E1 + E2.
// For Set 0/1/2 W2 means the iterated W1 second-order term E2Iter (the sets
// carry no explicit W2 operator); legacy table-driven sets with a W2 piece
// also add the direct expectation E2Direct. Response-SVM/response-candidate
// selection minimizes E2 and requires W2.
enum class PerturbationStop { H0, W1, W2 };
std::string perturbationStopName(PerturbationStop stop);
PerturbationStop parsePerturbationStop(const std::string &text);

struct PerturbativeSectorSpec {
  int particles{3};
  Basis basis0; // reference primitives (spin-local X/R widths; L=0 unless
                // orbitalL=1/2 for A=3,4 with nonzero directions)
  Basis basis2; // L=2 quadratic primitives with global directions
                // (used for L=0 reference tensor/pair-wave response)
  // O30/C (A=5,6 cluster spin-local driver only): orbital channel 0 (S) or
  // 1 (A=5 P), and selected internal cluster component index (A=5 0..3
  // identical; A=6 0..2 = S=1,T=0 and 3..5 = S=0,T=1). For A=3,4 this is
  // the reference orbitalL 0, 1 or 2 (L=1/2 requires nonzero basis0
  // directions and central S-wave sources only). Ignored by the A=5,6
  // cluster branches except for their explicit channel rules.
  // O30 R93/R146/R186: clusterChannel = "SD" selects the selected-component
  // coupled L=0+L=2 cluster response using basis0/basis2 (orbitalL must be
  // 0) and reads clusterComponent; Stage B (`iterateTensor`) also uses
  // clusterComponent. "D" is a dense/SVM channel only (rejected by the
  // perturbative cluster driver). Empty keeps the S/P single-component
  // path.
  int orbitalL{0};
  int clusterComponent{0};
  // O50/R178: optional physical twice-M_T for the A=3,4 explicit-sector
  // point-proton insertion (A=2/5/6, Stage B and table-driven Stage A
  // reject it). Unset keeps the legacy charge-conjugate A=3 T=1/2 triton
  // insertion; set combines the unnormalized proton/neutron projectors of
  // the highest-weight (M_S=S, M_T=T) reference space with the Wigner-
  // Eckart weights c_pm = (twoT +- twoMT)/(twoT*(A + twoMT))
  // (c_p = 1/protons for twoT == 0) and uses Z = (A + twoMT)/2 for the
  // charge radius. The combination is exact for isospin-scalar forces
  // (charge symmetry), which all Set 0/1/2 force sets satisfy.
  //
  // Isospin convention (canonical definition in Sector.h): M_T = +1/2 for
  // a proton and -1/2 for a neutron, so twoMT = 2 M_T = 2*Z - A and
  // Z = (A + twoMT)/2; for A=3, T=1/2, twoMT=+1 is 3He (Z=2) and
  // twoMT=-1 is 3H (Z=1).
  std::optional<int> twoMT;
  std::string clusterChannel;
  Interaction force; // spin-local convention H0 force (spinMev = 0 for SU(4))
  // P6c-2b: optional PPI-inspired separable singlet/triplet NN pair force in
  // H0 (explicit-sector separable projectors, L=0 reference and L=2
  // channels). force.terms are scalar separable many-body projectors
  // (body rank 2..4, kappa in fm^-2) iterated in H0.
  std::optional<SeparablePairForce> separableH0;
  // P6d-2 (R58): optional table-driven H0. When set, force must be the
  // zero-strength spin-local basis-scale force and separableH0 must be
  // unset. H0 adds the H0 table S-wave pair operator (L=0
  // reference and L=2 response blocks); the driver appends the table W1/W2
  // groups from tables->w1/w2 plus the H0 tensor blocks as perturbative W1
  // sources (Stage A). spec.w1/w2 hold only additional operator groups.
  // P6d-3 (R61b): iterateTensor selects Stage B, which requires tables and
  // iterates the H0 tensor in the coupled L=0/L=2 reference group.
  std::shared_ptr<const TablePotentialSet> tables;
  // O44 Set-1 standalone incremental W1 table source (no H0 table). The
  // table blocks are appended to W1 in buildPerturbativeSystem.
  std::shared_ptr<const TableW1Source> tableW1;
  bool iterateTensor{false};
  double h0Mev{0.0}; // trap hbar omega0 in MeV (0 = free)
  int twoS{1};       // reference (S,T) sector, doubled
  int twoT{1};
  double overlapTolerance{1e-8};
  PhysConst physConst{};
  std::vector<SectorOperatorGroup> w1;
  std::vector<SectorOperatorGroup> w2;
  PerturbationOptions ptOptions{};
  PerturbationStop stop{PerturbationStop::W2};
};

// Assembled retained system of one sector: the enlarged block-diagonal
// space (reference block, followed for L=0 references by one shared set of
// rank-2 L=2 channels; L=1/2 references keep the reference block only
// because only central L'=L sources are accepted), the embedded reference,
// the retained response complement, the W1 sources and the direct W2
// expectation (<0|W2|0>). In Stage A W2
// tensor terms have no second-order direct piece (they couple the
// reference to L=2 states only) and enter at third order; they are
// validated and counted in w2DeferredTerms (counting expanded tensor and
// pair-wave terms, so one scalar:<l> group contributes several terms)
// instead of adding blocks. In Stage B (iterateTensor) W1/W2 act on all
// reference-block pairs through the dense source path, w2DeferredTerms is
// 0 and tensorMode is "iterated".
struct PerturbativeSystem {
  int particles{0};
  int twoS{0};
  int twoT{0};
  std::optional<int> twoMT;
  double rangeFm{1.0};
  double h0Mev{0.0};
  double overlapTolerance{1e-8};
  PhysConst physConst{};
  ExplicitSectorStates referenceStates;
  // Reference-sector insertion matrices in retained coordinates (X/R
  // units: physical fm^2 = rangeFm^2 * value; proton only for A=3 T=1/2).
  std::vector<double> rhoRetained;
  std::vector<double> protonRetained;
  RetainedSpace space;
  // Block containing the reference: 0 for Stage A; -1 for the Stage B
  // coupled multi-block reference (L=0 plus the J_ref L=2 block).
  int referenceBlock{0};
  std::vector<double> reference; // embedded unit reference
  std::vector<double> response;  // dim x responseKets row-major columns
  // P6d-3 (R61b): Stage B block-local first-order insertion matrices in X/R
  // units (rho/proton), one rank x rank matrix per retained block; empty in
  // Stage A (legacy rhoRetained/protonRetained on block 0).
  std::vector<std::vector<double>> rhoBlocks;
  std::vector<std::vector<double>> protonBlocks;
  int responseKets{0};
  SourceSet w1;
  std::optional<double> w2Direct;
  int w2DeferredTerms{0};
  PerturbationOptions ptOptions{};
  PerturbationStop stop{PerturbationStop::W2};
  // P6d table-driven provenance (null/"none"/1 for other prescriptions):
  // the designated table set, the tensor treatment ("perturbative" Stage A
  // or "iterated" Stage B), the reference D-wave weight (0 in Stage A),
  // the number of retained blocks forming the reference space (1 in
  // Stage A, 1 + n_J in Stage B), and the per-source W2 direct
  // expectation.
  std::shared_ptr<const TablePotentialSet> tables;
  std::string tensorMode{"none"};
  double dWaveProbability{0.0};
  int referenceBlocks{1};
  std::vector<std::string> w2SourceNames;
  std::vector<double> w2DirectSplit;
};

// Solved perturbative level of the sector: energies, source split, radii
// with first-order corrections (physical fm; point-proton and charge radii
// only for physical isospin content, A=3 T=1/2 and A=4 T=0) and the full
// PerturbationResult.
struct PerturbativeLevel {
  double e0{0.0};
  double e1{0.0};
  double e2Direct{0.0};
  double e2Iter{0.0};
  double e2{0.0};
  double cumulative{0.0};
  bool hasW2{false};
  int w2DeferredTerms{0};
  double referenceResidual{0.0};
  int responseDimension{0};
  double solveResidual{0.0};
  double minGap{0.0};
  double certifiedGap{0.0};
  RadiusValue matterRadius; // r_m = sqrt(<rho^2>/A)
  std::optional<RadiusValue> pointProtonRadius;
  std::optional<RadiusValue> chargeRadius;
  std::vector<std::string> sourceNames;
  std::vector<double> sourceSplit;
  PerturbationResult pt;
  double dWaveProbability{0.0};
  int referenceBlocks{1};
  std::vector<std::string> w2SourceNames;
  std::vector<double> w2DirectSplit;
};

// P6d-3 (R61b): Stage B coupled reference group of a table-driven spec
// (iterateTensor=true; CG_FewBody [eq:coupled-reference-h0]): L=0 block
// plus the J-coupled maximal-spin L=2 partner blocks at M_J = M_S, with
// the H0 tensor in the coupled H0, diagonalized once. Returns the full dense H0
// retained space, the lowest nondegenerate reference eigenvector, the retained
// orthogonal complement and the dense certified gap values[1] - values[0].
struct ReferenceGroup {
  int particles{0};
  double groundEnergy{0.0};
  double gap{0.0};
  double dWaveProbability{0.0};
  double matterRadiusFm{0.0};
  int referenceBlocks{1};
  RetainedSpace space;
  std::vector<double> eigenvalues; // full coupled reference-group spectrum
  std::vector<double> reference;
  std::vector<double> response;
  int responseKets{0};
};
ReferenceGroup buildReferenceGroup(const PerturbativeSectorSpec &spec);

// P6d-2 (R58/R59): retained reference sector states of a spec (canonical
// map, H0, eigenpairs; A=3,4 orbitalL 0/1/2, A=2/5/6 L=0) from the
// spin-local force, the separable H0, or the designated H0 table (with the
// same table/separable/constants validation as buildPerturbativeSystem).
// Shared by buildPerturbativeSystem and the table-H0 reference SVM.
ExplicitSectorStates buildReferenceSpace(const PerturbativeSectorSpec &spec,
                                         int orbitalL = 0);
PerturbativeSystem buildPerturbativeSystem(const PerturbativeSectorSpec &spec);
PerturbativeLevel solvePerturbativeSystem(const PerturbativeSystem &system);
// P8b-2: solve with an explicit response matrix (dim x responseKets,
// row-major columns) such as a response-SVM selection; the default
// solvePerturbativeSystem uses system.response/system.responseKets.
PerturbativeLevel
solvePerturbativeSystemWithResponse(const PerturbativeSystem &system,
                                    const std::vector<double> &response,
                                    int responseKets);
PerturbativeLevel perturbSector(const PerturbativeSectorSpec &spec);

} // namespace gausscode

#endif
