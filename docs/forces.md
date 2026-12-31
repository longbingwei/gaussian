# Force and interaction capabilities

Status snapshot of the force models, the harmonic-oscillator trap and
the particle numbers (A=2 deuteron, A=3, 4, 5 n-alpha, 6) the native
C++ tree supports. The CLI parameters for each capability are in
[`manual.md`](manual.md); solver architecture and module map are in
[`solver.md`](solver.md); open gaps are tracked in
[`open-items.md`](open-items.md) (O21 active; O30 closed by R96; O33
closed by R100; O44 closed by R120). Code comments are canonical for
interfaces; this memo is the capability index. The project builds only
the default Set-0 core two-runner (`gausscode`, `gausscode-expert`); the
legacy cgv1/cgv2 CLI, extended table/EFT backend, Set-1/Set-2 force sets
and legacy Python UI/runner are retired and archived under `legacy/`.
Legacy sections below are retained as historical reference only.

## Glossary: H0/W1/W2 placements

- **H0 / reference Hamiltonian**: the Hamiltonian solved
  nonperturbatively to obtain the reference state and response space.
  Terms placed in H0 are iterated in the reference solve.
- **W1**: first perturbation in
  `H(lambda) = H0 + lambda W1 + lambda^2 W2`; `E1 = <0|W1|0>` and W1
  drives the first-order response `psi1` used at second order.
- **W2**: second perturbation; contributes `E2 = <0|W2|0> +
  <0|W1|psi1>`.
- **Explicit placement**: the code records only whether an operator is
  in H0, W1 or W2.
  A term iterated directly in the dense H0 solver is an H0 model term,
  even if its operator content is shared with perturbative W1/W2
  sources.
- **W1/W2 injection**: keep H0 fixed and assemble the operator as a
  perturbation source in W1 or W2. Scalar many-body sources use explicit
  many-body primitive matrices on A=3,4 (R85); A=5,6 has a
  single-component cluster driver for scalar and L=0 sources plus A=5 P
  higher partial waves (R87/R88); R93 adds the coupled `SD` perturbative
  response (L=0 reference plus quadratic L=2 response block with generic
  table/S-D W1 sources; W2 cross terms are deferred to third order);
  R96 adds the cluster Stage B coupled L=0/L=2 reference group for
  table-driven SD. The nonperturbative dense cluster solve covers the L=2
  (D) and coupled L=0/L=2 (SD) orbital channels (R92).
- **Taylor/NTE verification**: Cauchy-circle projection (`taylorScan`)
  extracts E1/E2 from `H(lambda)` solves and verifies W1/W2 injection; it
  does not replace direct H0 checks.
- **Records**: `ordering=` and inventory `placement=` record which terms
  are iterated in H0 and which are W1/W2; `E0`, `E1`, `E2Direct`,
  `E2Iter` separate the contributions. See
  [`manual.md`](manual.md#perturbative-runs-and-inventories) and
  [`solver.md`](solver.md) (perturbation driver section).

## Force models

| model | physics | code identifier | A |
|---|---|---|---|
| SU(4) separable 2NF | separable Gaussian pair projector | `Interaction` kind `separable` | 2-6 |
| SU(4) local 2NF | local Gaussian pair potential | `Interaction` kind `local` | 2-6 |
| SU(4) scalar 3NF | Gaussian separable projector summed over 3-subsets | `ForceTerm` b=3; `Scalar3NF` | 3-6 |
| SU(4) scalar 4NF | Gaussian separable projector summed over 4-subsets | `ForceTerm` b=4; `Model4NF` | 4-6 |
| spin-local 2NF | `(V_c + V_sigma sigma_i.sigma_j) exp(-r_ij^2/R^2)`; also zero-strength spin-local basis fixtures for force-set explicit/cluster/channel drivers | `Interaction` kind `spin-local` | 3-6 dense/legacy (A=5 S, A=6 L=0); A=2 force-set uses the channel path basis |
| separable singlet/triplet 2NF | independent 1S0 / 3S1 Gaussian projectors; Set 0/1 `NNCommon` maps to the equal-strength SU(4)-common separable projector | `SeparablePairForce`; `Interaction::separablePair`; `NNSinglet`, `NNTriplet`; `SeparablePair` | 2–6 (A=2 channel path; A=3,4 explicit; A=5,6 direct dense/SVM/perturbative; Set 0/1/2) |
| nn2b NN table | Y-projected momentum-space partial-wave blocks | `NNTable`; `NNTablePotential`; `TableW1Source` | 2–6 (Set-1 standalone incremental W1 table; legacy table-driven H0/W1/W2; dense/PT generic blocks) |
| derivative contacts | `C2 (p'^2+p^2) f(p') f(p)` on 1S0/3S1, `CP0 p'p f(p') f(p)` on 3P0, `C2SD` on S-D | `DerivativeContact` (legacy table) | 2–6 (Set 0/1/2 W1: 1S0/3S1 only; legacy paths also allow 3P0/SD per A/channel) |
| analytic W1 derivative pair | coordinate-space `S^(2)` rank-two kernel `c2(|chi_R><phi_R|+|phi_R><chi_R|)` with normalized `c2 [MeV fm^2]` and common range `R`; `c2=(kappa^2 d_kappa+3kappa/2) S^(0)` | `DerivativePair`; `pair.derivative:w1`; expert `--derivative-pair C2S,C2T,R` | 2–6 (A=2 L=0; A=3,4 explicit L=0/1/2 requiring direction-bearing bases for L>0; A=5 S with scalar primitives / P with ell=1 linear primitives; A=6 L=0; A=5/6 ell=2, SD and generic partial waves excluded); two-runner Set-0 core W1 only |
| static OPE | central, tensor and 3P0 partial-wave blocks, Gaussian leg regulator | `OPE`; `eftOpeTable`; `eftOpeChannelBlocks` | 3–6 (A=5,6 table blocks/PPI; 3P0 pair-wave source) |
| fitted shifts | perturbation correction of a fitted term | `FittedShift` | 3–6 legacy inventory schema only (PPI/table paths); rejected in force-set schema |
| force-set inventory schema | declarative Set 0/1/2 H0/W1 pair + many-body placements | `force_set`, `h0_model`, `parameter_set`, `SeparablePair` | A=2-6; Set 0/1 SU(4)-common separable H0, Set 2 separable central+spin-spin H0, W1 separable pair; Set-1 standalone incremental W1 table |
| A=2 force-set channel path | channel-resolved 1S0/3S1 radial Gaussian H0 + W1 separable pair/contacts | `PerturbativeSector` A=2 explicit channel, CLI deuteron `--inventory` | A=2 S-wave first cut (no 3NF/4NF, no SD/3P0 contacts/non-S-wave blocks); legacy dense deuteron unchanged |
| Set-1 W1 table source | standalone incremental W1 nn2b table (no H0 table) | `TableW1Source`; `--nn-table-w1`; `table-w1` inventory term | A=2 S-wave; A=3/4 full named/pw/scalar; A=5/6 S/L0 S-wave; A=5 P full; A=5/6 SD S-wave+SD/L0<->L2; record/CSV W1 table provenance |
| Set-2 separable H0/W1 | independent central+spin-spin separable 2NF in H0 and W1 | `force_set=2`; H0/W1 `SeparablePair`; `spec.separableH0` | A=2 channel path, A=3,4 explicit sectors, A=5,6 selected-component/SD-response cluster paths; golden rows in `TestSet2A2`/`TestSet2A3A4`/`TestSet2A5A6` |
| Force-set example tiers | committed tiny A=2–6 jobs, toy bases, tables and per-system inventories; realistic A=2/A=3/A=4 L=0/L=1/L=2 jobs and 160/320/640 realistic bases; derivative-free Set-0 core inventory `set0-core.inv`, `{deuteron,triton,alpha,a5,a6}-core.job`, numeric baselines `core-golden.txt` and `a5a6-core-golden.txt` (R253/R263/R264), plus R269 analytic contact inventories `{deuteron,triton,alpha,a5,a6}-core-c2.inv` and golden `core-c2-golden.txt` | `examples/force-sets/set{0,1,2}`, `examples/force-sets/realistic`, `examples/force-sets/bases` | `TestSet0/1/2Examples` (`setN;examples;fast;cli`); realistic A=2/A=3/A=4 job `--check` in `TestCgv2Cli`; `TestTwoRunnerCli` core jobs/goldens |

The 3NF and 4NF are spin- and isospin-independent (SU(4)-invariant)
separable Gaussian projectors. There is no spin-isospin-dependent 3NF,
no position-space tensor or spin-orbit force, and no Coulomb force.

## Production PPI fit (R100)

`PpiProduction.h/.cpp` provides the production PPI-inspired Gaussian fit
used for production rows and the committed production fixture:

- **Cutoff/regulator**: Lambda = 400 MeV, Gaussian power 2, standard
  gausscode constants (`hbarC = 197.3269804 MeV fm`, `mN = 939 MeV`).
  The 1S0/3S1/3P0 momentum-space LECs are the legacy PPIG400 fit to
  Nijmegen partial-wave phase shifts stored in
  `nnscat/src/pots/chengdu_data.f90` (`ppi1s0_400_para`,
  `ppi3s1_400_para`, `ppi3p0_400_para`); they are converted once with
  `(hbar c)^3/m_N` to the Y-projected table convention.
- **H0 separable pair**: the two fitted contacts map exactly to
  normalized Gaussian separable pair strengths at range
  `R = 2 hbarC/Lambda = 0.986634902 fm` (`projectorFromContact`), with
  independent singlet/triplet values (`g_s = -40.489485162 MeV`,
  `g_t = -56.114488569 MeV`). This is the R99 direct
  `SeparablePairForce` representation (`nn-singlet-h0`, `nn-triplet-h0`).
- **H0 scalar 3NF**: one scalar separable 3NF projector (`3nf-h0`) with
  `kappa = Lambda^2 = 4.109103140 fm^-2`, strength fitted to the triton
  binding energy `B(3H) = 8.4818 MeV` on the declared production trial
  basis `trialShapes(3, spin-local range R, 80 shapes, seed 38603)` in
  free space (`h0 = 0`), giving `g_3 = 36.506591799 MeV`.
- **W1 scalar 3NF shift**: `FittedShift` of `3nf-h0` (`3nf-w1`) at the
  same `kappa`, with `delta g_3 = -8.976018381 MeV` fitted on the same
  N=80 production trial basis so that `E0 + E1 = -8.4818 MeV` (E0 is the
  H0 pair + H0 3NF reference; E1 includes all production W1 two-body
  terms and this 3NF shift). The H0 3NF remains iterated in H0; the shift
  is a W1 perturbation only.
- **W1 terms**: `FittedShift` of `Scalar3NF` (`3nf-w1`), OPE central,
  tensor and 3P0 tables (same Gaussian power/cutoff), fitted shifts of
  the separable H0 pair strengths (`nn-singlet-w1`, `nn-triplet-w1`),
  and derivative contacts (`c2s-w1`, `c2t-w1`, `c2sd-w1`, `cp0-w1`:
  1S0/3S1 Q^2, SD mixing, 3P0 p'p).
- **W2 terms**: full contact kernels for 1S0, 3S1, SD and 3P0
  (`c-w2-1s0`, `c-w2-3s1`, `c-w2-sd`, `c-w2-3p0`) from the fitted
  PPIG400 Cs4..Cs9/Cs2..Cs3 arrays as operator tables on the production
  grid.
- **Inventory/fixture/rows**: `ppiProductionFit()` and
  `ppiProductionInventory(grid, angularOrder)` return the ordered,
  validated `ppi-inspired` inventory with provenance source strings;
  `cpp/tests/fixtures/ppi/triton_ppig400.txt` is the committed
  production triton fixture (separable pair + H0 3NF term, 12 trial
  shapes); `TestProductionBasis` pins the production fit anchors
  (including the W1 3NF shift), fixture row, N=80 H0/W1 binding rows and
  N=4/6 W1/W2 perturbative rows. Production 4NF, cutoff/refit scans and
  uncertainty estimates remain calibration follow-ups under O26; the PPI
  inventory keeps 4NF placement configurable.

## Harmonic-oscillator trap

The trap is the intrinsic hyperradial confinement
`(h0^2 / 2K) rho^2` with `h0 = hbar*omega0` in MeV and
`rho^2 = tr(X^T X)` in the mass-scaled Jacobi coordinates. It is always
part of H0, never of W1 or W2. A=2, 3, 4 accept `h0 >= 0` (free space
uses 0); A=5, 6 require `h0 > 0`. In perturbative runs the trap enters
the reference sector (L=0, or L=1 or L=2 for A=3,4 in cgv2), the A=2 channel
matrices and the L=1/L=2 response blocks; every trap in the list
produces one output row (A=2 produces one `1S0` and one `3S1` row per
trap). The basis width scale `h/K` is a
basis parameter independent of the trap `h0`. See
[`manual.md#trap`](manual.md#trap).

## Capability table

`yes` = supported; `H0 only` = iterated in the reference Hamiltonian
only; `n/a` = not applicable/absent in that system; `no` = rejected.
The last column links to the CLI manual.

| capability | A=2 | A=3 | A=4 | A=5 | A=6 | manual |
|---|---|---|---|---|---|---|
| SU(4) separable/local Gaussian 2NF in H0 (dense, legacy) | yes | yes | yes | yes | yes | [link](manual.md#su4-pair-forces) |
| SU(4)-common separable force-set H0 (`NNCommon`, Set 0/1) | yes | yes | yes | yes | yes | [link](manual.md#force-set-schema-and-sets-o44) |
| separable central+spin-spin force-set H0 (`SeparablePair`, Set 2) | yes | yes | yes | yes | yes | [link](manual.md#force-set-schema-and-sets-o44) |
| W1 separable singlet/triplet pair (`SeparablePair`) | yes | yes | yes | yes | yes | [link](manual.md#force-set-schema-and-sets-o44) |
| W1 scalar separable 3NF/4NF (`Scalar3NF`/`Model4NF`, optional flag disable) | no (A=2 has no 3NF/4NF) | yes (4NF zero) | yes | yes | yes | [link](manual.md#many-body-projectors) |
| W1 legacy table derivative contacts (`DerivativeContact`) | 1S0/3S1 | 1S0/3S1 | 1S0/3S1 | 1S0/3S1 | 1S0/3S1 | [link](manual.md#derivative-contacts-and-ope) |
| W1 analytic derivative pair (`DerivativePair`, S^(2) c2) | 1S0/3S1 (L=0) | 1S0/3S1 (L=0/1/2) | 1S0/3S1 (L=0/1/2) | S + P (ell=1 linear) | L=0 | [link](manual.md#analytic-w1-derivative-pair-derivativepair) |
| Set-1 standalone incremental W1 nn2b table | 1S0/3S1 | named/pw/scalar | named/pw/scalar | S: 1S0/3S1; P: full linear set; SD: SD/L0<->L2 | L0: 1S0/3S1; SD: SD/L0<->L2 | [link](manual.md#momentum-space-nn-tables) |
| force-set perturbative driver (`--inventory --force-set 0|1|2`) | yes (channel 1S0/3S1) | yes | yes | selected-component S/P/SD | selected-component L0/SD | [link](manual.md#force-set-schema-and-sets-o44) |
| SU(4) scalar separable 3NF in H0 (legacy/direct) | n/a | yes | yes | yes | yes | [link](manual.md#many-body-projectors) |
| SU(4) scalar separable 4NF in H0 (legacy/direct) | n/a | n/a (zero) | yes | yes | yes | [link](manual.md#many-body-projectors) |
| separable singlet + triplet S-wave 2NF (direct dense/SVM/PPI) | no direct dense (channel path) | yes | yes | yes (dense/SVM S/P/D/SD; PPI/force-set) | yes (dense/SVM L=0/D/SD; PPI/force-set) | [link](manual.md#spin-local-force-and-explicit-sectors) |
| local spin-local `V_c + V_sigma sigma.sigma` | no (zero-strength basis fixture only) | yes (dense) | yes (dense) | yes (S/P/D/SD, dense) | yes (L=0/D/SD, dense) | [link](manual.md#spin-local-force-and-explicit-sectors) |
| W1 shift of singlet/triplet strength (`FittedShift`, legacy) | n/a | yes | yes | yes (PPI perturbative) | yes (PPI perturbative) | [link](manual.md#inventory-term-kinds) |
| static OPE central/tensor/3P0 | no | yes | yes | table blocks/PPI/P/SD sources | table blocks/PPI/SD sources | [link](manual.md#derivative-contacts-and-ope) |
| 3NF/4NF coupling shift (`FittedShift` legacy) | n/a | yes | yes | yes (cluster W1, L=0) | yes (cluster W1, L=0) | [link](manual.md#perturbative-runs-and-inventories) |
| 4NF as perturbation (legacy W1/W2) | n/a | n/a (zero) | yes | yes (L=0 reference block) | yes (L=0 reference block) | [link](manual.md#perturbative-runs-and-inventories) |
| nn2b table, SU(4) direct `--nn-table` | yes (3S1 S-S) | yes | yes | 3S1 S only | 3S1 S only | [link](manual.md#momentum-space-nn-tables) |
| nn2b table, spin-local `--nn-table` | no direct dense | yes | yes | yes (S/P/D/SD dense; generic blocks) | yes (L=0/D/SD dense; generic blocks) | [link](manual.md#momentum-space-nn-tables) |
| nn2b table, legacy table-driven PT (Stage A/B) | n/a | yes | yes | yes (cluster S/P/SD) | yes (cluster S/P/SD) | [link](manual.md#perturbative-runs-and-inventories) |
| spin-local reference SVM (legacy/extended only since R294) | no | yes | yes | yes (S/P/D/SD) | yes (L=0/D/SD) | [link](manual.md#legacy-cgv1-svm-gausscode-svm-opt-in) |
| explicit spin-isospin sectors (S,T; L=0/1/2) | no (channel path L=0 only) | yes | yes | no | no | [link](manual.md#spin-local-force-and-explicit-sectors) |
| retained HO trap (H0 only; never W1/W2) | yes optional (`h0 >= 0`) | yes optional (`h0 >= 0`) | yes optional (`h0 >= 0`) | mandatory (`h0 > 0`) | mandatory (`h0 > 0`) | [link](manual.md#trap) |

Rows naming a force-set schema capability are the current Set 0/1/2
interface; the remaining rows document the separate legacy `prescription`
and direct-solver capabilities.

## Per-system notes

### A=2 (deuteron)

- Legacy dense solver: SU(4) separable/local 2NF (`force` line,
  `solveNucleus`), optional trap (`h0 >= 0`), NN table 3S1 S-S block
  (`--nn-table`) and spatial SVM with the same force/table paths; basis
  generation/import use the generic A=2 `d=1` width files.
- Force-set perturbative path (`--inventory` with `force_set = 0|1|2`,
  spin-local X/R basis fixture): channel-resolved `1S0` and `3S1`
  two-channel reference (`twoS=0,twoT=2` and `twoS=2,twoT=0`), S-wave
  separable H0/W1 pair terms, S-wave 1S0/3S1 derivative contacts, and
  (Set 1) S-wave W1 table blocks. The trap remains in H0 both channels
  (`h0 >= 0`). A=2 has no 3NF/4NF and no non-S-wave W1 table blocks;
  the legacy dense solver is unchanged.

### A=3 (triton)

- SU(4) spatial solver: separable/local 2NF, 3NF, optional trap, NN
  table 3S1 block, dense or Lanczos.
- Explicit spin-local solver and SVM: L=0 (and L=1, L=2) sectors, all
  (2S, 2T) sectors; dense only.
- Legacy inventory prescriptions (L=0 reference): `su4-study` (local
  SU(4) H0 with common NN strength, `NNCommon`, optional 3NF/4NF H0),
  `ppi-inspired` (separable singlet/triplet H0 + 3NF in H0, 4NF fits W1
  by default), `table-driven` (designated H0/W1/W2 nn2b tables, optional
  3NF in H0, no 4NF). W1/W2 accept OPE, derivative contacts,
  `FittedShift` of fitted singlet/triplet/OPE/contact/3NF terms,
  `Model4NF` (accepted but its body rank exceeds A, so the matrix
  element is zero) and generic pair-wave table blocks. The W1 scalar
  3NF shift is `FittedShift` of `Scalar3NF` in W1; the production PPIG400
  inventory includes `3nf-w1` fitted to hold `B(3H)` with E0 + E1.
- `su4-study` cannot express spin-split corrections: `NNSinglet`/
  `NNTriplet` are forbidden and `NNCommon` has no shift mapping. Use
  `ppi-inspired` with equal singlet/triplet strengths for an
  SU(4)-symmetric H0.
- 3NF/4NF W1/W2 sources use the same scalar projector matrices as H0;
  Taylor/Cauchy-circle and direct source-element checks cover them.
- Force-set path (`--inventory --force-set 0|1|2`): Set 0/1 map
  `NNCommon` to the separable SU(4)-common H0; Set 2 uses the H0
  `SeparablePair`; W1 has the independent `SeparablePair` central+spin-
  spin source, required 1S0/3S1 derivative contacts, and required
  W1 `Scalar3NF`/`Model4NF` unless disabled with `--no-w1-3nf`/
  `--no-w1-4nf`; H0 3NF/4NF are optional in the schema, and the shipped
  shared Set-0/1 example inventories `set0.inv`/`set1.inv` include a
  fitted H0 scalar 3NF `3nf-h0` (see "Fitted H0 3NF example default"
  below); Set 1 adds one standalone incremental W1 table. The Python UI
  helper `scripts/gausscode_ui.py a3 new` exposes the same A=3
  Z=0..3 (`two_mt=2Z-3`), L=0..2, S=1/2|3/2, J=1/2..7/2, T=1/2|3/2
  sector fields (Z=0/3 require T=3/2). `FittedShift`/W2 are rejected in
  the new schema.
  Explicit A=3/4 `M_T`: `--two-mt M` / job key `two_mt` selects the
  physical isospin projection of the one-body radii (`1` = 3He Z=2,
  `-1` = 3H Z=1 for triton; `0` for alpha; unset keeps the legacy 3H
  insertion), with a `two_mt=` record field and unchanged CSV columns.
  Perturbative A=5/6 cluster runs reject an explicit `--sector`/`sector`
  instead of silently ignoring it (R186); fixture `sector` lines remain
  SU(4) metadata only. Perturbative runs take `--stop-at H0|W1|W2`/job
  `stop_at` (default `W2`, R189) to stop at the H0 reference (zero E1/E2
  and radius deltas, no response solve), after first-order W1 (E1, psi1,
  first-order deltas; E2 = 0) or at full second order; recorded as
  `stop_at=...`; incompatible with response-SVM selection.
- Stage B iterated tensor (`--iterate-tensor`, legacy table-driven) uses
  the maximal partner spin S'=3/2 with the four L=2 total-J transforms
  J'=1/2, 3/2, 5/2, 7/2 (5 reference blocks including L=0).

### A=4 (alpha)

- Same solver and inventory options as A=3, plus 4NF in H0 for every
  prescription (`Model4NF`, placement H0; table-driven forbids it).
- Spin-split corrections and derivative contacts work as for A=3.
- Legacy prescription path: 4NF in W1/W2 and `FittedShift` of
  `Scalar3NF`/`Model4NF` (delta strength at the base kappa) remain
  supported in the legacy `prescription` path. In the force-set schema
  H0 3NF/4NF are optional, W1 3NF/4NF are required unless disabled by
  `--no-w1-3nf`/`--no-w1-4nf`, and `FittedShift`/W2 are rejected; A=4
  follows the same Set 0/1/2 realization as A=3 with a nonzero 4NF
  matrix element.
- Stage B iterated tensor (`--iterate-tensor`, table-driven) uses the
  maximal partner spin S'=2 with all five L=2 total-J transforms
  J'=0, 1, 2, 3, 4 (6 reference blocks including L=0); the named H0
  SD/DS tensor drives the L=0<->L=2(J_ref) cross block, while D3D1 and
  pair-wave groups act on every L=2(J') diagonal block. For A=5,6
  cluster Stage B (`--channel SD --iterate-tensor`, table-driven) uses
  the selected single-component L=0 block plus the retained five-
  component quadratic L=2 orbital block from `clusterOrbitalReferenceStates`,
  coupled by the H0 scalar-quadratic table blocks, with dense W1/W2
  sources, block rho operators, certified gap and the SVM coupled
  reference objective; W1/W2 table groups enter the dense source path
  and `w2_deferred_terms` is zero.

### A=5 (n-alpha)

- SU(4) spatial solver only: separable/local 2NF, scalar 3NF and 4NF in
  H0, NN table 3S1 S-S block in the L=0 pair channel (S channel only;
  the P channel rejects NN tables), positive trap mandatory.
- L=0 (S) and L=1 (P) channels; `--sector` selects the [41] cluster
  partner labels.
- Dense spin-local cluster solve (`V_c + V_sigma sigma.sigma`, physical
  fm^-2 widths) in both S and P channels (R76/R79); scalar 3NF/4NF terms
  enter both channels, and L=0 1S0/3S1 S-wave NN tables (including
  S-wave derivative contacts) enter both S and P channels (R77/R81). The
  A=5 P channel also consumes higher partial-wave table blocks (3P0,
  SD/DS/D3D1, generic `pw:` and `scalar:<l>`) through the linear
  cluster pair-transition kernel (R88).
  Spin-local reference SVM (`svm n-alpha`) uses the same physical widths
  and supports scalar terms and L=0 1S0/3S1 tables (R86); R94 adds the
  dense quadratic `D` and coupled `SD` cluster reference SVM
  (`--channel D|SD`, v5 `l2Basis` or primary nonzero directions).
  R99 adds the direct separable singlet/triplet pair H0
  (`force.separablePair` / fixture `separable_pair` /
  `--separable-pair`) to the dense S/P/D/SD solves and the S/P/D/SD
  reference SVM, independently of scalar 3NF/4NF `--term` projectors and
  the spin-local central/spin parameters; combined independent
  singlet/triplet strengths represent direct H0 model strengths (they
  match the PPI `FittedShift` W1 expectation in R99), and the
  perturbative driver consumes `force.separablePair` when `separableH0`
  is unset (PPI inventory remains exclusive with table H0).
  The A=4 alpha reference uses the same explicit spin-local separable
  path, including scalar terms and trap-matched widths at A=6.
  The legacy spin-local perturbative driver (`--inventory`, R87/R88)
  works in one selected internal cluster component channel (default
  component 0):
  S/P orbital channels, scalar many-body and L=0 1S0/3S1 W1/W2 sources,
  plus A=5 P-channel higher partial-wave table/pair-wave sources,
  `su4-study`, `ppi-inspired` and table-driven inventories (R95);
  PPI-inspired uses the analytic separable singlet/triplet pair H0,
  scalar 3NF/4NF H0 terms, zero-strength spin-local basis force and
  separable NN coupling `FittedShift` sources; R96 adds table-driven
  cluster Stage B (`--channel SD --iterate-tensor`, coupled L=0/L=2
  reference group, dense W1/W2, block radii, certified gap).
- Force-set path (`--inventory --force-set 0|1|2`, selected cluster
  component): Set 0/1 use the separable SU(4)-common `NNCommon` H0 and
  Set 2 the H0 `SeparablePair`; W1 contains the independent
  `SeparablePair` source, required `1S0`/`3S1` derivative contacts,
  required W1 `Scalar3NF`/`Model4NF` unless disabled, and for Set 1 one
  standalone incremental W1 table (`1S0`/`3S1` in S/L0; named/pw/scalar
  in P; S-wave + SD/DS/D3D1 and L0<->L2 scalar/pw in SD, with
  3P0/L=1-only blocks rejected in SD). Cross-component sources are
  rejected in selected-component mode.
- Dense quadratic L=2 (D) and coupled L=0/L=2 (SD) cluster orbital
  solves (R92): `solveClusterOrbital` and CLI `--channel D|SD` assemble
  the five solid-harmonic L=2 components from `buildClusterSpinMatrices`
  (ell=2), scalar many-body terms in the L=0 block, and generic NN table
  blocks through the scalar-quadratic and quadratic-quadratic cluster
  pair-wave kernels (the phased real L=2 basis); `--channel SD` also
  includes the L=0 spin-local/table block and S-D table coupling. The
  quadratic basis needs nonzero directions (v5 `l2Basis` when present,
  else the primary basis).
- Coupled `SD` cluster perturbative response (R93): `--channel SD` with
  `--inventory` (or `PerturbativeSectorSpec::clusterChannel="SD"`) keeps
  the single-component L=0 reference and adds a quadratic L=2 response
  block from `clusterOrbitalReferenceStates`; `pairTerms`/`manyBodyTerms`
  act on the reference block, `pairWaveTerms`/`tensorTerms` supply W1
  L=0<->L=2 cross sources through the scalar-quadratic kernel, and W2
  cross terms are counted in `w2_deferred_terms`. `--channel D` remains
  dense-only. Cluster L=2/SD reference SVM (R94) selects the dense R92
  quadratic reference objective; R95 adds the PPI-inspired cluster
  inventory (analytic separable L=0/L=1/L=2 pair H0, scalar many-body H0,
  separable NN/3NF/4NF FittedShift sources) and fixes the quadratic-
  quadratic cluster permutation-rotation convention; R96 adds the
  cluster Stage B coupled reference and closes O30.

### A=6 (a6)

- SU(4) spatial solver only, L=0 [42]: separable/local 2NF, scalar 3NF
  and 4NF in H0, NN table 3S1 S-S block, positive trap mandatory.
- Dense L=0 spin-local cluster solve (`V_c + V_sigma sigma.sigma`,
  physical fm^-2 widths; R76) with scalar 3NF/4NF terms and L=0
  1S0/3S1 S-wave NN tables/contacts (R77); spin-local reference SVM
  (`svm a6`, L=0/D/SD) is supported (R86/R94), and the legacy spin-local
  perturbative driver (`--inventory`, R87) supports one selected internal
  cluster
  component (component 0 is S=1,T=0; components 3..5 are S=0,T=1),
  scalar many-body and L=0 1S0/3S1 W1/W2 sources, `su4-study` and
  table-driven inventories.
- Force-set path (`--inventory --force-set 0|1|2`, selected cluster
  component): Set 0/1 use the separable SU(4)-common `NNCommon` H0 and
  Set 2 the H0 `SeparablePair`; W1 has the independent `SeparablePair`,
  required `1S0`/`3S1` derivative contacts, required W1
  `Scalar3NF`/`Model4NF` unless disabled, and Set-1 incremental W1 table
  blocks (`1S0`/`3S1` in L0; S-wave plus SD/DS/D3D1 and L0<->L2
  scalar/pw in SD; 3P0/L1-only rejected). All-component A=6
  perturbation remains future work; selected components 0..5 are
  supported.
- Dense quadratic L=2 (D) and coupled L=0/L=2 (SD) cluster orbital
  solves (R92) use the same `solveClusterOrbital`/CLI `--channel D|SD`
  path as A=5, with the A=6 primitive scale F and diagonal floor; scalar
  many-body terms enter the SD L=0 block and generic table blocks enter
  through the L=2 quadratic kernels. R99 adds the direct separable
  singlet/triplet pair H0 (`force.separablePair` / `--separable-pair`) to
  the dense L=0/D/SD solves and reference SVM, including scalar 3NF/4NF
  H0 terms and the trap-matched alpha reference.
- Coupled `SD` cluster perturbative response (R93) uses the same
  `clusterChannel="SD"` path at A=6: L=0 reference plus L=2 response
  block, generic table/tensor W1 cross sources, deferred W2 cross terms;
  `--channel D` remains dense-only. Cluster L=2/SD reference SVM (R94)
  selects the dense R92 quadratic reference objective; R95 adds the
  PPI-inspired cluster perturbation inventory; R96 adds table-driven
  cluster Stage B (`--channel SD --iterate-tensor`, coupled L=0/L=2
  reference group with H0 table scalar-quadratic coupling, dense W1/W2
  and certified gap; O30 closed).

## Force sets (O44)

Set 0/1/2 are the declarative force-set schema selected by `force_set`.
The CLI inventory schema, overrides, A=2/A=5,6 channel rules and
record/CSV details are in
[`manual.md#force-set-schema-and-sets-o44`](manual.md#force-set-schema-and-sets-o44);
general perturbative options are in
[`manual.md#perturbative-runs-and-inventories`](manual.md#perturbative-runs-and-inventories).
All strengths and ranges are supplied externally in a resolved
inventory; no parameter is inherited silently between sets or
placements. The legacy
`prescription = su4-study|ppi-inspired|table-driven` path is a separate
compatibility interface and is not an alias for Set 1/2; its descriptions
below remain unchanged.

| set | H0 | W1 |
|---|---|---|
| Set 0 (`force_set=0`, `h0_model=su4-common`) | one `NNCommon` SU(4)-common separable Gaussian 2NF (equal singlet/triplet strengths and common `R_H0`); optional H0 `Scalar3NF`/`Model4NF` | one `SeparablePair` central+spin-spin separable 2NF (independent singlet/triplet strengths, common `R_W1`); `1S0`/`3S1` `DerivativeContact` terms; required `Scalar3NF`/`Model4NF` unless removed by `--no-w1-3nf`/`--no-w1-4nf`; no table |
| Set 1 (`force_set=1`, `h0_model=su4-common`) | same operator structure as Set 0 with an independent explicit parameter set `p1` | Set-0 W1 terms plus exactly one independent incremental `NNTablePotential` (`table-w1`, no H0 table) |
| Set 2 (`force_set=2`, `h0_model=separable-singlet-triplet`) | one `SeparablePair` central+spin-spin separable 2NF (common or independent singlet/triplet `R_H0`); optional H0 `Scalar3NF`/`Model4NF` | independent `SeparablePair` (common `R_W1`); `1S0`/`3S1` `DerivativeContact` terms; required W1 `Scalar3NF`/`Model4NF` unless disabled; no table |

All pair terms use separable Gaussian regulators. In the schema, H0
3NF/4NF terms are absent unless listed; explicit zero strength is present,
while disabling a required W1 3NF/4NF removes the term. **Fitted H0 3NF
example default (R219/R220):** the shipped shared Set-0/1 inventories
`examples/force-sets/set0/set0.inv` and `set1/set1.inv` (used by the
Set-0/1 triton and alpha jobs) include
`term label=3nf-h0 kind=Scalar3NF placement=H0 kappa_fm2=1.0
strength=12.1012896718457 regulator=none source=fit-B3H-8.4818MeV`.
This one-parameter strength was fitted with `scripts/fit_h0_3nf.py` to
the H0-only free-space 3H target `E0 = -8.4818 MeV` on the committed
320-shape triton basis; `kappa = (2/R_H0)^2 = 1.0 fm^-2` matches the
2NF `R_H0 = 2.0 fm`. The fit calibrates H0 only: the example W1 values
remain uncalibrated, so the full W2 result is overbound. Per-system A=2
deuteron inventories omit all many-body terms, and `--no-h0-3nf` removes
the fitted default when an H0-only 2NF run is wanted. `FittedShift` and
W2 terms are rejected in the new schema. Every Set 0/1/2 W1 uses the
same two [derivative contacts](manual.md#derivative-contacts-and-ope),
`1S0` and `3S1`, for all systems; `3P0` and `SD` contact channels remain
legacy-path capabilities and are not part of the predefined sets. The
harmonic [trap](manual.md#trap) remains in H0 for every set and system
(never W1/W2): `h0 >= 0` for A=2,3,4 and `h0 > 0` for A=5,6.

### Force-set capability matrix

| capability | A=2 | A=3 | A=4 | A=5 | A=6 | manual |
|---|---|---|---|---|---|---|
| H0 Set 0/1 SU(4)-common separable 2NF | yes | yes | yes | yes | yes | [link](manual.md#force-set-schema-and-sets-o44) |
| H0 Set 1 independent parameters | yes | yes | yes | yes | yes | [link](manual.md#force-set-schema-and-sets-o44) |
| H0 Set 2 separable central+spin-spin | yes | yes | yes | yes | yes | [link](manual.md#force-set-schema-and-sets-o44) |
| W1 separable central+spin-spin source | yes | yes | yes | yes | yes | [link](manual.md#force-set-schema-and-sets-o44) |
| W1 legacy table derivative contacts (`DerivativeContact`) | 1S0/3S1 | 1S0/3S1 | 1S0/3S1 | 1S0/3S1 | 1S0/3S1 | [link](manual.md#derivative-contacts-and-ope) |
| W1 analytic derivative pair (`DerivativePair`, S^(2) c2) | 1S0/3S1 (L=0) | 1S0/3S1 (L=0/1/2) | 1S0/3S1 (L=0/1/2) | S + P (ell=1 linear) | L=0 | [link](manual.md#analytic-w1-derivative-pair-derivativepair) |
| W1 3NF/4NF | n/a (rejected) | required unless disabled; 4NF zero | required unless disabled | required unless disabled | required unless disabled | [link](manual.md#many-body-projectors) |
| H0 3NF example default | n/a | Set 0/1 fitted `3nf-h0` in shared `setN.inv`; Set 2 none | Set 0/1 fitted `3nf-h0` in shared `setN.inv`; Set 2 none | none in per-system `nalpha.inv` | none in per-system `a6.inv` | [link](manual.md#force-set-schema-and-sets-o44) |
| Set-1 W1 table blocks | 1S0/3S1 | L=0: named 1S0/3S1/SD/DS/D3D1/3P0 + valid pw/scalar; L>0: 1S0/3S1 | same | S: 1S0/3S1; P: full linear set; SD: SD/DS/D3D1/L0<->L2 | L0: 1S0/3S1; SD: SD/DS/D3D1/L0<->L2 | [link](manual.md#momentum-space-nn-tables) |
| per trap CSV rows | 2 (`1S0`,`3S1`) | 1 | 1 | 1 | 1 | [link](manual.md#trap) |
| selected cluster components | n/a | n/a | n/a | 0..3 | 0..5 | [link](manual.md#force-set-schema-and-sets-o44) |
| all-component perturbative A=6 | n/a | n/a | n/a | n/a | deferred (no CLI mode) | [link](manual.md#force-set-schema-and-sets-o44) |

- **A=2 channel path:** the radial `d=1` basis is resolved into the two
  coupled S-wave channels `(S,T)=(0,1)` (`1S0`, `twoS=0,twoT=2`) and
  `(1,0)` (`3S1`, `twoS=2,twoT=0`). The SU(4)-common Set-0/1 H0 is
  degenerate between channels; the central+spin-spin W1 source is
  channel-diagonal, so channel-resolved references are sufficient. A=2
  supports S-wave separable pair/contact terms, S-wave Set-1 table
  blocks, optional trap and no 3NF/4NF; see
  [`manual.md#force-set-schema-and-sets-o44`](manual.md#force-set-schema-and-sets-o44).
- **A=3,4 explicit reference L:** the native cgv2 force-set path supports
  reference `L=0,1,2`. L=0 keeps the full named/pw/scalar Set-1 table
  and L=2 tensor/pair-wave response; L=1 or L=2 requires a reference basis
  with nonzero directions (primary block or v6/v5 `l1Basis`/`l2Basis`)
  and accepts only central `L'=L` W1 sources: separable central+spin-spin
  pair, `1S0`/`3S1` contacts, 3NF/4NF and S-wave `1S0`/`3S1` Set-1 table
  blocks. P-wave/SD/tensor response at L>0 is parked in O57.
- **Set-1 table:** `table-w1` is an independent incremental W1
  perturbation (no H0 table, no recalibration). `--nn-table-w1 PATH`
  supplies or overrides it. Records carry
  `inventory_tables=table-w1:<sha>` (no H0/contact entries),
  `nn_tables=w1:<sha>`, `w1_table_sha256=<sha>`, empty
  `h0_table_sha256=`, `pieces=incremental`, and W1 coverage; the CSV has
  47 columns with
  `force_set,h0_model,parameter_set,three_nf,pair_h0,pair_w1` appended,
  and `--pt-report` includes `table W1` provenance/coverage; see
  [`manual.md#momentum-space-nn-tables`](manual.md#momentum-space-nn-tables).
- **H0/W1 disable flags:** `--no-h0-3nf`/`--no-h0-4nf` and
  `--no-w1-3nf`/`--no-w1-4nf` remove the corresponding H0/W1 term before
  validation (so `--no-h0-3nf` removes the fitted `3nf-h0` default from
  shared Set-0/1 inventories); `manybody --inventory FILE [--basis FILE]`
  prints effective H0/W1 3NF/4NF terms
  (`h0_3nf = 1.0,12.1012896718457` for shared `set0.inv`/`set1.inv`);
  zero strength is a present term and is distinct from disabled/absent;
  see
  [`manual.md#perturbative-runs-and-inventories`](manual.md#perturbative-runs-and-inventories).
- **CLI/job many-body overrides:** `--term b,kappa,g` (job `term`) and
  `--term-w1 b,kappa,g` (job `term_w1`) replace the H0 or W1
  `Scalar3NF`/`Model4NF` list in a force-set inventory before the disable
  flags and validation (preserving an existing same-body-rank label when
  one is present). Pair and contact parameters have no CLI override and
  stay inventory-only; see
  [`manual.md#perturbative-runs-and-inventories`](manual.md#perturbative-runs-and-inventories)
  and [`manual.md#job-files-and-constants`](manual.md#job-files-and-constants).
- **A=5,6 component policy:** perturbation runs use one selected
  internal cluster component (A=5 components 0..3, A=6 components 0..5);
  W1 pair/table/contact sources must be component-diagonal in that
  path, and cross-component blocks are rejected with an explicit
  capability error. The coupled `SD` response keeps the selected L=0
  reference plus a five-component quadratic L=2 response block; see
  [`manual.md#force-set-schema-and-sets-o44`](manual.md#force-set-schema-and-sets-o44).
- **Tests/examples:** `TestSet0/1/2Inventory` (fast schema),
  `TestSet0/1/2Cli` (fast CLI), `TestSet0/1/2A2`/`A3A4`/`A5A6` (slow
  golden rows), and `TestSet0/1/2Examples` (`examples/force-sets/`).

## Pair-wave kernels and coverage

- Primitive orbital sectors are L=0 scalar, L=1 linear global-vector and
  L=2 quadratic global-vector bases; schema-v5/v6 fixtures carry separate
  `l2Basis`/`l1Basis` blocks selected by explicit-sector solves when
  present.
- Generic table blocks (`3P0`, `pw:<lp>,<l>,<s>,<j>,<t>`, `scalar:<l>`)
  are consumed in the Stage A response and in Stage B through the
  general quadratic-quadratic pair-wave kernel
  (`explicitPairWavePrimitiveQuadraticQuadratic`, O43), which builds the
  diagonal L=2(J') blocks for all coupled transforms (R72).
- Singlet pair-wave blocks with lp = l vanish between L=0 and L=2 by
  orbital-angular-momentum conservation. Triplet lp = l blocks are
  non-zero: their rank-2 spin-orbital part couples 2S_1/2 and 4D_1/2
  through the P-wave-pair x P-wave-spectator basis components, the same
  (L,S) change as the tensor force by another route.
- The 3P0 interaction acts through L=1 spectator P-waves at L=0/L=1; a
  total-J/component-aware L=1 reference H0 is not implemented (O42).
- **L=1 reference policy (decision, R100)**: the separate
  `svm --l1-reference` reference H0 is intentionally S-wave-only
  (1S0/3S1 blocks). All P/D/F/scalar/`pw:` blocks in the same table are
  reported as ignored by `tableCoverage(table, orbitalL=1)`, a non-zero
  ignored block warns, and `--nn-require-coverage` makes the run fail;
  no component-aware P-wave L=1 reference H0 is planned. Dynamical L=1
  response/Stage A/B pair-wave sources and the A=5 P linear cluster
  kernel still consume the full 3P0/`pw:`/`scalar:` blocks (including
  OPE 3P0 and `DerivativeContact channel=3P0`).

## Legacy standalone CLI apps and routing (R226-R232; opt-in)

R292 makes this section an opt-in legacy surface: configure with
`-DGAUSSCODE_BUILD_LEGACY_CLI=ON` to build the old cgv1 facade (installed
at `build/legacy/gausscode`, target `gausscode-cgv1`), the legacy core
library, cgv2 and the standalone apps below. The default build ships only
`gausscode`/`gausscode-expert` (new two-runner Set-0 core) and its core
physics tests.

The old facade is a thin in-process compatibility entry point over the
legacy shared entry points. The focused legacy entry points are:

- `gausscode-cgv2`: Set 0/1/2 force-set jobs (`run`, `job`, `capabilities`,
  `template`, `job --explain`, `job --keys`, `defaults`, `manybody`);
- `gausscode-basis`: basis generation/import (`gausscode basis` alias);
- `gausscode-svm`: SVM driver (`gausscode svm` alias);
- `gausscode-direct`: direct-Hamiltonian solves (dense/no-inventory jobs;
  rejects inventory/perturbative jobs with pointers to cgv2/legacy);
- `gausscode-legacy`: test/reference-only tool for legacy prescription/
  table-driven/PPI/W2 perturbative jobs (requires an inventory; rejects
  direct and force-set jobs, including force-set inventory content even
  when the job omits a `force_set` key).

The shared `gausscode_cli` library holds scalar parsers, job-key
metadata, per-front-end key policies and fixture/basis I/O;
`gausscode_apps` (legacy-only) holds the app entry points and the split
direct/legacy handlers (`GausscodeDirectHandler.cpp`,
`GausscodeLegacyHandler.cpp`). See O58/O59/O66 in `open-items.md` and
`archive/cgv1-app-split-plan.md`.

## Two-runner framework slice (R253/R254; default CLI R292)

R292 promotes the high-level two-runner to the default `gausscode`
binary, retires the temporary `gausscode-easy` target, and moves the old
cgv1/cgv2 CLIs, `gausscode_apps`, the legacy driver/table/inventory/EFT
support library `gausscode_legacy_core` (`ForceSetMaterialize`,
`OperatorInventory`, `PerturbativeSector`, `PpiProduction`,
`ResponseShapeSvm`, `SvmSpec`), `legacy/cpp/cgv2/`, the legacy tests and Python
UI/runner/fit tests behind
`-DGAUSSCODE_BUILD_LEGACY_CLI=ON` (default OFF). The default core is
`gausscode_core` without those drivers; the default test surface is the
two-runner tests plus retained core physics tests (including EFT/
momentum/tensor kernels). R294 moves the SVM kernel sources out of
default core into the leaf `gausscode_extended` backend (enabled by
`-DGAUSSCODE_BUILD_EXTENDED_PHYSICS=ON`, implied by legacy) and removes
SVM from the default two-runner CLI/API/capabilities; R296b removes the
NN-table carrier from core `Interaction` and routes table potentials
through `SolveExtras`; R297 moves the momentum/table/EFT kernels, headers
and tests into `gausscode_extended`/`cpp/inc-extended`, so default
binaries carry no table/EFT/SVM symbols (`TestDefaultIsolation`); the
legacy suite retains the SVM and table kernel tests. The old facade path in a legacy build is
`build/legacy/gausscode`; the cgv2 binary remains
`build/cgv2/gausscode-cgv2`.

- The plan module map is now split into targets: `gausscode_model`
  (INTERFACE `OperatorModel`), `gausscode_engine_api` (INTERFACE
  `Engine` port), `gausscode_engine_analytic` (`EngineAnalytic.cpp`),
  `gausscode_services` (input adapters, run preparation, preflight,
  record/output), and `gausscode_runner` (command dispatch/modules);
  metadata lives in `gausscode_cli`. No standalone service CLIs. The
  current layer/source map and the rule that cross-term range
  consistency belongs to the service/profile layer (not term parsing or
  the numerical kernel) are recorded in `two-runner-plan.md` §3,
  "Current implemented layer/source map (R266)".
- `RunnerMetadata` is the single table for both profiles: canonical
  kebab-case CLI options with temporary snake_case aliases, snake_case
  job keys, types/defaults/choices, per-command applicability, conflicts
  and required fields. The parser enforces applicability, boolean inline
  rejection, numeric/choice validation and conflicts; per-command
  `--help` lists only valid options (expert has no job keys).
- The engine port has typed `EngineCapabilities` plus
  `validateSupport`/`validate`; `capabilities`, `--check` and `--explain`
  use a shared capability block. The combined Set-0 core engine
  dispatches A=2..4 to the analytic branch and A=5/6 to the cluster
  branch (`maxParticles=6`, `cluster=true`); standalone backend
  capabilities keep their own solve limits. A=2 rejects any scalar
  many-body term, bodyRank must be 3 or 4, and unsupported
  contacts/tables/Set-1/Set-2 inventories are rejected by the core
  profile. `capabilities` accepts `--particles A` as a particle-count
  context when no basis is given (e.g. `deuteron-core.inv --particles
  2`), and suppresses the body-rank line for A=2; `job` requires a FILE
  and accepts flags before or after it. The capability report prints
  `cluster: A=5..6` and `capability: ok`.
- `gausscode` (default high-level profile since R292; formerly the
  temporary `gausscode-easy`) provides `job`, `run` and `capabilities`
  for the Set-0 core profile (`profile = core`,
  derivative-free `set0-core.inv` baseline with optional R269 analytic W1
  `DerivativePair`; A=2 no many-body, A=3 4NF zero/absent, A=4 3NF+4NF
  active; in the explicit L>0 primitives any `ManyBodyScalar` term with
  body rank `b=A` has an empty spectator space and vanishes, so A=3 3NF
  and A=4 4NF are zero at L=1/2 while A=4 3NF remains nonzero; R263/R264
  add derivative-free `a5-core.inv`/`a6-core.inv` profiles). R264 runs
  the A=5 (S/P,
  **P default**) and A=6 (L=0) selected-component cluster branch using
  analytic cluster primitives without the legacy `PerturbativeSector`
  driver; runs require a positive trap and are energy-only. Canonical
  A=5 naming in the two-runner profiles is `a5` (legacy `n-alpha`
  fixture system lines map to `a5`, while user system keys must use
  `a5`); `component` is required (A=5 0..3, A=6 0..5),
  `channel=P|S` is optional for A=5 and rejected for A=6.
  `component`/`channel` are rejected for A=2..4; records for A=5/6
  carry `channel=P|S|L0 component=N`. SD channels, tensor/OPE/p-wave W1
  terms and the dependent L=2 response-candidate SVM are deferred
  (O65); A=5/6 reference/response SVM remain unsupported.
  `gausscode-expert` provides explicit analytic `solve`/`perturb`
  commands (`--pair-h0`, `--pair-w1`, repeatable `--term`/`--term-w1`,
  plus A=5/6 `--component`/`--channel`). R265 moves the two-runner
  `profile = core` inventory reader to the gausscode-owned
  `CoreForceSet.h/.cpp` service; `gausscode_services` no longer includes
  `legacy/cpp/cgv2/` headers or links `cgv2_force_sets`, and the two-runner
  binaries depend only on gausscode libraries (`legacy/cpp/cgv2/` and
  `gausscode-cgv2` are opt-in legacy tools since R292; deletion remains
  O66). R266
  hardens the covered `profile = core` subset: W1 `SeparablePair`
  `vc`/`vsigma`, common H0 `a_fm`/`re_fm` targets and
  `pieces = incremental` are accepted; expected-set mismatches are
  checked before profile handling; per-channel target fields and other
  cgv2-only fields produce explicit `profile=core` errors. The legacy
  SVM spec/Stage-B and response-shape entry points now live in
  `SvmSpec.cpp`/`ResponseShapeSvm.cpp` and `tableContentDigest` in
  `Momentum.cpp` (both moved into the extended backend in R297), so the
  default runner link closure no longer pulls `PerturbativeSector.cpp.o`,
  `TablePotential.cpp.o` or `Momentum.cpp.o` (and those modules are not
  compiled at all unless the extended/legacy option is ON). Shared
  output is CSV/table; radii are deferred (O64) with explicit `n/a` and
  `radii=not-computed`, and radius-dependent options/job keys are
  rejected.
  R269 adds the analytic coordinate-space W1 `DerivativePair` (S^(2)
  c2 only) to the two-runner model, `profile=core` reader, easy/expert
  CLI, capability block (`EngineCapabilities::derivativePair`,
  `operators: pair.separable,pair.derivative,manybody.scalar` when the
  term is present; source token `pair.derivative:w1`) and analytic
  engines: A=2..4 use `explicitSectorDerivativePairPotential`
  (explicit L=0/1/2, with L>0 requiring direction-bearing bases;
  physical `1/R_ref^2` derivative factor), A=5 S/A=6 L=0 use the
  cluster scalar kernel, and A=5 P uses the raw polynomial linear
  primitive ell=1 kernel (no extra harmonic factor, matching
  `CG_FewBody [eq:primitive]`). The new
  operator takes `derivative_singlet_strength`,
  `derivative_triplet_strength` (MeV fm^2) and common `range_fm` (fm),
  plus `regulator`/`source`, and rejects legacy `channel`/`strength`/
  `table=` fields and `H0` placement. The A=5 P analytic-vs-table
  parity gate exposed a missing factor 2 in the mean-product terms of
  the legacy A=5 linear table kernel (the contraction term was
  unaffected); the A=5 cluster linear table kernel now carries the
  Gaussian moment's `2(mean products)+contraction` form, matching the
  analytic projector and the matched contact-table conversion for A=5
  P/S and A=6 L=0. R286 corrects the cluster A=5 linear harmonic
  factor to the raw-primitive unit convention in both the analytic
  derivative/separable kernels and the cluster linear table kernel, and
  fixes the shared pair-index permutation map between rotated spatial
  pairs and spin-isospin blocks (plus the same map in the
  scalar-quadratic and quadratic-quadratic cluster table kernels), so
  equal-strength `PairSeparable` reproduces the SU(4) spatial-identity
  `separable` interaction, including A=5 S/P and A=6 L=0. R270 extends
  the same Gaussian-moment factor-2 correction to the explicit A=3/4
  L=1 table kernel
  (`explicitPairWavePrimitiveLinearLinear`) and restores its
  normalized-linear harmonic factor `3/(4 pi)` (the table path had
  `3/(2 pi)`); the A=3/4 analytic-vs-table parity gate now matches to
  machine precision, while the analytic trapped-3n benchmark path is
  unchanged. R271 adds the independent position-space P/F linear
  reference and a pinned end-to-end table-driven A=3 L=1 H0/W1 anchor.
  Range
  consistency is warn-only and only when `DerivativePair` is present:
  stderr warnings plus record token
  `range_warnings=derivative_w1,w1_h0` (only emitted when nonempty);
  no hard rejection. Dedicated committed inventories
  `set0/{deuteron,triton,alpha,a5,a6}-core-c2.inv` and golden rows
  `set0/core-c2-golden.txt` cover all supported scalar/A=5 P kernels
  without changing `set0-core.inv` or `core-golden.txt`.
- R301 adds analytic A=2..4 excited-level support via NTE to the
  two-runner surface: `levels` is the number of H0 roots reported per
  case, `reference_level` (CLI `--reference-level`/`--reference_level`)
  is the 0-based perturbation reference (`0 <= reference_level < levels`),
  and defaults stay `levels=1`, `reference_level=0`. The ground
  `reference_level=0` path remains the unchanged PT1 solver; an excited
  reference (`reference_level > 0`) sums the full retained W1 matrices
  already assembled by `EngineAnalytic`, samples the retained
  `H0 + x W1 + x^2 W2` complex spectrum with `retainedHamiltonianSample`
  (`W2 = 0` in the current Set-0 analytic engine), and projects E0/E1/E2
  and retained `psi1` with `taylorScan`. Exact/near-degenerate excited
  references and ambiguous complex branches are rejected explicitly;
  `taylorScan` rejects failed circles and falls through to smaller
  radii. Each case emits rows `index=0..levels-1` with only the
  `index == reference_level` row carrying PT/NTE coefficients; other
  rows are H0-only. `stop_at=H0` emits H0-only rows for all levels and
  `stop_at=W1` keeps E1 with E2 zero. Two-runner CSV appends the
  trailing `reference_level` column (48 columns; legacy cgv1/cgv2 stays
  47), table output prints the level/reference state, and records carry
  `levels=N reference_level=M`. A=5/6 cluster excited references remain
  deferred and reject `levels != 1` or `reference_level != 0`.
  User-facing excited-state/state export is unchanged; NTE `psi1` is
  retained for tests/benchmarks. Tests: TestTaylor excited toy with
  full H0/W1/W2, `psi1` and observable vs retained-model direct-W2,
  2-level branch/radius rejection, degenerate branch-ambiguity
  diagnostic; TestTwoRunnerEngine A=3/A=4 NTE excited rows vs
  independent retained H0/W1 spectral and small-x finite-difference
  references plus level/reference validation; TestTwoRunnerCli easy/
  expert excited CSV/table/record/help/job-key and invalid-level gates.
- R302 hardens the R301 NTE path: `retainedHamiltonianSample` accepts an
  optional continuation seed (previous `psi`) so `EngineAnalytic` follows
  one analytic eigenbranch around each Cauchy circle and rejects a
  continuation/fresh-branch mismatch (monodromy or branch switching);
  NTE Taylor coefficients are checked for non-real imaginary parts beyond
  their error bars instead of silently taking `.real()`; `taylorScan`
  catches only `std::runtime_error` sample failures per radius and lets
  deterministic `std::invalid_argument` errors propagate. TestTaylor adds
  the branch-tie continuation test and invalid_argument propagation gate.
- R294 removes reference-state and response-ket SVM options from the
  default two-runner surface (`gausscode`, `gausscode-expert`): the
  parser rejects `--reference-svm`, `--response-svm`,
  `--response-candidates`, `svm_*` and `response_svm*` job keys, and
  default capabilities no longer report SVM lines. The default record
  keeps inert `reference_svm=off response_svm=off` tokens and the CSV
  keeps `off`/`0` columns for schema stability. SVM remains available
  in the opt-in legacy/extended build (`gausscode-svm`, legacy cgv1/cgv2,
  `TestSvm`, `TestResponseSvm`, `TestSvmApp`); R257/R259 behavior and
  O68 policy remain legacy-side documentation.
- R261/R262 add `gausscode-expert basis` backed by the shared
  `BasisService` (`BasisService.cpp`/`BasisCli.cpp` in
  `gausscode_basis_service`); generation/import covers L=0/L=1/L=2
  (`--orbital-l 0|1|2`, `--l1-widths/--l1-directions`,
  `--l2-widths/--l2-directions`) and delegates to the same implementation
  as `gausscode-basis`/`gausscode basis`. R262 moves basis option
  metadata/parsing/help to the single runner metadata table (including
  multi-value `--traps` and the `--overlap_tolerance` alias), documents
  import-required fields, and keeps basis-only binaries free of the cgv2
  force-set link dependency; no new service binary.
- Numeric golden rows for Set-0 core (`set0/core-golden.txt`) match a
  temporary copy of the default Set-0 inventory with W1 derivative-
  contact strengths set to zero (O63); energies/ranks/response/source
  splits match, radii are ignored, and target metadata is
  derivative-free. Per-system `set0/{deuteron,triton,alpha}-core.inv`
  preserve the matching parameter-set provenance; `TestTwoRunnerGolden`
  regenerates and checks the committed rows and source-name/source-split
  parity against the legacy zero-contact driver. R264 adds
  `set0/a5a6-core-golden.txt` for the A=5 P/S and A=6 L=0 toy cluster
  rows; `TestTwoRunnerEngine` checks those committed rows and the engine
  against the legacy cluster driver (including full default-P
  row/source-split parity), and `TestTwoRunnerCli` checks the easy CSV
  rows plus expert A=5 S/A=6 L=0 parity and negative cluster controls.
  R269 adds `set0/core-c2-golden.txt` and dedicated
  `set0/{deuteron,triton,alpha,a5,a6}-core-c2.inv` contact fixtures
  (common 1.7 fm ranges, no `range_warnings`), covering A=2..4 L=0,
  A=5 P/S and A=6 L=0; `TestTwoRunnerCli` checks the easy CSV rows and
  records while `TestTwoRunnerEngine` checks kernel parity, finite
  differences, component diagonality, linearity, stop levels and
  malformed-input boundaries.
- Legacy cgv1/cgv2 behavior is retained only in the opt-in legacy build;
  full Set-0 inventory and O63/O64 boundaries are unchanged for those
  legacy table paths. The analytic core W1 `DerivativePair` slice is
  landed under O63 while full legacy/Set-1/Set-2 contact migration remains
  open; see `manual.md` "Two-runner CLI" and `two-runner-plan.md`.

## Register pointers

- O21: OPE, derivative contacts and S-D couplings (active; remaining
  P5-3c is optional; R269 lands the analytic core W1 `DerivativePair`
  S^(2) slice under O63 while legacy P-wave/SD contact paths remain).
- O63: derivative-contact analytic redesign (open partial; R269 lands
  the two-runner `profile=core` analytic W1 `DerivativePair` for A=2..4
  S-wave, A=5 S/P and A=6 L=0 with warn-only range policy and dedicated
  `core-c2` fixtures/goldens; legacy table `DerivativeContact` and
  Set-1/Set-2 migration remain open).
- O30: A=5,6 SU(4)-breaking and generic nn2b forces (closed by R75–R96:
  dense S/P/D/SD cluster solves and generic table kernels in R92, SD
  perturbative response R93, L=2/SD reference SVM R94, PPI-inspired
  cluster inventory R95 and table-driven cluster Stage B coupled
  reference R96).
- O33: closed by R100 (many-body W1/W2 sources R85; 3P0 L=1 derivative
  contacts and OPE channel mapped to L=1 `3P0` pair-wave sources R97/R100;
  production PPIG400 PPI fit preset/inventory/fixture/rows R100).
  R104 adds the production W1 scalar 3NF `FittedShift` and its
  regression rows; broader calibration/cutoff refits and 4NF/uncertainty
  choices stay in O26.
- O42: L=1 reference H0 limitation (closed by R70; policy documented in
  R100).
- O43: Stage B diagonal pair-wave blocks and cache hardening (closed by
  R72); R73 added independent pair-wave reference/consistency gates.
- O44: force-set refactor closed by R114–R120: declarative Set 0/1/2
  schema/reader, A=2 channel path, A=3–6 explicit/cluster realization,
  Set-1 standalone W1 table, Set-2 separable H0/W1, record/CSV fields,
  layered Set-N test labels/check targets and committed
  `examples/force-sets/` tiers; legacy PPI/table-driven paths retained,
  all-component A=6 perturbation remains future work.
- O50: cgv2 M_T and quantum-number exposure closed (R157/R178):
  `QuantumContext`/`quantumContextRecord`/`ObservableCharacter`; R178
  adds `PerturbativeSectorSpec::twoMT`, the cgv1 `--two-mt`/`two_mt`
  CLI/job input and record field, direct A=3/4 M_T proton/neutron
  insertions in the highest-weight reference space, and enables
  `supportsExplicitMT` in the cgv1 backend descriptor.
- O54: cgv2 thin CLI (`gausscode-cgv2`, R179–R190): `capabilities`,
  `run` and `job FILE [key=value ...] [--format csv|table|wide] [--check]`
  (R190; shared cgv1 job keys plus cgv2-only `particles`/`orbital_l`/
  `channel`/`component`/`state`, strict unknown-key rejection and
  record `job=`) over the Set 0/1/2 reader/adapter with 47-column
  CSV/table (full-row parity with the cgv1 force-set path, including
  Set-1 table provenance and all 15 committed `setN/*.job` files),
  compact provenance record, `--check` full adapter preflight with no
  writes, and `--state FILE` reference/psi1 export (state file v3 plus
  record pointer/hash; single-channel A=3..6); see `manual.md` "cgv2 CLI
  (`gausscode-cgv2`)" and `cgv2.md`; R192 rejects unknown `--options`
  in job mode (only `--format`, `--check` and `--help`/`-h` are
  accepted; cgv1 `gausscode job` has the same rejection). R236 adds
  cgv2 `--format table` compact vertical summary and `--format wide`
  full-width grid output; cgv1 remains `csv|table`. R238 adds named
  `sector` syntax (`L=0, S=1/2, J=1/2, T=1/2, parity=+`, legacy
  positional still accepted) in the shared parser/templates/explain. R240
  shows resolved 3NF/4NF terms in the cgv2 table summary (under
  `many-body inventory:`) and `job --explain`.
- O58/O59: cgv2-first CLI migration and cgv1 app split (R226-R232
  implemented; shared `gausscode_cli`/`gausscode_apps`, focused apps and
  permanent facade; O59 evaluates facade retirement); see
  `docs/archive/cgv1-app-split-plan.md`.
- O56: scattering-length/effective-range H0 pair targets and independent
  pair ranges (R199): `NNCommon` common `a_fm`/`re_fm` (+ optional
  `range_fm`) and Set-2 H0 `SeparablePair` per-channel
  `singlet_{a,re,range}_fm`/`triplet_{a,re,range}_fm` (exactly two of
  `{a, r_e, R}` per channel, attractive branch, resolved with the
  fixture `physconst`; W1 targets rejected); Set-2 H0 independent
  `R_s`/`R_t` with `pair_h0` record `range_s`/`range_t`; job/CLI
  overrides `pair_h0_*`; capabilities `pair_targets`/`pair_observables`
  lines; core resolver in `SeparableScattering.h` (`TestSeparableScattering`);
  schema/job inputs accept the attractive branch only and reject
  repulsive-only targets (`a > 0`, `r_e <= 0`) and `a = 0`; Set-2 common
  `range_fm` targets record `R=..;` in `pair_targets`; R201 always emits
  `pair_observables` (capabilities line and record token) for the
  resolved H0 pair (strengths or targets), documents/tests that job
  `pair_h0_*` overrides replace the inventory H0 pair entirely and that
  partial overrides are rejected without fallback; the UI summary shows
  `H0 a/r_e:` from the record token; R202 adds native default H0 pair
  targets (`defaultH0PairTargets`/`pairDefaultTargetsRecord`, Nijmegen
  PWA values, Set 0/1 SU(4) average, Set 2 per-channel), `gausscode-cgv2
  defaults --force-set N`, the `pair_default_targets:` capabilities line,
  and UI prefilled target fields/`deuteron new` defaults (with
  `--no-default-targets`).
- O47: CLI output/UI done (R170–R173, audit fixes R176): native
  `--format csv|table` (job key `format`, also `job --format`) table
  output with default CSV/record unchanged (`TestReport`); standalone
  Python CSV report `scripts/gausscode_report.py` (16/47-column reader,
  select/filter/sort, text/Markdown, compare deltas, optional plot;
  `TestGausscodeReport`); thin job runner `scripts/gausscode_run.py`
  (presets, preflight, per-run outputs, `summary.json`;
  `TestGausscodeRun`); see `manual.md` "Output formats (O47)",
  "Python report (O47)", "Python job runner (O47)" and
  `archive/cli-ui-plan.md`.
