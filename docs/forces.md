# Force and interaction capabilities

Status snapshot of the force models, the harmonic-oscillator trap and
the particle numbers (A=2 deuteron, A=3, 4, 5 n-alpha, 6) the native
C++ tree supports. The CLI parameters for each capability are in
[`manual.md`](manual.md); solver architecture and module map are in
[`solver.md`](solver.md); open gaps are tracked in
[`open-items.md`](open-items.md) (O21 active; O33 closed by R100; O30 closed by R96). Code
comments are canonical for interfaces; this memo is the capability
index.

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
| spin-local 2NF | `(V_c + V_sigma sigma_i.sigma_j) exp(-r_ij^2/R^2)` | `Interaction` kind `spin-local` | 3-6 (A=5 S, A=6 L=0) |
| separable singlet/triplet 2NF | independent 1S0 / 3S1 Gaussian projectors | `SeparablePairForce`; `Interaction::separablePair`; `NNSinglet`, `NNTriplet` | 3–6 (A=3,4 explicit; A=5,6 direct dense/SVM S/P/D/SD; PPI perturbative) |
| nn2b NN table | Y-projected momentum-space partial-wave blocks | `NNTable`; `NNTablePotential` | 2–6 (SU(4) path 3S1 S only at A=5,6; spin-local dense/PT generic blocks) |
| derivative contacts | `C2 (p'^2+p^2) f(p') f(p)` on 1S0/3S1, `CP0 p'p f(p') f(p)` on 3P0, `C2SD` on S-D | `DerivativeContact` | 3–6 (A=5,6 perturbative P/suitable cluster channels) |
| static OPE | central, tensor and 3P0 partial-wave blocks, Gaussian leg regulator | `OPE`; `eftOpeTable`; `eftOpeChannelBlocks` | 3–6 (A=5,6 table blocks/PPI; 3P0 pair-wave source) |
| fitted shifts | perturbation correction of a fitted term | `FittedShift` | 3–6 (A=5,6 perturbative PPI/table paths; legacy inventory schema only) |
| force-set inventory schema | declarative Set 0/1/2 H0/W1 pair + many-body placements | `force_set`, `h0_model`, `parameter_set`, `SeparablePair` | Set 0/1 SU(4)-common separable H0, Set 2 separable central+spin-spin H0, W1 separable pair; A=2-6 wired (A=2 S-wave first cut); Set-1 standalone incremental W1 table source wired |
| A=2 force-set channel path | channel-resolved 1S0/3S1 radial Gaussian H0 + W1 separable pair/contacts | `PerturbativeSector` A=2 explicit channel, CLI deuteron `--inventory` | A=2 S-wave first cut (no 3NF/4NF, no SD/3P0 contacts/non-S-wave blocks); legacy dense deuteron unchanged |
| Set-1 W1 table source | standalone incremental W1 nn2b table (no H0 table) | `TableW1Source`; `--nn-table-w1`; `table-w1` inventory term | A=2 S-wave; A=3/4 full named/pw/scalar; A=5/6 S/L0 S-wave; A=5 P full; A=5/6 SD S-wave+SD/L0<->L2; record/CSV W1 table provenance |
| Set-2 separable H0/W1 | independent central+spin-spin separable 2NF in H0 and W1 | `force_set=2`; H0/W1 `SeparablePair`; `spec.separableH0` | A=2 channel path, A=3,4 explicit sectors, A=5,6 selected-component/SD-response cluster paths; golden rows in `TestSet2A2`/`TestSet2A3A4`/`TestSet2A5A6` |
| Force-set example tiers | committed tiny A=2–6 jobs, fixtures, tables and per-system inventories | `examples/force-sets/set{0,1,2}` | `TestSet0/1/2Examples` (`setN;examples;fast;cli`) |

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
the L=0 reference and the L=1/L=2 response blocks; every trap in the
list produces one output row. The basis width scale `h/K` is a basis
parameter independent of the trap `h0`. See
[`manual.md#trap`](manual.md#trap).

## Capability table

`yes` = supported; `H0 only` = iterated in the reference Hamiltonian
only; `no` = rejected. The last column links to the CLI manual.

| capability | A=3 | A=4 | A=5 | A=6 | manual |
|---|---|---|---|---|---|
| SU(4) separable/local Gaussian 2NF in H0 | yes | yes | yes | yes | [link](manual.md#su4-pair-forces) |
| SU(4) scalar separable 3NF in H0 | yes | yes | yes | yes | [link](manual.md#many-body-projectors) |
| SU(4) scalar separable 4NF in H0 | n/a | yes | yes | yes | [link](manual.md#many-body-projectors) |
| separable singlet + triplet S-wave 2NF | yes | yes | yes (direct dense/SVM S/P/D/SD; PPI perturbative S/P/SD) | yes (direct dense/SVM L=0/D/SD; PPI perturbative S/P/SD) | [link](manual.md#spin-local-force-and-explicit-sectors) |
| local spin-local `V_c + V_sigma sigma.sigma` | yes (dense) | yes (dense) | yes (S/P/D/SD, dense) | yes (L=0/D/SD, dense) | [link](manual.md#spin-local-force-and-explicit-sectors) |
| W1 shift of singlet/triplet strength | yes | yes | yes (PPI perturbative) | yes (PPI perturbative) | [link](manual.md#inventory-term-kinds) |
| two-derivative contacts 1S0/3S1/SD | yes | yes | table blocks (S/P/D/SD) | table blocks (L=0/D/SD) | [link](manual.md#derivative-contacts-and-ope) |
| static OPE central/tensor | yes | yes | table blocks (S/P/D/SD) | table blocks (L=0/D/SD) | [link](manual.md#derivative-contacts-and-ope) |
| 3NF coupling shift (`FittedShift` in W1; W2 optional) | yes | yes | yes (cluster W1, L=0 block) | yes (cluster W1, L=0 block) | [link](manual.md#perturbative-runs-and-inventories) |
| 4NF as perturbation (W1/W2) | n/a (zero) | yes | yes (L=0 reference block) | yes (L=0 reference block) | [link](manual.md#perturbative-runs-and-inventories) |
| nn2b table, SU(4) path (`--nn-table`) | yes | yes | 3S1 S only | 3S1 S only | [link](manual.md#momentum-space-nn-tables) |
| nn2b table, spin-local `--nn-table` | yes | yes | yes (S/P/D/SD dense; generic blocks) | yes (L=0/D/SD dense; generic blocks) | [link](manual.md#momentum-space-nn-tables) |
| nn2b table, table-driven PT (Stage A/B) | yes | yes | yes (cluster S/P/SD) | yes (cluster S/P/SD) | [link](manual.md#perturbative-runs-and-inventories) |
| spin-local reference SVM | yes | yes | yes (S/P/D/SD) | yes (L=0/D/SD) | [link](manual.md#reference-and-response-svm) |
| perturbation theory (`--inventory`) | yes | yes | yes (single cluster component S/P; SD L=2 response) | yes (single component L=0; SD L=2 response) | [link](manual.md#perturbative-runs-and-inventories) |
| explicit spin-isospin sectors (S,T; L=0/1/2) | yes | yes | no | no | [link](manual.md#spin-local-force-and-explicit-sectors) |
| retained HO trap, optional | yes | yes | mandatory | mandatory | [link](manual.md#trap) |

## Per-system notes

### A=2 (deuteron)

- SU(4) solver: separable/local 2NF (`force` line, `solveNucleus`),
  optional trap (`h0 >= 0`), NN table 3S1 S-S block (`--nn-table`) and
  spatial SVM with the same force/table paths; basis generation/import
  use the generic A=2 `d=1` width files.
- No spin-local explicit sectors, no many-body projectors and no
  perturbative driver (O33/O30).

### A=3 (triton)

- SU(4) spatial solver: separable/local 2NF, 3NF, optional trap, NN
  table 3S1 block, dense or Lanczos.
- Explicit spin-local solver and SVM: L=0 (and L=1, L=2) sectors, all
  (2S, 2T) sectors; dense only.
- Perturbative driver (L=0 reference): `su4-study` (local SU(4) H0 with
  common NN strength, `NNCommon`, optional 3NF/4NF H0), `ppi-inspired`
  (separable singlet/triplet H0 + 3NF in H0, 4NF fits W1 by default),
  `table-driven` (designated H0/W1/W2 nn2b tables, optional 3NF in H0,
  no 4NF). W1/W2 accept OPE, derivative contacts, `FittedShift` of
  fitted singlet/triplet/OPE/contact/3NF terms, `Model4NF` (accepted but
  its body rank exceeds A, so the matrix element is zero) and generic
  pair-wave table blocks. The target 3NF shift is `FittedShift` of
  `Scalar3NF` in W1; the production PPIG400 inventory includes `3nf-w1`
  fitted to hold `B(3H)` with E0 + E1.
- `su4-study` cannot express spin-split corrections: `NNSinglet`/
  `NNTriplet` are forbidden and `NNCommon` has no shift mapping. Use
  `ppi-inspired` with equal singlet/triplet strengths for an
  SU(4)-symmetric H0.
- 3NF/4NF W1/W2 sources use the same scalar projector matrices as H0;
  Taylor/Cauchy-circle and direct source-element checks cover them.
- Stage B iterated tensor (`--iterate-tensor`, table-driven) uses the
  maximal partner spin S'=3/2 with the four L=2 total-J transforms
  J'=1/2, 3/2, 5/2, 7/2 (5 reference blocks including L=0).

### A=4 (alpha)

- Same solver and inventory options as A=3, plus 4NF in H0 for every
  prescription (`Model4NF`, placement H0; table-driven forbids it).
- Spin-split corrections and derivative contacts work as for A=3.
- 4NF in W1/W2 and `FittedShift` of `Scalar3NF`/`Model4NF` (delta
  strength at the base kappa) are supported by the perturbative driver;
  target Set 1/2 place the 4NF directly in H0 and the scalar 3NF shift
  in W1 (`FittedShift` of `Scalar3NF`), with W1 as the target placement
  and W2 available for further perturbations.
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
  The spin-local perturbative driver (`--inventory`, R87/R88) works in
  one selected internal cluster component channel (default component 0):
  S/P orbital channels, scalar many-body and L=0 1S0/3S1 W1/W2 sources,
  plus A=5 P-channel higher partial-wave table/pair-wave sources,
  `su4-study`, `ppi-inspired` and table-driven inventories (R95);
  PPI-inspired uses the analytic separable singlet/triplet pair H0,
  scalar 3NF/4NF H0 terms, zero-strength spin-local basis force and
  separable NN coupling `FittedShift` sources; R96 adds table-driven
  cluster Stage B (`--channel SD --iterate-tensor`, coupled L=0/L=2
  reference group, dense W1/W2, block radii, certified gap).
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
  (`svm a6`, L=0/D/SD) is supported (R86/R94), and the spin-local perturbative
  driver (`--inventory`, R87) supports one selected internal cluster
  component (component 0 is S=1,T=0; components 3..5 are S=0,T=1),
  scalar many-body and L=0 1S0/3S1 W1/W2 sources, `su4-study` and
  table-driven inventories.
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

## Target force sets

### Set 1: SU(4)-invariant H0

H0: separable SU(4) 2NF + scalar separable 3NF. W1/W2 sources:
spin-split central/spin-spin 2NF, two-derivative 2NF, scalar 3NF
coupling shift in W1, separable scalar 4NF, and nn2b table pieces.

| requirement | A=3 | A=4 | A=5 | A=6 |
|---|---|---|---|---|
| H0 separable SU(4) 2NF + 3NF | H0 | H0 | H0 | H0 |
| central + spin-spin (1S0 != 3S1) | W1 `FittedShift` | W1 `FittedShift` | H0 direct (S) | H0 direct (L=0) |
| two-derivative 2NF | W1 contacts | W1 contacts | H0 direct (S) | H0 direct (L=0) |
| scalar 3NF shift | W1 | W1 | cluster W1 | cluster W1 |
| scalar 4NF model | n/a | H0 model | H0 model | H0 model |
| nn2b tables | W1 table-driven | W1 table-driven | H0 direct S/P/D/SD | H0 direct L=0/D/SD |

At A=5,6 the spin-local `V_c+V_sigma sigma.sigma` force, the
independent separable singlet/triplet pair force
(`Interaction::separablePair`, fixture `separable_pair`, CLI
`--separable-pair`, R99), scalar 3NF/4NF `--term` projectors, and
NN-table blocks (including derivative contacts) are direct dense-H0
model terms in the S/P channels and dense D/SD orbital channels (R92);
A=5 P-channel 3P0/L>0 table blocks use the linear cluster kernel (R88),
and the D/SD channels consume all named/pw/scalar table blocks through
the scalar-quadratic and quadratic-quadratic cluster kernels. The
optional `SD` perturbative response adds an L=2 response block around
the L=0 reference (R93); the cluster L=2/SD reference SVM landed in R94,
the PPI-inspired cluster perturbative inventory in R95 and the cluster
Stage B coupled reference in R96. The W1 scalar 3NF shift is the
perturbative entry at A=5,6: it is placed in W1 via the cluster driver
on the L=0 reference block (single selected cluster component or the
L=0 reference block of the coupled SD path). At A=3,4 the spin-split
pair term is `FittedShift` of `NNSinglet` and `NNTriplet` in W1
(ppi-inspired; equal H0 strengths give the SU(4) limit); the scalar 3NF
shift is `FittedShift` of `Scalar3NF` in W1, with the production PPIG400
preset fitting `3nf-w1` to hold `B(3H)` with E0 + E1 (R104). The
two-derivative terms are momentum-space regulated contacts (no
position-space derivative force). Table-driven sets cannot combine with
`Model4NF` or `NNSinglet`/`NNTriplet`. The perturbative driver also
accepts `Model4NF` in W1/W2 and `FittedShift` of `Scalar3NF` in W2.

### Set 2: SU(4)-breaking H0

H0: separable central + spin-spin 2NF and separable Gaussian 3NF.
W1/W2 sources: two-derivative central/spin-spin terms, separable scalar
4NF, scalar 3NF shift in W1, and nn2b table pieces.

| requirement | A=3 | A=4 | A=5 | A=6 |
|---|---|---|---|---|
| H0 central + spin-spin 2NF + 3NF | H0 | H0 | H0 direct (S) | H0 direct (L=0) |
| two-derivative 2NF | W1 contacts | W1 contacts | H0 direct (S) | H0 direct (L=0) |
| scalar 3NF shift | W1 | W1 | cluster W1 | cluster W1 |
| scalar 4NF model | n/a | H0 model | H0 model | H0 model |
| nn2b tables | W1 table-driven | W1 table-driven | H0 direct S/P/D/SD | H0 direct L=0/D/SD |

At A=5,6 the Set 2 two-body/4NF entries follow the same direct dense-H0
semantics as Set 1 (the scalar 3NF shift is in W1 through the cluster
perturbative driver, as for Set 1): the spin-local
`V_c+V_sigma sigma.sigma` force and the independent separable
singlet/triplet H0 (`SeparablePairForce` in `Interaction::separablePair`,
fixture `separable_pair`, CLI `--separable-pair`) both enter the dense
S/P/D/SD channels and reference SVM (R99), with scalar 3NF/4NF `--term`
projectors and table/contact blocks through the linear and quadratic
cluster kernels (R88/R92). Pair-strength shifts are represented by
the combined separable H0 strengths in the dense model solve (and match
the PPI `FittedShift` W1 expectation in R99). Optional SD perturbative
L=2 response (R93), cluster L=2/SD reference SVM (R94), PPI-inspired
cluster perturbation (R95) and cluster Stage B coupled reference (R96)
remain available. At A=3,4 this is the `ppi-inspired` prescription:
`NNSinglet` + `NNTriplet` + `Scalar3NF` in H0; W1 takes
`DerivativeContact` (1S0, 3S1, SD), `OPE`, fitted pair shifts, and the
scalar 3NF `FittedShift` (the production PPIG400 inventory includes
`3nf-w1`, R104).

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

## Register pointers

- O21: OPE, derivative contacts and S-D couplings (active; remaining
  P5-3c is optional).
- O30: A=5,6 SU(4)-breaking and generic nn2b forces (closed by R75–R96:
  dense S/P/D/SD cluster solves and generic table kernels in R92, SD
  perturbative response R93, L=2/SD reference SVM R94, PPI-inspired
  cluster inventory R95 and table-driven cluster Stage B coupled
  reference R96).
- O33: closed by R100 (many-body W1/W2 sources R85; 3P0 L=1 derivative
  contacts and OPE channel mapped to L=1 `3P0` pair-wave sources R97/R100;
  production PPIG400 PPI fit preset/inventory/fixture/rows R100).
  R104 adds the production W1 scalar 3NF `FittedShift` and its target
  rows; broader calibration/cutoff refits and 4NF/uncertainty choices
  stay in O26.
- O42: L=1 reference H0 limitation (closed by R70; policy documented in
  R100).
- O43: Stage B diagonal pair-wave blocks and cache hardening (closed by
  R72); R73 added independent pair-wave reference/consistency gates.
