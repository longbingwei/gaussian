# CG-v2 clean force-set plan

Status: detailed design plan (not yet implemented). The directory and C++
namespace for the trial implementation are `cgv2`. This plan distills the
declarative Set 0/1/2 force-set model from the current codebase and makes
the physics explicit before fixing implementation details.

## Planning guideline

Write the physics specification before the code design. State every
operator family, channel, placement, per-system capability and boundary
with the legacy code explicitly; do not rely on shorthand such as
"complete applicable contacts" without listing the channels.

Implementation details may be deferred while the plan is carried out.
The plan fixes the physics contract, schema semantics, provenance
requirements and acceptance tests. Module names, internal data
structures, parser helpers, storage layout, adapter internals and test
target names can be chosen during implementation as long as they preserve
the contract below.

Documentation should move with the code it describes. Do not create a
standalone commit for only a few lines of documentation; batch small doc
edits with the adjacent code/feature/plan split or a substantive doc
update.

## Scope and boundary

`cgv2` is a clean declarative layer for the predefined force sets
**Set 0, Set 1 and Set 2**. It owns:

- the Set 0/1/2 physics contract and canonical resolved data;
- the force-set-only inventory reader and canonicalization;
- schema validation, per-system capability validation and provenance;
- a thin adapter to the existing `gausscode::PerturbativeSectorSpec`
  operator/perturbation layer.

The following are **outside** Set 0/1/2 and outside `cgv2`:

- legacy `prescription = su4-study|ppi-inspired|table-driven`;
- `FittedShift`, `OPE`, `NNSinglet`/`NNTriplet`;
- table-driven Stage B / `--iterate-tensor`;
- `W2` and cumulative-table conventions;
- local spin-local `V_c + V_sigma sigma_i.sigma_j` as a Set model;
- `3P0` and `SD` **DerivativeContact** interactions.

Legacy behavior remains available in the existing implementation while
`cgv2` is developed and used as an oracle. All-component A=6
perturbation remains deferred (O45); this plan covers selected-component
A=5/6 perturbation only.

## Notation and conventions

- \(A\) is the particle number, \(A=2,\dots,6\).
- Spin-isospin pair channels are labelled by `(S,T)`:
  - `1S0`: \((S,T)=(0,1)\), \(\sigma_{12}=\sigma_1\cdot\sigma_2=-3\);
  - `3S1`: \((S,T)=(1,0)\), \(\sigma_{12}=+1\);
  - `3P0` and `SD` are separate partial-wave/channel labels and are not
    derivative-contact channels in Set 0/1/2.
- A normalized separable Gaussian pair projector with range \(R\) is
  \(\widehat P_R = |\varphi_R\rangle\langle\varphi_R|\) with
  \(\varphi_R(r)=\left(2/(\pi R^2)\right)^{3/4}e^{-r^2/R^2}\).
- Pair strengths in Set 0/1/2 are canonical singlet/triplet strengths
  with a **common range** per term:
  - `h0Pair`: Set 0/1 common pair or Set 2 separable pair;
  - `w1Pair`: independent W1 separable pair for every set.
- Central/spin-spin input is written
  \((V_c+V_\sigma \sigma_{12})P_R\). If supplied in that form, it is
  converted once to canonical strengths:
  \[
    g_s = V_c - 3V_\sigma,\qquad g_t = V_c + V_\sigma .
  \]
  The same conversion is written \(C_0^s=C_s-3C_t\),
  \(C_0^t=C_s+C_t\) in the theory note. Stored values and records use
  singlet/triplet strengths, never raw `vc`/`vsigma`.
- The local spin-local force
  \((V_c+V_\sigma\sigma_{12})e^{-r_{ij}^2/R^2}\) is a separate
  legacy/direct-dense model and is **not** the Set 2 H0 pair force.
  Set 2 H0 is a separable Gaussian projector model.
- A `DerivativeContact` term is a two-derivative momentum-space contact
  attached to its table channel:
  \(C_{2s}(p'^2+p^2)f_\Lambda(p')f_\Lambda(p)\) on `1S0` and
  \(C_{2t}(p'^2+p^2)f_\Lambda(p')f_\Lambda(p)\) on `3S1` (plus contact
  normalization conventions in `EftOperators`).
- An `NNTablePotential` W1 term is a momentum-space partial-wave table
  (`1S0`, `3S1`, `SD`, `DS`, `D3D1`, `3P0`, `scalar:<l>`, `pw:...`).
  **Table blocks are not derivative contacts**; in particular a
  `3P0`/`SD` table block permitted for Set 1 is not a `3P0`/`SD`
  `DerivativeContact`.

## Normative Set 0/1/2 physics

### Set definitions

| set | H0 pair | H0 many-body | W1 pair | W1 contacts | W1 many-body | W1 table |
|---|---|---|---|---|---|---|
| **Set 0** | one `NNCommon` SU(4)-common separable pair: equal singlet/triplet strengths \(g_s=g_t=g\), common \(R_{H0}\) | optional `Scalar3NF` and optional `Model4NF` | one independent `SeparablePair` with singlet/triplet strengths and common \(R_{W1}\) | exactly one `1S0` and one `3S1` `DerivativeContact` | required `Scalar3NF`/`Model4NF` unless removed by disable flags | none |
| **Set 1** | same operator structure as Set 0, independent explicit parameter set | same as Set 0 | same as Set 0, independent parameters | same as Set 0 | same as Set 0 | exactly one incremental `NNTablePotential` W1 table, no H0 table |
| **Set 2** | one `SeparablePair` with independent singlet/triplet strengths and common \(R_{H0}\) | optional `Scalar3NF` and optional `Model4NF` | independent `SeparablePair` with common \(R_{W1}\) | exactly one `1S0` and one `3S1` `DerivativeContact` | required `Scalar3NF`/`Model4NF` unless removed by disable flags | none |

All sets share the same pair/contact/many-body placement contract;
neither H0 nor W1 inherits values silently from another set or placement.

### Pair terms

- Set 0/1 H0 `NNCommon`: one term with a single strength/range. In pair
  channel form:
  \[
    V_{H0}^{(0/1)} = g\,\widehat P_{R_{H0}}
    \quad\text{(equal }g_s=g_t=g\text{)}.
  \]
  It recovers the SU(4)-common separable pair force on the SU(4)-singlet
  band.
- Set 2 H0 `SeparablePair`:
  \[
    V_{H0}^{(2)} = g_s \widehat P_{R_{H0}}P^{0,1}
                  + g_t \widehat P_{R_{H0}}P^{1,0}.
  \]
  \(g_s\) and \(g_t\) are independent; the range is common.
- Every set's W1 `SeparablePair` is independent of H0:
  \(g_s^{W1},g_t^{W1},R_{W1}\), even when numerical values coincide.
- `strength=` and `channel=` are not accepted for `SeparablePair`; use
  canonical `singlet_strength`/`triplet_strength` plus `range_fm`, or the
  documented `vc`/`vsigma` input alias. Zero strength is an explicit
  present value, not absence.

### Many-body projectors

- `Scalar3NF` and `Model4NF` are SU(4)-invariant scalar separable
  Gaussian projectors with width \(\kappa=\Lambda_b^2>0\) (fm\(^{-2}\))
  and strength in MeV. They are not channel-specific.
- H0 many-body terms are optional and absent unless listed.
- W1 3NF and 4NF are structurally required for Set 0/1/2 unless the
  corresponding disable flag removes them:
  - `--no-w1-3nf` removes/forbids W1 `Scalar3NF`;
  - `--no-w1-4nf` removes/forbids W1 `Model4NF`.
- Explicit zero strength is a present term and is distinct from
  disabled/absent. No `--no-w1-contacts` flag exists.
- A=2 has no 3NF/4NF terms; both W1 disable flags are needed for an A=2
  inventory.
- A=3 `Model4NF` may be present structurally but its body rank exceeds
  A, so its matrix element is zero. A=4 has a nonzero 4NF matrix element.
- `FittedShift` and `W2` placements are rejected; there is no double
  counting of many-body couplings.

### Derivative contacts

The predefined sets use **only** the `1S0` and `3S1` derivative-contact
channels. This rule is set-independent and system-mode-independent:

| system/mode | required W1 `DerivativeContact` channels |
|---|---|
| A=2 channel path | `1S0`, `3S1` |
| A=3,4 explicit sectors | `1S0`, `3S1` |
| A=5 S | `1S0`, `3S1` |
| A=5 P | `1S0`, `3S1` |
| A=5 SD response | `1S0`, `3S1` |
| A=6 L0 | `1S0`, `3S1` |
| A=6 SD response | `1S0`, `3S1` |

- Each set inventory must contain exactly one W1 `1S0` contact and exactly
  one W1 `3S1` contact, each with an attached table and canonical
  strength/provenance.
- `3P0` and `SD` **contact** terms are not part of Set 0/1/2 and are
  rejected in the force-set schema/capability validation. They remain
  legacy-prescription capabilities only.
- Do not confuse contact channels with Set-1 W1 table blocks: `3P0`/`SD`
  table blocks can appear in a Set-1 W1 momentum-space table where the
  per-mode table capability permits them (see below).

### Set-1 W1 momentum-space table blocks

Set 1 adds one independent incremental W1 table (`NNTablePotential`),
never an H0 table and never a recalibration of H0. The table is supplied
by the inventory term `table-w1`; `--nn-table-w1 PATH` (job
`nn_table_w1`) overrides or supplies it.

| A / mode | allowed W1 table blocks | rejected |
|---|---|---|
| A=2 | `1S0`, `3S1` | `SD`, `DS`, `D3D1`, `3P0`, non-S-wave `pw:`/`scalar:` |
| A=3,4 explicit | named `1S0`/`3S1`/`SD`/`DS`/`D3D1`/`3P0` and valid `pw:`/`scalar:` within coverage | malformed/unknown blocks; strict coverage failures |
| A=5 S | `1S0`, `3S1` | higher partial-wave blocks |
| A=5 P | `1S0`, `3S1`, `3P0`, `SD`/`DS`/`D3D1`, valid `pw:`/`scalar:` via linear cluster kernel | malformed/out-of-range blocks |
| A=5 SD response | `1S0`, `3S1`, `SD`, `DS`, `D3D1`, L0↔L2 `scalar:`/`pw:` blocks | `3P0`/L=1-only blocks; malformed/out-of-range blocks |
| A=6 L0 | `1S0`, `3S1` | higher partial-wave blocks |
| A=6 SD response | `1S0`, `3S1`, `SD`, `DS`, `D3D1`, L0↔L2 `scalar:`/`pw:` blocks | `3P0`/L=1-only blocks (future L=1 support) |

The table source stores label, table, incremental pieces and
mode-specific block coverage. Set-1 records/manifests contain only the
designated W1 table (`inventory_tables=table-w1:<sha>`,
`nn_tables=w1:<sha>`, empty `h0_table_sha256=`); contact source tables
are not listed in the Set-1 manifest.

### Harmonic-oscillator trap

- The trap is always part of H0, never W1/W2:
  \[
    V_{\rm trap}=\frac{h_0^2}{2K}\rho^2,\qquad h_0=\hbar\omega_0.
  \]
- A=2,3,4 accept \(h_0\ge 0\) (free space allowed); A=5,6 require
  \(h_0>0\).
- In perturbation runs the trap enters the L=0 reference, A=2 channel
  matrices and L=1/L=2 response blocks; each trap produces one row per
  channel (A=2 gives `1S0` and `3S1` rows per trap).
- Trap values come from the fixture/run context, not from Set 0/1/2
  pair or contact parameters.

### Per-system physics realization

- **A=2 (deuteron):** channel-resolved two-channel S-wave reference
  `1S0` `(twoS=0,twoT=2)` and `3S1` `(twoS=2,twoT=0)` with `d=1` radial
  Gaussian basis. Set 0/1 H0 is SU(4)-common and degenerate between
  channels; Set 2 H0 splits them. The W1 separable pair and the
  `1S0`/`3S1` contacts are channel-diagonal; no 3NF/4NF; Set-1 table
  blocks are S-wave only. Legacy dense deuteron solver is unchanged.
- **A=3,4 (triton/alpha):** explicit spin-isospin sectors; L=0 reference
  with L=2 response channels. H0 uses the explicit/cluster basis
  convention; W1 sources are the separable pair, `1S0`/`3S1` contacts,
  required 3NF/4NF (unless disabled), and Set-1 table blocks (A=3/4 full
  named/pw/scalar). No 3P0/SD contacts.
- **A=5 (n-alpha), A=6 (a6):** selected internal cluster component
  only:
  - A=5 has four orthonormal internal components (indices 0..3);
  - A=6 has six components (0..5: `(S,T)=(1,0)` 0..2 and `(0,1)` 3..5);
  - the selected component is `clusterComponent`, default 0;
  - S/P (A=5), L0 (A=6) and coupled SD response select the orbital mode;
  - W1 pair/table/contact sources must be component-diagonal; any
    nonzero cross-component block is a capability error;
  - SD response keeps the selected-component L=0 reference plus the
    five-component quadratic L=2 response block;
  - all-component A=6 perturbation is deferred (O45).
- **Unified Set contract across systems:** all systems use the same Set
  0/1/2 definition and the same `1S0`/`3S1` contact set; system/mode
  differences only select the realization, available table blocks and
  selected cluster component.

## Parameter input, overrides and provenance

### Inventory schema

Force-set inventories use the existing text header
`gausscode operator inventory v1` with:

- `force_set = 0|1|2`;
- `parameter_set = ID` (single token);
- `h0_model = su4-common` (Set 0/1) or
  `separable-singlet-triplet` (Set 2);
- every term has explicit `placement=H0|W1` (no `auto`, no W2).

Allowed term kinds are only:

- `NNCommon` (Set 0/1 H0);
- `SeparablePair` (Set 2 H0; Set 0/1/2 W1);
- `Scalar3NF` and `Model4NF` (H0 optional, W1 required unless disabled);
- `DerivativeContact` (W1, only channels `1S0`/`3S1`);
- `NNTablePotential` (Set 1 W1 only, strength 1, incremental).

`prescription`, legacy kinds, `fitted`, `shifts`, `W2`,
`pieces=cumulative` and unknown fields are rejected with explicit
errors.

### Canonical records

- Pair records are canonical:
  `common:g,range:R` for Set 0/1 H0 and
  `singlet:gs,triplet:gt,range:R` otherwise.
- Ordering records contain `force_set`, `h0_model`, sorted placement
  labels for `iterated`/`w1`/`w2=none`, 3NF/4NF placement lists and
  `iteration=W1-only`.
- Force-set CSV provenance appends
  `force_set,h0_model,parameter_set,three_nf,pair_h0,pair_w1` after the
  41 legacy columns (47 total).
- `--pt-report` includes `table W1` label/provenance and per-block
  mode-specific coverage for Set 1.

### CLI/job overrides and precedence

- `--term b,kappa,g` / job `term` replaces the H0 many-body list;
- `--term-w1 b,kappa,g` / job `term_w1` replaces the W1 many-body list;
- `--no-w1-3nf` / `--no-w1-4nf` remove the matching W1 term after
  overrides;
- `--nn-table-w1 PATH` / job `nn_table_w1` supplies/overrides the Set-1
  W1 table;
- `--force-set 0|1|2` must match the file if supplied;
- replacement preserves an existing same-body-rank label, otherwise uses
  canonical `3nf-h0`, `4nf-h0`, `3nf-w1`, `4nf-w1`;
- pair and contact parameters have no CLI overrides and stay
  inventory-only; `--separable-pair` is legacy direct-H0 only;
- precedence is CLI overrides > job file > inventory/parameter file.

## Legacy boundary

The following remain in the existing implementation and must not leak
into the Set 0/1/2 model:

- `prescription = su4-study|ppi-inspired|table-driven` inventories;
- `FittedShift`, `OPE`, `NNSinglet`, `NNTriplet`;
- `3P0` and `SD` `DerivativeContact` terms;
- table-driven H0/W2 and Stage B (`--iterate-tensor`);
- PPI production fit preset and local spin-local `V_c+V_\sigma` Set
  assumptions;
- legacy dense/SVM paths except as the reusable operator backend.

The legacy paths remain testable and serve as numerical oracle references;
they are not aliases for Set 1/2.

## Validation contract

### Schema validation

- metadata consistency (`force_set`/`h0_model`), single-token
  `parameter_set`;
- unique valid labels and non-empty regulator/source provenance;
- finite strengths/ranges; pair range > 0; many-body kappa > 0;
- Set 0/1 H0 pair equal singlet/triplet; Set 2 H0 independent pair;
- one W1 pair for every set;
- W1 3NF/4NF required unless disabled; disabled term must be absent;
- exactly one W1 `1S0` and one W1 `3S1` contact; duplicate or any
  `3P0`/`SD` contact rejected;
- Set 1 exactly one W1 `NNTablePotential`; Set 0/2 reject any table
  potential;
- `NNCommon`/`SeparablePair` placement and field restrictions.

### Capability validation

Given `SystemContext { particles, orbitalL, clusterChannel }`:

- validate A=2..6 and valid mode combinations (A=5 S/P/SD, A=6
  L0/SD);
- require exactly `1S0` and `3S1` W1 contacts for every mode;
- reject all many-body terms for A=2;
- reject `3P0`/`SD` contacts globally in force-set schema;
- validate Set-1 table block capabilities against the table matrix
  above;
- reject malformed/out-of-coverage table blocks;
- keep selected-component/cross-component validation in the adapter or
  driver boundary.

## Testing and conformance strategy

While the current implementation remains available, `cgv2` tests should
be layered and compare against it:

1. **Schema/parser tests:** parse committed
   `examples/force-sets/set{0,1,2}` inventories; verify canonical pair
   values, `1S0`/`3S1` contacts, many-body terms, Set-1 table and
   records/manifests. Test `vc`/`vsigma` conversion, zero-vs-disabled,
   overrides, legacy/W2/FittedShift/cumulative/3P0/SD contact
   rejections.
2. **Capability tests:** verify `1S0`/`3S1` contact requirement for all
   A/modes, A=2 many-body rejection, Set-1 table block matrix and
   malformed block rejection.
3. **Adapter/oracle parity tests:** for the same resolved Set 0/1/2
   inventory and tiny bases, compare fresh `PerturbativeSectorSpec`
   translation against current `sectorSpecFromInventory`:
   `separableH0`, W1 source names, E0/E1/E2 and Set-1 table metadata.
   Pin one A=2 row, one A=3/4 explicit row and one A=5/6 selected
   component/SD smoke.
4. **Example/CLI tests:** run committed Set 0/1/2 example jobs through a
   thin fresh interface if added; retain legacy reference checks until
   promotion.

The current implementation remains the numerical oracle and is not
modified by `cgv2` development.

## Reference architecture: critical lessons from fdv2

We reviewed `../faddeev/fdv2` (`nn2b`, `nd3b`, and shared `inc/`) as an
external architecture reference. The conclusion is that fdv2 supplies
useful **pipeline and boundary patterns**, but it is not a suitable base
for the full `cgv2` vision.

### What fdv2 is

- `nn2b` is a standalone momentum-space two-nucleon partial-wave
  library:
  - `OperatorPotential` is a six-term spin/isospin operator basis;
  - `PWProjector` maps it to channel partial waves;
  - `PartialWavePotential` is the solver-facing interface consumed by
    `LippmannSchwinger`;
  - `PotCompose` provides sum/scaled/regulated/ordered wrappers;
  - `PotProvider`/`PotFamilies`/`PotPreset`/`PotResolve`/`PotBuild`
    resolve named families/presets into typed `PotInstance` data and
    materialize `OrderedPWPot` objects;
  - `TwoBodyChannel` canonicalizes coupled NN channels and antisymmetry.
- `nd3b` is a three-nucleon Faddeev scattering/bound-state code:
  - `KernelBase` and `DrivingBase` are abstract operator/rhs contributors;
  - `KernelContext` is shared read-only run context;
  - `KernelTable`, `TwoBodyTMat`, `Amplitudes`, and runners own caches,
    setup and results;
  - `LinearSystemSolver` isolates the dense-solve backend;
  - applies are stateless `const` operations with explicit ownership
    lifetimes.
- `chiral3NF` keeps force templates independent of the solver, and the
  `nn2b`/`nd3b` tests combine unit, projection, solver and pinned-output
  checks against independent references.

### Patterns to adopt

1. **Rule-driven profile/resolver/materialization separation.**
   fdv2 separates family structure (`PotFamily` rules), parameter data
   (`PotPreset`), resolved instance (`PotInstance`), and materialization
   (`makePot`), with parsing/overrides normalized once at the boundary.
   `cgv2` should use the same separation in:

   ```text
   ForceSetProfile / feature rules
       -> parsed + canonicalized ResolvedModel
           -> materialized OperatorContribution list and backend spec
   ```

   Set 3 should be a profile-rule extension of Set 2, not a new solver
   branch.

2. **Explicit raw-operator to solver-space adapter chain.**
   fdv2 does not let the solver inspect OPE/contact/regulator families:
   `OperatorPotential -> PWProjector -> PartialWavePotential` is an
   explicit representation adapter. The `cgv2` analogue is:

   ```text
   RawPrimitiveOperator
       -> BasisTransform / SymmetryAdapter
           -> SolverOperatorSpace / BlockOperator
               -> PerturbationDriver / reference solver
   ```

   This is the extension point for O(d)/O(3d) symmetry adaptation and
   generic response sectors. Wrappers must make their operation order
   explicit (for example regulator vs projection). fdv2's "regulate after
   partial-wave projection" is a proven commutation result for separable
   momentum regulators, not a generic rule for CG/symmetry projection.

3. **Composable operator wrappers.**
   `SumPWPot`, `ScaledPWPot`, `RegulatedPWPot`, `ComposedPWPot`, and
   `PotWrapper` show how contributions can be composed without baking
   families into the solver. `cgv2` should compose H0/W1/W2 operator
   contributions through explicit contribution/group wrappers rather than
   large conditional branches.

4. **Stateless operator application, shared read-only context, runner
   ownership.**
   `KernelBase`/`DrivingBase`/`KernelContext`/runners demonstrate clean
   ownership and matrix-free apply discipline. We should adopt this
   discipline for generic `BlockOperator` applies and future A=7/8
   backends, but define our own dimension-generic context and operator
   interfaces instead of copying the 3N-specific layouts.

5. **Pluggable numerical backend and standalone test boundaries.**
   `LinearSystemSolver` and the independent ingredient/solver tests are
   good precedents for pluggable linear algebra and oracle-parity tests.
   Keep `cgv2` free of legacy `OperatorInventory` code and test each
   profile/system/symmetry layer independently.

6. **Typed boundaries and explicit provenance.**
   fdv2 converts string job keys into typed values once and never reads
   job strings in solvers. `cgv2` should keep string labels only at the
   inventory/CLI boundary and use typed `OperatorFamily`, `ChannelSpec`,
   `SymmetryLabel`, `Capability` internally.

### Patterns not to adopt as the foundation

1. **Fixed A=2/A=3 structure.**
   `nn2b` is a two-body partial-wave library; `nd3b` is hardwired to 3N
   Faddeev equations, fixed Jacobi channel tables, meshes, and
   `KernelContext` layout (`nAlpha`, `NP`, `NQ`, `NX`, `alphaBar`, ...).
   Adding A=7/8 there requires new solver modules, not a system
   registration. `cgv2` needs its own dimension-generic `SystemSpec`,
   `GeometryProvider`, `ExchangeProvider`, `SpinIsospinRepresentation`,
   and backend/capability registry.

2. **Momentum-space partial waves as the primitive abstraction.**
   fdv2 is built around `PartialWave(l,s,j)`, `TwoBodyChannel` (at most
   two coupled components and fixed `V[2][2]`), and momentum-space
   projection. It has no Gaussian width matrices, coordinate-space CG
   primitives, many-body separable Gaussian projectors, or O(d)/O(3d)
   primitive adaptation. Its abstractions cannot directly carry the
   coordinate-space CG and symmetry-adapted goals.

3. **Potential EFT orders as force-set semantics.**
   `OrderedPWPot` orders `V0/V1/V2` are EFT orders within one potential
   family; they are not H0/W1/W2 placements, force-set profiles, contact
   requirements, disable policies, or provenance rules. Do not collapse
   Set 0/1/2/3 into one ordered potential table.

4. **Stringly typed channel and ingredient dispatch.**
   `PotFamily::rules` keyed by partial-wave labels and ingredient names
   works for compact NN families, but `cgv2` should use typed
   `ChannelSpec`/`OperatorFamily`/`SymmetryLabel` descriptors in the
   core, with string labels only at schema/provenance edges.

5. **Fixed dense partial-wave layouts and 3N kernel tables.**
   A=7/8 and symmetry-adapted bases need generic block/sparse/streaming
   operators, representation-aware exchange, and memory/capability
   descriptors. Borrow the clean apply/lifetime discipline, not fdv2's
   fixed channel-major layouts or C++14 static-header conventions.

### Hybrid architecture decision

Use fdv2 as a reference for **rule-driven profiles, adapter chains,
composable wrappers, stateless applies and standalone test discipline**,
combined with `cgv2`'s own **SystemSpec + BasisSpec + SymmetryProvider +
BlockOperator + backend/capability registry**:

| fdv2 pattern | cgv2 counterpart |
|---|---|
| `PotFamily`/`PotPreset`/`PotInstance`/`resolvePot`/`makePot` | `ForceSetProfile`/feature rules + typed `ResolvedModel` + materialized operator contributions |
| `OperatorPotential -> PWProjector -> PartialWavePotential` | `RawPrimitiveOperator -> SymmetryAdapter/BasisTransform -> SolverOperatorSpace/BlockOperator` |
| `SumPWPot`/`ScaledPWPot`/`RegulatedPWPot`/`PotWrapper` | explicit composition wrappers for pair/many-body/contact/table contributions and regulator/projection order |
| `OrderedPWPot` order slots | H0/W1/W2 placement-resolved operator blocks (not Set IDs) |
| `LinearSystemSolver` | pluggable dense/iterative/streaming solver backends |
| `KernelBase`/`DrivingBase`/`KernelContext`/runner | generic `BlockOperator`/`DrivingOperator`/read-only context/runner ownership discipline |
| `chiral3NF` separate force library + `nn2b` standalone boundary | `cgv2` operator-family modules with legacy implementation only as oracle/adapter |

The architectural rule is therefore: **borrow fdv2's separation of
declarative rules, typed resolution, basis adapters, composable
operators and solver boundaries; do not inherit its fixed-A
momentum-space partial-wave structures as the core of `cgv2`.**

## Implementation outline and deferred details

Suggested fresh layout (names are implementation choices, not physics
requirements):

```text
cgv2/
  README.md
  CMakeLists.txt
  inc/cgv2/ForceSet.h
  src/ForceSet.cpp
  tests/TestCgv2ForceSet.cpp
```

Staged implementation (details deferred):

1. **F1 core model/parser:** resolved Set 0/1/2 model, canonical
   singlet/triplet pair storage, only `1S0`/`3S1` contacts, many-body
   placement/disable semantics, Set-1 table descriptor, canonical
   ordering/pair/manifest helpers.
2. **F2 capability table:** per-system contact requirements (`1S0`,
   `3S1` everywhere), A=2 many-body rules, Set-1 table block matrix and
   malformed/out-of-coverage rejection.
3. **F3 backend adapter:** map resolved model to
   `PerturbativeSectorSpec` without using `OperatorInventory`; compare
   with current implementation as oracle.
4. **F4 optional thin interface:** only after parity.
5. **F5 freeze golden rows/examples and decide promotion or retirement
   of legacy modules.**

Details intentionally deferred to implementation time:

- exact public class/struct/function names and header splits;
- which existing helper functions are reused vs factored;
- parser implementation strategy and table-loading details;
- internal ownership/lifetime representation for table pointers;
- CTest target naming and test file split;
- CLI wrapper structure (if any).

These choices must preserve the normative physics, validation,
provenance and oracle-parity acceptance criteria above.
