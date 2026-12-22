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
