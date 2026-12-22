# Force-set refactor plan

Status: implemented (O44, R114–R120, 2026-12-22). This document records
the agreed direction, the resolved interface decisions from the plan
audit, the Set 0/1/2 definitions, parameter-input and provenance rules,
the test hierarchy and committed job examples. The current
implementation is described in `forces.md`, `manual.md`, `solver.md` and
`testing.md`; legacy PPI/table-driven paths remain intact and
all-component A=6 perturbation remains future work.

## Goals

- Make force sets declarative data over one solver/operator pipeline
  instead of adding new branches for every force set.
- Start from a small, canonical Set 0 and add capabilities in layers.
- Keep the existing nn2b-table machinery in the codebase; Set 0 does not
  use it, and Set 1 adds it as an independent W1 perturbation.
- Allow external fitting/parameter-generation code to supply all
  couplings without hidden defaults or implicit Set-0 inheritance.
- Give Set-0/Set-1/Set-2 changes a small, explicit test hierarchy so a
  change in one force set does not require running the catch-all suite.

## Accepted amendment checklist and resolutions

The following ten items were accepted after auditing the initial plan.
Items 1-8 were blocking before implementation; items 9-10 are first-
implementation-split decisions. The detailed resolutions are recorded
in the next section.

1. **Term kinds and placement validation.** Standalone placement-aware
   separable-pair terms in H0/W1, one 3NF and one 4NF per placement;
   remove global single-term assumptions; keep `FittedShift` separate.
2. **`force_set` versus legacy `prescription` mapping.** New
   `force_set = 0|1|2` files are separate from legacy `prescription`
   files; both must remain readable.
3. **W1 separable-pair source representation.** Specify the W1 group
   field and reference-space construction for A=3,4 and A=5,6.
4. **W1-only table source and record behavior.** Standalone incremental
   W1 table with no H0 table; define record fields.
5. **A=2 two-body channel/reference-space design.** Define the A=2
   singlet/triplet reference and W1 source matrices.
6. **Parameter-file schema for pair and many-body terms.** Freeze exact
   fields, required/optional rules, common range and zero-vs-disabled
   semantics.
7. **`FittedShift` coexistence and double-counting rules.** Define the
   new-schema rule and legacy compatibility.
8. **Multi-placement record/CSV schema.** Replace the single `four_nf`
   field, add `three_nf`, pair parameters and force-set provenance.
9. **Existing-test label assignments and check targets.** Assign
   `shared`/`legacy`/`slow`/`heavy` labels and define `check-set*`.
10. **A=5,6 component policy.** Specify selected-component/cross-
    component behavior for W1 separable-pair terms.

## Resolved interface decisions

### A. Schema and legacy compatibility

- The inventory header remains `gausscode operator inventory v1`.
- New force-set files use `force_set = 0|1|2` and do **not** use
  `prescription`. `prescription` is retained for legacy files and the
  existing `SU4Study`/`PPIInspired`/`TableDriven` validation path is
  unchanged.
- `prescription` and `force_set` are mutually exclusive; having neither
  is an error. `readOperatorInventory` dispatches to the legacy path
  when `prescription` is present and to the force-set path when
  `force_set` is present.
- New force-set files carry `parameter_set = ID` and
  `h0_model = su4-common|separable-singlet-triplet`. The h0_model must
  match the force set: Set 0/1 require `su4-common`; Set 2 requires
  `separable-singlet-triplet`.
- `OperatorInventory` gains optional `forceSet`, `h0Model` and
  `parameterSet` metadata. Legacy fields remain untouched.
- Internal dispatch is explicit: `validateInventory`,
  `orderingSummary`/`orderingRecord`, `sectorSpecFromInventory` and
  `tablePotentialSetFromInventory` check `forceSet` first. When
  `forceSet` is present they use the new force-set rules and ignore the
  legacy `prescription`/`prescription` defaults; when absent they run
  the unchanged legacy path. New force-set files never populate
  `prescription`.
- Legacy inventory files, `FittedShift`, table-driven H0 and PPI-style
  inventories keep working through the legacy path; no legacy parse
  behavior is silently changed.

### B. Terms, fields and placement validation

New inventory kind `SeparablePair`:

- Fields: `singlet_strength`, `triplet_strength`, `range_fm`,
  `regulator`, `source`; `strength` is rejected for this kind, and
  `channel` is empty. The range is common for the singlet/triplet pair
  in that term.
- Placement: `H0` or `W1`; one `SeparablePair` term per placement.
- Central/spin-spin input maps once as
  `singlet = V_c - 3 V_sigma`, `triplet = V_c + V_sigma`; the
  parameter file may store either the canonical singlet/triplet fields
  or a documented `vc`/`vsigma` pair that is converted to the canonical
  fields before validation. The resolved record always stores the
  canonical singlet/triplet strengths and range.
- One `NNCommon` is required in H0 for Set 0/1; `NNCommon` is forbidden
  in Set 2.
- Set 2 requires exactly one `SeparablePair` in H0 and one in W1; Set
  0/1 require exactly one `SeparablePair` in W1.
- `Scalar3NF` and `Model4NF`: one per placement; `kappa_fm2 > 0` and
  finite strength, including explicit zero. H0 terms are optional and
  absent by default; W1 terms are required by default unless the
  corresponding `--no-w1-3nf`/`--no-w1-4nf` flag removes them. A=3
  `Model4NF` is allowed with zero matrix element.
- `FittedShift` is rejected in the new force-set schema to avoid double
  counting and ambiguous overlap. It remains available only through the
  legacy `prescription` path (or a future distinct correction kind).
- `NNTablePotential`: only Set 1 accepts one W1 term; placement must be
  W1, `strength = 1`, no channel, an attached table, and `pieces` is
  incremental (or defaults to incremental). H0 table terms are rejected
  in Set 1; Set 0/2 reject `NNTablePotential`; cumulative W1 tables are
  rejected because they imply an H0 table.
- `DerivativeContact` and other existing W1 term kinds retain their
  existing placement/channel rules, with one addition: the Set-0/1/2
  two-derivative contacts are required W1 terms, not implicit optional
  extras. The parameter file must supply the complete applicable
  contact channel set for the system; a missing required contact term is
  a validation error. The first implementation has no
  `--no-w1-contacts` flag.

Per-A first-cut W1 `DerivativeContact` capability matrix:

| A / channel | allowed contacts | rejected in first cut |
|---|---|---|
| A=2 | `1S0`, `3S1` | `SD`, `3P0` |
| A=3,4 explicit sectors | `1S0`, `3S1`, `3P0`, `SD` | none among the four |
| A=5 S (L=0) | `1S0`, `3S1` | `3P0`, `SD` (use P/SD channel) |
| A=5 P (L=1) | `1S0`, `3S1`, `3P0` | `SD` (use SD response path) |
| A=5 SD response | `1S0`, `3S1`, `SD` | `3P0` (use P channel) |
| A=6 L=0 | `1S0`, `3S1` | `3P0`, `SD` (use SD response path) |
| A=6 SD response | `1S0`, `3S1`, `SD` | `3P0` (needs future L=1 support) |

New-schema prescription summary:

| force_set | H0 | W1 |
|---|---|---|
| Set 0 | one `NNCommon`; optional `Scalar3NF`/`Model4NF` | one `SeparablePair`; required `Scalar3NF`/`Model4NF` unless disabled; contacts; no table |
| Set 1 | same as Set 0, independent `parameter_set` | Set-0 W1 terms plus exactly one incremental `NNTablePotential` W1 |
| Set 2 | one `SeparablePair`; optional `Scalar3NF`/`Model4NF` | one `SeparablePair`; required `Scalar3NF`/`Model4NF` unless disabled; contacts; no table |

### C. W1 separable-pair source representation

- Add `std::optional<SeparablePairForce> separablePair` to
  `SectorOperatorGroup` (one per W1 group). A `SeparablePair` term with
  placement H0 is the Set-2 H0 model and maps to
  `PerturbativeSectorSpec::separableH0` (or the explicit/cluster H0
  builder), **not** to `SectorOperatorGroup::separablePair`. Only W1
  `SeparablePair` terms populate that group field.
- Factor the separable-pair primitive matrix builder out of the
  `explicitSectorStates` separable H0 overload:
  `explicitSeparablePairPotential(...)` uses the same
  `separablePairSpatial` kernel and is called for both H0 and W1.
- In the A=3,4 explicit perturbative driver, a W1 `SeparablePair` term
  becomes a W1 source group carrying `separablePair`; the reference
  space is the explicit spin-isospin sector built from the H0 model
  (SU(4) common for Set 0/1, separable singlet/triplet for Set 2).
- In the A=5,6 cluster driver, use
  `buildClusterSeparablePairPotential(A, basis, pair, ell)` to build the
  W1 primitive matrix; wrap it in the existing source-group machinery.
- The `separablePair` W1 source must be accepted by both cluster
  perturbative paths: the selected-component L=0/S/P driver
  (`buildClusterSpinPerturbativeSystem`) and the coupled-L2/SD response
  driver (`buildClusterCoupledL2PerturbativeSystem`). Factor the
  separable-pair source-matrix construction into one shared helper used
  by both paths; add an A=5/A=6 SD-response `separablePair` W1 source
  test during the cluster split.
- The W1 pair source must be constructed independently of the H0 pair
  parameters; it never reuses the H0 `SeparablePairForce` unless the
  parameter file supplies identical values explicitly.
- Existing H0 separable code is not overloaded to mean W1; the helper
  and group field are shared, the placement-specific assembly is
  explicit.

### D. A=2 two-body channel/reference-space design

- Add an A=2 spin-isospin channel path shared by Set-0/1 W1 separable
  pair terms and Set-2 H0/W1 separable pair terms.
- Channel spaces are the two A=2 coupled channels:
  `(S,T) = (0,1)` (`1S0`, `twoS=0,twoT=2`) and
  `(S,T) = (1,0)` (`3S1`, `twoS=2,twoT=0`), using the existing
  `SpinIsospinSpace(2, ...)` support and the A=2 radial Gaussian basis
  (`d=1`).
- Build radial H0 matrices for kinetic, trap and the `SeparablePair`
  rank-one projector using the same separable-pair kernel as A=3,4;
  build W1 `SeparablePair` source matrices with the W1 parameters.
- The SU(4)-common Set-0/1 H0 is degenerate between the A=2 channels,
  but the central+spin-spin `SeparablePair` W1 operator is channel-
  diagonal in the A=2 singlet/triplet channels. A channel-resolved
  reference is therefore sufficient; degenerate-subspace diagonalization
  is only needed for a future W1 operator that mixes the channels.
- Existing `solveNucleus` A=2 legacy SU(4) path remains unchanged; new
  force-set runs dispatch to the channel path when Set 2 H0 or W1
  separable-pair terms require it.
- A=2 has no 3NF/4NF; A=2 W1 4NF is not present.

First-cut A=2 W1 capability:

- **Allowed:** `1S0`/`3S1` `SeparablePair` W1 terms, `1S0`/`3S1`
  `DerivativeContact` W1 terms, and S-wave `1S0`/`3S1`
  `NNTablePotential` W1 blocks for Set 1.
- **Rejected with an explicit capability error:** `SD`/`3P0` contacts
  and any `SD`/`DS`/`D3D1` or higher partial-wave W1 table block at A=2.
- A=2 W1 table/contact sources use the same channel-resolved A=2 basis:
  S-wave table blocks via `momentumExplicitPairOperator`, S-wave
  contacts via `eftContactTable` S-wave blocks. A=2 L=1/L=2 channels are
  out of scope for the first implementation.
- The A=2 reference remains channel-resolved for the two S-wave
  channels; no degenerate-subspace diagonalization is required for the
  first-cut operators.

### E. W1-only table source and record behavior

- Keep `TablePotentialSet` and `tablePotentialSetFromInventory` for the
  legacy table-driven H0 path.
- Add a standalone `TableW1Source` descriptor (label, table, pieces,
  coverage, consumed/ignored blocks, provenance) for Set 1; it does not
  require `table[0]`.
- Factor a table-only `appendTableGroups(table, placementLabel, groups)`
  overload for W1 table blocks; the existing `TablePotentialSet` overload
  remains for legacy table-driven H0 sets. No H0 table is synthesized.
- Record for Set 1:
  `nn_tables=w1:<sha>`, `w1_table_sha256=<sha>`,
  `h0_table_sha256=` (empty), `pieces=incremental`, plus
  `consumed_blocks`/`ignored_blocks` from the W1 table coverage.

Per-A first-cut Set-1 W1 table block capability matrix:

| A / channel | allowed W1 table blocks | rejected in first cut |
|---|---|---|
| A=2 | `1S0`, `3S1` | `SD`, `DS`, `D3D1`, `3P0`, non-S-wave `pw:`/`scalar:` |
| A=3,4 explicit | named `1S0`/`3S1`/`SD`/`DS`/`D3D1`/`3P0` and valid `pw:`/`scalar:` within coverage | malformed/unknown blocks; strict coverage failures |
| A=5 S (L=0) | `1S0`, `3S1` | higher partial-wave blocks (use P/SD channel) |
| A=5 P (L=1) | `1S0`, `3S1`, `3P0`, `SD`, `DS`, `D3D1`, valid `pw:`/`scalar:` via linear cluster kernel | non-component-diagonal blocks in selected-component mode |
| A=5 SD response | `1S0`, `3S1`, `SD`, `DS`, `D3D1`, L0<->L2 `scalar:`/`pw:` blocks | `3P0`/L=1-only blocks (use P channel) |
| A=6 L=0 | `1S0`, `3S1` | higher partial-wave blocks (use SD response or later L=1) |
| A=6 SD response | `1S0`, `3S1`, `SD`, `DS`, `D3D1`, L0<->L2 `scalar:`/`pw:` blocks | `3P0`/L=1-only blocks (future L=1 support) |

Non-component-diagonal W1 table blocks are rejected in selected-component
A=5/6 runs per section G.
- `inventory_tables`/`inventory_tables_sha256` use the W1 table label
  (`table-w1:<sha>`) and no H0 entry. The pair term label is
  `pair-w1`, so the Set-1 W1 labels are `pair-w1` and `table-w1`.
  Legacy table-driven records remain unchanged.

### F. Multi-placement record and CSV schema

New force-set mode:

- `OrderingSummary` gains `forceSet`, `h0Model` and `threeNf`; `fourNf`
  becomes a placement list (`H0,W1`, `W1`, `H0` or `none`). `str()` for
  new force-set runs is
  `force_set=...; h0_model=...; iterated=...; w1=...; w2=...; 3nf=...; 4nf=...; iteration=...`;
  `compact()` is the same without spaces. Legacy `prescription=...`
  summaries are unchanged.
- Record additions for new force-set runs:
  `force_set=0|1|2`, `h0_model=...`, `parameter_set=<ID>`,
  `three_nf=<placements>`, `four_nf=<placements>`,
  `pair_h0=<none|common:g,range:R|singlet:gs,triplet:gt,range:R>`,
  `pair_w1=<none|singlet:gs,triplet:gt,range:R>`.
  Set-1 runs also carry `nn_tables=w1:<sha>`, `w1_table_sha256=<sha>`
  and empty `h0_table_sha256`.
- CSV: keep the existing 41 columns and append six columns at the end:
  `force_set,h0_model,parameter_set,three_nf,pair_h0,pair_w1` (47
  columns total). For new force-set rows, the existing `four_nf`
  column carries the placement list and the `prescription` column is
  empty; legacy rows keep their existing `prescription`/`four_nf` and
  have empty new columns. String fields with commas remain quoted.
- Exact formatting uses the existing `formatDouble`/record helpers so
  values are deterministic and round-trip in tests.

### G. A=5,6 component policy

- Central + spin-spin separable pair terms are diagonal in the cluster
  internal components (`clusterInternalStates(5/6)`); the selected-
  component driver accepts component 0..3 for A=5 and 0..5 for A=6.
- Validate the W1 pair source for nonzero off-diagonal component blocks;
  reject cross-component terms in the selected-component path. Future
  tensor/rank-2 operators that mix components are rejected with an
  explicit capability message.
- The same component-diagonal check applies to W1 table and W1 contact
  sources: any nonzero off-diagonal cluster-component block in a
  selected-component run is rejected with an explicit capability error.
  A=5/6 selected-component support covers only component-diagonal
  table/contact blocks; all-component table/contact support is later.
- All-component A=6 support is later work: either loop over the six
  components or add a full component-space driver. Set 0/1/2 first
  support selected components for A=5,6 and all components for the
  dense H0 cluster solves. The first implementation exposes no
  all-component A=6 perturbative CLI mode. Design note for O45:
  `docs/a6-all-component-plan.md` (R169, pending review).

### H. Test labels, check targets and existing-test assignment

Add CTest labels and targets:

- Ownership: `set0`, `set1`, `set2`, `shared`, `legacy`.
- Speed: `fast`, `slow`, `heavy`.
- Capability: `inventory`, `cli`, `a2`, `a3a4`, `a5a6`, `all6`,
  `examples`.
- Check targets: `check-set0`, `check-set1`, `check-set2` run
  `ctest -L setN -LE "slow|heavy"`; `check-setN-full` runs
  `ctest -L setN`. Add `TestExampleJobs` with
  `examples;fast;cli` and `FIXTURES_REQUIRED deuteron_fixtures`.

New force-set test binaries and labels:

| test | labels |
|---|---|
| `TestSet0Inventory` | `set0;fast;inventory` |
| `TestSet0Cli` | `set0;fast;cli` |
| `TestSet0A2` | `set0;slow;a2` |
| `TestSet0A3A4` | `set0;slow;a3a4` |
| `TestSet0A5A6` | `set0;slow;a5a6` |
| `TestSet1Inventory` | `set1;fast;inventory` |
| `TestSet1Cli` | `set1;fast;cli` |
| `TestSet1A2` | `set1;slow;a2` |
| `TestSet1A3A4` | `set1;slow;a3a4` |
| `TestSet1A5A6` | `set1;slow;a5a6` |
| `TestSet2Inventory` | `set2;fast;inventory` |
| `TestSet2Cli` | `set2;fast;cli` |
| `TestSet2A2` | `set2;slow;a2` |
| `TestSet2A3A4` | `set2;slow;a3a4` |
| `TestSet2A5A6` | `set2;slow;a5a6` |
| `TestExampleJobs` | `examples;fast;cli` |

Initial existing-test assignment:

| tests | labels |
|---|---|
| `TestKernel`, `TestMetricMap`, `TestSymmetry`, `TestSpinLocal`, `TestIterative`, `TestProjector`, `TestRadialReference`, `TestReplayParity`, `TestAngular`, `TestBlocks`, `TestDWave`, `TestEftOperators`, `TestExplicitSector`, `TestJobFile`, `TestMomentum`, `TestOrbital`, `TestSector`, `TestSpinTensor`, `TestExplicitTensor`, `TestPerturbation`, `TestOperatorInventory`, `TestPpiH0`, `TestBasisGen`, `TestResponseSvm`, `TestProductionBasis`, `TestTaylor`, `TestNNProducer`, `TestPhysConstFdv2` | `shared;fast` (add `inventory` to `TestOperatorInventory`, `cli` to `TestJobFile`) |
| `TestCli` | `shared;cli;slow` |
| `TestExplicitMomentum`, `TestCluster`, `TestPerturbativeLevels`, `TestSvm`, `TestTargetForces` | `shared;slow` |
| `ExportFixtures` | `setup;fast` |
| `ExportHeavyFixtures` | `setup;heavy` |
| `TestReplayHeavy`, `TestCliHeavy` | `shared;heavy` |
| `TestExampleJobs` | `examples;fast;cli` |

`legacy` is reserved for tests that only exercise legacy PPI/table
paths once those are split; initially the table above is the complete
label assignment. No new Set-N cases are added to the catch-all tests.

CMake implementation details:

- Extend `gausscode_add_test` (or add a sibling helper) to accept
  `LABELS` and set `set_tests_properties(`${name}` PROPERTIES LABELS
  "...")`; register the new Set-0/1/2 binaries and `TestExampleJobs`
  with the labels above.
- Set `TestExampleJobs` properties `FIXTURES_REQUIRED deuteron_fixtures`
  and `WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}`; compile-in
  `GAUSSCODE_BINARY` and `GAUSSCODE_SOURCE_DIR` as for existing CLI
  tests. It passes temp `csv`/`record` overrides and checks exit status
  and `status=ok`.
- Add custom targets `check-set0`, `check-set1`, `check-set2` that run
  `ctest --test-dir ${CMAKE_BINARY_DIR} -L setN -LE "slow|heavy"
  --output-on-failure` and depend on the corresponding fast test
  targets; add `check-setN-full` running `-L setN`.
- Add `ExportFixtures`/`ExportHeavyFixtures` labels `setup;fast` and
  `setup;heavy`; keep existing fixture requirements intact.
- No automatic label inference from test names; labels live in the
  CMake registration alongside each test.

## Force-set definitions

### Set 0: SU(4) H0 baseline

| ingredient | placement | A | notes |
|---|---|---|---|
| SU(4) common separable Gaussian 2NF | H0 | 2-6 | `NNCommon`, common R_H0 and strength |
| scalar separable 3NF | optional H0 | 3-6 | absent by default |
| scalar separable 4NF | optional H0 | 4-6 | absent by default |
| central + spin-spin separable 2NF | W1 | 2-6 | `SeparablePair`, common R_W1 |
| two-derivative contacts | W1 | 2-6 | analytic contact tables |
| scalar 3NF | W1 | 3-6 | standalone, required unless disabled |
| scalar 4NF | W1 | 4-6 | standalone, required unless disabled |
| nn2b momentum-table W1 | not in Set 0 | - | Set-1 extension |

### Set 1: Set-0 structure plus independent W1 table

- Same H0 operator structure as Set 0, with an independent explicit
  parameter set `p1`; no parameter is inherited silently from Set 0.
- W1 has the Set-0 terms plus exactly one independent incremental
  `NNTablePotential` W1 table.
- The table is an independent perturbation: it never modifies H0 and
  does not recalibrate H0. External code may independently tune Set-1
  H0/W1 parameters before the run.
- The table term is not a `FittedShift` and has no base term.
- CLI/provenance: `--force-set 1`, `--nn-table-w1 PATH` (job key
  `nn_table_w1`), `force_set=1`, `parameter_set=<ID>`,
  `nn_tables=w1:<sha>`, `w1=...,pair-w1,table-w1`, empty
  `h0_table_sha256`.

### Retained harmonic-oscillator trap

The harmonic trap remains part of the model for all Set 0/1/2 and all
systems A=2-6; it is not a Set-specific force term and is never placed in
W1/W2.

- H0 includes the intrinsic hyperradial confinement
  `(h0^2 / 2K) rho^2`, `h0 = hbar omega0`, as in `forces.md` and
  `manual.md`.
- A=2,3,4 accept `h0 >= 0` (0 = free space); A=5,6 require `h0 > 0`.
- The trap enters the L=0 reference and the L=1/L=2 response blocks in
  perturbative runs; W1/W2 carry no trap.
- The A=2 channel path includes the trap term in both S-wave channel
  matrices; the Set-2 H0/W1 separable pair kernels and Set-0/1 H0 keep
  the existing trap handling.
- Trap values come from `--omega0`/fixture/job input and are recorded in
  `traps=`; no force-set-specific trap default is introduced.

### Set 2: separable central + spin-spin H0

Set 2 replaces the SU(4) common H0 pair term with separable central and
spin-spin 2NFs; H0 and W1 both use separable regulators, not a local
spin-dependent Gaussian.

| ingredient | placement | A | notes |
|---|---|---|---|
| central + spin-spin separable 2NF | H0 | 2-6 | `SeparablePair`, common R_H0 |
| scalar separable 3NF | optional H0 | 3-6 | absent by default |
| scalar separable 4NF | optional H0 | 4-6 | absent by default |
| central + spin-spin separable 2NF | W1 | 2-6 | independent of H0; common R_W1 |
| two-derivative contacts | W1 | 2-6 | as Set 0 |
| scalar 3NF | W1 | 3-6 | standalone, required unless disabled |
| scalar 4NF | W1 | 4-6 | standalone, required unless disabled |
| nn2b momentum-table W1 | not in Set 2 | - | later extension |

- H0 and W1 pair terms have independent strengths and ranges; within
  each placement the singlet/triplet strengths are independent and the
  range is common.
- Set 2 does not use `FittedShift` for W1 central/spin-spin terms.
- A=2 includes central + spin-spin separable terms via the A=2 channel
  path (not the legacy SU(4)-common `solveNucleus` path).

## Force-set architecture

New module in the existing tree (no new source tree):

```text
cpp/inc/gausscode/ForceSet.h      // ForceSetId, H0Model, parameter structs, builders
cpp/src/ForceSet.cpp
cpp/tests/set0/                   // Set-0 test binaries (or flat TestSet0*.cpp)
cpp/tests/set1/
cpp/tests/set2/
```

Layering:

1. **Force-set definition / builder**
   - `H0Model`: `Su4Common` (Set 0/1), `SeparableSingletTriplet`
     (Set 2), later `Table`/other models.
   - `ForceSetId`: `Set0`, `Set1`, `Set2`, later extensions.
   - `makeSet0Inventory(p0)`, `makeSet1Inventory(p1, w1Table)`,
     `makeSet2Inventory(p2)` build the resolved inventory and driver
     groups.
   - `p0`, `p1`, `p2` are explicit parameter structs; Set 1 requires a
     complete `p1` with no fallback to `p0`.
2. **Operator catalog / inventory**
   - Add `SeparablePair` terms in H0/W1 and per-placement 3NF/4NF;
     `FittedShift` is legacy-only.
   - Decouple H0 model from W1 sources: table W1 is allowed with a
     non-table H0; legacy table-driven H0 remains a separate path.
   - Preserve legacy `prescription` parsing and `FittedShift`/PPI/table
     behavior; new `force_set` parsing uses the rules in this document.
3. **Solver/operator realization**

   Realization matrix for new force-set perturbation runs:

   | A | H0 model/reference realization | W1 pair source realization |
   |---|---|---|
   | 2 | new two-channel path; SU4-common Set 0/1 or `separableH0` Set 2 | A=2 channel W1 source matrices |
   | 3,4 | explicit spin-isospin sectors; zero-spin spin-local basis force for SU4-common Set 0/1 or `separableH0` for Set 2 | factored explicit `explicitSeparablePairPotential` -> `SectorOperatorGroup::separablePair` |
   | 5,6 | cluster spin-isospin components; zero-spin spin-local basis force for SU4-common Set 0/1 or `separableH0` for Set 2 | `buildClusterSeparablePairPotential` in selected component -> W1 group |

   - The pure SU(4) spatial solver is used for H0-only/legacy checks,
     not as the perturbative reference when W1 contains the
     spin-dependent central+spin-spin pair term.
   - W1 many-body terms use `SectorOperatorGroup::manyBodyTerms`;
     H0 `SeparablePair` (Set 2) maps to `separableH0`/the explicit or
     cluster H0 builder, never to a W1 group.
   - A=5,6 selected-component W1 starts first (A=5 components 0..3,
     A=6 components 0..5); all A=6 components are later work.
   - Keep old table-driven/PPI/direct-H0 branches until equivalence,
     then retire duplicates.

## Parameter input and provenance

- Primary input is a complete resolved force-set inventory file
  emitted by external fitting code. CLI flags are overrides; job files
  are reproducible run configurations.
- CLI selection: `--force-set 0|1|2` (job key `force_set`) selects the
  new force-set path together with `--inventory FILE`. Existing
  `--term`/`--term-w1` (job keys `term`/`term_w1`),
  `--no-w1-3nf`, `--no-w1-4nf` and `--nn-table-w1` remain explicit
  overrides: `--term` replaces the H0 `Scalar3NF`/`Model4NF` list,
  `--term-w1` replaces the W1 list before the disable flags and
  validation, and labels are preserved for same-body-rank replacements.
  No new pair-force CLI override flags are added in the first
  implementation; pair parameters live only in the inventory/parameter
  file. Legacy `--separable-pair` remains unchanged for legacy runs.
- New inventory file skeleton:

```text
gausscode operator inventory v1
force_set = 0
parameter_set = set0-v1
h0_model = su4-common
term label=nn-h0 kind=NNCommon placement=H0 strength=... range_fm=...
term label=pair-w1 kind=SeparablePair placement=W1 \
     singlet_strength=... triplet_strength=... range_fm=... \
     regulator=... source=...
term label=c2s-w1 kind=DerivativeContact channel=1S0 placement=W1 \
     strength=... regulator=... source=... table=...
term label=c2sd-w1 kind=DerivativeContact channel=SD placement=W1 \
     strength=... regulator=... source=... table=...
term label=3nf-w1 kind=Scalar3NF placement=W1 \
     kappa_fm2=... strength=... regulator=... source=...
term label=4nf-w1 kind=Model4NF placement=W1 \
     kappa_fm2=... strength=... regulator=... source=...
```

The contact lines above are representative; the file must list the
complete applicable contact channel set. Set 1 adds
`term label=table-w1 kind=NNTablePotential placement=W1 strength=1
table=nn_w1.txt ...` and no H0 table. Set 2 replaces the H0 `NNCommon`
term with `kind=SeparablePair placement=H0` (label `pair-h0` or similar
non-colliding label).

- Pair terms use canonical `singlet_strength`/`triplet_strength` and a
  common `range_fm`; a `vc`/`vsigma` input pair is accepted only through
  the documented conversion and is written canonically.
- Optional H0 3NF/4NF are present only when explicitly listed. W1
  3NF/4NF must be present unless the CLI/job disable flag is supplied;
  missing required terms are validation errors. Explicit zero strength
  is present; disabling removes the term.
- `NNTablePotential` Set-1 table must be incremental; cumulative is an
  error in the new schema.
- Precedence: CLI overrides > job file > parameter/inventory file.
- Record provenance includes `force_set`, `h0_model`, `parameter_set`,
  resolved pair parameters and many-body placement lists; see the record
  schema above.

## Committed job examples

Current-force examples (first split):

```text
examples/jobs/
  README.md
  deuteron.job     # A=2
  triton.job       # A=3
  alpha.job        # A=4
  nalpha.job       # A=5
  a6.job           # A=6
```

- Smoke jobs use `build/fixtures/*`, one trap/level where possible, no
  committed output files; `csv`/`record` shown as comments.
- Setup documented in `examples/jobs/README.md`: build, run
  `ctest --test-dir build -R ExportFixtures`, then run from the repo
  root.
- `TestExampleJobs` (`examples;fast;cli`, `FIXTURES_REQUIRED
  deuteron_fixtures`) runs all five from the repository root with temp
  outputs and checks exit status/record.
- Later force-set examples:

```text
examples/force-sets/set0/{deuteron,triton,alpha,nalpha,a6}.job + set0.inv
examples/force-sets/set1/{...}.job + set1.inv + nn_w1.txt
examples/force-sets/set2/{...}.job + set2.inv
```

with labels `set0`/`set1`/`set2` plus `examples`.

## Staging

0. **Interface freeze:** review/accept the resolved decisions A-H in this
   document; no production code changes.
1. **Test hierarchy and examples:** add labels, `check-set*` targets,
   `examples/jobs/` + README and `TestExampleJobs`; run only the new
   example test.
2. **Inventory/schema foundation:** add `SeparablePair` fields/kind,
   force-set reader/validation, `force_set`/`h0_model`/`parameter_set`
   metadata, `FittedShift` new-schema rejection, record/CSV fields and
   fast inventory tests. Legacy tests must still pass via the legacy
   path.
3. **W1 separable-pair source:** factor the explicit separable-pair
   helper, add `SectorOperatorGroup::separablePair`, wire A=3,4 W1
   sources and the shared A=5/6 selected-component/SD-response helper,
   and add Set-0 A3A4 golden rows plus an SD-response separablePair
   source test.
4. **A=2 channel path:** add the two-channel channel-resolved reference
   and S-wave-only W1 source path; add Set-0/Set-2 A=2 tests and reject
   A=2 SD/3P0 contacts and non-S-wave table blocks.
5. **Set 1:** add W1-only table descriptor/record fields and golden
   A=3,4/A=5,6 selected-component rows.
6. **Set 2:** wire `SeparableSingletTriplet` H0 for A=3,4, A=5,6
   selected-component W1 and A=2; add golden rows.
7. **Completion:** add force-set example tiers, split/retire old
   catch-all tests and old placement branches after equivalence; then
   enable all-component A=6 work.

## Open decisions / risks

- Pair-force CLI override syntax is intentionally absent in the first
  implementation; the parameter file is authoritative. Legacy
  `--separable-pair` remains unchanged initially.
- All-component A=6 perturbative support remains a separate larger
  driver task after selected-component Set 0/1/2 work; no CLI mode is
  exposed for it initially.
- Existing table-driven/PPI paths must remain functional while new
  force-set paths are introduced; do not remove table code.
- The exact per-A applicable W1 `DerivativeContact` channel set must be
  frozen with the implementation capability matrix; required contact
  terms are already mandatory, but their channel list is per-system.
  A=2 is fixed to the S-wave 1S0/3S1 set for the first cut.
- Label assignments in this document are the initial map; CMake changes
  must keep labels synchronized with the test binaries.
