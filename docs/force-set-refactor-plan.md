# Force-set refactor plan

Status: active design plan (O44), accepted 2026-12-21; implementation
not started. This document records the agreed direction for the
force-set architecture, Set 0/1/2 definitions, parameter-input policy,
test hierarchy and accepted amendment checklist. The current
implementation is described in `forces.md`, `manual.md`, `solver.md`
and `testing.md`.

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

## Accepted amendment checklist

The following ten items were accepted after auditing the initial plan.
Items 1-8 are blocking before implementation; items 9-10 must be pinned
down in the first implementation splits.

1. **Term kinds and placement validation.** Add a standalone
   placement-aware separable-pair term for H0/W1 (singlet/triplet
   strengths, common range per placement, one term per placement).
   Allow one 3NF and one 4NF per placement; remove global single-term
   assumptions. Keep `FittedShift` separate from these terms.
2. **`force_set` versus legacy `prescription` mapping.** Define how the
   new `force_set = 0|1|2` header interacts with the existing
   `prescription = su4-study|ppi-inspired|table-driven` field and
   reader validation. Old inventory files and tests must remain
   parseable, or an explicit compatibility mapping/deprecation must be
   documented.
3. **W1 separable-pair source representation.** Specify the
   `SectorOperatorGroup` representation (for example a
   `separablePairTerms` field or precomputed W1 matrices) and the
   reference-space construction for A=3,4 explicit sectors and A=5,6
   cluster sectors. Do not assume the existing H0 separable overload
   automatically handles W1.
4. **W1-only table source and record behavior.** Define the standalone
   `NNTablePotential placement=W1` path with no H0 table, its
   incremental-piece validation, and the corresponding
   `nn_tables`/`pieces`/`h0_table_sha256`/`w1_table_sha256` record
   fields. `TablePotentialSet` currently assumes an H0 table.
5. **A=2 two-body channel/reference-space design.** Specify how the
   A=2 singlet/triplet separable channel path builds the reference
   space and W1 source matrices. The current native A=2 solver handles
   only the SU(4) common separable force and does not consume
   `separablePair`; explicit spin-isospin matrices are A=3,4 only.
6. **Parameter-file schema for pair and many-body terms.** Freeze the
   exact fields for `SeparablePair` (singlet/triplet strengths, common
   range; central/spin-spin conversion) and for 3NF/4NF (independent
   kappa and strength per placement), including how missing required
   Set-1 parameters are rejected and how explicit zero differs from a
   disabled term.
7. **`FittedShift` coexistence and double-counting rules.** Define
   whether standalone W1 3NF/4NF and W1 pair terms may coexist with a
   `FittedShift` of the same H0 base in the same placement. Reject
   overlapping operators for Set 0/1/2, or restrict `FittedShift` to
   legacy/true-correction use.
8. **Multi-placement many-body and pair-parameter record/CSV schema.**
   Replace the single `four_nf` field and add the corresponding 3NF
   placement field and pair-parameter provenance. Freeze the exact
   record and CSV fields for `3nf`, `4nf`, H0/W1 pair parameters and
   `force_set`/`parameter_set`.
9. **Existing-test label assignments and check targets.** List which
   existing tests receive `shared`, `legacy`, `slow` and `heavy`
   labels; define the `check-set0`, `check-set1`, `check-set2` targets
   and `TestExampleJobs` labels so a Set-N change does not pull in the
   old catch-all suite unintendedly.
10. **A=5,6 component policy.** Specify whether W1 separable-pair terms
    are diagonal in the cluster internal components or may mix them,
    and how the selected-component driver rejects cross-component
    couplings. All-component A=6 support remains later work.

## Force-set definitions

### Set 0: SU(4) H0 baseline

| ingredient | placement | A | notes |
|---|---|---|---|
| SU(4) common separable Gaussian 2NF | H0 | 2-6 | common range R_H0 and strength |
| scalar separable 3NF | optional H0 | 3-6 | not included by default |
| scalar separable 4NF | optional H0 | 4-6 | not included by default |
| central + spin-spin separable 2NF | W1 | 2-6 | independent strengths, common R_W1 |
| two-derivative contacts | W1 | 2-6 | analytic contact tables, not nn2b momentum tables |
| scalar 3NF | W1 | 3-6 | standalone term, required by default unless disabled |
| scalar 4NF | W1 | 4-6 | standalone term, required by default unless disabled |
| nn2b momentum-table W1 | not in Set 0 | - | Set-1 extension |

Pair-force parameterization:

- A separable pair term is a rank-one Gaussian projector family
  (`SeparablePairForce`): singlet and triplet strengths with one common
  range per placement. Central/spin-spin parameters map as
  `C_s = V_c - 3 V_sigma`, `C_t = V_c + V_sigma`.
- Set-0 H0 uses the SU(4) common separable pair term. W1 central/spin-spin
  pair terms are independent operators, not `FittedShift`s of the H0
  pair term.
- H0 and W1 pair parameters are independent. The H0 pair range and the
  W1 pair range are separate; within a placement the singlet/triplet
  projectors share the placement range.
- A=2 has no 3NF/4NF. Covering W1 pair terms at A=2 requires the
  two-body singlet/triplet channel path described under architecture.

Many-body rules:

- H0 3NF/4NF are optional, each with explicit `(kappa, strength)`.
  They can be added at CLI/inventory but are absent by default.
- W1 3NF/4NF are standalone `Scalar3NF`/`Model4NF` terms in W1,
  required by default with explicit `(kappa, strength)`.
- H0 and W1 3NF/4NF parameters are independent: kappa and strength may
  differ between placements. Equal values are allowed.
- No hidden defaults or strength relations. All couplings come from the
  external parameter/inventory source.
- A zero strength is a present term with `g = 0`; a disabled term is
  absent from the inventory and record.
- CLI disable flags are W1-only: `--no-w1-3nf`, `--no-w1-4nf`
  (job keys `no_w1_3nf`, `no_w1_4nf`). An optional H0 term survives.
- A=3 W1 4NF has zero matrix element by body rank but remains in the
  inventory/record unless disabled.

### Set 1: Set 0 plus nn2b-table W1

- Same H0 operator structure as Set 0, with an independent explicit
  parameter set `p1`. No parameter is inherited silently from Set 0;
  same values are allowed only when explicitly supplied.
- W1 has the Set-0 terms plus an independent `NNTablePotential`
  placement W1 table perturbation.
- The W1 table is an incremental W1 piece. A cumulative table implies a
  table H0 and is not Set 1 unless an explicit H0 table partner is
  supplied (a different force set).
- Adding the table never modifies H0: H0 is not recalibrated by the
  solver. External code may independently tune Set-1 H0 and W1
  parameters before the run.
- The table term is not a `FittedShift` and has no base term.
- CLI/provenance: `--force-set 1`, `--nn-table-w1 PATH` (job key
  `nn_table_w1`), record `force_set=1`, `parameter_set=<id/hash>`,
  `nn_tables=w1:<sha>`, `w1=...,nn-w1`, empty `h0_table_sha256`.

### Set 2: separable central + spin-spin H0

Set 2 replaces the SU(4) common H0 pair term with separable central and
spin-spin 2NFs; it uses separable regulators in both H0 and W1 (not a
local spin-dependent Gaussian).

| ingredient | placement | A | notes |
|---|---|---|---|
| central + spin-spin separable 2NF | H0 | 2-6 | singlet/triplet strengths, common R_H0 |
| scalar separable 3NF | optional H0 | 3-6 | as in Set 0 |
| scalar separable 4NF | optional H0 | 4-6 | as in Set 0 |
| central + spin-spin separable 2NF | W1 | 2-6 | independent of H0; common R_W1 |
| two-derivative contacts | W1 | 2-6 | as in Set 0 |
| scalar 3NF | W1 | 3-6 | standalone, required by default unless disabled |
| scalar 4NF | W1 | 4-6 | standalone, required by default unless disabled |
| nn2b momentum-table W1 | not in Set 2 | - | later extension |

- H0 and W1 pair terms have independent parameters and ranges; within
  each placement the singlet/triplet strengths are independent and the
  range is common.
- Set 2 does not use `FittedShift` for the W1 central/spin-spin terms.
- A=2 includes central + spin-spin separable terms, requiring the
  two-body singlet/triplet channel path (the current native A=2 solver
  handles only the SU(4) common separable force).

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
     `makeSet2Inventory(p2)` produce the existing resolved
     `OperatorInventory`/driver groups.
   - `p0`, `p1`, `p2` are explicit parameter structs; Set 1 requires a
     complete `p1` and does not fall back to `p0`.
2. **Operator catalog / inventory**
   - Add standalone separable pair terms in H0 and W1 (placement-aware
     singlet/triplet pair term; independent strengths, common range per
     placement).
   - Allow one 3NF and one 4NF per placement; remove global single-term
     assumptions.
   - Decouple the H0 model from W1 source types: table W1 terms must be
     allowed with a non-table H0, while table H0 remains a separate
     model.
   - Keep `FittedShift` for true coupling corrections; do not use it for
     Set-0/1/2 W1 3NF/4NF or central/spin-spin pair terms.
3. **Solver/operator realization**
   - H0 uses the existing SU(4) spatial or explicit/cluster solvers.
   - W1 separable pair terms reuse the existing separable-pair kernels
     (`explicitSectorStates` separable overload,
     `buildClusterSeparablePairPotential`) as W1 source matrices.
   - W1 many-body terms reuse `SectorOperatorGroup::manyBodyTerms`.
   - A=2 needs a two-body singlet/triplet channel path shared by Set 0/1
     W1 pair terms and Set 2 H0/W1 pair terms.
   - A=5,6 cluster W1 starts with the selected internal component; all
     A=6 components are later work.
   - Keep old table-driven/PPI/direct-H0 branches until equivalence is
     verified, then retire duplicates.

## Parameter input and provenance

- The primary input is a complete resolved force-set
  parameter/inventory file emitted by external fitting code. CLI flags
  are overrides for quick experiments; job files are reproducible run
  configurations.
- Proposed inventory header additions: `force_set = 0|1|2`,
  `parameter_set = ID`, with existing `term` lines carrying placement,
  strength, kappa/range and attached tables.
- Precedence: CLI overrides > job file > parameter/inventory file.
  For Set 1 there is no Set-0 fallback: missing required parameters are
  validation errors.
- Record `force_set`, `parameter_set` (or hash), and resolved pair/many-
  body parameters per placement. The exact `three_nf`/`four_nf` and
  pair-parameter record/CSV schema must be fixed before implementation.
- Proposed many-body placement summary: `3nf=H0,W1` / `4nf=H0,W1` (or
  `none`), with parameter details in a structured field.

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
- Add `TestExampleJobs` (`examples;fast;cli`, fixture dependency) that
  runs all five from the repository root with temp outputs.
- Later force-set examples:

```text
examples/force-sets/set0/{deuteron,triton,alpha,nalpha,a6}.job + set0.inv
examples/force-sets/set1/{...}.job + set1.inv + nn_w1.txt
examples/force-sets/set2/{...}.job + set2.inv
```

with labels `set0`/`set1`/`set2` plus `examples`.

## Test hierarchy

Use orthogonal CTest labels:

- ownership: `set0`, `set1`, `set2`, `shared`, `legacy`
- speed: `fast`, `slow`, `heavy`
- capability: `inventory`, `cli`, `a2`, `a3a4`, `a5a6`, `all6`, `examples`

Separate Test binaries (not cases in old catch-all tests):

```text
TestSet0Inventory/TestSet0Cli/TestSet0A2/TestSet0A3A4/TestSet0A5A6
TestSet1Inventory/TestSet1Cli/TestSet1A2/TestSet1A3A4/TestSet1A5A6
TestSet2Inventory/TestSet2Cli/TestSet2A2/TestSet2A3A4/TestSet2A5A6
TestExampleJobs
```

Commands:

```bash
ctest --test-dir build -L set0 -LE slow --output-on-failure
ctest --test-dir build -L set1 -LE slow --output-on-failure
ctest --test-dir build -L set2 -LE slow --output-on-failure
ctest --test-dir build -L "set1|inventory" --output-on-failure
```

Dependency rules:

- Pure Set-N builder/CLI/parameter change: run `-L setN -LE slow`.
- Shared inventory/record change: run `-L "set0|set1|set2|inventory"`.
- Shared CLI change: run `-L "set0|set1|set2|cli"`.
- Shared separable-pair or solver-kernel change: run affected
  `shared`/slow tests.
- Milestones/landing only: full default + heavy + legacy + reference.

## Staging

1. Record this plan; add current-force `examples/jobs/` and
   `TestExampleJobs`; add the label infrastructure and check targets.
2. Add `ForceSet.h/.cpp`, explicit parameter structs and Set-0 fast
   inventory tests. No solver changes.
3. Make inventory composable: standalone separable pair terms in H0/W1,
   one 3NF/4NF per placement, table W1 with non-table H0, and record/
   CSV placement/parameter schema.
4. Wire Set 0 for A=3,4 (existing explicit driver) and add golden rows.
5. Add the A=2 two-body singlet/triplet channel path.
6. Add Set 1 as Set 0 plus independent incremental W1 table.
7. Add Set 2 by selecting the `SeparableSingletTriplet` H0 model
   (existing separable-pair kernels), then A=5,6 selected-component W1;
   A=6 all components later.
8. Add force-set example tiers, split/retire old catch-all tests and
   old placement branches after equivalence.

## Open decisions / risks

- Exact CLI syntax for pair-force parameter overrides; parameter file is
  primary.
- Exact parameter-file fields for pair/many-body terms and requiredness.
- Legacy `prescription` compatibility mapping and whether it is replaced
  by `force_set` or kept as an alias.
- `FittedShift` coexistence/double-counting rule.
- Exact record/CSV schema for per-placement parameter lists, including
  pair parameters and 3NF/4NF placements.
- A=5,6 selected-component/cross-component policy for W1 pair terms;
  A=6 all-component perturbative support remains a larger separate
  driver task.
- Existing-test label assignments and `check-set*` targets.
- Current inventory validation and tests assume single 3NF/4NF and
  single-placement `four_nf`; these must change before Set 0/2 work.
- Old table-driven/PPI paths must remain functional while new force-set
  paths are introduced; do not remove table code.
