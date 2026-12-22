# Test-suite split plan

Status: implemented (R165; gate integration R167; follow-ups R168/R172/R176).

Purpose: reduce full-gate wall time and make targeted test runs practical
without dropping coverage or changing production code. The plan targets
the three monolithic native tests that dominate the default and full
gates: `TestCluster`, `TestSvm` and `TestTargetForces`.

## Implementation outcome (R165)

- Added `cpp/tests/TestSections.h` (section parser/timing helper) and
  `cmake/CheckTestSections.cmake` with the `TestSectionManifest` CTest check.
- Split the three monolithic binaries into section-filtered CTest entries
  (no separate executables); aggregate modes remain available through the
  manual `check-target-all`, `check-svm-all`, `check-cluster-all` targets.
- Added `check-fast`, `check-default` (`check-full` alias), `check-heavy`,
  `check-target`, `check-svm` and `check-cluster` custom targets;
  `check-default` runs `ctest -j${GAUSSCODE_CTEST_JOBS}` and native
  CTest entries carry `OMP_NUM_THREADS=1` per test (R168), while the
  Python fixture generators and `check-heavy` keep the default
  environment. R167 added the 12-job default, `check-all` and build
  dependencies for the gate targets; R168 added `check-set*`
  dependencies, per-test OpenMP pinning and the `--parallel` gate
  invocation.
- Measured R166 result: default native suite is 82 tests and runs in
  `184.0 s` (~3m 04s) with `OMP_NUM_THREADS=1 ctest -j4 -LE heavy`,
  down from `490.6 s` (serial); `TestSectionManifest` passes. The
  slowest split entries in serial isolation are `TestClusterPtStageB6`
  (51.6 s, retained single cross-check section), `TestSvmClusterStageB`
  (38.6 s), `TestClusterPtPpi` (36.2 s), and
  `TestTargetForcesA5A6D6`/`SD6` (32.2/32.8 s). Parallelism without
  `OMP_NUM_THREADS=1` was slower because of OpenMP thread
  oversubscription.
- The final section map and measured times are recorded below and in
  `docs/testing.md`.

## Gate integration (R167)

- Renamed the parallel default-suite target `check-full` to
  `check-default`; `check-full` remains as an alias that runs
  `check-default`. R165/R166 worklog entries keep the historical name.
- Added the `GAUSSCODE_CTEST_JOBS` cache variable (default 12) feeding
  `check-default` (`OMP_NUM_THREADS=1 ctest -j$N -LE heavy`),
  `check-heavy` (`ctest -j$N -L heavy`) and `check-all`.
- Added `check-all`, the complete landing gate: `check-default`,
  `check-heavy`, the legacy unittest suite and
  `legacy/scripts/check_examples.py`, run sequentially; it is defined
  only when the Python fixture dependencies are found.
- Gate targets (`check-fast`, `check-default`, `check-heavy`,
  `check-all`) build all test programs before running: dependencies are
  collected at test registration plus `gausscode`, the fdv2/ExportNN
  targets and the five cgv2 test targets. A touched test source is
  rebuilt before CTest starts.
- Measured R167 result: default suite 82/82 in `129.4 s` and
  `129.0 s` at 12 jobs (`8` jobs: `134.1 s`; R166 4-job baseline
  `184.0 s`), target wall `138.6 s` including the dependency check;
  `check-fast` 43/43 in `57.5 s` ctest (`67.4 s` target wall);
  `check-all` passed end to end in `316.3 s` (~5m 16s): default
  `127.6 s`, heavy 4/4 `111.7 s`, legacy 23/23 `22.5 s`, reference data
  OK `43.9 s`. At 12 jobs the default suite is limited by the fixture
  chain and SMT contention (under 12-job load
  `TestPerturbativeLevels` 93.7 s, `TestSvmClusterStageB` 92.0 s,
  `TestClusterPtStageB6` 83.3 s, `TestCli` 79.7 s).

## Gate follow-ups (R168)

- Extended the gate dependencies to `check-set0/1/2` and
  `check-set0/1/2-full` (same 59 dependency targets as the other gate
  targets).
- Moved the OpenMP pin from the `check-default` command to per-test
  `ENVIRONMENT` entries appended for top-level native tests and the
  five cgv2 tests (`OMP_NUM_THREADS=1`); `ExportFixtures`,
  `ExportHeavyFixtures` and heavy-labelled tests keep the default
  environment. `ExportFixtures` runs in ~15.6 s instead of ~25 s, and
  `check-default` is plain `ctest -j$N -LE heavy`.
- `cmake --build build --target <gate> --parallel 12` rebuilds stale
  test programs in parallel and cuts the Makefile dependency-check
  overhead from ~10 s to ~2.3 s.
- Measured R168 result: default suite 82/82 at 12 jobs in `116.4 s` and
  `115.4 s` ctest (`~1m 56s`), target wall `118.9 s` and `117.6 s` with
  `--parallel 12`; slowest under load `TestPerturbativeLevels` 97.4 s,
  `TestSvmClusterStageB` 96.3 s, `TestClusterPtStageB6` 94.6 s,
  `TestCli` 92.8 s. `check-fast` 43/43 in `62.0 s` ctest (`64.5 s`
  target wall). `check-all` passed end to end in `299.5 s` (~5m 00s):
  default `117.8 s`, heavy 4/4 `111.7 s`, legacy 23/23 `22.6 s`,
  reference data OK `43.4 s`.
- R176 runs `check-set0/1/2` and `check-setN-full` with `-j$N` like the
  other gate targets (measured `check-set0` 3/3 in `2.77 s` and
  `check-set0-full` 6/6 in `6.09 s` ctest at 12 jobs with
  `--parallel 12`).

## Baseline (R161 full gates)

- Default native CTest (`-LE heavy`): 58 tests, `490.6 s` (~8m 11s).
- Heavy CTest (`-L heavy`): 4 tests, `125.2 s` (~2m 05s).
- Legacy unittest suite: 23 tests, `22.0 s`.
- `legacy/scripts/check_examples.py`: `47.7 s`.
- The three largest tests in the default set:

| Test | Time | Share | Source size | Labels |
|---|---:|---:|---:|---|
| `TestCluster` | 140.8 s | 28.7% | 3,028 lines | `shared;slow` |
| `TestSvm` | 86.7 s | 17.7% | 2,004 lines | `shared;slow` |
| `TestTargetForces` | 74.4 s | 15.2% | 584 lines | `shared;slow` |

Top three total `301.9 s` (61.5% of the default suite). The cgv2 tests
total only `15.5 s` and are not the target of this work.

Full-gate scope matters for timing targets: the native default suite is
only one part. Even if the native default suite becomes parallel and
fast, the full gate also includes heavy tests (~117 s), legacy tests
(~25 s) and reference data (~50 s); measured full-gate test time is
~6m 17s at 4 jobs (R166) and ~5m 16s via `check-all` at 12 jobs (R167),
not 2–3 min.

## Feedback incorporated

1. **Splitting source alone does not reduce serial wall time.** The full
   gate currently runs `ctest` serially; splitting must be paired with
   CTest parallelism and/or a fast/selected gate.
2. **Prefer one section-filtered binary over many executables first.**
   Multiple executables add compile/link work and duplicate setup. A
   section registry with `--section` gives per-test selection and
   parallelism with a single executable.
3. **Preserve an aggregate oracle and a coverage manifest.** No section
   may be dropped silently; the aggregate run remains available while
   the split is validated.
4. **Audit parallel safety before relying on `ctest -j`.**
   Check temp directories, generated fixtures, process-local caches and
   OpenMP oversubscription.
5. **Keep `slow` tests in the full gate, but make the fast loop and
   parallel full gate explicit.** Do not weaken coverage to get speed.
6. **Pilot on the smallest monolith first.** `TestTargetForces` is the
   pilot; `TestSvm` and `TestCluster` follow only after the mechanism is
   proven and measured.
7. **Benchmark parallel CTest on the existing suite before splitting
   anything.** If current tests are parallel-safe, `ctest -j4 -LE heavy`
   can immediately reduce native-default wall time; update the normal
   full-gate command first if that works.
8. **Scope wall-time targets explicitly.** ~2–3 min applies to the native
   default suite under `-j`; the measured full gate including heavy,
   legacy and reference data is ~6m 17s of test time at 4 jobs (R166)
   and ~5m 16s via `check-all` at 12 jobs (R167).
9. **Strengthen coverage checks.** Compare `--list-sections` output with
   registered CTest entries via a script/check, use split tests as
   isolation checks, and retain the aggregate oracle for internal
   coverage.
10. **Track the plan in the open-item register.** Add an open item so the
    plan does not go stale after timing changes.

## Approach: section-filtered executables

Each of the three tests gains a small section registry in its existing
source file:

```text
TestTargetForces --list-sections
TestTargetForces --section a3a4
TestTargetForces --section a5a6
TestTargetForces --section stageab
TestTargetForces                 # aggregate: all sections, original order
```

- `--list-sections` prints the registered section names and exits.
- `--section <name>` may be repeated (or comma-separated) to run a subset.
- No arguments runs every section in original order (aggregate oracle).
- Exit status is nonzero if any selected section has a failure.
- A small test-only `TestSections.h` helper provides registry, argument
  parsing, per-section timing and section failure accounting; it is not
  production code.
- The existing block-scoped sections become functions. Shared local
  lambdas/helpers (for example the repeated `anis(A)` basis builders in
  `TestCluster`) move into a test-only support header/library.

CMake registers multiple CTest entries against the same executable:

```cmake
add_executable(TestTargetForcesSections cpp/tests/TestTargetForces.cpp)
add_test(NAME TestTargetForcesA3A4
         COMMAND TestTargetForcesSections --section a3a4)
set_tests_properties(TestTargetForcesA3A4 PROPERTIES
  LABELS "shared;slow;target;a3a4")
# repeat for a5a6 / stageab
```

The old aggregate mode is not registered as a default CTest test; add a
manual custom target such as `check-target-all` that invokes the binary
with no arguments. Do not change the existing `gausscode_add_test`
behavior for other tests; add a separate helper for section entries.

If a section still exceeds the runtime target after measurement, split
it further (by A, channel or CLI group) or add a CTest fixture for shared
setup. Move to separate executables only if compile/link or isolation
requires it.

## Proposed section map

### `TestTargetForces` (pilot)

| CTest entry | Section | Contents |
|---|---|---|
| `TestTargetForcesA3A4` | `a3a4` | Set 1/2 A=3/4 SU(4), spin-local, contact/table H0, separable H0, W1 contacts and 3NF/4NF shifts |
| `TestTargetForcesA5A6` | `a5a6` | A=5/6 dense SU(4)/spin-local/contact-table S/P/A6 rows |
| `TestTargetForcesA5A6D5` | `a5a6_d5` | A=5 contact-table D/SD orbital dense rows |
| `TestTargetForcesA5A6D6` | `a5a6_d6` | A=6 contact-table D orbital dense row |
| `TestTargetForcesA5A6SD6` | `a5a6_sd6` | A=6 contact-table SD orbital dense row |
| `TestTargetForcesA5A6Sep` | `a5a6_sep` | A=5/6 direct separable H0 in S/P/D/SD and SVM initial-energy parity |
| `TestTargetForcesStageAB` | `stageab` | Table-driven Stage A/B zero-tensor parity and production/inventory rows |

### `TestSvm`

| CTest entry | Section | Contents |
|---|---|---|
| `TestSvmCore` | `core` | Candidate rows, full-pool A=3/4, budget/dependency/stagnation, checkpoint/restart, many-body, observable radius/seeds, excited-state subspace |
| `TestSvmReference` | `reference` | Spin-local explicit-sector reference SVM |
| `TestSvmClusterSpin` | `cluster_spin` | Cluster spin-local S/P reference SVM |
| `TestSvmClusterL2` | `cluster_l2` | Cluster quadratic L=2 / coupled SD reference SVM |
| `TestSvmClusterStageB` | `cluster_stageb` | Cluster Stage B coupled-reference SVM |
| `TestSvmClusterSep` | `cluster_sep` | Direct separable-pair H0 SVM in S/P/D/SD |
| `TestSvmTable` | `table` | Table-H0 SVM, Stage B SVM, disk-backed NN-table cache |
| `TestSvmCli` | `cli` | Core CLI `svm` subprocess cases (fixtures, records, checkpoints, seeds, spin-local) |
| `TestSvmCliCluster` | `cli_cluster` | Cluster/L2/Stage-B/direct-separable/table-H0 CLI subprocess cases |
| `TestSvmL1` | `l1` | L=1 odd-parity reference SVM and `solveExplicitSector` checks |

### `TestCluster`

| CTest entry | Section | Contents |
|---|---|---|
| `TestClusterStates` | `states` | Explicit internal states, S^2/T^2, antisymmetrizer vs `[41]`/`[42]` weights, pair blocks/projectors/transitions, partner resolution, kernel proportionality and memory estimate |
| `TestClusterSolves` | `solves` | Spin-local A=5/6 S/P solves, NN-table S/P kernels, target smoke, P-channel linear kernels and fixture spectrum parity |
| `TestClusterL2` | `l2` | Quadratic L=2 primitives, scalar-quadratic/quadratic-quadratic kernels, dense D/SD orbital solves |
| `TestClusterPt` | `pt` | Cluster perturbative W1/W2/SD response driver (including embedded CLI checks) |
| `TestClusterPtPpi` | `pt_ppi` | PPI-inspired cluster inventory API/CLI checks |
| `TestClusterPtStageB5` | `pt_stageb5` | A=5 cluster Stage B coupled-reference API and CLI checks |
| `TestClusterPtStageB6` | `pt_stageb6` | A=6 cluster Stage B system/solve and reference-group cross-checks (single section for semantic equivalence) |
| `TestClusterCli` | `cli` | CLI sector-label fixture cases for n-alpha/a6 |
| `TestClusterSeparable` | `separable` | Direct separable singlet/triplet H0, SU(4) equal-strength limit, shift parity and direct separable CLI checks |

Labels: add `cluster`, `svm`, `target`, plus capability labels `cli`,
`l2`, `pt`, `table`, `a3a4`, `a5a6`, `states`, `core`. Keep the existing
`shared;slow` labels so the full gate semantics are unchanged.

## Implementation phases

### Phase 0 — Parallel benchmark and baseline/safety audit

1. Add section timing and a section manifest (name, target, fixtures,
   temp files, measured time).
2. Audit tests for fixed paths, shared temp files, process-local caches
   and generated fixture dependencies.
3. **Before splitting, benchmark the existing monoliths in parallel:**
   ```bash
   ctest --test-dir build -j4 -LE heavy
   ctest --test-dir build -j4 -L heavy
   ```
   Compare with serial runs; try `OMP_NUM_THREADS=1` for workers to
   avoid oversubscription. If the existing suite is parallel-safe and
   scales, update the normal full-gate command immediately (Phase 4
   targets can follow).
4. Add a manifest check: every registered section must map to exactly
   one CTest entry (or the aggregate oracle). Define the
   `--list-sections` output format (one section name per line) and a
   test/CI script that compares it with the CMake-registered entries and
   returns nonzero on missing/duplicate mappings.
5. Confirm `TestTargetForces` sections are independent and move to the
   pilot.

### Phase 1 — CMake/test harness support and `TestTargetForces` pilot

1. Add `TestSections.h` and section functions; add CMake section-test
   helper; register the final seven `TestTargetForces` entries in the
   section map above (A3A4, A5A6, A5A6D5, A5A6D6, A5A6SD6, A5A6Sep,
   StageAB; expanded from the initial three during measurement).
2. Add manual aggregate target `check-target-all`.
3. Run aggregate and split entries; verify identical coverage/results
   (split runs also prove section isolation).
4. Measure section times and `ctest -j4 -L target` versus serial.

### Phase 2 — `TestSvm`

1. Register the final ten SVM entries in the section map above (the
   cluster SVM blocks and cluster CLI cases were split out during
   measurement because the combined section exceeded ~40 s).
2. Ensure CLI tests use unique temp directories and do not share files.
3. Verify aggregate vs split coverage and measure.

### Phase 3 — `TestCluster`

1. Move repeated basis/kernel helpers into test support.
2. Register the final nine cluster entries in the section map above;
   keep A=6 Stage B as one section because splitting its system/solve
   and reference-group work would remove the direct cross-check.
3. Verify aggregate vs split coverage and measure; split further only
   when a section remains above the runtime target, except the retained
   A=6 Stage B cross-check section.

### Phase 4 — Fixtures, parallel tuning and gate targets

1. Add CTest fixture requirements to every split entry that depends on
   generated fixtures (`ExportFixtures` / `ExportHeavyFixtures`).
2. Re-benchmark `ctest -j4 -LE heavy` and `ctest -j4 -L heavy` after the
   split; tune the worker count and `OMP_NUM_THREADS`; use
   `RESOURCE_LOCK`/`RUN_SERIAL` only where tests genuinely share a file.
3. Add custom targets:
   - `check-fast`: `ctest -j$N -LE "slow|heavy"`
   - `check-cluster`, `check-svm`, `check-target`
   - `check-default` (`check-full` alias): `ctest -j$N -LE heavy` with
     `N = GAUSSCODE_CTEST_JOBS` (default 12) and native tests pinned to
     `OMP_NUM_THREADS=1` per test
   - `check-heavy`: `ctest -j$N -L heavy` (default Python/OpenMP env)
   - `check-all`: `check-default`, `check-heavy`, legacy unittest and
     `check_examples.py` in sequence (defined when Python deps exist)
4. Keep plain `ctest -LE heavy` as a serial debugging command; document
   `check-default` as the normal full gate. Gate targets build the test
   programs before running, so stale binaries cannot pass a gate.

### Phase 5 — Validation and documentation

1. Run aggregate oracles and split set; confirm no lost checks/results.
2. Run full gates before/after: native default, heavy, legacy suite,
   reference-data check, clang-format dry-run and `git diff --check`.
3. Update `docs/testing.md` (targets/labels/commands/timings),
   `docs/codestyle.md` (gate commands), `README.md` and a worklog record.

## Check-fast audit fix (R172)

- R168 pinned every native test to `OMP_NUM_THREADS=1`, which made the
  serial `check-fast` target single-threaded: 45/45 tests passed but
  took `165.2 s` on the loaded machine (the `62.0 s` R168
  `check-fast` measurement predated the pin). `check-fast` now runs
  `ctest -j$N -LE "slow|heavy"` like the other gates; measured
  `46.5–48.3 s` ctest for 45/45 tests at 12 jobs (`53.3 s` target
  wall with `--parallel 12`, including the R170/R171 `TestReport` and
  `TestGausscodeReport` gates).

## Acceptance criteria

- Every old section/check runs in exactly one split CTest entry or the
  aggregate oracle; the script/check comparing `--list-sections` and
  registered CTest entries passes.
- Aggregate and split runs both pass with no golden/reference changes;
  split runs prove section isolation.
- No production code changes.
- Slowest split CTest entry is below ~40 s on the current machine,
  except the retained A=6 Stage B cross-check section (~57 s) where a
  single section preserves the in-process `rg` vs `sys`/`lv` checks.
- Native default `ctest -j12 -LE heavy` (native tests pinned to one
  OpenMP thread) measured `115.4–116.4 s` (~1m 56s) at the R168 default
  (R167: `129.0–129.4 s`; R166 4-job `184.0 s`); gate target wall
  `117.6–118.9 s` including the test-program dependency check with
  `--parallel 12`.
- Full gate `check-all` including heavy, legacy and reference data
  measured `316.3 s` (~5m 16s) at 12 jobs in R167 (R166 4-job phases
  summed to ~6m 17s); verify by measurement rather than promising a
  lower bound.
- `check-fast` remains ~77 s or faster (measured R172 `46.5–48.3 s`
  ctest at 12 jobs, 45 tests; R168 serial target `165.2 s` after the
  per-test OpenMP pin).
- Full gates pass.

## Risks and mitigations

- **Process-local caches and duplicate setup:** sections that currently
  reuse caches in one process may be slower or duplicate setup when split.
  Measure per-section time and group coupled sections if needed.
- **Parallel oversubscription:** OpenMP tests plus CTest workers can
  contend. Benchmark with `OMP_NUM_THREADS=1` and moderate `-j`.
- **Hidden section order/fixture dependencies:** audit before splitting;
  use CTest fixtures and keep the aggregate oracle as a cross-check.
- **Coverage drift:** generated section manifest plus aggregate-vs-split
  comparison.
- **Test-name regex confusion:** section test names share a prefix with
  the aggregate binary; use CTest labels for groups and avoid registering
  the aggregate as a default test.
- **More CTest entries:** minor output overhead; no extra link if the
  single-binary section approach is used.

## Critical audit of this plan

This plan is intentionally conservative, but it has weaknesses to watch:

1. **Splitting alone will not reduce serial full-gate time.** The plan
   only pays off if the full command uses `ctest -j` (or a selected
   fast gate). The policy/docs change is therefore not optional; it is
   part of the result. If `-j` is not adopted, section filters mostly
   improve selection, not total wall time.
2. **Section-filtered processes duplicate setup.** Every section process
   starts fresh; process-local kernel/cache warm-up is lost and expensive
   basis/cluster setup may repeat. `TestCluster` may see the worst
   duplication. The plan needs per-section timing before fixing the
   section count; merging small sections may beat splitting them.
3. **The measured 2–3 min target is for the native default suite, not
   the full gate.** Heavy tests (~117 s), legacy (~25 s) and reference
   data (~50 s) remain; a full gate also includes setup tests and
   potential OpenMP contention, so the measured full-gate time is
   ~5m 16s via `check-all` at 12 jobs (R166 4-job phases ~6m 17s) rather
   than the early ~4–5 min estimate. Real speedup depends on core count
   and test thread behavior; measure before promising a wall-time target.
4. **Same binary with many CTest entries needs naming discipline.**
   `ctest -R TestCluster` will match every section entry; `ctest -L
   cluster` should be the documented group selector. The aggregate
   oracle must not accidentally enter the default set.
5. **Manifest maintenance can drift.** A `--list-sections` check catches
   missing/duplicate section names, but it cannot prove that a section's
   internal checks are complete. The aggregate oracle and a code review
   of the moved blocks remain necessary.
6. **TestTargetForces is the easiest pilot, not necessarily the biggest
   win.** It validates the mechanism with low risk; the wall-time payoff
   comes from `TestCluster` and `TestSvm`, where splitting/duplication
   risks are highest. Plan to revisit the section boundaries after the
   pilot's timings.
7. **Parallel safety is assumed until audited.** Fixed paths, shared
   fixture output or process-wide environment assumptions could make
   `ctest -j` flaky; Phase 0 explicitly benchmarks and audits the
   existing suite before changing default gate commands.
8. **Parallelizing the existing monoliths may deliver most of the
   immediate wall-time win.** If the current suite already scales with
   `ctest -j`, splitting is mainly a selectivity/maintainability
   improvement rather than a prerequisite for speed; do not invest in
   the split before measuring the parallel baseline.
9. **The parallel benchmark may expose existing test interference.**
   If `ctest -j4` fails or flakes on the current monoliths because of
   fixed paths or shared fixtures, time must be budgeted to fix those
   before either the gate change or the split; this is a prerequisite,
   not part of the split payoff.
10. **`test-suite-split-plan.md` itself has no automated enforcement.**
    The plan is tracked by an open item (O52), linked from
    `docs/testing.md` and `docs/README.md`, and should be reviewed when
    timing changes.

## Post-implementation audit (R165–R167)

- `TestSectionManifest` verifies executable section names against the
  generated manifest and CTest entries, and rejects orphan/duplicate
  CTest registrations for the three section-filtered executables; it
  cannot verify internal check coverage. Split targets and aggregate
  oracles both pass, and the full default suite is 82/82.
- Measured wall time with `OMP_NUM_THREADS=1 ctest -j4 -LE heavy` (R166)
  is `184.0 s` (~3m 04s), down from `490.6 s` serial. Most of the
  remaining time is contention among large sections plus tests outside
  the split (`TestPerturbativeLevels` and `TestCli` can stretch under
  parallel load). Running `-j4` without limiting OpenMP was slower due
  to thread oversubscription; `check-default` (then `check-full`)
  therefore sets `OMP_NUM_THREADS=1`. R167 raises the default to 12
  jobs; the extra four slots are SMT siblings on this 8-core host and
  only shave ~5 s off the 8-job time (`129 s` vs `134 s`), while
  individual tests stretch under load.
- The gate targets declare executable dependencies; the Makefile
  generator checks every test-program target before CTest starts (59
  targets in the fdv2-enabled local build, 56 without the fdv2 opt-in),
  which adds ~10 s to target wall time serially and ~2.3 s with
  `--parallel 12` when the tree is up to date. This is the price of
  preventing stale binaries from passing a gate; the reported ctest
  times exclude it. R168 extends the same dependency list to the
  `check-set*` targets.
- At 12 jobs the default suite is partly bound by the fixture chain:
  `ExportFixtures` ran with `OMP_NUM_THREADS=1` (~25 s) and every
  cluster section, `TestCli` and the replay tests waited for it. R168
  moves the pin to per-test environments so the Python export runs
  multi-threaded (~15.6 s) while native tests stay single-threaded and
  heavy scans keep the default environment; the default suite dropped
  by ~13 s. The remaining tail is dominated by the long sections under
  12-job load (`TestClusterPtStageB6` ~94.5 s, `TestCli` ~92.8 s).
- Serial section times are all below ~40 s in isolation, but total CPU
  work rises slightly because section processes duplicate setup (for
  example, A=5/A=6 repeated table/basis construction). This is the
  expected tradeoff for parallelism.
- `TestClusterPtStageB6` remains one section (~52 s) so the A=6 Stage B
  reference group is compared in-process against `sys`/`lv` values; this
  is the documented exception to the ~40 s section target. Splitting it
  into two sections would require dropping or pinning that cross-check.
- Aggregate/label custom targets declare executable `DEPENDS`,
  `TestSectionManifest` rejects orphan/duplicate CTest registrations for
  the three section-filtered executables, and the gate targets
  (`check-fast`, `check-default`, `check-heavy`, `check-all`) build all
  test programs first.
- This implementation keeps the split mechanism test-only: no
  production code changes, no CSV/reference-data changes.
