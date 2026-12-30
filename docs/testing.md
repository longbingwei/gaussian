# Testing, gates and reference data

How the change gates are run, what the native CTest suite and the legacy
reference suite cover, and how long they take. The gate policy is owned
by `codestyle.md`; this section is the command-level summary and must
match it. The solver architecture and validation summary are in
`solver.md` sec. 7; the reference rows and generating commands are in
`../examples/README.md`.

R292 default/legacy split: the default build builds only the two-runner
Set-0 CLI (`gausscode`, `gausscode-expert`), the default core library
(`gausscode_core` without the legacy driver/table/inventory/force-set
sources) and the retained core physics tests. The old cgv1/cgv2 CLIs,
`gausscode_legacy_core`, `legacy/cpp/cgv2/`, the section-filtered
monolithic legacy tests, Set-1/Set-2 tests, legacy CLI apps and Python
UI/runner/fit tests are built/tested only with
`-DGAUSSCODE_BUILD_LEGACY_CLI=ON` (default OFF). In a legacy build the old cgv1 facade is `build/legacy/gausscode`
(target `gausscode-cgv1`), cgv2 remains `build/cgv2/gausscode-cgv2`, and
the default `build/gausscode` is always the new high-level runner.

## Gate matrix

- Comments/docs only: native build check (configure/build target; compile
  the legacy kernel via
  `python -c "from fewbody_cg.backend import load_kernel; load_kernel()"`
  in `legacy/` if shared kernel comments changed) plus
  `docs/build_note.sh` when the note or label index changed; other
  documentation-only changes do not need legacy tests or the
  reference-data check.
- Mechanical renames (symbols, files, formatting): native build plus the
  affected CTest targets, legacy kernel load if `legacy/` paths changed,
  and the format checks.
- Output-affecting changes (CSV columns, CLI text, record/report fields,
  `examples/*.csv`): the affected native CLI/record/report tests (for
  example `TestCli` and the relevant `TestSet*Cli`) and the reference-data
  check (`legacy/scripts/check_examples.py`) when committed reference rows
  or output formats are affected; CLI changes also update `docs/forces.md`
  and `docs/manual.md`.
- Numeric or shared-behavior changes, generated-output changes, and the
  final check before landing (and before any push the user explicitly
  requests): full native CTest (default + heavy), full legacy Python suite
  (`legacy/tests`), reference-data check, clang-format dry-run on changed
  C++ files, the GCC/OpenMP-off portability build when touching C++ build
  paths, and `docs/build_note.sh` when the note or label index changed.

## Native build and tests

    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
          -DPython3_EXECUTABLE=/path/to/python-with-deps \
          -DGAUSSCODE_NN2B_DIR=../faddeev/fdv2
    # opt-in legacy cgv1/cgv2 CLIs and legacy tests:
    cmake -S . -B build -DGAUSSCODE_BUILD_LEGACY_CLI=ON
    cmake --build build --parallel
    cmake --build build --target check-fast               # quick subset (parallel)
    cmake --build build --target check-default            # parallel default suite
    cmake --build build --target check-heavy              # heavy scans, ~2 min
    cmake --build build --target check-all                # complete landing gate
    ctest --test-dir build --output-on-failure -LE "heavy|benchmark"  # serial debugging
    ctest --test-dir build -L heavy --output-on-failure
    # opt-in committed benchmark suite (configure with
    # -DGAUSSCODE_BUILD_BENCHMARK_TESTS=ON first):
    cmake --build build --target check-benchmarks
    ctest --test-dir build -L benchmark --output-on-failure

Pass `--parallel 12` with a gate command to rebuild stale test programs
in parallel and cut the Makefile dependency-check overhead to ~2–3 s
(serial: ~10 s). Native CTest entries (top-level and cgv2) carry
`OMP_NUM_THREADS=1` in their test environment; the Python fixture
generators (`ExportFixtures`, `ExportHeavyFixtures`) and the heavy scans
keep the default environment. A single binary run directly still uses
the default OpenMP thread count for multi-threaded debugging.

CMake defaults to GNU `g++` (when available, unless `CXX` or
`-DCMAKE_CXX_COMPILER=...` overrides it) and `-DGAUSSCODE_OPENMP=ON`
(GNU `-fopenmp`/libgomp; Apple clang remains supported explicitly with
libomp). Other CMake options: `-DGAUSSCODE_OPENMP=ON|OFF`,
`-DGAUSSCODE_NATIVE=ON` (`-march=native`),
`-DGAUSSCODE_BUILD_EXTENDED_PHYSICS=ON|OFF` (default OFF; builds the leaf
`gausscode_extended` backend; `GAUSSCODE_BUILD_LEGACY_CLI=ON` implies it),
`-DGAUSSCODE_BUILD_LEGACY_CLI=ON|OFF` (default OFF; enables the legacy
cgv1/cgv2 CLIs, `legacy/cpp/cgv2/`, `gausscode_legacy_core` and legacy
tests),
`-DGAUSSCODE_BUILD_BENCHMARK_TESTS=ON|OFF` (default OFF; registers the
slow optional `benchmark` CTest suite and `check-benchmarks` target),
`-DGAUSSCODE_NN2B_DIR=../faddeev/fdv2` (opt-in fdv2 tests and
`ExportNN`), `-DGAUSSCODE_FDV2_CXX=...` (libstdc++ compiler for fdv2,
default system `g++` on Linux / MacPorts `g++` on macOS),
`-DPython3_EXECUTABLE=...` (legacy fixture-generator bridge),
`-DGAUSSCODE_CTEST_JOBS=N` (parallel CTest jobs for `check-default`,
`check-heavy` and `check-all`; default 12). The
portability gate uses GCC (`/opt/local/bin/g++-mp-15` on this macOS
host) with `-DGAUSSCODE_OPENMP=OFF` and builds `gausscode`, `ExportNN`
and the test executables without warnings beyond ignored `#pragma omp`.

With Python 3 plus NumPy/SciPy/threadpoolctl, CMake registers two
fixture-setup tests calling `legacy/scripts/export_basis.py`:
`ExportFixtures` (default set under `build/fixtures`) and
`ExportHeavyFixtures` (heavy scans under `build/fixtures/heavy`, label
`heavy`). Fixture-dependent tests receive `GAUSSCODE_FIXTURES`; without
the Python dependencies they are skipped by CMake and the committed
small fixtures in `cpp/tests/fixtures/` still run.

CTest labels are orthogonal: ownership `set0`/`set1`/`set2`/`shared`/
`legacy`, speed `fast`/`slow`/`heavy`, section group `cluster`/`svm`/
`target`, capability `inventory`/`cli`/`a2`/`a3a4`/`a5a6`/`all6`/
`examples`/`core`/`states`/`solves`/`l2`/`pt`/`separable`/`stageab`/
`table`/`svmcluster`/`manifest`/`invariants`, plus `setup` for fixture generators and
opt-in `benchmark` for the slow committed benchmark suite. New Set-0/1/2 tests
and labels are introduced with the force-set refactor
(`archive/force-set-refactor-plan.md`, O44).

Default CTest surface (R292/R297/R297b/R299/R301, no legacy option): 24
entries in `check-default` (25 with `ExportFixtures` when Python deps
are available) and 2 entries in `check-heavy` (`ExportHeavyFixtures`,
`TestReplayHeavy`): the analytic Set-0 tests (`TestKernel`,
`TestMetricMap`, `TestSymmetry`, `TestSpinLocal`, `TestIterative`,
`TestProjector`, `TestRadialReference`, `TestReplayParity`,
`TestAngular`, `TestBlocks`, `TestExplicitSector`, `TestJobSchema`,
`TestSeparableScattering`, `TestOrbital`, `TestSector`,
`TestSpinTensor`, `TestPerturbation`, `TestTaylor`) plus
`TestTwoRunnerEngine`, `TestTwoRunnerCli`, `TestTwoRunnerGolden`,
`TestGausscodeReport`, `TestFitH03nf` and `TestDefaultIsolation`
(`shared;fast;isolation`; checks that default sources and public core
headers never include extended/table/EFT/SVM or legacy headers, that
stable extended headers live only under `cpp/inc-extended` and legacy-only
headers only under `legacy/cpp/inc`, and that the default core archive and
the `gausscode`/`gausscode-expert` binaries contain no forbidden
table/EFT/SVM symbols). `TestPerturbation` and `TestTaylor`
compile their core analytic sections in the default target and their
table/EFT sections only in the extended build. The table/EFT/SVM tests
(`TestDWave`, `TestEftOperators`, `TestMomentum`,
`TestExplicitMomentum`, `TestExplicitTensor`, `TestPerturbation` and
`TestTaylor` extended cases, optional `TestNNProducer` under
`GAUSSCODE_NN2B_DIR`) and `TestExtendedBackend` are registered/linked
with `gausscode_extended` only when
`-DGAUSSCODE_BUILD_EXTENDED_PHYSICS=ON`, i.e. in extended-only and
legacy builds (legacy implies extended), labelled `extended`.
`check-extended` runs `-L extended`; `check-legacy` runs `-L legacy`.
R294 moved the SVM sources, R296b added the `SolveExtras`/`TableForce`
seams and R297 moved the momentum/table/EFT kernels and headers into
`gausscode_extended` (`cpp/inc-extended` include root) and the
table/EFT tests out of the default suite. `TestExtendedBackend` is the
non-legacy extended API contract consumer and covers the SVM response
view, the `TableForce` digest/handle, the `SolveExtras` table seam
(including SU(4) alpha references, A=5/6 direct extras and cluster L=2
SVM table propagation).

Legacy-only tests (built only with `-DGAUSSCODE_BUILD_LEGACY_CLI=ON`):
`TestCli`, `TestJobFile`, `TestReport`, `TestCluster`/sections,
`TestSvm`/sections, `TestTargetForces`/sections, `TestPerturbativeLevels`,
`TestOperatorInventory`, `TestSet0*/Set1*/Set2*`, `TestPpiH0`,
`TestBasisGen`, `TestBasisCli`, `TestSvmApp`, `TestDirectApp`,
`TestLegacyApp`, `TestResponseSvm`, `TestProductionBasis`,
`TestExampleJobs`, all `TestCgv2*`, `TestSectionManifest`, and the
Python `TestGausscodeRun`/`TestGausscodeUi` tests. The monolithic
`TestCluster`, `TestSvm` and `TestTargetForces` executables are split
into section-filtered CTest entries sharing one binary per file
(`--section`; `--list-sections` prints the manifest; no arguments is the
aggregate oracle). `TestSectionManifest` checks the manifest against the
CTest registrations. Aggregate oracles are manual custom targets
(`check-target-all`, `check-svm-all`, `check-cluster-all`) and are not
part of the default suite. CMake defines the gate ladder:
`check-fast` (`ctest -j$N -LE "slow|heavy|benchmark"`), `check-default`
(`ctest -j$N -LE "heavy|benchmark"`; native tests carry
`OMP_NUM_THREADS=1` per test), `check-heavy` (`ctest -j$N -L heavy`,
default Python/OpenMP environment), and `check-all` (complete landing
gate: `check-default`, `check-heavy`, the legacy Python suite and
`legacy/scripts/check_examples.py`, sequentially). `N` is the
`GAUSSCODE_CTEST_JOBS` cache variable (default 12). `check-full` is kept
as an alias for `check-default`. Routine validation uses `check-default`,
plus targeted `check-extended`/`check-legacy` runs only when those
surfaces are touched; reserve `check-all` for full landing checks or when
the legacy reference/example gate is specifically required. The gate
targets build all registered test programs first so stale binaries cannot
pass a gate; run the build
with `--parallel 12` to keep the dependency check cheap. `check-all` is
defined only when the Python fixture dependencies (numpy, scipy,
threadpoolctl) are found. `check-set0`/`check-set0-full` exists in every
build (default labels cover the two-runner Set-0 tests); `check-set1`,
`check-set2`, `check-set1-full`, `check-set2-full`, `check-target`,
`check-svm`, `check-cluster` and the `check-*-all` aggregate targets exist
only in the legacy build. The legacy example gate is
`ctest --test-dir build -L examples -LE slow` (legacy build only).

CTest targets:

- `TestKernel` — analytic kernel checks: A=2..4 vacuum Gaussian pair
  ratios, closed-form d=1 slots, A=5 Pauli-null projection and A=6 pair
  kernels against the joint Gaussian integral (both forces), with
  `Geometry` pair frames at d=2..5.
- `TestMetricMap` — `C^T N C = I`, transformed operators, primitive
  scaling F, overlap spectrum, diagonal floor (deleted row in the
  middle) and overlap tolerance.
- `TestSymmetry` — [41]/[42] weights, [42] rank-one projector on the 15
  pairs and incidence annihilation, A=6 valence-exchange ket lists
  (360 vs 720 entries), reduced versus full slots.
- `TestSpinLocal` — coupled spin/isospin algebra (`INTERNAL`
  orthogonal, Σ σ_i·σ_j = −3/−6, orthogonal permutation actions; A=2
  rejects `internalAlgebra` and uses `particlePermutationLabels`),
  closed-form inverse/determinant against Cholesky, single-shape trapped
  ground state (rank 1, E = 1.5 (A−1) h0 exactly).
- `TestIterative` — overflow-checked sizes and memory estimates
  (including a synthetic 20,000-shape A=6 basis without allocation),
  streamed retained product against the assembled Hamiltonian and the
  adjoint identity ⟨Cz, H_prim C z′⟩ = ⟨z, H_canon z′⟩, thick-restart
  Lanczos against dense subset solver (roots, residuals, orthogonality,
  deliberate nonconvergence and dense fallback).
- `TestProjector` — many-body Gaussian separable projectors b=2,3,4:
  subset frames, reduced overlap form against independent J_*
  integration (scalar/linear, mixed internal–spectator blocks, rotated
  frames, b=A), b=2 against the legacy pair kernel (L=0 and A=5 L=1),
  PSD, one-sided versus explicit two-sided permutation sums (A=3,5,6),
  and b=A one-shape analytic shift E(g) = E(0) + g.
- `TestRadialReference` — finite-difference radial equation and
  separable resolvent root; with generated fixtures compares native
  deuteron levels against the references.
- `TestReplayParity` — replay of every fixture in
  `cpp/tests/fixtures` and `build/fixtures` for deuteron, triton, alpha,
  n-alpha and a6, including spin-local triton/alpha (expected rows
  written by the legacy Python path), permutation weights,
  primitive-space round trip `c = C z`, spin-local benchmarks and
  validation errors.
- `TestExampleJobs` (`examples;fast;cli`; legacy build only) — runs the committed A=2–6
  `examples/jobs/*.job` files through `gausscode job` from the
  repository root with temporary `csv`/`record` overrides, checks the
  CSV system row and `status=ok` record, and removes the temp outputs.
- `TestSet0Inventory`, `TestSet1Inventory`, `TestSet2Inventory` (legacy build only)
  (`set0|set1|set2;fast;inventory`) — O44 fast schema gates for the
  force-set inventory reader/validation (`force_set`/`h0_model`/
  `parameter_set`, `SeparablePair` canonical and `vc`/`vsigma` input,
  Set-1 W1 table and `nn_table_w1` override, force-set `--term`/
  `--term-w1` many-body overrides, W1-only disable flags, Set-2
  separable H0, force-set table manifest filtering), ordering records
  and 47-column CSV provenance.
- `TestSet0A3A4` (`set0;slow;a3a4`; legacy build only) — Set-0 triton/alpha explicit-sector
  golden rows through `sectorSpecFromInventory`: W1 separable
  central+spin-spin pair source, contacts, 3NF/4NF, pair-only direct
  expectation and zero-strength control.
- `TestSet0A5A6` (`set0;slow;a5a6`; legacy build only) — A=5,6 selected-component and
  coupled `SD` response W1 `separablePair` source parity, direct
  expectation, independent W1 scaling, and component-range checks.
- `TestSet0A2`, `TestSet2A2` (`set0|set2;slow;a2`; legacy build only) — A=2 two-channel
  `1S0`/`3S1` channel-resolved H0/W1 tests: Set-0 SU(4)-common separable
  H0 parity with the dense deuteron solver, Set-2 independent separable
  central+spin-spin H0/W1, W1 pair-only expectations, channel contact
  selection, trap optionality, radii/charge radius, and S-wave-only
  capability rejections.
- `TestSet0Cli`, `TestSet2Cli` (`set0|set2;fast;cli`; legacy build only) — fast deuteron
  `--inventory --force-set` CLI gates (two channel rows, 47-column CSV,
  force-set record fields, golden energies/radii), triton `--term`/
  `--term-w1`/job-key overrides and Stage-B rejection, and
  mismatch/missing-flag/SD-contact/legacy-inventory/missing-H0 error
  exits.
- `TestSet1Cli` (`set1;fast;cli`; legacy build only) — Set-1 deuteron CLI gate for the
  standalone incremental W1 table (`inventory_tables=table-w1:<sha>`,
  `nn_tables=w1:<sha>`, `w1_table_sha256`, empty `h0_table_sha256`,
  `pieces=incremental`, consumed/ignored blocks), `--pt-report` W1 table
  provenance/coverage, `--nn-table-w1` supply path, and
  non-S-wave/mismatch error exits.
- `TestSet1A3A4`, `TestSet1A5A6` (`set1;slow;a3a4`/`a5a6`; legacy build only) — Set-1
  golden triton/alpha rows with the W1 table source (removing the table
  changes E1/E2 but not E0), block coverage/capability rejection, and
  A=5 S/A=6 L0 selected-component golden rows plus A=5 SD-response
  table-source smoke.
- `TestSet2A3A4`, `TestSet2A5A6` (`set2;slow;a3a4`/`a5a6`; legacy build only) — Set-2
  separable central+spin-spin H0 golden triton/alpha rows, A=5 S/A=6 L0
  selected-component golden rows, independent W1 pair scaling, and
  A=5 SD-response smoke with the complete contact set.
- `TestSet0Examples`, `TestSet1Examples`, `TestSet2Examples`
  (`setN;examples;fast;cli`; legacy build only) — run all five `examples/force-sets/setN/*.job`
  files from the repository root with temporary outputs and verify the
  A=2–6 rows, 47-column CSV, `status=ok` record and Set-1 W1 table fields.
  R220 updates the expected Set-0/1 triton/alpha rows for the fitted H0
  `3nf-h0` default in the shared `setN.inv` inventories.
- `TestTwoRunnerEngine` (`shared;fast;set0;two-runner`),
  `TestTwoRunnerCli` (`shared;fast;cli;set0;two-runner`) and
  `TestTwoRunnerGolden` (`shared;slow;golden;two-runner;set0`) —
  default-surface two-runner contract coverage (R292: legacy-driver
  oracle comparisons in `TestTwoRunnerEngine`/`TestTwoRunnerGolden` and
  the old `gausscode-basis` parity check in `TestTwoRunnerCli` run only
  when the opt-in legacy build is enabled; the default paths compare
  engine rows to the committed golden rows):
  R252–R266 analytic A=2..4 and cluster A=5 S/P (P default)/A=6 L=0
  engine parity with the legacy driver, capability/validation boundaries,
  malformed/unsupported core-inventory errors, easy/expert CLI
  rows/records/check/explain, and Set-0 core golden rows. R265 moved
  `TestTwoRunnerGolden` from `legacy/cpp/cgv2/CMakeLists.txt` to the top-level
  CMake and rewrote it onto `OperatorInventory`/`PerturbativeSector`
  (no cgv2 headers or `gausscode-cgv2` binary). R266 adds direct checks
  of `set0/a5a6-core-golden.txt` against the legacy cluster driver,
  expert A=5 S/A=6 L=0 runtime parity and component/trap rejections,
  full default-P row/source-split parity, A=5 P nonzero-direction
  validation, and the expanded `CoreForceSet` subset (`vc`/`vsigma`,
  common H0 `a_fm`/`re_fm` targets, `pieces = incremental`,
  expected-set mismatch and explicit unsupported-field errors). R269 adds
  analytic W1 `DerivativePair` coverage: A=5 P `S^(0)` parity against the
  legacy linear table kernel, matched momentum-table `S^(2)` parity for
  A=5 P and A=5 S/A=6 L=0, width-derivative finite differences for those
  plus explicit A=2..4 scalar sectors, component diagonality/boundary rejections,
  engine source linearity/stop checks, capability/source token
  `operators: pair.derivative` and `pair.derivative:w1`, inventory/CLI
  parsing (single-use expert flag, malformed fields, duplicate terms),
  warn-only `range_warnings=derivative_w1,w1_h0` stderr/record behavior,
  and the committed `set0/*-core-c2.inv` + `set0/core-c2-golden.txt`
  fixtures (7 rows, no warning token) checked by `TestTwoRunnerCli`.
  R272 had rejected A=3/4 `L>0` requests in the two-runner paths;
  R279-R282 replace that restriction with explicit reference `L=0/1/2`
  support for `PairSeparable`, `ManyBodyScalar` and `DerivativePair`
  (direction-bearing bases for L>0), carrying S/T/MT/J validation and
  record provenance, rejecting L=2 reference SVM, and adding explicit
  A=3/A=4 L=1/2 finite-difference and two-runner parity checks. R283
  adds the plan-audit checks: A=3 3NF/A=4 4NF zero and A=4 3NF nonzero
  at L=1/2, mixed-L and parity-invalid M_T rejection, L=2 J-degeneracy,
  M_T independence, DerivativePair L=1/2 source E0/linearity checks,
  L=1 reference-SVM initial-energy parity, L=1/L=2 response-SVM smoke,
  and end-to-end A=3 L=1/L=2 record provenance (`two_mt`/`two_j`). R284
  forwards the fixture `diagonal_floor` through `RunRequest` and
  `EngineAnalytic` (and the direct explicit-sector API) into
  canonicalization, with a forwarding/rejection test; this supports
  external basis conditioning such as the 4N L=1 trap benchmark's
  `diagonal_floor=1e-11` cutoff. R285 extends the same floor validation
  and forwarding to the A=5/6 `EngineCluster` (A=6 uses
  `max(1e-8, diagonal_floor)` to retain its legacy Pauli-null floor) and
  adds negative-floor/large-floor rejection tests for both cluster
  particle numbers; the direct A=5 SU(4) solver also reproduces the
  n-alpha harmonic-trap benchmark primary and radial-excited tables.
  R286 fixes the A=5/6 analytic spin-isospin cluster pair assembly:
  rotated spatial pair `k=(i,j)` now pairs with the spin-isospin block
  of its sorted permutation image via `clusterPairPermutationMap`, and
  the A=5 linear/derivative cluster kernel uses the raw polynomial
  primitive convention (no extra harmonic factor, matching the cluster
  linear table kernel `overall=1`). `TestCluster` adds direct
  unit-potential equality against `spatialMatrices`/`spatialOperators`
  for A=5 S/P and A=6 L=0 components 0 and 3 plus full-solve equality
  between equal-strength `PairSeparable` (`P^{0,1}+P^{1,0}`) and the
  SU(4) spatial-identity `separable` interaction; A=5/A=6 spin-dependent
  table/golden rows and cgv2 golden rows are re-baselined accordingly.
  The committed toy A=5 L=0 reference is now the lowest retained state,
  so the legacy cgv2 CLI `--channel SD` example succeeds instead of
  hitting the mixed-L ordering guard. SVM checkpoint options hashes
  include the `cluster_pair=image-v1` convention token for A=5/6. R287
  centralizes diagonal-floor validation in `canonicalize` and forwards
  the fixture floor through direct `solveNucleus`/`solveNalpha`/`solveA6`/
  `solveClusterOrbital` and `alphaGrounds`, explicit/cluster reference SVM
  and `EngineAnalytic` SVM options, adds `diagonal_floor=` to two-runner
  records, and tests positive floor rank selection plus negative/large
  floor rejection on those paths; the legacy cgv2/PerturbativeSector path
  is documented as not consuming fixture `diagonal_floor`. R288 hardens
  the R286 rebaseline: equal-strength PairSeparable unit-potential
  checks run over every A=5/A=6 internal component; an independent
  bit-level spin-spin, P1S0/P3S1 and transition-block assembly validates
  the pair-image map without `clusterPairBlocks`/`clusterPairPermutationMap`;
  a synthetic mixed L0/L2 case restores the `cluster reference is not the
  lowest retained state` guard test; and Stage B6 independently
  diagonalizes its stored coupled H0 to verify the L=2 weight and
  subspace overlap against `dWaveProbability`/`reference`. R294 removes
  SVM from the default two-runner surface: `TestTwoRunnerEngine` and
  `TestTwoRunnerCli` now assert that `--reference-svm`/`--response-svm`
  and `svm_*`/`response_svm*` job keys are rejected, capabilities omit
  SVM lines, and default rows keep inert `response_svm=off` output;
  SVM engine/kernel/CLI coverage remains in the legacy suite
  (`TestSvm`, `TestResponseSvm`, `TestSvmApp`, `TestProductionBasis`,
  `TestCli`, cgv2 tests). R301 adds excited-level NTE coverage:
  `TestTwoRunnerEngine` checks A=3 `levels=2/referenceLevel=1` rows
  against an independent retained H0/W1 spectral sum and direct small-x
  diagonalization (E2 -0.083023 vs FD -0.083022 MeV on the 2-shape toy,
  NTE ~1-2 ms), A=4 excited smoke, ground `levels=2/referenceLevel=0`
  parity with H0-only companion rows, `stop_at=H0/W1`, invalid
  levels/reference rejection, retained-rank overflow, and deferred
  cluster rejection; `TestTwoRunnerCli` checks easy/expert CSV trailing
  `reference_level` (48 columns), H0-only vs reference rows, table level
  lines, record `levels`/`reference_level`, job-key `reference_level`,
  explain output, validation failures and cluster deferral; committed
  ground golden rows still match.
- `TestCgv2ForceSet`, `TestCgv2Capabilities`, `TestCgv2StateExport` (legacy build only)
  (`cgv2;fast;inventory|capability|state`), `TestCgv2Adapter`
  (`cgv2;slow;adapter`), `TestCgv2GoldenRows` (`cgv2;slow;golden`; R220
  Set-0/1 A=3/4 rows include the fitted H0 3NF),
  `TestCgv2Invariants` (`cgv2;slow;invariants`) and `TestCgv2Cli`
  (`cgv2;fast;cli`) — legacy cgv2 schema/capability, cgv1 oracle parity,
  coefficient-level state export validation, frozen Set 0/1/2 regression
  rows, oracle-free invariants (reference-space identities, perturbation
  arithmetic, W1 scaling, SU(4) degeneracy, many-body kernel PSD, exact
  trap limit, reference-block `psi1` slice, A=3/4 `M_T` legacy parity,
  charge symmetry, direct `|T,M_T>` checks for intermediate `M_T`
  without the highest-weight combination and H0/W1/W2 stop levels) and
  the thin `gausscode-cgv2`
  CLI (`capabilities`, `run`, R190 `job`: committed-job CSV parity with
  `gausscode job` for all 15 `setN/*.job` files (A=5/6 jobs carry
  `component = 0` so they run directly with cgv2), `--check` equals
  `capabilities` on success and writes
  nothing, `--check` rejects adapter/materialization and A=2 `state`
  errors, key/flag equivalence, overrides/`--format` precedence,
  unknown/constant/`two_t`/levels/`omega0`/system rejections, unknown
  `--options` in job mode (`--bogus` rejected) and record
  `job=`; R236 checks the cgv2 `--format table` summary, `--format
  wide` grid and `format` metadata; R238 checks named sector job/template/
  explain coverage; R240 checks many-body term summary/`--explain` lines;
  R243/R244/R245 check the committed realistic A=2 L=0, A=3 L=0/L=1/L=2
  and A=4 L=0/L=1/L=2 example jobs and 160/320/640 bases via
  `job --check`/`--explain`; golden rows, record/table,
  `--two-mt`,
  `--stop-at H0|W1|W2`
  (including H0 v2 state), `--trap`, `--term-w1`, `--state`
  reference/psi1 export and record pointer/hash, full-row cgv1 CLI parity
  across Sets 0/1/2 and A=2..6, option-rejection contract, error exits;
  R199 adds H0 pair scattering-target inventory/job/flag tests
  (`pair_targets`/`pair_observables` capabilities lines, record token,
  independent `range_s`/`range_t` Set-2 pair runs, target override
  rejections); R201 checks always-on strength-based `pair_observables`
  and partial-target rejection; R202 checks `defaults --force-set 0|1|2`
  output and the `pair_default_targets:` capabilities line; R209 checks
  H0 3NF/4NF disable flags/keys, `manybody` query output and
  override-then-disable ordering; R214 adds A=3/4 L=1/L=2 capabilities,
  run, job `--check` and state-export cases, Set-1 S-wave L=1 coverage,
  zero-direction rejection, L=3 rejection and `--orbital-l` A=5-only
  wording; R217 also checks capabilities L>0 direction rejection;
  R220 updates shared Set-0/1 golden rows and `manybody` output for the
  fitted `3nf-h0` default (`h0_3nf = 1.0,12.1012896718457`) and routes
  A=2 tests through the per-system `deuteron.inv` inventories.
  `TestCgv2ForceSet` covers the
  target/range parser rules (common vs per-channel, exactly-two targets,
  mixing and W1 target rejections, constants dependence, provenance
  records including the Set-2 common-range `R=..;` prefix,
  attractive-only branch and `a = 0` rejections, forward-observable
  round-off clamp, inventory-targets + job-targets replacement, partial
  job-target rejection with no inventory fallback, native default target
  values/SU(4) average/per-channel resolution, and H0/W1 many-body
  disable-flag removal after overrides); R220 pins the fitted `3nf-h0`
  in shared Set-0/1 inventories and updates ordering/disable
  expectations.
- `TestTargetForcesA3A4`, `TestTargetForcesA5A6` (legacy build only),
  `TestTargetForcesA5A6D5`, `TestTargetForcesA5A6D6`,
  `TestTargetForcesA5A6SD6`, `TestTargetForcesA5A6Sep`,
  `TestTargetForcesStageAB` (`shared;slow;target;...`) —
  section-filtered entries of `TestTargetForces`; `TestTargetForces`
  with no arguments is the aggregate oracle via `check-target-all`.
- `TestSvmCore`, `TestSvmReference`, `TestSvmClusterSpin` (legacy build only),
  `TestSvmClusterL2`, `TestSvmClusterStageB`, `TestSvmClusterSep`,
  `TestSvmTable`, `TestSvmCli`, `TestSvmCliCluster`, `TestSvmL1`
  (`shared;slow;svm;...`) — section-filtered entries of `TestSvm`;
  aggregate via `check-svm-all`.
- `TestClusterStates`, `TestClusterSolves`, `TestClusterL2` (legacy build only),
  `TestClusterPt`, `TestClusterPtPpi`, `TestClusterPtStageB5`,
  `TestClusterPtStageB6`, `TestClusterCli`, `TestClusterSeparable`
  (`shared;slow;cluster;...`) — section-filtered entries of
  `TestCluster`; `TestClusterPtStageB6` stays one section (~52 s) to keep
  the A=6 Stage B reference-group cross-check in-process; aggregate via
  `check-cluster-all`.
- `TestSectionManifest` (`shared;fast;manifest`; legacy build only) — compares each
  monolithic test executable's `--list-sections` output with the
  generated section manifest and CTest registrations.
- `TestCli` (legacy build only) — the old cgv1 binary on fixtures; with generated fixtures compares
  all six rows of `examples/deuteron.csv`, charge-radii rows
  (`examples/charge_radii.csv`), the 12 default-basis rows of
  `examples/a6_convergence.csv` (rows 13–36 under the heavy label),
  n-alpha channels, NN-table smoke (`separable+nn`, record fields) and
  error exits. P6c-3 adds temporary explicit fixtures, analytic unit NN
  tables and inventory files: SU4-study inventory through a job file with
  `pt_solver=cg`, `pt_cg_tol=1e-11`, `pt_cg_max_iterations=200`
  reproduces the triton and alpha pins and checks all 47 perturbative CSV
  columns (41 legacy + 6 force-set provenance columns) plus record
  ordering fields (`mode=perturbative`,
  `inventory_sha256`, `prescription`, `iterated`, `w1`, `w2`, `4nf`,
  `iteration`, `ordering=` compact record); explicit W2 placement gives
  `W1+W2`, `has_w2=true`,
  `e2 = e2_direct + e2_iter` and `w2=c2s` in the record;
  PPI-inspired inventory (separable H0 -17/-9 MeV, 3NF -5 MeV, iterated
  4NF, W1 OPE + contacts + singlet shift, fixture spin-local strength
  ignored) reproduces the R42 triton pins and record; R85 adds an alpha
  SU4-study inventory with Model4NF in W1 (record `4nf=W1`, E1 changes,
  `e2_direct=0`); error exits cover
  non-L=0/missing sectors, wrong system, levels > 1, `--nn-table` with
  `--inventory` and malformed inventory text. R58 adds the table-driven
  pionlessG_600 CLI run (47 columns, record and `--pt-report` content,
  ignored fixture force, constants-mismatch rejection, coverage warning
  vs `--nn-require-coverage` failure on a non-zero scalar block). R70
  adds L=1 table-driven coverage (`svm --l1-reference --inventory`
  reports `consumed_blocks=1S0,3S1`, `ignored_blocks=3P0,scalar:0` and
  warns on the non-zero ignored blocks, still writing a schema-v6 L=1
  fixture). R71 adds width-only L=1 candidate fallback checks, compares
  an explicit L=1 solve of a v6 fixture without primary directions with
  the equivalent v4 L=1 fixture, and exercises the R70 L=1 coverage
  warning path; R72 adds the v5 `l2Basis` L=2 explicit-solve parity check.
  R62 adds schema-v5 L=2 import and Stage B production rows: triton
  mmwly_600 v5 import -> Stage B reference SVM (`--iterate-tensor`,
  `l2_shapes=3`, `l2_rank`, `tensor_mode=iterated`) -> PT with
  `--response-svm` (`tensor_mode=iterated`, nonzero `d_wave_probability`,
  `reference_blocks=5`, `w2_deferred_terms=0`, record/report
  `l2_shapes`/`l2_reference_blocks`); triton/alpha pionlessG_600
  zero-tensor reduction rows (`reference_blocks=5/6`,
  `d_wave_probability=0`); grid-sensitivity comparison pionlessG_600
  lo24 vs lo48 (E0 difference 1.9e-6 MeV on the test fixture); and an
  alpha mmwly_600 D3D1 row under the heavy label. R62a adds Stage A with a
  v5 fixture without `--iterate-tensor` (tensor_mode `perturbative`,
  `l2_reference_blocks=0`) and Stage A SVM preserving the input v5 L=2
  basis in its v5 output fixture. R62b adds v5 `--candidates` Stage B
  L=2 candidate-pool checks and non-perturbative `--iterate-tensor`
  rejection; R63 adds spatial `svm deuteron --nn-table` record/fixture
  provenance and `--inventory` rejection.
- `TestSeparableScattering` (`shared;fast`) — R199 separable-Gaussian
  S-wave scattering observables and target resolution
  (`cpp/inc/gausscode/SeparableScattering.h`, formulas validated by the
  one-off Wolfram scripts under `scripts/oneoff`): forward `a`/`r_e`
  reference values, (g,R) round-trips including repulsive and
  near-unitary points, fixed-R inversion, `r_e = 0`/`a = 0`/singular and
  infeasible-band rejections, repulsive-branch selection (including
  `r_e = 0` rejected on the default attractive branch and accepted with
  `repulsiveBranch = true`).
- `TestJobFile` (legacy build only) — job-file parsing (comments, `&` continuation, last
  wins, CLI overrides, stdin, warnings), constant keys/aliases and
  record fields; R192 also checks that unknown `--options` in job mode
  are rejected (`unrecognized option '--bogus'`, no output written) and
  `job --help` prints the usage.
- `TestLegacyApp` (`shared;fast;cli`; legacy build only) — R231 `gausscode-legacy`
  test/reference app parity on a tiny su4-study H0 job, plus routing
  rejection of direct and force-set jobs.
- `TestDirectApp` (`shared;fast;cli`; legacy build only) — R230 `gausscode-direct` parity
  with the facade for dense jobs, rejection of inventory/perturbative jobs,
  and basis/SVM subcommand routing to the dedicated apps.
- `TestSvmApp` (`shared;fast;cli`; legacy build only) — R229 `gausscode-svm` app parity
  against the `gausscode svm` compatibility alias (accepted fixture bytes
  and rejection status).
- `TestBasisCli` (`shared;fast;cli`; legacy build only) — R228 `gausscode-basis` app parity
  against the `gausscode basis` compatibility alias (generated fixture
  bytes for L=0 and L=1 sector cases, rejection status).
- `TestJobSchema` (`shared;fast;cli`) — R227/R232 shared `gausscode_cli`
  gate: cgv2 job-key metadata uniqueness/completeness, per-front-end
  cgv1/cgv2/physconst key policies, alias/edit-distance suggestions,
  force-set template text, and shared scalar/sector/term parsers (R238:
  named and legacy positional sectors); R232 also drives cgv2 accepted
  keys from metadata (each metadata key must
  have a parser branch) and covers app help/program names, routing order
  and metadata-driven `job --keys` diagnostics.
- `TestReport` (`shared;fast;cli`; legacy build only) — O47 output-format gate: table
  renderer layout (aligned columns, six fixed decimals, optional
  columns, `-` for missing cells, force/provenance footers), default
  CSV byte-identical to `--format csv`, `--format table` with and
  without `--csv PATH` (file stays CSV), `format` job key, job-mode
  `--format` flag and invalid value rejection, perturbative table
  values matching the CSV, and R236 `writePerturbativeSummary` compact
  vertical summary (labels, pair formatting, many-body inventory terms, optional
  fields, Set-2 observables, provenance, malformed-input fallback, legacy
  rows, negative-zero normalization and a <=100-column line-width check).
- `TestGausscodeReport` (`shared;fast;cli`) — O47 Python report gate
  (`scripts/tests/test_gausscode_report.py`): reads the committed 16-
  and synthetic 47-column CSV examples by header name, filters, selects,
  sorts and renders text/Markdown, compares two files with numeric
  deltas, stacks multiple files with a `source` column, rejects unknown
  columns/keys, and exercises the CLI via subprocess.
- `TestGausscodeRun` (`shared;fast;cli`; legacy build only) — O47 runner gate
  (`scripts/tests/test_gausscode_run.py`): preset aliases/job parsing,
  missing-basis preflight setup command, `--dry-run` command printing
  and `--job` override, real runs with a fake binary (output.csv,
  job.txt, command.txt, run.log, summary.json, env overrides), failure
  continue vs `--fail-fast`, `--workers 2` env pinning, and usage
  errors.
- `TestGausscodeUi` (`shared;fast;cli`; legacy build only) — R191 deuteron-UI gate
  (`scripts/tests/test_gausscode_ui.py`): `--help` for every command,
  JobFile-style reader parity, dependency discovery for the committed
  set0/1/2 deuteron jobs (relative `../tables/contact.txt` and
  `nn_w1.txt`, `nn_table_w1` override, hashes), backend rule (cgv2 with
  `inventory`, dense cgv1 without), `describe` probe argv/verbatim
  output/exit codes/skipped-probe and missing-input/binary hints,
  non-deuteron and `state` rejections, `run` with a fake binary
  (run-directory contents, exact argv and cwd, output keys redirected,
  existing-directory refusal/`--force`, failure log tail, relative
  `--out` from a foreign cwd, default run-dir naming, dense summary),
  `deuteron new` (template/override keys, dependency header, hashes,
  stdout/`--out`/overwrite, invalid values, missing output directory
  error), both summary layouts (exact verbatim `label: value` blocks),
  console manifest compaction vs full saved manifest, and scripted
  interactive sessions (defaults/review/run, change-field and again
  loops, set-rewrites-inventory, invalid input/`?`/EOF, probe failure
  returning to the menu, missing binary, base-job editing, base-job key
  preservation, dense/`state` base rejection, Run? invalid input without
  re-probing) using fake binaries only (no `build/` dependency). R192
  adds the probe guard test (a fake binary printing CSV on `--check` is
  rejected) and manifest run-result checks. R193 adds set-change base
  reset (base-only `nn_table_w1` dropped when switching sets), custom
  inventory preservation when the set is unchanged, relative run-dir
  display/default, relative review problems, per-line options with
  compact absolute path values, relative problem paths on screen vs
  absolute in saved manifests, relative preflight errors, the `next:`
  hint forms, and the relative-vs-absolute `saved:` block. R196 updates
  the summary/form labels to physics symbols (`E0_MeV`, `E_cumulative_MeV`,
  `r_m_fm`, `Δr_m_fm`, `r_p_fm`, `r_ch_fm`, `Δr_ch_fm`, `pair_H0`/
  `pair_W1`, dense `h0_MeV`, `E_MeV`, `R_fm`, `g_MeV`, `stop level:`;
  form `force set`, `trap (ħω0, MeV)`, `stop level`, `overlap
  tolerance`, `run directory`) and formats pair records with `g_s`/`g_t`/
  `R` and MeV/fm units. R199 adds interactive H0 target fields (common
  for Sets 0/1, per-channel for Set 2), target clearing on set change,
  `deuteron new` target flags, and unequal-range pair formatting
  (`range_s`/`range_t` → `g_s`, `R_s`; `g_t`, `R_t`). R201 adds the
  summary `H0 a/r_e:` line derived from the `pair_observables=` record
  token (common and Set-2 tokens, absent without the token); R202 adds
  fake-binary `defaults` handling and tests for `deuteron new` default
  targets, explicit-target skip, `--no-default-targets`, missing-binary
  error, interactive prefilled common/Set-2 defaults, set-change
  re-query, `none` clearing back to inventory strengths, and explicit
  base-job targets staying untouched; R203 makes the fixed-range `R`
  prompt conditional (asked only when exactly one of `a`/`r_e` is set or
  `R` is already set), hiding inactive unset `R` from the form, menu and
  review, with tests for common/Set-2 conditional prompts, `none`
  clearing, base `a`+`R` jobs, and menu hiding; R204 adds `basis`
  command tests with a fake native binary (committed/native/legacy list
  roles and hashes, `--all`/`--full-hash`, `check` present/missing/
  missing-binary hints, `create` default/`--out`/parent creation/
  existing refusal, `refresh` overwrite with old/new hash, forwarded
  native options, native failure text, and usage errors); R205 fixes
  test hermeticity (fake binary/temp dir for default `check`), restores
  standard argparse diagnostics, lists any-suffix native files, adds
  `--no-hash`, rejects ambiguous `SYSTEM`+`--out` and `--out`+`--dir`,
  reports `created` on missing refreshes, and adds R203 carry-over tests
  (clearing `a` to trigger `R`, active `R` change-menu listing); R206
  adds A=3 UI tests (`a3 new` defaults/sectors/Z mapping/L validation/
  target defaults, `a3 interactive` defaults and Z change, triton base
  job parsing and deuteron rejection, set-change state, triton
  `describe`/`run`); R207 adds unified `interactive` system-prompt tests
  (default deuteron, choose `a3`, change-menu switch, triton base-job
  prompt default `a3`); R208 adds again-refresh test (new timestamped
  default run dir in change menu, existing/previous-path `-2` suffix);
  R209 adds numeric H0/W1 many-body prompt/default/override/flag tests
  and base-job `term`/`no_*` defaults; R210 checks the displayed fixture
  overlap tolerance (`1e-8`, custom `2.5e-9`, missing/fallback, basis
  edit refresh); R211 points the UI defaults at the committed realistic
  bases under `examples/force-sets/bases/` and adds the manual basis
  tutorial; R212 changes the UI stop-level default to `H0`, skips W1
  many-body prompts/keys at `H0`, and restores them at `W1`/`W2`; R213
  moves the UI reference into the dedicated `docs/ui.md` manual; R216
  adds committed-realistic `basis list`/`check` roles, `basis import`
  forwarding/refusal/error cases and `basis create --orbital-l/--sector`
  pass-through (R215 native directions are covered in `TestBasisGen`);
  R221 removes the A=3 Z=1|2 and L=0-only limits: tests cover Z=0..3
  (`two_mt=-3,-1,1,3`), L=0..2 with `J=1/2..7/2` defaults/override,
  3n L=1 job generation (`sector = L=1, S=1/2, J=3/2, T=3/2, parity=-`,
  `two_mt=-3`), interactive
  J/T auto-adjust, L=1 base-job editing and inconsistent sector/
  `two_mt` rejection.
- `TestFitH03nf` (`shared;fast;cli`) — R219/R299 standard-library fitter
  gate (`scripts/tests/test_fit_h0_3nf.py`) using a fake
  `gausscode-expert` binary: inventory-derived `force_set`,
  `NNCommon` `pair-h0`, and `kappa = 4/R_H0^2`; positive bisection target
  with ready-to-paste `3nf-h0` term output; explicit
  `--force-set`/`--kappa`/`--pair-h0` overrides with negative-strength
  direction; and missing-`kappa`/missing-pair/non-executable-binary
  errors.
- `TestAngular` — P4b-1 pair-channel validation and labels
  (`(-1)^(l+s+t)=-1`, triangle rules), Clebsch-Gordan special cases and
  completeness, and spin-1/2 recoupling orthogonality.
- `TestSector` — P4b-1 total `J/parity/T` sector validation, spin-isospin
  dimensions for A=2..4, pair-projector decomposition/idempotence, signed
  permutation matrices and the antisymmetric A=3,4 pair-weight check
  (3P0 pair weight vanishes for a symmetric spatial L=0 state).
- `TestExplicitSector` — P4b-3 explicit A=3,4 spin-isospin sector
  matrices: the L=0 energies and point-proton radii match the spin-local
  triton/alpha solvers at 1e-8; L=2 energies are J-independent, reduce to
  the central force at S=3/2 and are SU(4)-degenerate with V_sigma=0;
  Pauli-null and antisymmetrized L=2 ranks match the Sym^2 spatial
  decomposition (triton 2/1/1/0, alpha 2/1/1/1/1/2 and 0 for the
  [211]-only sectors), the symmetric sum_k Y_20(x_k) is null for the
  alpha S=2 and triton S=3/2 spaces; cross-sector spin-isospin blocks
  agree with stored projectors/permutations and vanish between different
  total S sectors; the rectangular L=0<->L=2 quadrupole transition
  matches the explicit 6x6 permutation double sum (1e-15) via the Blocks
  API with unequal basis sizes and reverse adjoint; L=2 radii are checked
  (physical triton T=1/2 proton/charge radii differ from the matter
  radius; T=0 alpha has r_pp = r_m; T=3/2 and T=2 test sectors report no
  proton/charge radius); the kappa>0 pair-local transition matches the
  explicit double sum (1e-15) and rejects a zero pair direction; non-finite
  forces and non-SPD/asymmetric L=2 widths are rejected; fixture v4
  `sector` metadata (duplicate and v3-header sector lines rejected),
  nonzero-direction validation, and (in the opt-in legacy build) the old
  cgv1 CLI `--sector` dispatch/record check for triton L=0 and L=2.
- `TestEftOperators` — P5-1 pair-level EFT operators: regulator factor
  (power 2/4), exact derivative-contact blocks (1S0, 3S1, 3P0, SD/DS
  asymmetry and transposes, Lyu signs), closed-form 1S0 OPE and the
  central/tensor split (tensor has zero 1S0 and 3S1–3S1 diagonal, nonzero
  SD/D3D1; Hermiticity), angular quadrature convergence (order 8 vs 16
  1.8e-6, 16 vs 20 3.5e-9), the committed `mmwly_600` OPE-only table at
  power 4 (rel 5e-9–3e-8), MMWLY H0 deuteron binding −2.2325 MeV in a
  Gaussian 3S1–3D1 basis, A=2 1S0/3P0 contact levels and 3S1–3D1 mixing
  with explicit `tan(theta) = c_D/c_S` and the derivative slope check,
  the signed two-state PT2 interference (audit finding 1: −1.125 and
  −0.125 MeV), and table round trip with `3P0` and `lambda_reg`.
  P4a-4 (R30): part split (central + tensor == both, 1e-14; central
  D3D1/singlet vs independent 1D quadrature 7e-12), general channels
  `eftOpeChannelBlocks` for 1P1, 3P0, 3P1, 3P2-3F2, 1D2, 3D2, 3D3-3G3
  (13 blocks: standard channels equal `eftOpeTable`, Hermiticity 1e-14,
  symmetry 6e-15, split 2e-14, j-independent central diagonals 2e-14,
  1P1 central ratio 8e-13, s=0 tensor exactly zero, nonzero tensor
  diagonals and coupled blocks, angular convergence 1.1e-5/2.0e-8), and
  the committed channel-complete table `ope_600_all.txt` (18 blocks,
  worst 2.3e-7 at order 16, producer projection).
- `TestSpinTensor` — P5-3a spin rank-2 pair tensors and all-M
  spin-isospin spaces ([eq:pair-tensor]): `spinIsospinSpace` at all
  `M_S`, `M_T` (dims equal, orthonormal bases, invalid M rejected, and
  S^2/T^2 diagonal plus S_z/T_z label checks on the arbitrary-M bases);
  Cartesian/Hermitian pair tensor, `s_i.s_j = P^{s=1} - 3/4`, singlet
  annihilation, all-M sum rule `sum_{M',c} ||S_c|psi>||^2 = 25/(32 pi)
  <P^{s=1}>` (1e-16); cross-sector Hermiticity and same-space
  consistency; exact per-pair strengths `25/(64 pi)` for the triton
  `S'=3/2` and alpha `S'=2`, zero in the other channels, independent of
  `M_S`, `M_T`, identical for all pairs; the pair-summed internal
  tensor annihilates the triton and alpha SU(4)-singlets; L=0 and L=2
  `ExplicitSector` matrices at every `M_S`, `M_T` equal the
  highest-weight ones to 3e-15; R64a adds pair spin-transition projector
  sum identities (s=0/1, t=0/1, cross-space); R64c adds L=1 linear
  primitive moment identity checks (TestOrbital) and ExplicitSpin L=1
  direction-scaling invariance (TestExplicitSector); R64d adds the A=2
  3P0 linear-linear calibration, A=3 L=1 table-H0 symmetry/component/
  direction checks, a direct double-sphere A=3 S-wave quadrature check and
  TestPerturbativeLevels L=1 table-H0 retained parity. R222/R223/R224
  cover the H0-only reference path, explicit-spin/table OpenMP loops,
  systematic S/T/L sector parity and zero-norm guards with full-gate
  golden-row parity. R225 fixes the L=1 separable pair/subset harmonic
  normalization (3/(4 pi)) and adds independent `directElement` pair
  and many-body linear references in `TestExplicitSector`. R270 corrects
  the explicit linear-primitive table kernel (`explicitPairWavePrimitiveLinearLinear`):
  the missing Gaussian-moment mean-product factor 2 and the `3/(4 pi)`
  normalized-linear harmonic factor; `TestExplicitMomentum` adds A=3/4
  analytic-vs-table L=1 parity checks and updates the direct-quadrature
  helpers to the same convention. R271 extends the independent
  position-space Gauss-Hermite reference to linear primitives, including
  the generic lp=1,l=3 P/F channel (quartet spin sector), and documents
  the direct-quadrature helpers as consistency checks rather than
  independent normalization references.
- `TestExplicitTensor` — P5-3b L=0<->L=2 spin rank-2 tensor / S-D
  transitions ([eq:tensor-transition], [eq:tensor-source]): validation,
  zero kernels, and rejection of mismatched term block grids, changed
  same-shape basis widths/directions and malformed kernel orbital arrays;
  A=2 reduction to `pairOrbitalOperators` (rel 1e-15, exact
  `-1/sqrt(10)` product-state factor and zero other components/DS);
  rotational component diagnostics `T_{cc'}` off-diagonal 6e-17, all
  five component norms equal and nonzero, summed strength independent of
  M_S and M_T to 2e-15; independent position-space separable SD+DS
  operator by product Gauss-Hermite quadrature (A=2 6e-14, A=3 2e-11
  over all permutations/pairs, A=4 selected q/k 2e-11); independent
  single-sphere angular reference for generic P/F/G channels with t=1
  and c=0..4 (3P0, 3P2-3F2, 3D3-3G3, 3F2; worst 1.9e-15 after the R60
  negative-m spherical-harmonic phase fix); one-sided vs
  explicit (A!)^2 two-sided permutation sum for A=3; Blocks adapter
  `C^T M C` and reverse adjoint via `transposeBlock`; selection rules
  (s=0 and scalar l=l'=0 terms zero, 3P0/3P1/3D3-3G3 nonzero); analytic
  P5 tensor+contact E2 of the trapped triton/alpha (E0
  72.888030/106.196515 MeV, E2 -17.611780/-31.907528 MeV), forbidden
  S'=1/2 triton and S'=0 alpha contributions below 1e-32, direct
  diagonalization of the L=0/L=2 off-diagonal block at lambda=0.02/0.01
  matching E2 with 4x error reduction (the L=2 diagonal tensor block is
  not built; it enters at O(lambda^3)), and the MMWLY W2 producer
  smoke (triton -0.688318 MeV, alpha -1.510190 MeV).
- `TestPerturbation` — P6a perturbation-theory core
  ([eq:cg-perturbation], [eq:pt-expansion], [eq:pt-spectral],
  [eq:response-reduction], [eq:response-solve], [eq:pt-hylleraas],
  [eq:pt-finite-difference]): plan vectors with and without W2 (E2
  -1.25/-1.5 MeV, missing excitation -0.25 MeV, signed interference
  -0.125/-1.125 MeV with symmetric source-split cross terms), response
  containing the ground state/dependent/unnormalized kets and scaling
  invariance across nine orders of magnitude, reference subtraction,
  empty response symmetry zero vs insufficient basis, nested response
  spaces R_k = {e1..ek} reproducing the exact partial sums
  -0.5/-1.5/-5/3; nonstationary reference residual 0.2 MeV flagged and
  re-solved (E1 -0.196116, E2 -0.471433 MeV); central differences over
  an h sweep and curvature/input validation; congruence transformation
  of the toy problems; analytic A=2 3S1-3D1 two-state E2 = -w^2/gap
  (-15.460626 MeV) and finite differences; A=3,4 explicit-sector
  benchmark with the P5 tensor (reference L=0 sector plus allowed L=2
  channels: dim 88/108): trap-only H0 reproduces triton E0 72.888030/E2
  -17.611780 MeV and alpha 106.196515/-31.907528 MeV with spectral sum =
  projected solve = +/-lambda model (4x error reduction, tracked overlap
  > 0.9998); truncated response estimates are monotone with captured
  weight nondecreasing and missed source weight reported; forbidden
  S'=1/2,0 sources <1e-12 with the actual forbidden triton source fed to
  the engine; spin-local H0 gives triton 60.677795/-18.056981 MeV and
  alpha 81.975689/-42.352588 MeV. P6b: source providers through the
  Blocks convention (`buildSources` evaluations 41 = 1 central + 2 x 20
  tensor channels, name aggregation, cache hits and state-fingerprint
  mismatch refusal, transposed tensor provider equals the P6a
  blockMatrix source), conjugate gradients vs dense on toys and the
  A=3,4 benchmarks (2-4 iterations, residual <= 1e-10, loose tolerance
  respects the eta/gap bound, symmetry-zero zero iterations, iteration
  cap and negative curvature rejected), E1 path with central OPE +
  tensor OPE + S-D contact on the triton (E0 60.677795, E1 3.900978, E2
  -0.321656 MeV; pi/SD split, zero central-tensor cross terms, grouped
  split, direct W2 expectation 1.950489 MeV, W1 on psi1), tracked-state
  block, and an A=4 4-shape response timing print (dim 216, dense ~44 ms
  vs CG ~13 ms). R37 audit fixes: `MetricMap::basisHash`/
  `basisFingerprint` and `SourceTerm` basis hashes validated in
  `buildSources`; `operatorId` in the cache key (changed operator misses,
  empty id with cache rejected); `certifyGroundState` block certificate +
  `perturbSecondOrder(space, ...)` certified overload (`certifiedGap`
  lower bound, excited reference rejected for CG too); orientation check
  on nonzero channel M'=-1/2, c=1; pinned E1-path/A=4 numbers; X/R vs
  B/R^2 convention discriminator (> 1 MeV, extended in R42 to the tensor
  kernels: X/R-width tensor kernels give E2 -18.498880 vs -0.321656 MeV).
  R61a A=2 test-only coupled reference group (radial L=0/L=2 maps plus
  cross-channel D3D1, J-coupled transform and phased SD/DS transitions):
  H0 and W1 potential blocks match `pairOrbitalOperators` 3S1-3D1
  (rel 9.2e-16/7.3e-17, eigen 5.7e-14, PT 3.4e-18).
- `TestTaylor` — R38 numerical Taylor expansion gates
  ([eq:taylor-projection]): Cauchy-circle projection engine on `exp(a x)`
  and `1/(1-x)` (order-4 coefficients to 1e-10, rung error bars, pole
  radius scan picks r=0.4, single-rung unsettled, ladder/radii validation
  and no-settled-pair error, roundoff-floor settling: exp order 4 at
  r = 0.01 settles at the floor with error > 1e-8 covering the true
  coefficients); toy model E2 -1.25, psi1 difference
  2.7e-16, observable delta O -1; triton E1-path space (spin-local H0 +
  central OPE + tensor OPE + S-D contact): E0/E1/E2
  60.677795/3.900978/-0.321656 MeV, psi1 max difference 6.1e-16 (max
  |psi1| 0.021), radius 0.5 M 16 max error 7.0e-10; rho and proton insertion
  coefficients match 2<0|O|psi1> (delta 0.001782/0.000552) and give
  first-order radii r_m 2.133783 -> +0.000593 fm, r_pp 2.094839 ->
  +0.000562 fm. R301 adds excited-state NTE core gates: selected root 1
  on a 3x3 H0/W1/W2 toy validates E1=0.3, E2=0.376666667 MeV, psi1 and
  bilinear observable coefficients against analytic formulas and the
  retained-model direct-W2 sampler through second order; a 2-level toy
  with branch points at |x|=1 recovers E2=0.5/psi1=0.5 inside and rejects
  outer circles; an exactly degenerate excited toy reports the explicit
  branch-ambiguity diagnostic at both the sampler and `taylorScan`; R302
  adds a reference-overlap tie resolved by a continuation seed and checks
  that deterministic `std::invalid_argument` sampler errors propagate
  instead of being swallowed by the radius scan. `TestTwoRunnerEngine`
  exercises the engine's continuation/closure and real-coefficient checks
  through the A=3/A=4 excited runs.
- `TestPerturbativeLevels` — P6d-2 (R58) table-driven H0: explicit
  table H0 parity with spin-local `--nn-table` (3H (1/2,1/2), 4He (0,0))
  and the SU(4) path (symmetric table); L=2 diagonal parity; table-group
  driver parity against manual groups (E0/E1/E2Direct/E2Iter), per-block
  source names and W2 splits; `sectorSpecFromInventory` table-driven
  branch with coexisting contact, Scalar3NF validation and rejections;
  fdv2 anchor on the 169-shape systematic basis with the 48-node
  pionlessG_600 H0 table: explicit -28.533746 vs spin-local -28.533764
  vs fdv2 -28.585001 MeV (51 keV, gate 0.1 MeV; ~22 s total test).
  R247 adds 24-shape A=3/A=4 serial-vs-OpenMP-4 parity checks for the
  H0 separable-pair and many-body assembly loops. R270/R271 add an
  end-to-end table-driven A=3 L=1 anchor: fine-grid retained linear H0
  parity with the analytic separable H0 (1.1e-6 MeV on the 48-node
  grid) and pinned coarse-fixture table values E0=14.882728564425 MeV,
  E1=-0.640975939074 MeV. Also
  P6c-1 perturbation driver and first-order
  observables ([eq:pt-expansion], [eq:point-proton], [eq:charge]): SU(4)
  symmetry of the spin-off H0 (triton [21] degeneracy 10.353009628 MeV in
  (3/2,1/2)/(1/2,3/2) and in the (1/2,1/2) spectrum, alpha (2,0)/(0,2)
  spectra equal to 2.8e-9, triton -5.137711208 MeV equal to the native
  SU(4) path); trap-0 two-shape regression table (W1 = OPE + contacts,
  unfitted couplings) for triton and alpha with SU4 and spin-local H0
  (pinned E0/E1/E2 and r_m/r_pp/r_ch with corrections; alpha r_pp = r_m);
  weak-W1 rows (strengths x0.1: exact 0.1/0.01 energy scaling and delta r
  scaling; model iterate E(1) vs E0+E1+E2 within 0.12/0.17/0.42/0.60 keV;
  E2 -0.970023/-1.196266/-2.150025/-2.726461 MeV) and weak Taylor scans
  (radius 1.5, M 16, max error 8.0e-11/1.0e-9); shared L=2 channel blocks
  (two half-strength tensor groups reproduce E2 -0.970023 at 21 blocks/dim
  88 with cross split -0.227110 each; W2 tensor group: w2DeferredTerms 3,
  no block growth, e2Direct 0; W2 central: e2Direct = E1 3.577105);
  Taylor gates on triton/alpha E, psi1 and rho/proton coefficients
  (radius 0.125, M 16, max error 1.9e-11/2.4e-10); +-lambda h=0.01 radius
  derivatives; pair-density insertion and O1 shift; nested shape trend
  2..5 shapes (E0 -5.137711/-5.408707/-6.490312/-6.492309, E2 -0.970023/
  -1.708877/-2.093762/-2.459762 MeV, delta r_m 0.013336/0.203121/0.280627/
  0.284474 fm), tolerance 1e-10 and response keep 21/43/87 (E2
  -0.147565/-0.262324/-0.970023 MeV). R61b Stage B T5: zero-tensor
  reduction to Stage A for triton/alpha (E0 diff 5.3e-15/4.6e-14, E1/E2
  <3e-16, radii parity, `referenceBlocks` 5/6, D-wave weight 0, non-
  table-driven rejection); triton coupled tensor reference
  (`dWaveProbability` 2.96e-4, `certifiedGap` 9.171174 MeV = dense second
  eigenvalue gap, `buildReferenceGroup` agreement, W1/W2 D3D1 source names,
  source-split reciprocity, `rhoBlocks` radius check, lambda FD 9.9e-11/
  2.4e-10, Taylor scan, response SVM 9/23 kets to full E2Iter, response
  shape SVM base -0.000292012 -> -0.000461700); alpha coupled reference
  (6 blocks, D-wave weight 3.78e-4, gap 10.057181 MeV, r_pp = r_m,
  W2 tensor included); R62 also checks the enlarged Stage B
  `estimatePerturbativeMemory(..., iterateTensor=true)` estimate; R62b
  checks `referenceBlock` 0 (Stage A) versus -1 (Stage B coupled) and the
  zero-tensor L=0-lowest assumption; R64a adds the Stage C diagonal D-wave
  3D2 source/coverage gate (`nn-w1:pw:2,2,1,2,0`, nonzero E2 shift);
  R64e adds P/F/generic/scalar source/coverage gates (`nn-w1:3P0`,
  `pw:1,1,0,1,0`, `pw:2,4,1,3,0`, `scalar:0`) and updates the
  channel-complete `ope_600_all` coverage count to 18 consumed; R64f
  adds Stage B dense pair-wave cross-source acceptance (T6c); R71 checks
  Stage B pair-wave E0/E1/E2Iter/E2 equal Stage A in the zero-tensor
  limit for both W1 and H0 generic pair-wave groups; R72 checks the
  Stage B W2 `scalar:0` diagonal expectation on an L=2-admixed reference
  (nonzero) versus a pure L=0 reference (zero). R85 adds Stage B
  scalar many-body W1 3NF shift + W2 4NF parity with Stage A on the
  zero-tensor alpha set (E2 equal, W2 direct named and nonzero);
  R214 adds A=3/4 L=1 or L=2 central-force-set reference tests (E0 parity
  vs `buildReferenceSpace`, separable spin-spin/contact/many-body W1
  sources, finite-difference E1/E2, radii/twoMT, `stop_at` levels,
  `d_wave_probability` 0/1 and rejection of tensor/pair-wave/non-S-wave
  pair terms at L>0).
- `TestOperatorInventory` — P6c-2a operator inventory and ordering
  prescription (O33 data model): C0/projector conversions (C_0^s = C_s -
  3 C_t, C_0^t = C_s + C_t, equal-strength SU(4) limit, C_0 = sqrt(2/pi)
  R^3 g; separable table vs power-2 Gaussian contact anchor 2.0e-16);
  SU(4)-study inventory of the R39/R40 table (record
  `prescription=su4-study; iterated=nn-common;
  w1=c2s,c2sd,c2t,ope-central,ope-tensor; w2=none;
  4nf=none; iteration=W1-only`; `orderingSummary` fields checked against
  the record) reproduces the triton (E0 -5.137711, E1
  3.577105, E2 -0.970023 MeV and radii) and alpha (-16.611703/7.177907/
  -2.150025) regression rows through `sectorSpecFromInventory` (5 groups;
  equal to the direct two-group spec); validation rejections (missing/
  duplicate/misplaced NNCommon, double counting, kind/channel/placement/provenance,
  force mismatch); 3NF/4NF H0 record and many-body-term mismatch
  rejection, 4NF placement H0/W1/W2 with W1/W2 driver acceptance
  (zero matrix on A=3; R85); FittedShift rules and W2 shift mapping;
  3P0 and missing-table rejections (R100 adds valid `DerivativeContact`
  `3P0` and `OPE` `3P0` pair-wave mappings and rejects malformed OPE
  channels); explicit W2 placement
  (e2Direct = E1 of that term, e2Iter loses its quadratic-form share);
  PPI-inspired ordering/record (independent singlet/triplet, 3NF, shifts,
  4NF at W1; equal strengths valid) and table manifest/hash changes.
  R57 table-driven sets: ordering record
  `prescription=table-driven; iterated=nn-h0; w1=nn-w1;
  w2=nn-w2; 4nf=none; iteration=W1+W2`, incremental aliasing vs
  cumulative element-wise differences, partial-sum tables round-tripped on
  disk back to the committed `mmwly_600` tables (1e-12), coverage
  (`mmwly_600_h0`: 5 consumed, 0 ignored; `ope_600_all` at R57: 8
  consumed, 10 ignored with the three diagonal D-wave blocks; after R64e
  all 18 blocks are consumed), and validation/reader rejections (grid,
  channels, preset, regulator, gaussian_power, nz,
  lambda_reg, physconst, missing S-wave, cumulative without W1,
  difference block mismatch, pieces errors). The PPI-inspired driver path is covered by
  `TestPpiH0`. R100 adds `OPE channel=3P0` mapping to L=1
  `pairWaveTerms` (including malformed-channel rejection). R58 adds
  scalar/pw-block differences (scalar:0..2
  coverage of `localGaussianTable`, `tableDifference` on scalar and pw
  blocks with mismatch rejections), incremental W2 without W1, and
  non-table-driven set rejection. R62a adds directly assembled
  `validateTablePotentialSet` checks (missing earlier-slot block,
  missing/mismatched incremental W1 piece, grid mismatch, cumulative piece
  content) and a direct malformed TablePotentialSet driver rejection in
  `TestPerturbativeLevels`. R70 checks `tableCoverage(table, orbitalL=1)`
  marks only 1S0/3S1 consumed, reports all other blocks as ignored and
  rejects other orbital L values.
- `TestTargetForces` — legacy target-force regression matrix (R101):
  pins and parity-checks the pre-force-set direct-H0, PPI and
  table-driven rows across A=3–6 and S/P/D/SD channels: A=3/4 SU(4)
  separable H0+3NF+4NF
  (-7.130167537/-24.773633090 MeV), spin-local central+spin+3NF+4NF
  (-1.131565/-12.490340 MeV, matter/proton radii), derivative-contact and
  nn2b-table H0 rows, 4NF H0-only shift, A=3/4 separable singlet/triplet
  H0+3NF/4NF, A=3 PPI-style W1 contacts (E0 1.626482, E1 -0.274385,
  E2 -0.001100 MeV, r_m 1.87358, dr -0.00150, sources c2-w1/c2sd-w1);
  A=5/A=6 SU4 H0+3NF+4NF, spin-local central+spin+3NF+4NF and contact-table
  dense S/P/D/SD rows (R286 re-baselines the spin-dependent/table rows
  after the pair-image and A=5 linear-factor fixes), direct separable
  H0+3NF/4NF dense S/P/D/SD rows with
  `clusterSpinReferenceStates`/`clusterOrbitalReferenceStates` and
  SVM initial-energy parity; A=3/4 W1 scalar 3NF `FittedShift` W1
  source/level rows; table-driven Stage A/B zero-tensor parity
  (E0 9.769235, E1 -0.256333, E2 -0.000944 MeV, r_m 1.87546) with
  source-name check; production PPIG400 inventory record/source check
  including `3nf-w1`.
- `TestProductionBasis` — P8c production-basis hand-off: small native
  reference convergence rows with equal-dimension controls (A=2 fixed
  15/10 -0.575866664, fixed@SVM 12/9 -0.575056675, SVM 12/10
  -0.576119260; A=3 fixed 21/15 -8.173627091, fixed@SVM 20/14
  -8.173552834, SVM 20/15 -8.173627316; A=4 fixed 11/7 -28.715418391,
  fixed@SVM 11/7 -28.715418391, SVM 11/7 -28.715418391; spin-local
  triton fixed 15/18 -8.831189637, fixed@SVM 13/16 -8.617888704, SVM
  13/16 -8.838596134 MeV) and response-SVM budget table
  (5/10/20/unlimited kets:
  -0.461647408/-0.747795424/-1.025656899/-1.132973563 MeV vs full
  -1.132973563, errors 6.71e-1/3.85e-1/1.07e-1/2.22e-16; the unlimited
  run reports Converged). Trapped-channel reference rows (R52, shapes/rank/E
  in MeV): n-alpha S fixed 36/17 -25.850709, fixed@SVM 15/9 -25.720557, SVM
  15/14 -25.851635; n-alpha P fixed 36/21 -27.409696, fixed@SVM 23/15
  -27.070967, SVM 23/18 -27.409004; a6 [42] fixed 18/18 -28.209400,
  fixed@SVM 14/14 -20.860148, SVM 14/14 -27.351975 (single-batch pool,
  4-shape budget); CLI `svm` round-trips generated n-alpha (channel P,
  alpha block kept) and a6 fixtures. Small-basis
  reproducibility/convergence gates, not fitted production tables; see the
  P8c table in `solver.md`. R100 adds the PPIG400 production PPI fit
  gates: fit parameter/conversion anchors, validated production H0/W1/W2
  inventory (`ppiProductionFit`/`ppiProductionInventory`), W2
  contact-table polynomial check, committed production fixture
  `cpp/tests/fixtures/ppi/triton_ppig400.txt` (12 shapes, `sep_pair` +
  H0 3NF, E0 -7.103094343 MeV), and N=80 triton binding fit row
  (-8.4818 MeV). R104 adds the W1 3NF `FittedShift` in W1
  (`3nf-w1`, `delta g3 = -8.976018381 MeV`, 17-term inventory),
  pins the N=80 W1 anchor E0 + E1 = -8.4818 MeV and updates the N=4/6
  W1/W2 rows (E0 -5.809210/-6.050136, E1 -1.980615/-1.287847,
  E2 5.320861/4.555672 MeV).
- `TestResponseSvm` — P8b-1/P8b-2 response-state SVM: 87 orthonormal
  candidates from the triton spin-local P6 tensor benchmark (all-pairs
  orthonormality; non-orthogonal candidate rejection); 5-ket greedy
  selection E2 -0.461647408 MeV equals direct `perturbSecondOrder` on the
  selected response and `sum(gains) = -E2`; unbudgeted selection converges
  with 28 nonzero-gain kets (`Converged`, `minPivot > 0`, distinct
  `rejected = 87 - 28`), `compareWithFull` matches the full driver E2Iter
  -1.132973563 MeV; `solvePerturbativeSystemWithResponse` selected
  E2/radii equal the full driver; reference-sector exclusion removes the
  block-0 complement; a two-source split (0.6 s + delta, 0.4 s - delta)
  reproduces the full driver `sourceSplit` to 1.4e-16 relative; `TestCli`
  covers the perturbative `--response-svm` run (27-column CSV status/kets
  and per-trap record fields).
- `TestSvm` — P8a-2 reference-state SVM: candidate rows equal the full
  union spatial matrices (max diffs 0.0); A=3 full-pool SVM (9+3 shapes)
  reproduces the direct 12-shape energy -8.152347 MeV/rank 8 with
  monotone accepted energies; A=4 cutoff-changing shape 12 is rejected by
  the full-energy/nested recheck (2 accepted, Converged, own-basis energy
  match); partial budget (2 accepted, BudgetExhausted), duplicate
  residual rejection/stagnation (batches 2), checkpoint v2 parity
  (basis, accepted/rejected/batches/span counter, labels, energies,
  status) with options-mismatch rejection and deterministic repeat, SU(4)
  3NF-term SVM matches direct -8.671565 MeV, CLI `basis` -> `svm`
  fixture/record/checkpoint smoke, output fixture preserves term lines,
  channel and display force and re-solves to `final_energy`, seed-0
  continuation, designed `--candidates` pools (accepted pool, duplicate
  rejected, `--native-stream` continuation); observable radius tracking
  (`finalMatterRadius` matches `solveNucleus` radii to 1e-8 rel,
  loose/tight `observableTolerance`, explicit spin-local rejection) and
  seed repeats (3 seeds at a 3-ket budget, deterministic repeat, E
  -8.168265..-8.057631 MeV spread 0.1106, CLI `--seeds`/
  `--observable-tolerance` record fields); R59 table-H0 reference SVM
  (H0 pionlessG_600 table: monotone accepted energies, final energy equal
  to fixed `explicitSectorStates` and the PT driver E0, checkpoint restore
  parity, table-change options-hash rejection; CLI `svm --inventory` run
  checking record `h0=table h0_table_sha256=`/`l2_shapes=0`, zero-strength
  kernel force, determinism, `--nn-table` and SU(4)-inventory rejections);
  R55 new response shapes
  (base E2 -1.132974, one shape -1.919544, two shapes -2.381080 = full;
  CLI `--response-candidates` run and record fields); excited-state
  subspace objective
  (`--level 1`: spatial E1 13.651686 -> 3.336984 MeV, objective 5.734172 ->
  -4.815363 monotone, matching `solveNucleus` two-level energies; explicit
  spin-local E1 1.233612 -> 1.071233 MeV, objective -6.893991 -> -7.443326
  matching `explicitSectorStates`; checkpoint objective parity; CLI
  `target_level`/`subspace_energy` record); spin-local explicit-sector
  SVM matches `explicitSectorStates` and CLI spin-local `svm` writes the
  sector/generator record. R62 adds Stage B coupled reference SVM:
  separate L=2 basis, fallback nonzero candidate directions, coupled
  ground-state monotonicity, fixed-basis `buildReferenceGroup` parity,
  checkpoint restore with L=2 basis and table-change options-hash
  rejection; R62a adds explicit `SvmOptions` trap/overlap/physConst
  synchronization tests on both table Stage A and Stage B spec overloads;
  R62b adds both-basis `maxShapes` caps, the separate L=2 candidate
  generator and output/input basis-hash record checks; R63 adds the SU(4)
  spatial NN-table SVM (plain-force parity, direct-solve parity, monotone
  acceptance, table-change checkpoint rejection); R73 restores parity
  between the disk-backed NN table cache and the same in-memory table
  (1e-10 relative); R86 adds A=5 (S/P) and A=6 (L=0) spin-local cluster
  reference SVM checks against `clusterSpinReferenceStates` and
  `solveNalpha`/`solveA6`, plus CLI `basis import --kind spin-local`
  -> `svm` lowering runs for both systems. R94 adds A=5,6 dense
  quadratic D/SD cluster reference SVM checks against
  `clusterOrbitalReferenceStates`, direct `solveClusterOrbital`
  energy/radius parity, fallback L=2 directions, checkpoint restore
  preserving `l2Basis`, and CLI `svm n-alpha|a6 --channel D|SD` v5
  fixture/record checks (`svm_channel`, `cluster_channel`, `l2_shapes`,
  `l2_rank`).
- `TestBasisGen` — P8a-1 native basis generation: `seedFrequency`
  against 12 legacy references (worst relative 2.37e-7); `compactBasis`
  A=2..5 shape counts, SPD, determinism, nested extension (first nine
  shapes fixed) and A=5 36-shape extension; `trialShapes` exact count,
  SPD, determinism, seed dependence and R215 L=1/L=2 deterministic unit
  directions (A=3,4; invalid L/A rejected); cluster `clusterBasis`/pair
  sources, `alphaSubset`/`clusterCore`, and A=6 `a6Basis` counts/SPD;
  generated n-alpha/a6 fixtures solve through the CLI; legacy-pinned
  values for cluster products, both `clusterPairSources` branches and the
  a6 deterministic shapes; CLI `basis` writes fixtures with
  `generator=native-basisgen-v1`, `generator_family`, 64-bit
  `generator_seed` (seed 0 and >= 2^31 round-trip), `generator_requested`,
  `basis_hash` and a version/commit comment, solver replay matches the
  direct solve and records generator provenance plus `code_version`/
  `code_commit`; `--version`; `basis import` round trip (widths file ->
  fixture -> CLI solve equals the API solve), symmetric-indefinite
  rejection, `--add-shapes`, spin-local sector imports (L=2 requires
  directions), n-alpha import with `--alpha-widths`; invalid
  family/kind/shape options rejected; R215 adds generated L=1/L=2 trial
  fixtures with nonzero directions and sector lines, `--sector`-implied
  orbitalL, and `--orbital-l` mismatch/import/generation rejections;
  R217 adds the v6 zero-primary/L=1 reference import validation.
  R62 adds schema-v5 import with
  `--l2-widths/--l2-directions`, `l2Basis` parsing and SPD/direction
  checks, `fixtureBasisHash(basis, l2)` coverage, missing-direction and
  v4-with-l2-key rejections; R62b adds tampered `basis_hash` rejection on
  fixture read; R65 adds schema-v6 L=1 import with
  `--l1-widths/--l1-directions`, v5-with-l1-key rejection and combined
  L=2+L=1 hash checks; R67 adds spin-local L=1 reference SVM and
  `solveExplicitSector` L=1 tests (`TestSvm`) plus `svm --l1-reference`
  CLI/fixture/record checks (`TestCli`); R68 adds L=1 separable/many-body
  H0 and direct `Projector::directElement` linear reference checks
  (`TestExplicitSector`); R69 adds A=3 P/F pair-wave direct double-sphere
  quadrature checks for both quadratic and linear-linear kernels; R71
  extends the quadrature checks to all five quadratic and three linear
  components, adds A=4 L=1 many-body direct reference checks, explicit
  sector v6/v5 basis selection and width-only L=1 candidate checks
  (`TestCli`), and spatial `referenceOrbitalL` rejection, disk `nnTable`
  cache invalidation, L=1 width-only candidates and L=1 checkpoint
  direction checks (`TestSvm`); R72 adds quadratic-quadratic D3D1
  primitive matches for A=3/4 (A=4 aliasing/regression), direct
  quadrature for A=2, independent quadratic-quadratic double-sphere
  quadrature for A=2/3/4 (P/F/D3D1), and same-size/same-timestamp NN
  table cache invalidation; R73 adds the independent position-space
  separable reference, rotational-consistency gates, and tightened
  tolerances (`TestExplicitMomentum`), disk-vs-memory NN table parity
  (`TestSvm`), and the J-coupled imaginary-part guard
  (`coupledPairWaveRetained`).
- `TestPpiH0` — P6c-2b PPI-inspired H0: momentum-table L=0 and L=2
  diagonal pair kernels with independent singlet/triplet strengths and
  ranges against the analytic separable-projector explicit-sector matrices
  (L0 8e-16, L2 7e-10 on a 64/32-node grid; A=4 L2 2e-10; A=2 L2 zero;
  l>0 terms rejected); equal-strength SU(4) limits of the explicit-sector
  separable singlet/triplet H0 against the SU(4) solver path for triton
  (-6.654347842 MeV; with scalar 3NF -7.130167537) and alpha
  (-21.848213356; with 3NF -23.793359005); 3NF L=2 diagonal zero for A=3
  and generalized eigenvalues in [-0.80, 0] for A=4; PPI-inspired
  inventory through `sectorSpecFromInventory` (separableH0 -17/-9 MeV,
  3NF and iterated 4NF in H0, 6 W1 groups including the singlet shift
  pair term; R97 checks the `3P0` derivative-contact inventory maps to
  the L=1 `3P0` pair-wave source and drives `perturbSector`; record
  `prescription=ppi-inspired; iterated=3nf,
  4nf,nn-singlet-h0,nn-triplet-h0; w1=c2s,c2sd,
  c2t,ope-central,ope-tensor,shift-singlet; w2=none;
  4nf=H0; iteration=W1-only`): triton E0 -1.498567, E1 5.599964, E2
  -1.606509 MeV, r_m 1.86052 (+0.019945), r_pp 1.93765 (+0.025285), r_ch
  2.06483 (+0.023727) fm; alpha E0 -12.178106, E1 10.873217, E2 -3.353718
  MeV, r_m 1.96591 (+0.027699), r_ch 2.11881 (+0.025701) fm; rejections
  for missing many-body force terms and nonzero basis force strength.
  R85 adds O33 many-body W1/W2 coverage: `explicitSectorManyBodyOperator`
  L=0 matrices vs an independent `Projector::directElement` reference
  (A=3 8e-17, A=4 1e-16), linearity, A=4 Model4NF W1 source against
  `C^T M C z0`, W2 direct expectation/name split, A=3 `Scalar3NF`
  `FittedShift` delta coupling with inherited base kappa, and direct
  full-`H(x)=H0+xW1+x^2W2` Taylor/Cauchy-circle plus finite differences
  on 2- and 3-shape alpha bases (E1/E2 match the driver and the driver
  E2 = E2Direct + E2Iter); R222 checks that `stop_at = H0` systems have
  empty W1 sources, one reference block, zero response vectors, and the
  same reference E0/radius as the full W1/W2 system; R224 adds a
  78-sector A=3 `L=0..2`, `S/T=1/2|3/2`, all valid `J/twoMT` matrix
  comparing dense vs cgv2 H0 and serial vs OpenMP-4, an A=4 representative
  sector, clear Pauli-forbidden/zero-norm guards, and cluster/Stage-B H0
  stop checks (empty W1 sources, unchanged reference E0/radius).
- `TestExplicitMomentum` — P5-2 explicit-sector L=0 momentum pair
  operators: validation (A, channels, blocks, strength, grid); A=2
  reduction to `pairOrbitalOperators` (1e-15); singlet pair weights
  `e^T V e = 1/2 F_iF_j C_SU4` (1e-14) and nonzero singlet-partner
  weights; equal-strength SU(4) reduction; local-Gaussian position-space
  reference for the identity (`central`) and sigma.sigma (`spin`) slots
  (2e-15); one-sided vs explicit (A!)² two-sided permutation sum (1e-14);
  Blocks adapter `C^T M C`; SU(4)-path singlet-band and spin-local
  momentum-path energy parity (1e-9); printed S-wave smoke of
  `mmwly_600_h0` (S-wave H0 unbound, as without the 3S1-3D1 tensor) and
  analytic power-2 OPE (repulsive). P6d-2 (R60) adds the L=2 diagonal
  l=2 D3D1 kernel: validation of the D3D1-only l=2 channel and l in
  {0,2}; A=2 reduction to `pairOrbitalOperators` l=2 with exact factors
  `1/10` (`M_S=+-1`) and `4/10` (`M_S=0`) and direction-scale invariance;
  A=2 spin-trace `3/5` of the radial block for every solid-harmonic
  component `c=0..4` (component-trace independence 7e-15); Hermiticity,
  global-direction scaling, `M_T` independence and l=0+l=2 additivity for
  A=3/A=4; and an independent direct double-sphere angular quadrature on
  a one-shape A=3 fully spin-polarized basis (8x16 nodes, rel 1.2e-14).
  P6d-3 (R61a) adds the cross-channel D3D1 kernel and J-coupled L=2
  transforms: same-component/space parity with R60; A=2 full 15-channel
  complex product matrix vs the CG/solid-harmonic factor (rel 1.8e-16),
  Hermiticity and direct angular quadrature (1.1e-16); J-coupled
  transform unitarity/selection (J=1 factor 1, other J' < 2e-16),
  triton/alpha transform multiplicities/rejections and twoMJ/twoSp
  parity-mismatch rejection; R64a adds the A=2 SD scalar-to-quadratic
  Stage C calibration against DWave. R61b adds complex
  weighted-kernel bilinearity (1.2e-16) and the factorized J-coupled
  A=2 contraction against the direct product-channel sum (3.6e-16). R69
  adds A=3 double-sphere quadrature for P/F and off-diagonal pair-wave
  channels, extended in R71 to all components; the direct quadrature
  helpers share the production Wick/Gaunt reduction. R72 adds the
  quadratic-quadratic kernel match (A=3/4 D3D1 with A=4 labelled
  aliasing/regression) and direct quadrature (A=2 D3D1, tightened to
  `1e-8 * scale` for A=4; A=2 relative). R73 adds the independent
  position-space separable reference (9D Gauss-Hermite with conditional
  role covariance) for scalar->quadratic channels (SD/DS, 3P0/3P1/3P2,
  3D2, 3P2-3F2, 3D3-3G3, 1P1 zero) and quadratic-quadratic channels
  (D3D1, 3P0/3P2, 3D2, 3P2-3F2, DS/SD; worst 1.2e-9 relative), plus
  rotational-consistency gates at A=3/4 (Hermiticity, reality after
  J-coupling, M_J independence, J-block diagonality; off-diagonal
  channels supplied in both orientations); R223/R224 compare the L=1
  linear-linear and L=2 quadratic primitives, cluster linear/scalar-
  quadratic pair-wave primitives and `explicitTensorPrimitive` at
  `omp_set_num_threads(1)` and `(4)` to `1e-12` relative tolerance.
- `TestCluster` — P4b-4 explicit A=5,6 cluster spin-isospin states
  (orthonormal, S^2/T^2 eigenstates), explicit antisymmetrizer weights
  equal to the [41]/[42] projector weights divided by 4/9 over all
  120/720 permutations (class ratios 1/-1/4 and 1/-1/4/1/6, sum 0,
  component-degenerate, cross-component overlap 0), partner resolution
  and rejection of non-cluster sectors, kernel-slot proportionality with
  explicit vs SU(4) weights (A=5 separable/local, A=6 with the
  valence-exchange reduction and non-tau-invariant fallback), spectrum
  parity of `solveNalpha` S/P and `solveA6` on truncated generated
  fixtures, the ketEntryCount entry count for tau-invariant and
  non-invariant weight overrides, and CLI `--sector`/v4 fixture labels for
  n-alpha and a6 (invalid partners and channel conflicts rejected). O30
  R75 adds `clusterPairBlocks` checks: identity permutation blocks equal
  `explicitClusterWeights` times delta_ab, and the summed sigma.sigma
  diagonal reproduces the total-S relation (A=5 -6/120, A=6 -5/720 for
  S=1 and -9/720 for S=0) to 1e-11. R76 adds A=5/6 spin-local cluster
  checks: central-limit parity with the SU(4) local path (including the
  alpha reference), A=5 component degeneracy, A=6 (S,T)=(1,0)/(0,1)
  splitting vs `buildClusterSpinMatrices` (4.008387 MeV on the test
  shape), and the 4x4/6x6 internal spin block scalar structure. R84
  extends the scalar many-body parity target smoke to include a 4NF
  term alongside 3NF for A=5/A=6 and the CLI `--term` run. R87 adds the
  A=5,6 spin-local perturbative W1/W2 driver checks: A=5 S, A=5 P
  (`orbitalL=1`) and A=6 L=0 E0 against the full cluster eigenvalue,
  source/W2 direct expectations, canonical matter radius, S-wave table
  W1 source, SU4-study inventory mapping (3NF FittedShift + 4NF W1) and
  an `n-alpha --channel S --term ... --inventory` CLI row (record
  `4nf=W1`, CSV 47 columns, energy matching the API). R88 adds
  `clusterPairTransitionBlocks` reduction checks (1S0/3S1 sums vs
  `clusterPairBlocks`, ~1e-18), A=5 P-channel 3P0/pw/scalar linear
  cluster table kernel symmetry/linearity/explicit-term parity and a
  nonzero p30 solve shift, plus a cluster perturbative `pairWaveTerms`
  3P0 W1 source check. R286 adds A=5/6 equal-strength PairSeparable
  SU(4)-identity regressions (S/P/L=0 components 0 and 3), pair-image
  fixes in the analytic spin/separable/derivative/pair-wave builders and
  the cluster transition table kernels (`ExplicitTensor`/
  `ExplicitMomentum`), and re-baselines the A=5/A=6 spin-dependent
  Stage B6 and dense L=2 targets. R91 adds A=5,6 ell=2 quadratic
  cluster matrix checks: finite/symmetric blocks, SPD overlap, and 16x
  scaling under
  direction doubling. R92 adds the A=5,6 scalar-quadratic and quadratic-
  quadratic cluster pair-wave kernels and dense D/SD orbital solve:
  `clusterNNTableTerms` collection, A=5 scalar-quadratic selection zero
  and A=6 S=1,T=0/S=0,T=1 block selection, component-phase Hermiticity,
  kernel linearity, cached pair-transition block sharing (process-local
  `clusterPairTransitionBlocksCached`), D/SD solve shifts,
  zero-direction/channel/force rejections, and CLI
  `n-alpha|a6 --channel D|SD` CSV rows. R93 adds cluster perturbative SD
  response checks: blockCount 2, L=2 response map dimension, E0 parity
  with the L0 driver, pair-source E1, A=5 selection-zero / A=6 nonzero
  cross E2, deferred W2 cross terms, table-driven SD source names, and
  CLI `n-alpha|a6 --channel SD --inventory` rows. R77 adds
  cluster NN-table linearity/additivity/symmetry checks, A=6
  derivative-contact table solve and scalar many-body-term parity with
  the SU(4) local path including the alpha reference. R78 adds the
  combined A=5/A=6 spin-local+3NF+NN contact target smoke and the CLI
  `basis import --kind spin-local` -> `n-alpha --channel S --term ...
  --nn-table ...` run. R79 adds A=5 P-channel spin-local central parity
  with the SU(4) local P path, nonzero spin split, S/P combined row
  ordering and finite P-channel solves. R81 adds A=5 P-channel linear
  NN-table linearity/symmetry/additivity and a P-channel contact solve
  plus CLI P-channel `--term`/`--nn-table` smoke.
- `TestOrbital` — P4b-3b L=2 quadratic primitive moments: isotropic
  harmonic-oscillator identities (T/K, rho^2, <Y_20^2>), rotational
  covariance/orthogonality of the five real harmonics, the w=I (rho_u^2)
  reduction 9ab+6c^2, an independent product Gauss-Hermite quadrature
  check (d=2) of overlap/kinetic/rho/line-rho/transition, the transition
  kernel tracelessness and 2 w_ab (Cu)_k (Cu)_l factorization, and the
  pair-local shifted inverse/determinant ratio.
- `TestDWave` — P4b-2 A=2 radial orbital Gaussians: analytic
  overlap/kinetic/trap moments against quadrature, S-wave consistency
  with the P4a deuteron solver, manufactured 3S1-3D1 mixing and symmetry,
  committed `mmwly_600` W2 D-wave solve, and the 3P0 control with `p30`
  table I/O round trip.
- `TestBlocks` — P4b-1 rectangular `C_B^T M C_K` block and `apply` API
  against a direct reference, reverse-adjoint transpose, unequal bra/ket
  dimensions and validation errors.
- `TestMomentum` — P4a momentum-space pair kernels: grid integrals,
  modified spherical Bessel closed forms/parity/zero limits, angular
  quadrature, Parseval and free kinetic energy with the 2^(3/4) leg
  factor (normalized and SU(4) conventions, d=1..3), spectral kernel
  against position-space separable/local Gaussian kernels (A=2, A=3 with
  anisotropic spectators; errors 2e-15/1e-15), scalar partial-wave
  cutoff refinement (l≤4: 2e-9, l≤8: 1e-14), grid refinement
  (n=16→48: 1.3e-4→1.8e-15), table I/O round trip/tamper rejection and
  non-finite rejection, SU(4) A=4–6 separable pair contraction, SU(4)
  deuteron NN parity with a separable table, spin-local vs SU(4) A=3 and
  A=4 equality for split (1,1) and (1,0), and D-wave rejection.
  P4a-4: generic partial-wave block round trip (`pw:lp,l,s,j,t` plus the
  `channels` manifest), `findBlock` lookup (named blocks, generic
  blocks, `nullptr`), writer/reader validation of pair antisymmetry
  parity, adjoint Hermiticity and symmetric diagonal blocks, writer
  rejection of invalid quantum numbers (including negative l) and
  duplicates, and reader rejection of malformed tokens, triangle/parity
  violations, non-symmetric/non-Hermitian blocks and duplicates of named
  or generic blocks. `TestExplicitMomentum` and `TestExplicitTensor`
  reject mismatched term-block grids.
- `ExportFixtures` / `ExportHeavyFixtures` — fixture setup tests calling
  the legacy reference generator (not solver tests).
- `TestReplayHeavy`, `TestCliHeavy` — heavy-label replay/CLI scans using
  generated heavy fixtures.
- `TestPhysConstFdv2` (opt-in `GAUSSCODE_NN2B_DIR`) — standalone
  libstdc++ test against fdv2's `PhysConst` and `JobFile` headers:
  baselines, constants block, `nnphase_physconst.job`.
- `TestNNProducer` (opt-in `GAUSSCODE_NN2B_DIR`) — provenance checks:
  committed tables carry `code_version`/`code_commit`, resolved
  `regulator` + `gaussian_power=4`/`nz=32`/`lambda_reg=600`, job,
  `parameters_sha256`, `manifest_sha256` and always-on `channels`; a
  fresh `pionlessG_600` export records power 2/`lambda=600`/digest;
  header tamper is caught by `manifest_sha256`; missing required
  provenance fields are rejected. Reads committed
  tables in `cpp/tests/fixtures/nn/` (manifest, grid, SHA-256,
  Hermiticity `V_DS(p',p) = V_SD(p,p')`, symmetric diagonal blocks),
  prints the signed 3S1–3D1 S-D element at unequal momenta with its
  adjoint (`mmwly_600` W2, after the R28 conversion fix:
  `SD = -6.91155215`, transposed `SD = -4.32683399`, `DS` adjoint
  identical at p' = 1.948, p = 2.669 fm⁻¹; max |SD(p',p) − SD(p,p')| =
  5.520), regenerates W2 and OPE-only H0 tables with `ExportNN`
  (blocks agree to 1e-12), compares a withheld point (p' = 137.5,
  p = 249.7 MeV) against bilinear interpolation (relative errors
  3.3e-3, 5.5e-3, 5.8e-3 for 1S0, 3S1, SD), checks the analytic OPE
  (P5-1) at power 4 against the committed OPE-only table (3e-8) and at
  power 2 against a fresh `gaussian_power=2` producer table (1e-9),
  checks the absolute conversion against analytic
  `pionlessQ` contacts with `regulator=none` (H0 constants and W1
  c + d(p'^2+p^2), relative error 0), checks producer provenance
  equality for regenerated tables, and rejects a truncated table.
  P4a-4: checks the committed `ope_600_all.txt` (9 channels, 12 generic
  blocks, block-level Hermiticity), regenerates it with `ExportNN` from
  the ppi family skeleton (blocks identical to 0, `channels` and
  producer strings equal), compares a fresh `gaussian_power=2` 9-channel
  export with `eftOpeChannelBlocks` (18 blocks, worst 1.4e-8), and checks
  a withheld point of the 3D2 block (2.0e-3).

## NN partial-wave tables (P4a)

The momentum-space path (`cpp/inc/gausscode/Momentum.h`,
`cpp/src/Momentum.cpp`) contracts an energy-independent partial-wave
kernel V(p',p) [MeV fm³] with the pair-projected primitives:
`sum d_i d_j K(p_i,p_j) V(p_i,p_j)`, `d_i = w_i p_i^2`, on a radial
grid `glTailGrid(n, nTail, lambda)` (Gauss-Legendre on [0, lambda] plus
the tangent tail). Conventions: Y-projected kernel in the pair relative
momentum (states δ(p'−p)/p², no 2/π), the 2^(3/4) leg factor per
transformed side belongs to the primitives, the spectral kernel
`norm exp(-a p'^2 − b p² + c p'.p)` comes from the inverse-width blocks
in the pair frame, and its angular reduction is `4π i_l(c p' p)` with
scaled modified spherical Bessel functions (a scalar potential sums
`(2l+1)` over l). Manufactured separable and local Gaussian tables
reproduce the position-space pair kernels to 1e-15 including A=3
spectator correlations.

fdv2 tables: `ExportNN <preset> <piece> <Lambda_mesh_MeV> <n> <nTail>
<out> [key=value ...]` (built with the fdv2 compiler when
`-DGAUSSCODE_NN2B_DIR` is set) writes the `gausscode-nn-table v1` text
format: header (`schema`, `preset`, `code_version`,
`code_commit`, `producer` `fdv2@<commit>[+dirty];headers=<hash>`,
resolved `regulator`, `gaussian_power`, `nz`, `lambda_reg`, `job`,
`parameters_sha256`, `physconst` `hbarC`/`mN`, `mesh`, `channels`,
`p` in fm⁻¹, `w` in fm, `sha256` of block body, `manifest_sha256` of
the header) and `block <token>` sections (`1S0`, `3S1`, `SD`, `DS`, `D3D1`, `3P0`,
`scalar:<l>`, and generic `pw:<lp>,<l>,<s>,<j>,<t>` blocks with an
optional `channels <labels>` manifest line; `ExportNN channels=...`
selects further fdv2 channels, defaulting to 1S0 and 3S1-3D1). Conversion at the boundary: `p_fm = p_MeV/hbarC`,
`w_fm = w_MeV/hbarC`, `V_Y = (ħc)³/m_N V_nn2b` (fdv2 LS-convention
kernels carry `m_N/(2π)³` relative to the `<r|p> = e^{i p r}` plane-wave
kernel; corrected in R28 from `(2π)³/m_N`); the regulator is already
included per leg by the producer and the leg factor is not in the
table. Imported blocks satisfy Hermiticity
`V_DS(p',p) = V_SD(p,p')`; the signed `V_SD(p',p)` at unequal momenta
from `mmwly_600` W2 is the signed reference for P5. `readNNTable`
rejects unknown keys, bad grids, truncated blocks, missing provenance,
and body/manifest hash mismatches;
`interpolateTable` gives bilinear values between nodes (withheld-point
check in `TestNNProducer`); non-finite grid/block values are rejected on
read and write. Committed reference tables:
`cpp/tests/fixtures/nn/` (the mmwly_600 designated table set and
`mmwly_600_ope_h0.txt` with the contact `*_paras` zeroed,
and `ope_600_all.txt` with all contacts zeroed,
gaussian4, 9 channels: 1S0, 3S1-3D1, 1P1, 3P0, 3P1, 3P2-3F2, 1D2, 3D2,
3D3-3G3, 18 blocks), all on 24 nodes (n=16, nTail=8, Lambda_mesh=600
MeV). The native CLI attaches
a table with `--nn-table PATH` / job key `nn_table`; the CSV force
label gains `+nn` and the record carries `nn_table_sha256=`,
`nn_preset=`. Only the pair S-wave block (l=0) enters
an L=0 solve (SU(4): 3S1 S-S; spin-local: 1S0 and 3S1 S-S with the
projectors `P^{s=0}P^{t=1}` and `P^{s=1}P^{t=0}`); S-D/D-D mixing is
deferred to P4b.

## Job files and physical constants (legacy cgv1 CLI; opt-in)

The legacy cgv1 CLI reads the fdv2 job format (`key = value`, `#` comments,
`&` continuation, last wins, unknown keys kept) via
`cpp/inc/gausscode/JobFile.h`:

    build/legacy/gausscode job FILE [key=value ...]

Every `key=value` token overrides the job; the first bare token is the
job file and with none the job is read from stdin. Precedence: command
line, job file, fixture, built-in default. Native keys: `system`,
`basis` (required), `omega0`, `levels`, `channel`, `overlap_tolerance`,
`term`, `eigensolver`, `lanczos_tol`, `lanczos_restarts`,
`max_memory_gb`, `csv`, `record`, `profile`, `nn_table`; shared constant
keys: `hbarC`, `mN` (`massN`), `mpi` (`massPi`), `gA`, `fpi`, `massP`,
`r_proton`, `r2_neutron`. Constants live in
`cpp/inc/gausscode/PhysConst.h` (`cpp/src/PhysConst.cpp`); the legacy
Python constants are in `legacy/fewbody_cg/physconst.py`. The fdv2
baseline is `hbarC = 197.3269804` MeV fm, `mN = 939.0` MeV,
`mpi = 138.03` MeV, `gA = 1.29`, `fpi = 92.4` MeV; `K = hbarC^2/mN =
41.4674518` MeV fm². `massP = 938.27208943` MeV, `r_proton = 0.84075`
fm and `r2_neutron = −0.1155` fm² are gausscode-only inputs. Record
lines carry `physconst=`, `job=`, `nn_table_sha256=`, `nn_preset=`
and solver/limits/status fields.

## Reference data

Committed files at the repository root: `examples/deuteron.csv`,
`examples/charge_radii.csv`, `examples/a6_convergence.csv`; row contents
and generating commands are in `../examples/README.md`. The rows are
produced by the legacy Python CLI and checked by native `TestCli`.

Protocol (implemented by `legacy/scripts/check_examples.py`):

    python legacy/scripts/check_examples.py            # check against examples/
    python legacy/scripts/check_examples.py --update   # re-baseline (review diff)

- regenerate each file into a temporary directory with the
  `examples/README.md` commands (legacy CLI `python -m fewbody_cg ...
  --csv`);
- compare with the committed copy using the acceptance below;
- re-baselining (a deliberate numeric change): regenerate, review
  `git diff examples/`, record the cause and magnitude in the commit
  message, then re-run the comparison;
- do not hand-edit the CSV files; the CLI writes CRLF line endings.

Acceptance: text columns identical; |ΔE| ≤ 1e-6 MeV and |Δr| ≤ 1e-6 fm
against the committed rows; `rank` identical. Larger moves are a
re-baseline and must be recorded in the commit. The rows were
re-baselined twice on 2026-12-18 (overlap tolerance 1e-11 → 1e-8 and
legacy K → fdv2 mN = 939.0); details are in `worklog.md` and
`legacy/docs/testing.md`. With the 1e-8 default the native/Python ranks
agree exactly in every fixture.

## Optional committed benchmark suite (R293)

The six committed benchmark specifications below have an opt-in CTest
suite (default OFF, excluded from `check-fast`, `check-default`,
`check-heavy` and `check-all`):

    cmake -S . -B build -DGAUSSCODE_BUILD_BENCHMARK_TESTS=ON \
          -DPython3_EXECUTABLE=/path/to/python-with-deps \
          -DGAUSSCODE_BUILD_LEGACY_CLI=ON   # needed for BenchmarkNalphaHO
    cmake --build build --target check-benchmarks --parallel 12
    # or selectively:
    ctest --test-dir build -L benchmark --output-on-failure

The tests are labelled `benchmark;slow`, keep the default OpenMP
environment (they are not pinned to one thread), and run serially under
`check-benchmarks`; the CTest command can add `-jN` if desired. All
benchmark fixtures and outputs are created in temporary directories and
cleaned up automatically.

- `BenchmarkPT1` — runs
  `scripts/calibrate_pt1_derivative_pair.py` against
  `examples/benchmarks/CG_3H_4He_PT1_Benchmarks.txt` (1e-8 relative gate;
  current deviations <= 7.45e-11).
- `BenchmarkTrineutron` — runs
  `scripts/benchmarks/benchmark_trineutron.py`: the documented
  `x=0.02`/`x=0.01` 320/640-shape cases against
  `examples/benchmarks/TrineutronBenchmark.txt`, with a 0.02 MeV
  reference tolerance and 0.2 keV native-pin tolerance.
- `BenchmarkSU4FiniteA` — runs
  `scripts/benchmarks/benchmark_su4_finite_a.py`: the harder,
  zero-3NF-control and range-matched alpha cases against
  `examples/benchmarks/SU4_CG_2NF_3NF_Benchmarks.txt` via
  `gausscode-expert basis` and the default `gausscode run --stop-at H0`
  core path (30 keV reference tolerance, 0.1 keV native pins).
- `BenchmarkTetraneutron` — runs
  `scripts/benchmarks/benchmark_tetraneutron.py`: the 13 documented R249
  trap points against `examples/benchmarks/TetraneutronBenchmark.txt`
  (per-case reference tolerances up to 12 keV, 0.2 keV native pins).
- `BenchmarkNalphaHO` — runs
  `scripts/benchmarks/benchmark_n_alpha_ho.py`: constructs the
  documented 1600-shape large and 772/1180-shape nested bases plus the
  620-shape alpha basis with the legacy Python reference, then checks
  free alpha, the primary 32-trap S/P table, all 192 appendix D radial
  rows and appendix F nested bases against
  `examples/benchmarks/n_alpha_HO_Benchmarks.txt`. Requires
  `-DGAUSSCODE_BUILD_LEGACY_CLI=ON` and NumPy/SciPy/threadpoolctl; the
  test is not registered otherwise.
- `Benchmark4NL1` — runs
  `scripts/benchmarks/benchmark_4n_l1.py`, which uses the vendored
  deterministic basis generator and
  `scripts/benchmarks/4n_l1_matrix.cpp` kernel to regenerate the three
  model groups. It verifies the exact matched-trap energies and compares
  all 288 generated rows with
  `examples/benchmarks/4N_L1_HO_Benchmarks.txt` (1e-6 MeV tolerance).
  No external archive is required; the script needs
  NumPy/SciPy/threadpoolctl and a g++ with OpenMP, and returns skip code
  77 if the Python dependencies are missing.

Measured serial wall times on the current tree (R297d legacy build,
`check-benchmarks` 6/6 pass in 191.9 s): PT1 36 s, trineutron 6.5 s,
SU(4) finite-a 5.5 s, tetraneutron 58 s, n-alpha HO 54 s and 4N L=1
32 s (~3 min 12 s total for all six).

## Committed benchmark specifications

External benchmark specifications are kept under `examples/benchmarks/`;
they are specifications, not generated reference rows:

- [`TrineutronBenchmark.txt`](../examples/benchmarks/TrineutronBenchmark.txt)
  — trapped unitary trineutron benchmark (three equal-mass neutrons,
  `L^pi=1^-`, `S=1/2`, `Kmass=41.4710733 MeV fm^2`, `R=1 fm`,
  `g2=-41.4710733 MeV`, no 3NF), with the HO reference table. Native
  reproduction in R225 used `build/basis/triton_l1_{320,640}.txt`
  (matching the committed `triton_l1_{320,640}.txt` widths/directions)
  and `--separable-pair -41.4710733,1.0,0.0,1.0`: `E3int=9.396118`
  (320) / `9.390001` (640) MeV vs reference `9.379206842` at `x=0.02`
  (`hw=3.317685864 MeV`), and `4.670005` (320) / `4.669524` (640) vs
  `4.659993088` at `x=0.01` (`hw=1.658842932 MeV`). R225 fixed the
  missing L=1 separable-pair harmonic normalization (`3/(4 pi)`).
- [`SU4_CG_2NF_3NF_Benchmarks.txt`](../examples/benchmarks/SU4_CG_2NF_3NF_Benchmarks.txt)
  — SU(4)-invariant normalized separable 2NF+3NF CG benchmarks for triton
  and alpha (finite-a harder/zero-3NF/range-matched cases plus unitary
  and independent-range stress tests, with pair/3NF normalization and
  matrix-element checks). A 320-shape native alpha check used
  range-matched spin-local trial bases (`gausscode basis alpha --kind
  spin-local --family trial --shapes 320 --seed 817 --range R_2` with
  zero base strengths/traps), `mN=938.91799983344` in a temporary
  fixture to match `Kmass=41.4710733`, H0 `NNCommon`/`Scalar3NF` with
  the tabulated `g2,R_2` and `kappa=4/R_3^2,g3`, alpha sector
  `L=0, S=0, J=0, T=0, parity=+`, `two_mt=0`, and `--stop-at H0`:

  | case | target E(4He) [MeV] | 320-shape E0 [MeV] | ΔE [keV] |
  |---|---:|---:|---:|
  | harder (`R=1 fm`, `g3=20.498901102842`) | -30.100820276 | -30.100800265 | +0.020 |
  | zero-3NF control (`R=1.3452541992 fm`) | -35.508110170 | -35.508104240 | +0.0059 |
  | range matched (`R=1.504661831902 fm`, `g3=-3.616018958557`) | -37.417407784 | -37.417399120 | +0.0087 |

  Pair observables matched the benchmark (for the harder case
  `a=14.054048140045 fm`, `r_e=1.52461524551 fm`). Using the committed
  range-2.0 `alpha_320.txt` without matching the benchmark range gave
  `E0=-30.043015 MeV` for the harder case (~58 keV high), so the
  320-shape basis range must follow `R_2`.
- [`CG_3H_4He_PT1_Benchmarks.txt`](../examples/benchmarks/CG_3H_4He_PT1_Benchmarks.txt)
  — untrapped self-bound 3H/4He PT1 reference (separable SU(4) H0 with
  `g,R` and first-order W1 contacts `c01*S^(0) + c2*S^(2) + gP*P`;
  Appendix A exact physical `fm^-2` basis widths for A=3 N=320 and
  A=4 N=620; reference E0/M0/M2/E1c0/E1c2/EPT1). Native calibration uses
  `python3 scripts/calibrate_pt1_derivative_pair.py`: physical Appendix A
  widths, fixture `kernel_force range=1.0`, `overlap_tolerance=1e-11`,
  `K=41.4674518` (via `mN=hbarC^2/K`), H0 `PairSeparable(g,R)`, W1
  `PairSeparable(c01,R)` and `DerivativePair(c2,c2,R)`, A=3 sector
  `0,1,1,1,1`, A=4 sector `0,0,0,0,1`. It reproduces E0/M0/M2/E1c0/E1c2
  to at most `8e-11` relative for both systems (default gate `1e-8`);
  the omitted `gP*P` term has reference `MP` `~1e-17`.
- [`TetraneutronBenchmark.txt`](../examples/benchmarks/TetraneutronBenchmark.txt)
  — trapped unitary tetraneutron benchmark (`A=4`, lowest `L^pi=0^+` in the
  2-up/2-down fixed-spin sector, `Kmass=41.4710733 MeV fm^2`, `R=1 fm`,
  `g2=-41.4710733 MeV`, singlet-only nonlocal rank-one 2NF, no 3NF).
  Native reproduction used the Set-2 separable H0
  `singlet=-41.4710733, triplet=0, R=1.0` with a zero-strength
  spin-local basis force (`range=2.0`), sector
  `L=0, S=0, J=0, T=2, parity=+`, `two_mt=-4`, `stop_at=H0`, and a
  temporary fixture with `mN=938.91799983344` to match `Kmass`.
  Committed `alpha_{160,320,640}.txt` trial widths were scaled by
  `qref=16x` (`X=R^2 B`, trap optimum `16x`) for `x>=0.1`, and the
  unscaled `qref=1` multi-scale family was used at `x<=0.02` with
  1280/1920 shapes. With `overlap_tolerance=1e-12` (the default `1e-8`
  drops diffuse directions: at `x=0.1`, 640 shapes gave `+6.29 keV`
  instead of `+0.43 keV`), the matched trap `x=1` gave
  `E0=974.570223 MeV` (`eps4=5.875000003` vs exact `5.875`, table
  `974.570255041 MeV`), and 640-shape results gave
  `dE=-0.015..-0.035 keV` versus the CG table for `0.25<=x<=1`.
  Larger bases gave `+0.083 keV` at `x=0.1` (1280 shapes),
  `+5.88 keV` at `x=0.02` (1920 shapes), `+7.10 keV` at `x=0.01` and
  `+10.25 keV` at `x=0.005` (1280 shapes); weaker traps need the
  benchmark's larger 4023/6023 CG-scale bases. Direct 640-shape H0
  timing at `x=0.25` (`OPENBLAS_NUM_THREADS=1`) was 13.83/5.09/3.17 s
  at 1/4/8 OpenMP threads.

## Legacy Python reference suite

The frozen Python reference lives under `legacy/`. Its 23 tests
(16 solver + 7 job-file tests) run from `legacy/` with
`python -m unittest discover -s tests` (or from the repository root
`PYTHONPATH=legacy python -m unittest discover -s legacy/tests`); see
`../legacy/docs/testing.md` for the test inventory, tolerances and Python
run times. The fixture generator `legacy/scripts/export_basis.py` is
invoked by CTest `ExportFixtures`/`ExportHeavyFixtures`; its fixture
schema v3/v4 format (v4 adds optional `sector L twoS twoJ twoT parity`)
is documented in `cpp/inc/gausscode/Fixture.h`; the native CLI accepts
the same sector as `--sector L,twoS,twoJ,twoT,parity` (or named
`L=0, S=1/2, J=1/2, T=1/2, parity=+`) or job key `sector`
(A=3,4 explicit sectors; for n-alpha and a6 the allowed SU(4) cluster
partners only validate and label the unchanged SU(4) rows, `TestCluster`).

## Docs check

Build/check the theory note without leaving LaTeX intermediates:

    docs/build_note.sh

The script compiles `docs/CG_FewBody.tex` twice in a temporary
directory, fails on LaTeX errors/unresolved references, updates the local
generated `docs/CG_FewBody.pdf` on success (ignored by Git; run the script
to create it in a fresh clone), and verifies the `eq:` label
cross-check over `cpp`, `legacy/fewbody_cg` and `legacy/tests`.

## Force-set acceptance matrix (O44)

These Set-0/1/2 acceptance tests are registered only in the opt-in legacy
build (`-DGAUSSCODE_BUILD_LEGACY_CLI=ON`); the default build instead runs
the Set-0 core two-runner tests listed above.

The Set 0/1/2 definitions in [`forces.md`](forces.md) map to the
following native gates (`TestSet0/1/2Inventory` are fast schema/reader/
record/CSV gates; `TestSet0/1/2Cli` are fast CLI gates;
`TestSet0/1/2A2`, `A3A4` and `A5A6` are the slow golden numerical rows;
`TestSet0/1/2Examples` run the committed `examples/force-sets/` jobs).

| gate | Set 0 | Set 1 | Set 2 |
|---|---|---|---|
| inventory/schema/records | `TestSet0Inventory` | `TestSet1Inventory` | `TestSet2Inventory` |
| A=2 channel path | `TestSet0A2`, `TestSet0Cli` | `TestSet1Cli` (A=2 W1 table) | `TestSet2A2`, `TestSet2Cli` |
| A=3/4 explicit sectors | `TestSet0A3A4` | `TestSet1A3A4` | `TestSet2A3A4` |
| A=5/6 selected component / SD | `TestSet0A5A6` | `TestSet1A5A6` | `TestSet2A5A6` |
| committed example jobs A=2–6 | `TestSet0Examples` | `TestSet1Examples` | `TestSet2Examples` |

`TestTargetForces`, `TestProductionBasis`, and the PPI/table-driven test
sections remain the legacy `prescription` regression matrix; they are
not the acceptance gates for the force-set Set 0/1/2 definitions. The
L=1 reference policy is pinned by the R70 coverage checks in OP/Cli and
documented in forces/manual/solver.

## P8 production-basis convergence (R50)

`TestProductionBasis` runs small native production-style bases and prints
the reference fixed-vs-SVM and response-budget tables below. These are
reproducibility/convergence gates, not fitted production tables; the A=2
and spin-local differences reflect retained-subspace selection under the
relative overlap cutoff. Committed legacy reference rows remain fixture
replay (`examples/*.csv`).

| reference path | fixed full | fixed@SVM | SVM |
|---|---|---|---|
| deuteron SU(4) separable | 15/10/-0.575866664 | 12/9/-0.575056675 | 12/10/-0.576119260 |
| triton SU(4) separable | 21/15/-8.173627091 | 20/14/-8.173552834 | 20/15/-8.173627316 |
| alpha SU(4) separable | 11/7/-28.715418391 | 11/7/-28.715418391 | 11/7/-28.715418391 |
| triton spin-local explicit | 15/18/-8.831189637 | 13/16/-8.617888704 | 13/16/-8.838596134 |
| n-alpha S trapped | 36/17/-25.850709 | 15/9/-25.720557 | 15/14/-25.851635 |
| n-alpha P trapped | 36/21/-27.409696 | 23/15/-27.070967 | 23/18/-27.409004 |
| a6 [42] trapped (4-shape budget) | 18/18/-28.209400 | 14/14/-20.860148 | 14/14/-27.351975 |

Values are shapes/rank/E (MeV). The equal-dimension control (`fixed@SVM`)
truncates the fixed pool to the SVM-selected shape count; the SVM matches
or beats it in every row.

Response shapes (R55): base E2Iter -1.132974, one new L=2 shape -1.919544,
all two candidate shapes -2.381080 matching the full base+candidates system
-2.381080; CLI `--response-candidates` SU4 run E2Iter -1.999998 MeV vs the
base pin -0.970023 with record `response_shapes_status/selected/candidates`.

Response SVM on the triton P6 tensor benchmark (87 candidates; full driver
E2Iter -1.132973563 MeV):

| response budget (kets) | selected kets | E2Iter (MeV) | error vs full (MeV) |
|---:|---:|---:|---:|
| 5 | 5 | -0.461647408 | 6.71e-1 |
| 10 | 10 | -0.747795424 | 3.85e-1 |
| 20 | 20 | -1.025656899 | 1.07e-1 |
| unlimited | 28 | -1.132973563 | 2.22e-16 |

## OpenMP timing

The `build/cgv2/gausscode-cgv2` timing commands below require the opt-in
legacy build (`-DGAUSSCODE_BUILD_LEGACY_CLI=ON`).

CTest pins `OMP_NUM_THREADS=1` in the native test environment, so CTest
wall times do not measure OpenMP scaling. Use direct binary runs with
explicit thread counts and isolate BLAS threads:

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 /usr/bin/time -l \
        build/cgv2/gausscode-cgv2 job JOB stop_at=H0 --format table > /dev/null
    OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 /usr/bin/time -l \
        build/cgv2/gausscode-cgv2 job JOB stop_at=H0 --format table > /dev/null
    OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1 /usr/bin/time -l \
        build/cgv2/gausscode-cgv2 job JOB stop_at=H0 --format table > /dev/null

Use the same job/basis for each thread count, repeat 2–3 times, and
record wall/user/sys plus the observed thread count (for example with
`ps -M` during assembly). `stop_at=H0` isolates the H0 reference
assembly. Two-runner `retainedCongruence`, dense source application,
`canonicalize` and retained eigen-solves use the linked OpenBLAS CBLAS/
LAPACKE kernels; isolate their thread count with `OPENBLAS_NUM_THREADS`
when measuring OpenMP scaling (the CTest pin sets only
`OMP_NUM_THREADS=1`). The R247 pair/3NF loops use a universal `kParallelMinShapes=16`
threshold: tiny bases (`n < 16` shapes) take the serial path; compare
`n = 8, 16, 32` as well as 320/640-shape bases when tuning. The
serial/parallel numerical parity checks inside `TestPerturbativeLevels`
use `omp_set_num_threads(1/4)` and are independent of CTest's thread pin.
For the two-runner optimization microbenchmarks, run

    OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 \
        GAUSSCODE_TWO_RUNNER_BENCHMARK=1 build/TestTwoRunnerEngine

which prints explicit energy-only vs full and cluster selected vs full
assembly timings without changing production output or records.

## Measured run times

Intel i9-9980HK (8 cores, 16 threads), macOS 26.7.1, 2026-12-22;
Python 3.14.7 (`.venv`), NumPy 2.5.5, SciPy 1.18.1; R165–R167 gate
times use MacPorts GNU g++ 15.2.0 with libgomp (OpenMP). Older rows
(R101–R104) used Apple clang + libomp (8 threads):

| gate | real |
|---|---:|
| native CTest default set (R165/R166 split sections, 82 tests, `OMP_NUM_THREADS=1 ctest -j4 -LE heavy`) | `184.0 s` (~3m 04s); slowest serial sections: `TestClusterPtStageB6` 51.6 s (retained cross-check section), `TestSvmClusterStageB` 38.6 s, `TestClusterPtPpi` 36.2 s, `TestTargetForcesA5A6D6`/`SD6` 32.2/32.8 s; `TestSectionManifest` 0.3 s; previous serial R161 baseline `490.6 s` |
| native CTest default set (R167 `check-default`, 82 tests, global `OMP_NUM_THREADS=1`, `ctest -j12 -LE heavy`; `GAUSSCODE_CTEST_JOBS` default 12) | `129.4 s` / `129.0 s` ctest (~2m 09s) in two 12-job runs; 8 jobs `134.1 s`; target wall `138.6 s` including the test-program dependency check; slowest under 12-job load: `TestPerturbativeLevels` 93.7 s, `TestSvmClusterStageB` 92.0 s, `TestClusterPtStageB6` 83.3 s, `TestCli` 79.7 s; R166 4-job baseline `184.0 s` |
| native CTest default set (R168 `check-default`, 82 tests, native tests pinned to `OMP_NUM_THREADS=1` per test, `ctest -j12 -LE heavy`, `--parallel 12`) | `116.4 s` / `115.4 s` ctest (~1m 56s); target wall `118.9 s` / `117.6 s`; `ExportFixtures` 15.6 s multi-threaded (was 25.0 s); slowest under load: `TestPerturbativeLevels` 97.4 s, `TestSvmClusterStageB` 96.3 s, `TestClusterPtStageB6` 94.6 s, `TestCli` 92.8 s |
| `check-fast` (`ctest -j$N -LE "slow\|heavy"`, 49 tests incl. report/runner/UI/tooling/cgv2-CLI/scattering-resolver gates) | R191: `56.38 s` ctest at 12 jobs (`62.26 s` wall); R181: `52.2 s` ctest at 12 jobs (`54.5 s` wall); R179: `55.9 s` ctest (`58.3 s` wall); R172: `46.5–48.3 s` ctest at 12 jobs (parallel, 45/45 at that time; `53.3 s` target wall with `--parallel 12`); R168 serial target `165.2 s` after the per-test OpenMP pin (pre-pin `57.5–62.0 s` ctest, 43 tests) |
| `check-all` (landing gate at 12 jobs: `check-default`, `check-heavy`, legacy unittest, `check_examples.py`) | R182: `294.7 s` (~4m 55s) with `--parallel 12` and 87 default tests: `check-default` 115.0 s, `check-heavy` 4/4 110.6 s, legacy 23/23 22.2 s, reference data OK 43.0 s; R175: `290.3 s` (~4m 50s) with `--parallel 12` and 85 default tests: `check-default` 114.5 s, `check-heavy` 4/4 108.4 s, legacy 23/23 21.7 s, reference data OK 42.1 s, plus build/command overhead; R168: `299.5 s` (~5m 00s, 82 default tests); R167: `316.3 s` (~5m 16s) |
| native CTest default set (`-LE heavy`, 95 tests with migration app gates included; R232 `check-all --parallel 12`) | `143.01 s` ctest default phase; heavy 4/4 `110.50 s`; legacy 23/23 `23.537 s`; reference data OK `47.8 s`; includes `TestJobSchema`, `TestBasisCli`, `TestSvmApp`, `TestDirectApp`, `TestLegacyApp` and all existing section gates |
| native CTest heavy label (`-L heavy`, 4 tests incl. setup) | `111.7 s` R167/R168 `check-heavy` phase at `-j12` (4/4; heavy scans keep the default OpenMP environment); `117.3 s` R165 with `check-heavy` (`-j4`: ExportFixtures 14.6 s, ExportHeavyFixtures 40.7 s, TestReplayHeavy 55.6 s, TestCliHeavy 76.5 s); R101 serial ~122 s |
| native replay: deuteron 10 ms; triton 30 ms; alpha 0.14 s; reduced n-alpha 1.7 s; a6 default 2.2 s; triton spin-local 0.36 s; alpha spin-local 1.1 s | peak RSS 9 / 30 / 116 / 319 / 774 / 291 / 425 MB |
| `legacy`: `python -m unittest discover -s tests` (23 tests) | ~31 s on R101 (solver 6 s, job files 20 s) |
| `legacy`: `tests.test_solver` with `FEWBODY_CG_OPENMP=0` | 13 s (6 s with OpenMP) |
| `legacy`: `fewbody-cg triton` / `alpha` / `deuteron` (defaults, with startup) | ≈ 1 s each |
| `legacy`: `fewbody-cg n-alpha` (default, 1600 shapes) | 8.3 s (kernel 5.2 s; 4.1 s with `FEWBODY_CG_NATIVE=1`) |
| `legacy`: `fewbody-cg a6` (default, 4 traps) | 2.9 s (kernel 2.6 s; 2.2 s native) |
| `legacy`: `fewbody-cg a6 --omega0 0.25 0.5 1 2 4 8 --levels 2 --core-shapes 10 --relative-widths 7 --compact-shapes 600` | 20 s (was 63 s) |
| reference-data regeneration (`legacy/scripts/check_examples.py`, 14 CLI runs + comparison) | ~55 s on R101 (deuteron 6 s; charge radii 11 s; a6 38 s) |

Numbers fluctuate by ~15% between runs on this laptop. Gate targets
verify the test-program dependencies before running, which adds ~10 s
to target wall time on the Makefile generator when the tree is already
up to date; `--parallel 12` cuts that to ~2.3 s (the ctest times above
exclude it). The separable kernel
branch is memory-bound (blocking, A=6 valence exchange); the local and
L=1 branches are compute-bound and gain ~1.2–1.3× from the opt-in
native flags. Linux builds default to OpenMP. Re-measure after changes
that alter the suite mix or the kernel and update this table with the
machine and date.
