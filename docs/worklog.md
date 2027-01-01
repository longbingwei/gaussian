# 2027-01-01: R308 Count active code lines without legacy/

- Updated `scripts/count_lines.py` to exclude the repository `legacy/`
  tree from default and explicit scans: pruned `legacy/` during traversal,
  removed legacy production/test/script category rules, and updated the
  docstring and `--by-dir` labels.
- Checked default root count (131 files, 35,440 lines including the shell
  note build script), `count_lines.py cpp scripts` (130 files, 35,341
  lines), and `count_lines.py legacy` (0 files, 0 lines); `py_compile`
  and `git diff --check` clean. Committed locally as R308; no push.

# 2026-12-31: R307 Pack legacy archive snapshot

- Added `legacy/ARCHIVE.md`, `legacy/legacy-archive-2026-12-31.zip` (197
  files, 911 KiB) and `legacy/legacy-archive-2026-12-31.zip.sha256`.
  The zip snapshots the post-R306 `legacy/` tree at source commit `c28cb09`
  and excludes `__pycache__`, `*.pyc`, `.DS_Store`, the zip itself and its
  checksum. Unpacked source files remain in the repository.
- Archive-only commit; `git diff --check` clean. Committed locally as R307;
  no push.

# 2026-12-31: R306 Retire extended backend and legacy C++ surface

- Removed `GAUSSCODE_BUILD_EXTENDED_PHYSICS` and
  `GAUSSCODE_BUILD_LEGACY_CLI`, together with `gausscode_extended`,
  `gausscode_legacy_core`, `gausscode_apps`, the old cgv1/cgv2 apps,
  `ExportNN`/`TestNNProducer`, extended/legacy test registrations,
  `TestDefaultIsolation`, `check-extended`/`check-legacy` and the
  section-filtered legacy test targets. The default build is the only
  build.
- Archived the retired extended backend under `legacy/cpp/extended/`
  (headers, sources, tests, `fixtures/{nn,ppi}`, `ExportNN.cpp`,
  `CheckDefaultIsolation.cmake` and the historical API contract as
  `README.md`). The old cgv1/cgv2 C++ stack remains under `legacy/cpp/`
  as unbuilt provenance, with `legacy/cpp/README.md`.
- Moved the frozen Python UI and legacy runner packages/tests from
  `scripts/` to `legacy/python-tools/` and removed their CMake tests;
  kept `gausscode_report.py`, `fit_h0_3nf.py`, benchmarks and calibration
  scripts active.
- Moved archived manuals `docs/cgv2.md` and `docs/ui.md` to
  `legacy/docs/`, moved the extended API contract to
  `legacy/cpp/extended/README.md`, and updated `docs/README.md`,
  `README.md`, `legacy/README.md`, `docs/manual.md`, `docs/forces.md`,
  `docs/solver.md`, `docs/testing.md`, `docs/codestyle.md`,
  `docs/open-items.md` (O66/O71 closed) and plan status notes.
- Stripped inactive extended/legacy preprocessor blocks from active core
  tests and removed the now-unused helper warning.
- Gates: default build clean; default CTest 25/25 passed; legacy Python
  reference unittest 23/23 passed; `git diff --check` clean. Committed
  locally as R306; paused before the separate archive-zip commit.

# 2026-12-30: R305 Clean up milestone register and plan status

- Registered the previously referenced but missing O72 item in
  `docs/open-items.md` for A=5 L=2 / A=6 L=1/L=2 table-free analytic
  orbital support.
- Tightened O66 and O69 status/details to reflect completed isolation and
  legacy/cpp relocation work (through R298a) and the R301/R302 analytic
  excited-state milestone, removing stale deferred-move wording.
- Added current status summaries to `docs/peel-plan.md` and
  `docs/two-runner-plan.md`, updated the docs index range to O01–O72, and
  refreshed the plan rows in `docs/README.md`.
- Retired the completed cgv1 app split plan by moving
  `docs/cgv1-app-split-plan.md` to `docs/archive/cgv1-app-split-plan.md`;
  updated `docs/archive/README.md`, `docs/README.md`, `docs/forces.md`,
  `docs/open-items.md` and `docs/two-runner-plan.md` references.
- Removed ignored LaTeX intermediate files from `docs/` (`*.aux`,
  `*.fls`, `*.fdb_latexmk`, `*.log`, `*.out`, `*.synctex.gz`); generated
  PDFs were kept.
- Documentation-only cleanup; no solver or script behavior changes.

# 2026-12-30: R304 Commit external-sourced benchmark examples

- Added the remaining externally prepared benchmark examples under
  `examples/benchmarks/`:
  - `6N_L012_HO_Benchmarks.txt` and `6N_L012_HO_CG_code.zip`;
  - `A4_g2_PT1_PT2_Benchmark.txt` and `A4_g2_PT_Benchmark_Code.zip`;
  - `n_alpha_Unitary_Pwave_Benchmark.txt`,
    `n_alpha_Unitary_Pwave_Code.zip` and
    `n_alpha_Unitary_Pwave_Spectra.csv`.
- Documentation/data-only addition; no solver or script changes.
  `git diff --cached --check` clean. Committed locally as R304; no push.

# 2026-12-30: R303 Move external benchmark specifications to examples/benchmarks

- Moved the six previously committed external benchmark specifications
  from `docs/` to `examples/benchmarks/`:
  `4N_L1_HO_Benchmarks.txt`, `CG_3H_4He_PT1_Benchmarks.txt`,
  `n_alpha_HO_Benchmarks.txt`, `SU4_CG_2NF_3NF_Benchmarks.txt`,
  `TetraneutronBenchmark.txt` and `TrineutronBenchmark.txt`. The two
  previously untracked `6N_L012_HO_*` benchmark files were already moved
  to the same directory and remain untracked.
- Updated benchmark document paths in `CMakeLists.txt`,
  `scripts/calibrate_pt1_derivative_pair.py`,
  `scripts/benchmarks/benchmark_4n_l1.py`,
  `scripts/benchmarks/benchmark_n_alpha_ho.py` and
  `scripts/benchmarks/common.py`; updated the documentation index,
  reproduction instructions and `examples/README.md` links.
- Gates: CMake reconfigure and build of `gausscode`/`gausscode-expert`;
  `py_compile` and destination-path assertions for the three path-dependent
  benchmark scripts; `git diff --check` clean; path-dependent benchmark
  tests passed (`BenchmarkPT1` 37.57 s, `Benchmark4NL1` 33.48 s,
  `BenchmarkNalphaHO` 57.09 s; 3/3). No C++ files changed, so no
  clang-format run was required. Committed locally as R303; no push.

# 2026-12-30: R302 Harden NTE branch continuity and coefficient validation

- Addressed the top three R301 audit findings:
  - `retainedHamiltonianSample` accepts an optional continuation seed
    (previous sample's `psi`), selecting the eigenpair by largest overlap
    with that continued eigenvector while still checking the original H0
    reference overlap for intermediate normalization.
  - `EngineAnalytic`'s excited NTE sampler tracks the current Cauchy-circle
    radius/angle, follows one eigenbranch through consecutive samples, and
    at each new rung closure checks the continued branch against a fresh
    branch; energy/psi mismatch rejects the circle as a branch
    discontinuity or monodromy. It also rejects non-real projected Taylor
    coefficients beyond `max(10*projection.error, 100*tolerance*scale)`
    instead of silently taking `.real()`.
  - `taylorScan` catches only `std::runtime_error` sample failures per
    radius; deterministic `std::invalid_argument` errors propagate.
- Tests: `TestTaylor` adds a reference-overlap-tie continuation gate
  (fresh sample ambiguous, continuation seed follows the analytic sheet)
  and an invalid_argument propagation gate; existing excited/branch/
  degenerate, A=3/A=4 engine and CLI tests pass; trial rank 74/179 CLI
  smoke still succeeds (~0.6/4.4 s wall).
- Docs: updated `docs/manual.md`, `docs/forces.md`, `docs/testing.md`.
- Gates: `TestTaylor` and `TestTwoRunnerEngine` pass after the change;
  `check-default` (legacy+extended build) 100/100 including extended and
  legacy tests; `git diff --check` clean. `clang-format` binary remains
  unavailable on this host (manual width/style check only). Committed
  locally as R302; no push.

# 2026-12-30: R301 Analytic A=2..4 excited references via NTE

- Added `RunRequest::levels` (H0 roots reported per case, default 1) and
  `RunRequest::referenceLevel` (0-based perturbation/NTE reference,
  default 0), enforced `levels >= 1` and
  `0 <= referenceLevel < levels`, and added `PerturbativeRow::referenceLevel`.
  `EngineAnalytic` keeps the existing ground PT1 path unchanged for
  `referenceLevel=0`; for `referenceLevel>0` it assembles/sums the full
  retained W1 matrices already built from the analytic W1 terms and runs
  the generic NTE sampler (`retainedHamiltonianSample` with zero W2,
  `taylorScan`) on the selected excited H0 root. H0-only companion rows
  are emitted for `index != referenceLevel`; `stop_at=H0` yields H0-only
  rows for every level and `stop_at=W1` keeps E1/E2 zero. `EngineCluster`
  explicitly rejects nonzero levels/reference (deferred).
- NTE robustness: excited references with an exact/near-degenerate H0 gap
  are rejected explicitly; `retainedComplexBranch` reports an ambiguous
  branch when the two largest reference overlaps tie instead of silently
  switching sheets; `taylorScan` rejects circles whose complex sampler
  fails (branch/radius failure) and falls through to smaller radii. The
  Cauchy radius is scaled from direct reference couplings
  (`Delta/(2|c|)`) so larger retained spaces do not force
  roundoff-dominated radii. Degenerate/branch/radius toys and a full
  H0/W1/W2 excited toy (E1/E2, psi1, bilinear observable, retained-model
  direct-W2 comparison through second order) are in `TestTaylor`.
- Runner/CLI/output plumbing: added `--reference-level`/
  `--reference_level` and `reference_level` job key for easy/expert,
  updated `levels` metadata/validation, explain output, and records
  (`levels=N reference_level=M`). Two-runner CSV appends trailing
  `reference_level` (48 columns; legacy cgv1/cgv2 writer stays 47 via the
  default flag) and compact table prints the level/reference state. Root
  mapping note: `levels` is the number of H0 roots reported per case;
  `reference_level` selects the NTE/PT reference (e.g. `levels=2,
  reference_level=1` reports ground+H0-excited rows with NTE on the
  excited `index=1` reference row).
- Validation and performance: `TestTaylor` excited/full-W2/branch/
  degenerate gates pass; `TestTwoRunnerEngine` A=3 toy (rank 8) gives
  E0=11.994476670, E1=-5.532789048, E2=-0.083023179 MeV versus direct
  spectral/FD (-0.083021945) in ~1-2 ms, with A=4 excited smoke,
  `levels=2,referenceLevel=0` ground parity, stop-level and invalid/
  overflow/cluster rejection; `TestTwoRunnerCli` covers easy/expert
  CSV/table/record/job-key/explain/validation. Trial triton Set-0 CLI
  timings (rank 40/74/135/179) were ~0.8/0.6/2.8/4.0 s wall including H0
  assembly; full large retained spaces still need truncation/response-
  space assessment. Committed ground golden rows remain unchanged.
- Docs: updated `docs/manual.md`, `docs/forces.md`, `docs/testing.md`,
  `docs/solver.md`, `docs/open-items.md` (O69 active milestone, deferred
  cluster/O72/state-export items) and `README.md`.
- Gates: `check-default` (legacy+extended build) 100/100 including
  TestTaylor extended, TestTwoRunnerEngine/Cli/Golden, legacy Cgv2 and
  target suites; `git diff --check` clean. `clang-format` binary is not
  installed on this host (no dry-run possible; changed C++ checked
  manually for style/width). Committed locally as R301; no push.

# 2026-12-30: R300 Record O71 extended-backend retention decision

- Added O71 to `docs/open-items.md`: parked evaluation of
  `gausscode_extended` retention/repurposing after O67 Coulomb and O66 legacy
  deletion, including its stable API/extended tests and `extended-api.md`
  contract; updated the open-items range in `docs/README.md` to O01–O71.
- Documentation-only change; no code or test behavior changes.

# 2026-12-29: R299 Update fit_h0_3nf.py to Set-0 expert path

- Updated `scripts/fit_h0_3nf.py` from the legacy cgv2 CLI to the default
  Set-0 `gausscode-expert solve` path. It parses the Set-0 inventory
  `NNCommon` H0 `strength`/`range_fm` into `--pair-h0`, keeps the
  `kappa = 4/R_H0^2` default and bisection, and passes
  `--term 3,KAPPA,STRENGTH --stop-at H0 --omega0 TRAP`; an explicit
  `--pair-h0` override is supported. Added `--pair-h0` argv normalization
  for Python 3.9 negative-leading values.
- Updated `scripts/tests/test_fit_h0_3nf.py` to fake
  `gausscode-expert solve`; moved `TestFitH03nf` out of the legacy CMake
  block to the default `shared;fast;cli` suite. Updated `docs/manual.md`,
  `docs/cgv2.md`, `docs/testing.md`, `README.md` and O66/O48/O54 path
  notes.
- Also applied the R298/R298a audit doc fixes: `legacy/cpp/cgv2/README.md`
  relative links, removed stale `cgv2/` from `docs/build_note.sh` and
  `docs/codestyle.md`, corrected O66's source count and paths.
- Gates: real Set-0 refit on `set0.inv` + `triton.txt` fitted
  `12.1012896718457 MeV` at `e0 = -8.48179999957392 MeV`; fake-binary
  test 3/3; default-only CTest 24/24; extended-only CTest 30/30;
  legacy+extended `check-default` 100/100; `check-legacy` 69/69;
  `docs/build_note.sh` label check OK; `py_compile` and
  `git diff --check` clean.
- Committed locally as R299; no push.

# 2026-12-28: R298a Move legacy C++ stack under legacy/cpp

- Moved the native legacy C++ tree under `legacy/cpp/`:
  - `gausscode_legacy_core` and `gausscode_apps` sources to
    `legacy/cpp/src/`;
  - legacy app entry points (`GausscodeCgv1/Basis/Svm/Direct/Legacy/Cgv2`)
    to `legacy/cpp/app/`;
  - legacy-only test sources/helpers (`TestCli`, Set 0/1/2, inventory,
    SVM/cluster/target-forces tests, `TestSections.h`,
    `ForceSetExampleHelpers.h`, `SetInventoryHelpers.h`) to
    `legacy/cpp/tests/`;
  - `cgv2/` to `legacy/cpp/cgv2/`.
- Updated `CMakeLists.txt` source paths, `gausscode_add_legacy_test_executable`
  (default `legacy/cpp/tests` plus `SOURCE` override for dual-mode
  `TestExplicitSector`), and added `cpp/tests` to legacy test include paths
  for shared `TestHarness.h`. Added a private `cpp/src` include for
  `legacy/cpp/src/SvmSpec.cpp` to find extended-internal `SvmInternal.h`.
- Preserved output paths: `build/legacy/gausscode` and
  `build/cgv2/gausscode-cgv2` (explicit `RUNTIME_OUTPUT_DIRECTORY` on
  `gausscode-cgv2`).
- Updated path docs (`AGENTS.md`, `README.md`, `docs/testing.md`,
  `docs/solver.md`, `docs/forces.md`, `docs/manual.md`,
  `docs/two-runner-plan.md`, `docs/cgv2.md`, `docs/codestyle.md`, O66 and
  `docs/CG_FewBody.tex`); `docs/build_note.sh` label check OK and both
  notes rebuilt.
- Gates: default-only build + CTest 23/23, extended-only build + CTest
  29/29, legacy+extended build, `check-default` 100/100, `check-legacy`
  70/70, GCC/OpenMP-off portability build, `git diff --check` clean.
  Python scripts were intentionally left in place.
- Committed locally as R298a; no push.

# 2026-12-28: R298 Split legacy header include root

- Moved legacy-only headers out of `cpp/inc-extended/gausscode/` into
  `legacy/cpp/inc/gausscode/`: `ForceSetMaterialize.h`,
  `GausscodeInternal.h`, `OperatorInventory.h`, `PerturbativeSector.h`,
  `PpiProduction.h`, `ResponseSvmSpec.h`, `SvmCli.h`, `SvmSpec.h`; also
  moved `cpp/inc/gausscode/GausscodeMain.h` there. Stable extended headers
  remain under `cpp/inc-extended/gausscode/`.
- Added `legacy/cpp/inc` as a PUBLIC include directory on
  `gausscode_legacy_core`; default and extended include roots are
  unchanged. Split `cmake/CheckDefaultIsolation.cmake` into extended and
  legacy header lists, added `GausscodeMain.h` to the forbidden-header
  gate, and verified legacy headers are absent from default/extended roots.
- Added `legacy/cpp` to the `docs/build_note.sh` label-check search paths;
  updated header path references in `AGENTS.md`, `README.md`,
  `docs/extended-api.md`, `docs/testing.md`, `docs/two-runner-plan.md`,
  `docs/solver.md`, `docs/README.md` and `docs/CG_FewBody.tex`.
- Gates: default-only build + CTest 23/23, extended-only build + CTest
  29/29, legacy+extended build, targeted legacy/dual-mode/cgv2/isolation
  tests 9/9, `docs/build_note.sh` label check OK and both notes rebuilt,
  `git diff --check` clean.
- Committed locally as R298; no push.

# 2026-12-28: R297d Make 4N L=1 benchmark self-contained

- Replaced the external `4N_L1_HO_CG_code.zip` execution in
  `scripts/benchmarks/benchmark_4n_l1.py` with the vendored deterministic
  basis generator and C++ matrix kernel
  (`scripts/benchmarks/4n_l1_matrix.cpp`). The script reads the 288
  expected rows from `docs/4N_L1_HO_Benchmarks.txt`, regenerates all
  three force-model groups, checks row keys, ranks, energies at 1e-6 MeV,
  and the exact matched-trap identities at 1e-5 MeV. The kernel compiles
  into a temporary directory; no external archive or environment variable
  is needed. Missing Python dependencies still return skip code 77.
- Updated `README.md`, `docs/testing.md` and the reproduction note in
  `docs/4N_L1_HO_Benchmarks.txt`; removed the archive requirement.
- Gates: `Benchmark4NL1` passed standalone (36.65 s) and full
  `check-benchmarks` passed 6/6 in 191.9 s without
  `GAUSSCODE_4N_L1_ARCHIVE`; `check-default` passed on the legacy+extended
  build (100 tests); `py_compile`, clang-format dry-run on the new C++
  helper and `git diff --check` clean.

# 2026-12-28: R297c Document gate preference and extended API header split

- Corrected `docs/extended-api.md` so `SvmSpec.h` and
  `ResponseSvmSpec.h` are classified as legacy-only SVM adapters requiring
  `gausscode_legacy_core` (implemented by `SvmSpec.cpp` /
  `ResponseShapeSvm.cpp`), and narrowed the stability rule to the
  non-legacy extended surface.
- Recorded the validation-gate preference in `AGENTS.md`,
  `docs/codestyle.md` and `docs/testing.md`: use `check-default` for
  routine validation, add targeted `check-extended`/`check-legacy` checks
  only when those surfaces are touched, and reserve `check-all` for full
  landing/reference/example validation when genuinely required.
- Documentation-only change; `git diff --check` clean.

# 2026-12-28: R297b Close Milestone B (test split, API contract, gates)

- Split the mixed analytic/table tests without moving whole files:
  `TestPerturbation` and `TestTaylor` now guard their extended includes,
  helpers and table/EFT sections behind
  `GAUSSCODE_BUILD_EXTENDED_PHYSICS`; the same test names compile as
  core-only default tests when extended is OFF and as extended tests when
  it is ON. Default-only keeps the analytic perturbation-core/Taylor
  coverage; extended builds run the table/EFT cases.
- Rebaselined `docs/two-runner-plan.md` (target/layer map and explicit
  default/extended/legacy allowlist), and added `docs/extended-api.md` as
  the extended include-root and public/legacy-shared header contract.
  Documented `TestPerturbation`/`TestTaylor` split and `check-extended`/
  `check-legacy`; indexed the saved peel plan (`docs/peel-plan.md`) and
  extended API contract in `docs/README.md`; updated O66 progress.
- Added `check-extended`/`check-legacy` CMake targets and labels:
  extended tests are labelled `extended` (including `TestNNProducer` when
  configured); legacy tests, section-filtered tests, cgv2 tests and legacy
  Python tests are labelled `legacy`. `TestExtendedBackend` now also
  includes `TableKernels.h`/`ExplicitSpinTable.h` as contract headers.
- Gates: default-only build + CTest 23/23, extended-only build + CTest
  29/29, `check-extended` 9/9, `check-legacy` 69/69, full legacy+extended
  CTest `-LE "heavy|benchmark"` 100/100, GCC/OpenMP-off portability build,
  clang-format dry-run and `git diff --check` clean.
- Committed locally as R297b; no push.

# 2026-12-28: R297a Fix R297 audit medium findings

- Moved the remaining extended-dependent legacy/SVM CLI headers
  (`GausscodeInternal.h`, `OperatorInventory.h`, `PerturbativeSector.h`,
  `ForceSetMaterialize.h`, `PpiProduction.h`, `SvmCli.h`) to
  `cpp/inc-extended/gausscode/` and normalized their includes to the
  `gausscode/` spelling. The core public include root (`cpp/inc/gausscode`)
  now contains no header that includes extended/table/EFT/SVM headers.
- Extended `TestDefaultIsolation` (`cmake/CheckDefaultIsolation.cmake`) to
  require those headers under `cpp/inc-extended` and to scan every public
  header in `cpp/inc/gausscode` for forbidden extended/table/EFT/SVM
  includes; added the new moved headers to the default-source include
  blocklist.
- Added a SU(4) `n-alpha`/`a6` `--nn-table` CLI parity test in
  `TestCluster` (`solves` section) that exercises
  `GausscodeDirectHandler` table extras and SU(4) alpha-ground overrides,
  checks CSV relative energies against `SolveExtras` references, verifies
  the table shift, and checks the `+nn` display label.
- Updated `AGENTS.md`, `README.md`, `docs/solver.md`, `docs/testing.md`,
  `docs/open-items.md` (O66) and the `CG_FewBody.tex` file-map path.
- Gates: targeted CTest 7/7 (`TestDefaultIsolation`,
  `TestExtendedBackend`, `TestClusterCli`, `TestClusterSolves`,
  `TestTwoRunnerEngine`, `TestCli`, `ExportFixtures`), full
  legacy+extended CTest `-LE "heavy|benchmark"` 100/100, default-only
  build + CTest 21/21, extended-only build + `TestDefaultIsolation`,
  clean GCC/OpenMP-off portability build, `docs/build_note.sh` label check
  and PDF builds, clang-format dry-run and `git diff --check` clean.
- Committed locally as R297a; no push.

# 2026-12-28: R297 Move table/EFT/SVM headers, kernels and tests to extended

- Physically moved the table/EFT headers (`Momentum.h`, `TablePotential.h`,
  `EftOperators.h`, `ExplicitMomentum.h`, `ExplicitTensor.h`, `DWave.h`)
  and the SVM headers (`Svm.h`, `ResponseSvm.h`, `SvmSpec.h`,
  `ResponseSvmSpec.h`) to `cpp/inc-extended/gausscode/` (same
  `gausscode/` include spelling), and moved `Momentum.cpp`,
  `EftOperators.cpp`, `ExplicitMomentum.cpp`, `ExplicitTensor.cpp`,
  `DWave.cpp` and `TablePotential.cpp` into `gausscode_extended`.
  `TablePotential.cpp` left `gausscode_legacy_core`.
- Extracted table kernels from mixed core files: `SpinLocalTable.cpp`
  (`momentumSpinLocalPotential`), `ClusterSpinTable.cpp`
  (`clusterNNTableTerms`, `buildClusterPairWavePotential`),
  `ExplicitSpinTable.h/.cpp` (the `TablePotentialSet` overload of
  `explicitSectorStates`), and `TableKernels.h` declarations.
  Exposed the shared `clusterKetBuffersCached` helper from `ClusterSpin.h`.
  Core `ExplicitSpin.h`, `ClusterSpin.h`, `SpinLocal.h` and `Solver.cpp`
  are now analytic-only with no transitive table headers.
- Core seam cleanup: `SolveExtras` uses `extraPotentials[0..1]` plus a
  dedicated `clusterOrbitalPotential` field instead of overloaded index
  2; `estimateMemory` takes an explicit extra-operator count (S+P table
  matrices counted for the n-alpha `both` channel); removed the unused
  `physConst` parameter from `explicitSectorTablePotential` and leftover
  `<map>`/`<mutex>` includes in `SvmInternal.cpp`.
- Moved `TestDWave`, `TestEftOperators`, `TestMomentum`,
  `TestExplicitTensor`, `TestPerturbation`, `TestTaylor` and
  `TestExplicitMomentum` out of the default test list into the
  `gausscode_extended` test suite (`gausscode_add_extended_test`, also
  used for `TestNNProducer` when fdv2 is configured); `TestTwoRunnerEngine`
  guards its table/EFT parity blocks behind `GAUSSCODE_BUILD_EXTENDED_PHYSICS`
  and links extended when enabled. Added `TestDefaultIsolation`
  (`cmake/CheckDefaultIsolation.cmake`) asserting moved headers live only
  under `cpp/inc-extended`, default sources never include extended/table/
  EFT/SVM headers, and the core archive plus `gausscode`/`gausscode-expert`
  contain no forbidden symbols.
- Audit follow-ups folded in: expanded `TestExtendedBackend` with SU(4)
  alpha-grounds/A=5/6 direct table-extra checks and cluster L=2 SVM
  `tableForce` coverage, added nonzero table-shift assertions for the
  spin-local cluster SVM seam, restored a table-carrying direct solve
  check in `TestSvm`, and documented the A=3/4 `explicitReferenceSvm`
  `tableForce` rejection.
- Updated `CMakeLists.txt`, `README.md`, `AGENTS.md`, `docs/solver.md`,
  `docs/testing.md`, `docs/forces.md` and `docs/open-items.md` (O66).
- Gates: full legacy+extended CTest `-LE "heavy|benchmark"` 100/100,
  `-L heavy` 4/4 (160 s), legacy Python unittest 23/23, reference-data
  check OK, default-only build and CTest 21/21, extended-only build and
  CTest 29/29, GCC/OpenMP-off portability build plus `TestDefaultIsolation`,
  clang-format dry-run and `git diff --check` clean.
- Committed locally as R297; no push.

# 2026-12-28: R296b Make core Interaction/Solver table-free via SolveExtras

- Removed `Interaction::nn`/`nnTable` and the `Momentum.h` include from
  `Interaction.h`; core `Solver.cpp` no longer includes table headers or
  branches on table fields. `SolveExtras` now carries
  `extraPotentials[0..2]` (L=0/L=1 and the coupled cluster-orbital L2
  block at index 2) plus `alphaGroundsOverride`; `buildProblem`,
  `spinProblem`, `clusterSpinProblem`, `clusterOrbitalProblem`,
  `solveNucleus`, `solveNalpha`, `solveA6`, `solveClusterOrbital`,
  `clusterSpinReferenceStates` and `clusterOrbitalReferenceStates` apply
  the generic matrices, and `estimateMemory` takes an extra-potential
  flag.
- Added extended `TableForce` loader/digest helpers (content digest and
  path/file-digest cache preserving same-size/mtime invalidation) and
  `TableSolver` table-potential assembly: `su4TablePotential`,
  `spinLocalTablePotential`, `clusterTablePotential`,
  `clusterOrbitalTablePotential`, `explicitSectorTablePotential` and
  `tableAlphaGrounds` (spin-local explicit-sector and SU(4) alpha
  references). Added both sources to `gausscode_extended` and expanded
  `TestExtendedBackend` with table handle/digest, `SolveExtras` and
  spin-local cluster SVM table smoke coverage.
- Moved SVM table input to `SvmOptions::tableForce`; spatial,
  spin-local cluster and coupled L=0/L=2 reference SVM paths propagate it
  through `SolveExtras`, `spatialCandidateRows` accepts optional
  `SvmOptions`, and `svmOptionsHash` retains table-content checkpoint
  invalidation. Updated `SvmCli` table loading and removed fixture
  `force.nn` guards.
- Updated legacy direct/perturbative paths: `GausscodeMain` loads
  `TableForce` and `GausscodeDirectHandler` supplies table extras/alpha
  overrides for SU(4), spin-local, cluster S/P, A=6 and D/SD orbital
  solves; `PerturbativeSector` drops `spec.force.nn` fallbacks in favor
  of `spec.tables`/`tableW1` and passes orbital table extras through
  `SolveExtras`; `ForceSetMaterialize`/`SectorAdapter` and cgv2 tests
  drop the obsolete base-force NN-table rejection. Adapted default and
  legacy tests to `TableForce`/`SolveExtras`; table/EFT source/header/
  test relocation remains R297.
- Updated `README.md`, `CMakeLists.txt`, `docs/solver.md`,
  `docs/testing.md`, `docs/forces.md`, `docs/cgv2.md` and
  `docs/open-items.md` (O66).
- Gates: full legacy+extended CTest `-LE "heavy|benchmark"` 99/99,
  `-L heavy` 4/4 (136 s), legacy Python unittest 23/23, reference-data
  check OK, default-only build, extended-only build and
  `TestExtendedBackend`, GCC/OpenMP-off portability build, clang-format
  dry-run and `git diff --check` clean.
- Committed locally as R296b; no push.

# 2026-12-28: R296a Add table-force/solver-extras interface seam

- Extracted `ForceSetId` into `ForceSetId.h`; `Cli.h` no longer includes
  `OperatorInventory.h` (legacy `SvmCli.cpp` now includes the inventory
  header explicitly).
- Added extended `TableForce` under
  `cpp/inc-extended/gausscode/extended/TableForce.h` and added that
  include directory to `gausscode_extended`; `SvmOptions` now carries a
  forward-declared `tableForce` handle (callers unchanged yet).
- Added core `SolveExtras` (`extraPotential`, `alphaGroundsOverride`)
  and trailing default-empty parameters on `solveNucleus`, `solveNalpha`,
  `solveA6`, `solveClusterOrbital`, `clusterSpinReferenceStates`,
  `clusterOrbitalReferenceStates`; added the generic `extraPotential`
  parameter to the three `explicitSectorStates` overloads and applied it
  after the table/analytic primitive assembly (default nullptr leaves
  behavior unchanged).
- Gates: legacy+extended build, targeted CTest 7/7 (two-runner engine/
  CLI/golden, explicit momentum, job schema, response SVM, SVM core),
  default-only build, clang-format dry-run and `git diff --check` clean.
- Committed locally as R296a; no push.

# 2026-12-28: R295 Split SVM headers and correct extended scope wording

- Split the reusable SVM headers from the legacy PerturbativeSector
  adapters: `Svm.h` and `ResponseSvm.h` no longer include
  `PerturbativeSector.h`; the spec/table-driven overloads moved to new
  `SvmSpec.h`/`ResponseSvmSpec.h`. Updated `SvmSpec.cpp`,
  `ResponseShapeSvm.cpp`, `SvmCli.cpp`, `GausscodeLegacyHandler.cpp`,
  `GausscodeMain.cpp` and the SVM/perturbative tests.
- Expanded `TestExtendedBackend` with a response-view selection smoke
  (2-state retained space, unit source, expected E2Iter = -1).
- Corrected CMake/README/docs wording: `gausscode_extended` currently
  contains only the SVM sources; table/EFT isolation follows in the
  next split. This addresses the R294 audit overclaim; default binaries
  still contain table machinery until that split.
- Gates: targeted CTest 16/16 (`TestExtendedBackend`, `TestTwoRunner*`,
  `TestSvm*`, `TestResponseSvm`, `TestProductionBasis`), after-format
  rebuild/tests 3/3, extended-only build/`TestExtendedBackend` pass,
  clang-format dry-run and `git diff --check` clean.
- Committed locally as R295; no push.

# 2026-12-28: R294 Move SVM to extended backend and remove default SVM surface

- Added `GAUSSCODE_BUILD_EXTENDED_PHYSICS` (default OFF; implied by
  `GAUSSCODE_BUILD_LEGACY_CLI=ON`) and the leaf `gausscode_extended`
  static library holding `Svm.cpp`, `ResponseSvm.cpp` and
  `SvmInternal.cpp`; removed them from `gausscode_core`, linked
  `gausscode_legacy_core` against extended, and moved generic
  `concatBasis` out of `Svm.h/.cpp` into core `Basis.h`/`Basis.cpp`
  (the unused `BasisService.cpp` SVM include was removed).
- Removed SVM from the default two-runner API/engine/metadata surface:
  deleted `ReferenceSvmRunOptions`/`ResponseSvmRunOptions`/
  `ReferenceSvmDiagnostic` and `RunRequest`/`RunResult` SVM fields, the
  `EngineCapabilities` SVM fields, `EngineAnalytic` SVM execution,
  `EngineCluster` SVM rejections, `RunnerMetadata` SVM flags/job keys,
  and `RunnerServices` SVM parsing/capability helpers. Default records
  keep inert `reference_svm=off response_svm=off` tokens and CSV/table
  columns remain `off`/`0` (output-schema decision deferred).
- Tests: `TestTwoRunnerEngine`/`TestTwoRunnerCli` now verify SVM flags
  and job keys are rejected and capability lines omit SVM; obsolete
  default-runner SVM scenarios were removed. Legacy SVM coverage stays
  in `TestSvm`, `TestResponseSvm`, `TestSvmApp`, `TestProductionBasis`,
  `TestCli` and cgv2 tests. Added `TestExtendedBackend`
  (`shared;fast;extended`) when extended is ON, including the new
  extended-only build configuration.
- Updated `README.md`, `docs/manual.md`, `docs/forces.md`,
  `docs/testing.md`, `docs/two-runner-plan.md`, `docs/open-items.md`
  (O66/O68) and `examples/force-sets/README.md`.
- Gates: full legacy+extended CTest `-LE "heavy|benchmark"` 99/99
  (744.4 s serial), `-L heavy` 4/4 (163.4 s), reference-data check OK
  (82.0 s, all deltas 0); default-only build with two-runner tests pass
  (legacy/extended OFF) and extended-only build/`TestExtendedBackend`
  pass; GCC
  OpenMP-off portability build passes; clang-format dry-run and
  `git diff --check` clean.
- Committed locally as R294; no push.

# 2026-12-28: R293 Optional docs benchmark CTest suite

- Added the opt-in `GAUSSCODE_BUILD_BENCHMARK_TESTS` CMake option
  (default OFF) registering six `Benchmark*` tests labelled
  `benchmark;slow` and the `check-benchmarks` target (builds the runner
  binaries, then runs `ctest -L benchmark` serially). The benchmark
  tests keep the default OpenMP environment and are excluded from
  `check-fast`/`check-default`/`check-heavy`/`check-all` via the gate
  label filters.
- Added `scripts/benchmarks/common.py` plus
  `benchmark_trineutron.py`, `benchmark_tetraneutron.py`,
  `benchmark_su4_finite_a.py`, `benchmark_n_alpha_ho.py` and
  `benchmark_4n_l1.py`; `BenchmarkPT1` reuses the existing
  `scripts/calibrate_pt1_derivative_pair.py`. Scripts generate their
  fixtures/results in temporary directories and check the committed
  `docs/` benchmark tables/tolerances.
- `BenchmarkNalphaHO` is registered only when
  `GAUSSCODE_BUILD_LEGACY_CLI=ON` and NumPy/SciPy/threadpoolctl are
  available (it builds the documented bases via the frozen Python
  reference and runs `build/legacy/gausscode`). `Benchmark4NL1` takes
  the external companion archive via `GAUSSCODE_4N_L1_ARCHIVE` or
  `--archive` and exits 77 (CTest skipped) when it is absent.
- Updated `docs/testing.md` and `README.md` with the option, test list,
  commands and measured timings. Also committed the pending docs-only
  O66 deferral and prior benchmark-revalidation worklog notes with this
  code change.
- Gates: reconfigured the legacy build with
  `-DGAUSSCODE_BUILD_BENCHMARK_TESTS=ON`; `ctest -N -L benchmark`
  listed 6 tests and all six passed individually via `ctest` (PT1
  33.8 s, trineutron 6.4 s, SU(4) finite-a 4.7 s, tetraneutron 54.3 s,
  n-alpha HO 49.7 s, 4N L=1 38.8 s); the `check-benchmarks` target then
  built the binaries and passed 6/6 in 198.9 s; the 4N L=1 skip path was
  verified (0.1 s); a default-only configure with the option ON skipped
  n-alpha and registered 5 benchmark tests while keeping 28 default
  gate entries; `py_compile` and `git diff --check` clean.
- Committed locally as R293; no push.

# 2026-12-28: Revalidate all docs benchmark specifications

- Re-ran all six benchmark specifications in `docs/` against the current
  tree (no numerical changes):
  - `CG_3H_4He_PT1_Benchmarks.txt`: `scripts/calibrate_pt1_derivative_pair.py`
    passed (`calibration OK`; max relative deviation 7.45e-11 for A=3 and
    1.52e-11 for A=4 vs 1e-8 gate).
  - `4N_L1_HO_Benchmarks.txt`: extracted the companion
    `4N_L1_HO_CG_code.zip`; ran all three model groups (`local`,
    `separable`, `range_matched_3NF`, `harder_3NF`), `validate.py` and
    `verify_matched.py` all passed. Compared all 288 generated rows with
    the committed CSV: max absolute deltas E3 4.9e-10, E4_0 4.2e-9,
    E4_1 9.6e-9, E4_2 1.7e-8 and E4_0-E3 9.5e-10 MeV (CSV rounding).
  - `n_alpha_HO_Benchmarks.txt`: rebuilt the documented 1600-shape
    separable basis (alpha 620, core 28, relative 28x26, deformed 8x9,
    compact 800 seed 991) with `mN=938.91799983344`: free alpha
    `-28.840034143842` vs `-28.840034144` MeV (delta 1.6e-10); primary
    32-trap S/P max abs E5 delta 1.04e-9 MeV and max relative delta
    8.98e-10 MeV; appendix D 192 radial rows max relative delta
    2.28e-8 MeV; appendix F nested 772/1180/1600 bases max deltas
    3.34e-9/1.60e-9/1.04e-9 MeV.
  - `TetraneutronBenchmark.txt`: using the R249 recipe (Set-2-like
    separable H0 via expert runner, `mN=938.91799983344`,
    `overlap_tolerance=1e-12`), reproduced all documented R249 trap
    points: x=1 `974.570223` MeV (`-0.032 keV`), x=.98..0.25 all within
    `-0.016..-0.035 keV`, x=.1 1280-shape `+0.083 keV`, x=.02 1920-shape
    `+5.881 keV`, x=.01 1280-shape `+7.104 keV`, x=.005 1280-shape
    `+10.247 keV`; weak traps x=.002..0.0001 with the 1920-shape basis
    remain variationally high by `+78..+665 keV` (archived benchmark
    uses 4023/6023 shapes; no code discrepancy indicated).
  - `SU4_CG_2NF_3NF_Benchmarks.txt`: 320-shape alpha finite-a cases via
    the default `gausscode` core runner: harder `-30.100800265` vs
    `-30.100820276` (+20.0 keV), zero-3NF control `-35.508104240` vs
    `-35.508110170` (+5.9 keV), range matched `-37.417399120` vs
    `-37.417407784` (+8.7 keV), matching R246.
  - `TrineutronBenchmark.txt`: committed 320/640 L=1 bases with
    separable pair: x=.02 `9.396118354/9.390001140` vs `9.379206842`
    and x=.01 `4.670005255/4.669523554` vs `4.659993088`, matching
    R225/R246. A broader 640-shape sweep reproduces the documented
    trend and shows basis-limited positive shifts at very strong/weak
    traps.
- Regenerated temporary benchmark fixtures/results outside the
  repository; no tracked source or data changes. Documentation-only
  worklog update, uncommitted per policy.

# 2026-12-28: Defer native legacy subtree move (O66)

- Decided to leave the R292 directory structure in place for now and
  record the physical cleanup in O66 (`docs/open-items.md`): later move
  the native legacy C++ stack (old CLIs, legacy-only core sources/headers
  and C++ tests, and `cgv2/`) into `legacy/cpp/` with full header
  isolation, while keeping legacy Python tooling and `examples/` in
  place. Detailed scope and estimate are in O66.
- Documentation-only uncommitted update; no code changes or push.

# 2026-12-28: R292 decouple default CLI and core from legacy cgv1/cgv2

- `CMakeLists.txt`: added `GAUSSCODE_BUILD_LEGACY_CLI` (default OFF).
  The default build now produces only the Set-0 two-runner stack
  (`gausscode`, `gausscode-expert`), `gausscode_runner` and the default
  numerical core/tests. `gausscode_legacy_core` (ForceSetMaterialize,
  OperatorInventory, PerturbativeSector, PpiProduction, ResponseShapeSvm,
  SvmSpec, TablePotential), `gausscode_apps`, `cgv2/`, the old CLIs,
  cgv2 tests and legacy tests are built only with the option ON.
- Promoted the high-level two-runner to the default `gausscode` binary:
  renamed the temporary runner source to `cpp/app/Gausscode.cpp` (program
  name `gausscode`; `gausscode-easy` target removed) and the old cgv1
  facade to `cpp/app/GausscodeCgv1.cpp` (target `gausscode-cgv1`,
  installed as `build/legacy/gausscode`, keeping its historical program
  name for legacy diagnostics/tests). `gausscode-expert` is unchanged.
- Default `gausscode_core` no longer compiles the legacy driver sources;
  `EftOperators.cpp` remains in the default core because retained core
  physics tests (EFT/OPE, perturbation, momentum/tensor, SVM core) use it
  directly, while the new runner runtime does not call it. Advanced W1
  and SVM decoupling was intentionally not started yet (deferred).
- `cgv2/CMakeLists.txt`: only added in legacy builds; `cgv2_force_sets`
  links `gausscode_legacy_core` + `gausscode_core`; TestCgv2Cli compares
  against `gausscode-cgv1`.
- Default tests: 28 non-heavy + 2 heavy entries (core physics tests,
  `TestTwoRunnerEngine`, `TestTwoRunnerCli`, `TestTwoRunnerGolden`,
  `TestGausscodeReport`). Legacy-only tests include old CLI app tests,
  Set-1/Set-2/force-set CLI/example tests, monolithic section tests,
  cgv2 tests and Python UI/runner/fit tests. TestTwoRunnerEngine/Golden
  legacy-oracle comparisons and TestTwoRunnerGolden zero-contact
  regeneration are under `GAUSSCODE_BUILD_LEGACY_CLI`; the default
  golden test compares engine rows to committed golden rows, and
  TestTwoRunnerCli's old gausscode-basis parity check is legacy-only.
  TestExplicitSector keeps fixture checks default and guards its old CLI
  dispatch/record checks. `TestTwoRunner*` labels include `set0`;
  `check-set0` remains available in both builds.
- Updated `scripts/gausscode_ui/deps.py` (legacy cgv1 default
  `build/legacy/gausscode`, legacy build hints) and
  `scripts/gausscode_run.py` (legacy default binary/preflight); all
  Python `TestGausscodeRun`/`TestGausscodeUi`/`TestFitH03nf` tests are
  legacy-only.
- Docs/examples updated for the default/legacy split: `README.md`,
  `docs/manual.md`, `docs/forces.md`, `docs/testing.md`,
  `docs/open-items.md` (O59 closed; O66 opt-in gating recorded; O60
  legacy-only), `docs/two-runner-plan.md`, `docs/cgv2.md`, `docs/ui.md`,
  `docs/solver.md`, `docs/README.md`, and `examples/{README.md,
  force-sets/README.md,jobs/README.md}`. Historical worklog entries are
  unchanged.
- Checks: default build CTest 28/28 (`-LE heavy`) + 2/2 heavy; legacy
  build CTest 96/96 (`-LE heavy`) including changed TestTwoRunner*,
  TestExplicitSector, TestCli, TestJobFile, TestBasisCli/Cli apps,
  cgv2 CLI and Python UI/run/fit tests; legacy Python suite 23/23 OK
  (46.7 s) and reference-data check OK (50.0 s, all deltas 0); GCC/
  OpenMP-off portability build
  (`g++-mp-15 -DGAUSSCODE_OPENMP=OFF -DGAUSSCODE_BUILD_LEGACY_CLI=OFF`)
  passed; `clang-format --dry-run -Werror` on changed C++ files,
  `git diff --check` and Markdown relative-link check (0 missing) clean.
  Committed locally as R292; no push.

# 2026-12-28: R291 Commit benchmark tables

- Added the two benchmark tables `docs/4N_L1_HO_Benchmarks.txt`
  (A=4 trapped L=1) and `docs/n_alpha_HO_Benchmarks.txt` (A=5
  neutron-alpha intrinsic trap) to version control.
- Documentation/data-only; committed locally, no push.

# 2026-12-28: R290 Register priority directives and R288 audit residuals

- `docs/open-items.md`: registered the top-priority O67 Coulomb and O69
  excited-level directives, refreshed the O67 status/details, and added
  O70 for the residual R284–R288 cluster pair-map/audit follow-ups.
- `docs/README.md`: updated the open-items index range to O01–O70.
- Documentation-only; committed locally, no push.

# 2026-12-28: R289 Theory note engine coverage and TOC

- `docs/CG_FewBody.tex`: added `\tableofcontents` after the abstract and
  documented the urgent/medium engine-scan gaps: analytic radial
  integrals (`DWave.cpp`); normalization policy (raw vs normalized
  primitives, explicit `3/(4\pi)` vs raw `1`, invalid `3/(2\pi)`, `F_R`
  conversion, pair-image map); explicit A=3/4 shape scales and
  spin-local matrix elements (`ExplicitSpin.cpp`, `SpinLocal.cpp`);
  A=5/6 cluster pair/transition blocks and assembly (`Cluster.cpp`,
  `ClusterSpin.cpp`); explicit linear/quadratic momentum-table kernels
  and general angular/cross-form construction (`ExplicitTensor.cpp`,
  `ExplicitMomentum.cpp`); production PPI400 and operator-inventory
  mapping (`PpiProduction.cpp`, `OperatorInventory.cpp`); SVM subspace
  objective, observable convergence and response-shape selection
  (`Svm.cpp`, `ResponseShapeSvm.cpp`).
- Follow-up engine scan added the remaining high/medium gaps:
  A=6 primitive scale `F = det(2B)^(3/4)` and diagonal floor; explicit
  A=3/4 sector H0 assembly and `twoMT` proton/neutron Wigner--Eckart
  combination; A=5/6 cluster L=0/L=2 (D/SD) matrix, Stage A/B assembly
  and D-wave probability; explicit spin-isospin space construction and
  isospin convention; native basis generation and cluster pair sources;
  EFT OPE quadrature/contact-table construction; thick-restart Lanczos
  and retained residual split; Stage A perturbative driver/stop levels;
  ground-state certification, generalized perturbation, response-SVM
  details and table pieces/coverage.
- Second engine-scan pass added remaining physics: OPE closed-form
  l=0 projection; spin-independent scalar partial-wave decomposition
  into allowed (s,j,t) channels; A=5/6 cluster spin-local H0 formula;
  explicit A=3/4 L=1/L=2 matrix moments and one-body insertion;
  A=2 radial retained solve; A=6 trap-matched alpha reference widths;
  source-split sum rule and Stage B D-wave probability. Corrected the
  SU(4)-study inventory bullet (optional many-body terms), defined the
  projector `J_*` blocks and prefactor, and clarified cluster many-body
  L=0 support and A=6 floor usage.
- `docs/build_note.sh`: compile each note until cross-references
  stabilize (up to 4 passes) so TOC page references converge; label
  check passes; `CG_FewBody.pdf` 49 pages, `physics.pdf` 8 pages.
- Kept the note additions free of source paths, function names and
  code-field names: the LaTeX notes state the mathematics, while code
  comments cite equation labels. Removed the temporary section-label
  code-comment references.
  Recorded the cluster D/SD limitation explicitly: scalar many-body
  terms act only in the L=0 cluster block; the L=2 diagonal many-body
  contribution remains missing from the cluster orbital/Stage B code.
  Validation: native `gausscode` build and `docs/build_note.sh` pass;
  `git diff --check` clean. Committed locally as R289; no push.

# 2026-12-27: R288 Cluster pair-map validation hardening and guard coverage

- Audit follow-up to R286: restored independent validation for the
  rebaselined A=5/A=6 spin, table and L=2/SD paths without changing the
  R286 kernels.
- Restored the mixed L0/L2 reference-ordering guard test: a synthetic
  A=5 `clusterChannel="SD"` case with a narrow L0 basis
  (`diag 100+3a`) and a broader L2 basis (`diag 0.5+0.03a`) reaches
  `buildPerturbativeSystem` and asserts `cluster reference is not the
  lowest retained state` (instead of relying on the old toy-basis SD
  failure). The legacy cgv2 SD success test remains.
- Extended the equal-strength `PairSeparable` direct unit-potential
  regression to every A=5 (4) and A=6 (6) internal component for the
  supported S/P/A=6 L=0 cases; full-solve equality is unchanged.
- Added an independent bit-level cluster test in `TestCluster`: it
  applies `sigma_i.sigma_j`, P1S0/P3S1 and the 3S1 transition sum
  directly to physical pairs `(i,j)` with `U_q` bit permutations, using
  only `Geometry`/`ketBuffers` and independent Cholesky inverses, without
  `clusterPairBlocks` or `clusterPairPermutationMap`. It also verifies
  the pair map is a bijection. Residuals:
  A=5 p1/p3 `3.47e-18`, spin block `1.20e-17`; A=6 p1/p3 `5.42e-18`,
  spin block `2.81e-18` (relative to block scale). This independently
  validates the pair-image convention used by the analytic cluster and
  transition table kernels (including the L2/SD kernel path); the
  existing L2 analytic-vs-table parity tests now have an independent
  map/transition anchor.
- Stage B6 A=6 now independently diagonalizes the stored coupled H0
  (`retainedEigenSystem(rg.space.h0, dim)`) and checks the L=2 block
  weight and reference-subspace overlap against `dWaveProbability` and
  `reference`; the D-wave pin remains `1.2291779268e-8` and matches the
  independent dense extraction. No kernel values changed in R288.
- Checks: clang-format dry-run and `git diff --check` clean; targeted
  `TestCluster --section states`, `pt`, `separable` and `pt_stageb6`
  passed; full `check-all --parallel 12` passed on the exact tree:
  default 98/98 (123.16 s ctest), heavy 4/4 (106.67 s), legacy 23/23
  (21.892 s), reference data OK (all max |dE|/|dr| 0).

# 2026-12-27: R287 Diagonal-floor validation and forwarding consistency

- Audit follow-up to R284-R286: `diagonal_floor` validation and
  forwarding were incomplete. Centralized finite/nonnegative validation
  in `MetricMap::canonicalize`, added fixture-parser rejection for
  invalid `diagonal_floor`, and added direct-solver validation in
  `solveNucleus`.
- Threaded a trailing `diagonalFloor` argument (default 0, preserving
  existing APIs and defaults) through `solveNalpha`, `solveA6`,
  `solveClusterOrbital`, `clusterOrbitalProblem`,
  `clusterOrbitalReferenceStates` and `alphaGrounds`; A=6 six-body and
  cluster-orbital canonicalization keeps `max(1e-8, diagonalFloor)`.
  The direct handler now passes `fx.diagonalFloor` to n-alpha/A6 S/P/D/SD
  and alpha-reference paths. `alphaGrounds` passes the floor into both
  explicit A=4 and SU(4) reference solves.
- Forwarded the floor through reference SVM: `EngineAnalytic` sets
  `svmOptions.diagonalFloor`; `Svm.cpp` validates the option, passes it
  to explicit `explicitSectorStates`, cluster `clusterSpinReferenceStates`
  and `clusterOrbitalReferenceStates` (A=6 uses `max(1e-8, floor)`), and
  uses `opt.diagonalFloor` for A=5/6 spatial SVM as well. Two-runner
  records now include `diagonal_floor=`. The legacy
  cgv2/`PerturbativeSector` driver is documented as not consuming the
  fixture floor (O66 retirement path).
- Tests: `TestTwoRunnerEngine` adds direct `canonicalize` positive rank
  selection (rank 2 -> 1 for a 1e-6 diagonal with floor 1e-4),
  negative/NaN floor rejection, EngineAnalytic reference-SVM forwarding
  (large floor reaches the SVM reference and rejects), and direct
  `solveNucleus`/`solveNalpha`/`solveA6`/`solveClusterOrbital`
  negative/large-floor rejection. `TestTwoRunnerCli` checks
  `diagonal_floor=0.0` and nonzero `1e-11` record fields. `TestSvm`
  checks explicit, cluster spin and cluster L2/D/SD SVM floor rejection
  and negative rejection. Updated `docs/manual.md`, `docs/solver.md` and
  `docs/testing.md`.
- Checks: clang-format dry-run and `git diff --check` clean; targeted
  `TestTwoRunnerEngine`, `TestTwoRunnerCli` and `TestSvm` sections
  reference/cluster_spin/cluster_l2 passed; full `check-all --parallel
  12` passed: default 98/98 (134.72 s ctest), heavy 4/4 (114.34 s),
  legacy 23/23, reference data OK.

# 2026-12-27: R286 Cluster spin-isospin pair-image map and raw linear-primitive factor

- Accepted the user physics correction: for S-wave pair operators on
  correctly antisymmetrized states only the pair spin-isospin channel
  `[11] = P^{0,1}+P^{1,0}` contributes, so equal-strength
  `PairSeparable` must reproduce the SU(4) spatial-identity
  `Interaction("separable")` result. The previous A=5/A=6 spin-dependent
  mismatch was an assembly bug, not an operator-model difference.
- Root cause 1: a rotated ket permutation `q` pairs spatial pair frame
  `k=(i,j)` with the spin-isospin block of the sorted image pair
  `(labels[q][i], labels[q][j])`, not with block `k`. Added
  `clusterPairPermutationMap(A)` in `Cluster.cpp`/`Cluster.h` and applied
  it in the analytic cluster spin (ell=0/1/2), separable-pair,
  derivative-pair and S-wave pair-wave builders, and in the transition
  table kernels (`ExplicitTensor` linear-linear and scalar-quadratic;
  `ExplicitMomentum` quadratic-quadratic).
- Root cause 2: the raw `(u^T X_c) G_B` linear primitive of
  `CG_FewBody [eq:primitive]` has no extra harmonic factor. Corrected the
  cluster `ell=1` separable/derivative spatial factor from `3/(2 pi)` to
  `1` in `ClusterSpin.cpp` and the A=5 cluster linear table kernel
  `overall` from `3/(2 pi)` to `1` in `ExplicitTensor.cpp`; the
  normalized explicit A=3/4 L=1 convention keeps `3/(4 pi)`, and table
  spin-channel semantics are unchanged. Updated
  `docs/CG_FewBody.tex` `[eq:coord-ct-a5p-projector]` plus the
  pair-image convention note, `docs/forces.md`, `docs/manual.md`,
  `docs/solver.md` and `docs/testing.md`; rebuilt the note PDFs.
- Regression coverage: `TestCluster` now checks direct unit-potential
  equality of equal-strength `PairSeparable` against
  `spatialMatrices`/`spatialOperators` scaled by 4/9 for A=5 S/P and
  A=6 L=0 components 0 and 3 (max diff <= 1e-10 relative), plus full
  `solveNalpha` S/P and `solveA6` L=0 equality against the SU(4)
  `separable` interaction (toy-basis full-solve diffs <= 1e-8 relative;
  scratch A=5 S/P direct-vs-spin-local diffs 9.18e-12/1.19e-12 and A=6
  ground 7.01e-12). Existing R269/R95/R270/R271 analytic-vs-table parity
  and finite-difference gates pass after the consistent factor and
  pair-map fixes. SVM checkpoint options hashes gain the
  `cluster_pair=image-v1` token for A=5/6 so pre-fix cluster checkpoints
  fail the options match before the recomputed-energy guard.
- Benchmark identity check: on the archived 1180-shape A=5 medium
  separable benchmark basis at `h0=0.0125 MeV` (same physical widths,
  `K=41.4710733 MeV fm^2`), the equal-strength `PairSeparable` cluster
  spin-local solve reproduces the direct SU(4) `separable` ground state
  (`S -28.820498831903` vs `-28.820498831909`; `P -28.808650002310` vs
  `-28.808650002310`, ranks `929/961`). The direct benchmark identity
  `Interaction("separable")` itself is unchanged from R285; equal
  strength now makes `PairSeparable` the same operator on A=5 S/P and
  A=6 L=0.
- A=6 convergence spot-check: on the archived 412-shape default A=6
  `[42]` basis (`build/fixtures/a6_default.txt`) at `h0=0.25 MeV`, the
  direct SU(4) solver reproduces the fixture/legacy ground row
  `-32.401564278264 MeV` (`-32.401564278029`, 2.3e-10 MeV), and the
  equal-strength `PairSeparable` spin-local solve gives
  `-32.401564273525` (4.5e-9 MeV absolute, 1.4e-10 relative); the alpha
  references agree to 7.5e-9 MeV. The two-runner path still lacks
  excited levels and in-trap alpha threshold output (O69), so only the
  ground absolute row is checked here.
- Re-baselined the spin-dependent A=5/A=6 rows that encoded the old
  assembly (preserved post-fix values):
  - `set0/a5a6-core-golden.txt`: a5 P `30.2843352377/-60.4660548867/
    -1.1879793873e-8/-30.1817196609`; a5 S `68.9939141724/
    -51.9743779606/-6.2971101953e-10/17.0195362112`; a6 L0
    `49.4263852497/-76.5643569280/-3.1666686329e-11/-27.1379716784`
    (E0/E1/E2/cumulative MeV).
  - `set0/core-c2-golden.txt`: a5 P `46.0366035030/-60.2690730687/
    -1.1630118701e-8/-14.2324695774`; a5 S `80.7166880986/
    -51.7947572311/-6.1738962587e-10/28.9219308669`; a6 L0
    `68.5532289321/-76.3497662428/-3.1021899666e-11/-7.7965373107`.
  - `TestCgv2GoldenRows` and `TestCgv2Cli` Set-0/1/2 A=5/6 rows
    (`set0/1/2` A=5 E0 `68.9939141724/68.9939141724/77.6809033702`,
    A=6 E0 `49.4263852497/49.4263852497/64.8270855371`); the toy A=5
    L=0 reference is now the lowest retained state, so the legacy cgv2
    CLI `--channel SD` example succeeds and its test checks the SD row.
  - `TestSet1A5A6`: n-alpha S `153.306198912/-119.348825641/
    -1.158082212`, r_m `1.241084257`, dr `-0.017046055`; a6 L0
    `177.992717628/-180.618070142/-1.714722218`, r_m `1.187112340`,
    dr `-0.015390010`. `TestSet2A5A6`: n-alpha S `119.214551135/
    -84.630756358/-0.576590584`, r_m `1.239803176`, dr `-0.011998820`;
    a6 L0 `129.021802557/-127.024414613/-0.836314375`, r_m
    `1.186128991`, dr `-0.010660303`.
  - `TestTargetForces`: A=5/6 spin-local/contact-table/separable dense
    and Stage-AB pins updated (e.g. A=5 spin-local S/P relative energies
    `38.964451425/-1.227329202`, contact S/P `42.981135460/1.760018001`,
    A=5 D/SD `65.826478108/37.739378511`, A=6 D/SD
    `4.822858919/-30.549240689`, separable S/P/D/SD and A=6 rows).
  - `TestCluster` Stage B6 A=6 anchor: ground energy
    `288.762957539`, D-wave probability `1.2291779268e-8` (was
    `1.6958005297e-6`), radius `1.117179407` fm.
- Checks: clang-format clean, `git diff --check` clean,
  `docs/build_note.sh` OK (35-page note, label check OK), targeted
  `TestCluster --section separable/solves`, `TestSet1A5A6`,
  `TestSet2A5A6`, `TestTargetForces` aggregate, `TestCgv2GoldenRows`,
  `TestCgv2Cli`, `TestTwoRunnerEngine`, `TestTwoRunnerCli` passed.
  Full `check-all --parallel 12` passed: default 98/98
  (343.31 s ctest), heavy 4/4 (120.42 s), legacy 23/23, reference data
  within acceptance (all max |dE|/|dr| 0).

# 2026-12-27: R285 n-alpha harmonic-trap benchmark validation and cluster diagonal-floor forwarding

- Benchmarked the native A=5 SU(4) solver against
  `docs/n_alpha_HO_Benchmarks.txt` using the documented separable
  1600-shape basis construction in the frozen legacy generator (alpha
  620 compact shapes seed 817,
  28 selected core shapes at h0=0,6,12, 28x26 relative widths on
  h_j=0.005..60 MeV, 8x9 pair-deformed sources, 800 compact shapes seed
  991), `K=41.4710733 MeV fm^2` (`mN=938.91799983344`), normalized
  overlap cutoff 1e-11, relative diagonal cutoff 1e-15 and in-trap alpha
  subtraction. The generated nested small (772) and medium (1180) bases
  also match appendix F to <=3.34e-9 MeV and reproduce the archived
  medium-to-large largest trapped differences S 0.000104417 MeV and P
  0.000178576 MeV.
- Primary 33-row table and 192-row radial-excited appendix D (S/P
  n=0,1,2, all 32 traps) reproduce the benchmark within saved CSV
  rounding:
  - free alpha E4 -28.840034143842 vs -28.840034144 MeV (1.6e-10);
  - primary absolute E4/E5(S)/E5(P) max |delta| = 4.99e-10 / 1.04e-9 /
    4.98e-10 MeV, relative eps_S/eps_P max |delta| = 8.98e-10 /
    4.93e-10 MeV over the 32 positive traps;
  - lowest-channel ordering matches at all traps (S below P for
    h0<0.32667, P below S above; cubic interpolation of the native
    fixed-basis differences gives crossing 0.3266703 MeV and eps
    0.576480 MeV vs benchmark 0.32666981 / ~0.57648 MeV);
  - appendix D radial levels max |delta|: S n=0/1/2 = 8.98e-10 /
    6.88e-9 / 2.28e-8 MeV, P n=0/1/2 = 4.82e-10 / 5.03e-10 /
    4.66e-10 MeV; retained ranks S=1151, P=1202 at all traps.
- Note: the benchmark's separable operator is the spin-isospin identity
  spatial projector (`Interaction::kind = "separable"`), which the
  direct `solveNalpha` path reproduces. The two-runner cluster
  `PairSeparable` equal-strength model is the 1S0/3S1 spin-isospin
  projector P_[11]; on the A=5 [41] five-body sector it is a different
  Hamiltonian from the benchmark identity model (toy-basis check:
  absolute S/P differ by 46/60 MeV), and the cluster path also excludes
  `levels > 1` and the in-trap alpha threshold (O69). No production
  operator semantics were changed.
- Local section 3 (separate model) was not reconstructed: the frozen
  compact-basis recipe with 460 alpha shapes yields rank 222 and free
  alpha -31.014507041 MeV vs the archived rank 246 / -31.014508237 MeV
  (1.20e-6 MeV), so the note does not carry enough archive-generator
  detail for an exact local-basis replay; the recommended separable
  primary benchmark above is independent of this basis detail.
- Found the same R284 conditioning gap in the A=5/6 cluster engine:
  `RunRequest::diagonalFloor` was ignored by `EngineCluster`. Added
  finite/nonnegative validation, forwarded it to canonicalization for
  A=5 and used `max(1e-8, diagonalFloor)` for A=6 to preserve its legacy
  Pauli-null floor; added negative/large-floor rejection tests for both
  A=5 and A=6 in `TestTwoRunnerEngine`, and documented the cluster
  floor in `docs/manual.md`/`docs/testing.md`.
- Checks: targeted `TestTwoRunnerEngine` passed; clang-format dry-run and
  `git diff --check` clean; full `check-all --parallel 12` passed
  (98/98 default, 4/4 heavy, 23/23 legacy, reference data within
  acceptance).

# 2026-12-27: Priority directive — excited-level capability and Coulomb

- User directive: put excited-level solving capability at top priority,
  together with Coulomb.
- Updated `docs/open-items.md`: added O69 (`cgv2` excited-level solves,
  top priority) covering the two-runner `levels=1` restriction,
  excited-state CLI/record/state contracts, per-root perturbation
  semantics, and spatial-irrep projection for `[4]`/`[31]` excited
  spectra; marked O67 Coulomb as top priority alongside O69 and added
  the explicit top-priority directive note. Updated `docs/README.md`
  range to O01–O69.
- Documentation-only edit; left uncommitted per the repository policy.

# 2026-12-27: R284 4N L=1 trap benchmark comparison and explicit diagonal-floor forwarding

- Benchmarked native explicit A=4 L=1 kernels against
  `docs/4N_L1_HO_Benchmarks.txt` using the companion archived 480-shape
  physical widths/directions (`local_basis.npz`,
  `range_matched_3NF_basis.npz`, `harder_3NF_basis.npz`) with
  `K=41.4710733 MeV fm^2` (`mN=938.91799983344`), intrinsic trap h0 and
  no CM zero-point. The spatial `[4]` and `[31]` sectors were evaluated
  as the full A=4 explicit `S=0,T=0` and `S=1,T=0`, `L=1` spaces
  (internal `[1111]`/`[211]` components coupled by the existing
  antisymmetrizer); the A=3 `L=0` trimer E3 used `S=T=1/2` and the
  archived 440-shape core basis.
- Results vs the benchmark 480-shape rows (all 4 models, both sectors,
  9 traps; E4_0 is primary):
  - E3 trimer max |delta|: local 1.33e-9, separable 3.80e-9,
    range_matched_3NF 1.52e-9, harder_3NF 3.28e-9 MeV.
  - `[4]` E4_0 max |delta|: local 0.0034, separable 0.0011,
    range_matched_3NF 0.0002, harder_3NF 0.0042 keV (sub-5 eV; exact
    matched-trap errors 0.3-5.2 eV = 0.0003-0.0052 keV).
  - `[31]` E4_0 max |delta|: local 0.246, separable 0.475,
    range_matched_3NF 0.388, harder_3NF 2.068 keV; the larger
    harder/weak-trap difference reflects the richer full-spatial-irrep
    variational space vs the benchmark's rank-one line projection
    (matched-trap energies agree to <=5.2 eV = 0.0052 keV, and all
    E4_0 at h0>=4 MeV differ from the 1600-shape principal table by
    <1 keV).
  - Against the 1600-shape principal E4_0 values, 480-shape deviations
    are <=1 keV except weak-trap basis-size differences up to 1.46 keV
    (local [4]), 1.22 keV (separable [4]), 0.85 keV
    (range_matched_3NF [4]), and 3.9 keV (harder_3NF [4]/[31]); the
    benchmark's own 480->1600 convergence shifts reach 4.0 keV there.
- Found and fixed a real two-runner gap: fixtures carried
  `diagonal_floor`, and legacy `solveNucleus` honored it, but
  `RunRequest`/`EngineAnalytic` and explicit-sector APIs hardcoded 0.
  On the benchmark basis near-null projected primitive rows amplified
  cancellation and produced a spurious `[4]` ground (-23.7 vs -5.27 MeV
  at h0=1). Added `RunRequest::diagonalFloor`, copied it from the fixture
  in `RunnerServices::makeRunRequest`, validated it in `EngineAnalytic`,
  and forwarded it through `explicitSectorStates`,
  `solveExplicitSpinSector`/`solveExplicitSector` and the direct handler
  into `canonicalize` (default 0 preserves existing behavior). With
  `diagonal_floor 1e-11`, `gausscode-expert solve` on the benchmark
  separable 480 fixture reproduces -5.266926 MeV (`[4]`) and -6.073941
  MeV (`[31]`) at h0=1.
- Added R284 forwarding/rejection tests in `TestTwoRunnerEngine` and
  documented the fixture `diagonal_floor` plumbing in `docs/manual.md`
  and `docs/testing.md`. Checks: targeted `TestTwoRunnerEngine` and
  `TestExplicitSector` passed; clang-format dry-run and
  `git diff --check` clean; full `check-all --parallel 12` passed
  (98/98 default, 4/4 heavy, 23/23 legacy, reference data within
  acceptance).

# 2026-12-27: R283 audit of R279-R282 explicit L/S/T/MT/J slice

- Audit found stale `docs/manual.md` paragraphs still claiming two-runner
  A=3/4 L>0 sectors were rejected and omitting the new record tokens;
  rewrote the L/J/M_T support text, record grammar, SVM policy and
  ManyBodyScalar `b=A` documentation.
- Added the plan-mandated acceptance coverage: A=3 3NF/A=4 4NF vanish
  and A=4 3NF stays nonzero at L=1/2; mixed-L, parity-invalid M_T,
  L=2 J-degeneracy, M_T independence, DerivativePair L=1/2 source
  E0/linearity, A=4 L=2 derivative source, L=1 reference-SVM
  initial-energy parity, L=1/L=2 response-SVM smoke, and end-to-end
  A=3 L=1/L=2 record provenance including optional `two_mt`.
- Filed O68 for the deferred A<=6 explicit-sector SVM policy/scaling
  (fixed-basis primary, L=0/1 reference SVM only, L=2 reference SVM
  rejected, response SVM unchanged, revisit A>=7/8/large pools after an
  incremental candidate-row evaluator); updated `docs/README.md`,
  `docs/forces.md`, `docs/manual.md`, `docs/testing.md` and
  `docs/two-runner-plan.md`.
- Checks: `TestTwoRunnerEngine` and `TestTwoRunnerCli` passed;
  clang-format dry-run and `git diff --check` clean. No production
  kernel/engine logic changes were needed.

# 2026-12-27: R282 record provenance, SVM policy and documentation

- Added minimal A=3,4 record provenance (`orbital_l`, optional `two_mt`,
  optional `two_j`) in `writeRunnerRecord` and extended CLI record/check
  tests for L=0/1/2 with direction-bearing bases.
- Kept fixed-basis solves primary: `EngineAnalytic` passes
  `SvmOptions.referenceOrbitalL` for existing L=0/1 reference SVM, rejects
  L=2 reference SVM explicitly, and leaves the force-agnostic response SVM
  unchanged; added L=1 reference SVM smoke and L=2 rejection tests.
- Updated `docs/forces.md`, `docs/manual.md`, `docs/testing.md`,
  `docs/two-runner-plan.md` and O63 for A=3/4 explicit L=0/1/2 support.
- Checks: full `check-all --parallel 12` passed (98/98 default, 4/4 heavy,
  23/23 legacy tests, reference data within acceptance); clang-format
  dry-run and `git diff --check` clean.

# 2026-12-27: R281 analytic DerivativePair L=2 for A=3,4

- Implemented the missing `s2Out` quadratic derivative branch in
  `ExplicitSpin.cpp::separablePairSpatial` for `orbitalL=2`, factoring the
  common dN/dv/N^-1 derivative calculation with the existing L=1 branch and
  differentiating `2 w2 * pref * val^2` under the same
  `S^(2) = (kappa^2 d/dkappa + 3 kappa/2) S^(0)` definition.
- Enabled `DerivativePair` at L=2 in `explicitSectorDerivativePairPotential`
  and `EngineAnalytic`, and extended the finite-difference parity tests to
  A=3/A=4 L=2 plus a two-runner L=2 `DerivativePair` source check.
- Checks: `TestTwoRunnerEngine` passed; clang-format dry-run and
  `git diff --check` clean.

# 2026-12-27: R280 analytic DerivativePair L=1 for A=3,4

- Extended `explicitSectorDerivativePairPotential` to `orbitalL=0/1`,
  adding the linear primitive direction vectors (`basis.directions` and
  `st.rotatedU`), `w20`/`w2`, and `st.shapeScale` prefactor so it reuses
  the existing linear `S^(2)` branch in `separablePairSpatial`.
- Updated the engine validation gate to allow `DerivativePair` at L=1
  while rejecting L=2 until its quadratic derivative phase.
- Added A=3/A=4 L=1 finite-difference parity tests against
  `explicitSeparablePairPotential` and a two-runner A=3 L=1
  `DerivativePair` source check (plus L=2 rejection).
- Checks: `TestTwoRunnerEngine` passed; clang-format dry-run and
  `git diff --check` clean.

# 2026-12-27: R279 A=3,4 explicit-sector L/S/T/MT/J plumbing (PairSeparable/ManyBody)

- Extended `RunCase` with `orbitalL` and optional `twoJ`; `RunnerServices`
  now accepts A=3/4 explicit sectors with L=0/1/2, validates `twoMT`
  against T, selects `l1Basis`/`l2Basis` when present, validates
  direction-bearing bases, and rejects mixed L within one request.
- Extended `EngineAnalytic` to validate L/S/T/MT/J and directions, pass
  `runCase.orbitalL` through all explicit calls, label retained blocks by
  L, and reject L=2 reference SVM and L>0 `DerivativePair` until its
  kernel phase.
- Updated the legacy parity test helper to propagate `orbitalL` and
  `twoMT`; added A=3/A=4 L=1/2 `PairSeparable` + `ManyBodyScalar` parity,
  J-degeneracy, and L/J/MT/direction/A=2 validation tests.
- Updated the working plan with the SVM policy (fixed-basis primary;
  L=2 reference SVM rejected) and the L=2 `DerivativePair` scope decision.
- Checks: `TestTwoRunnerEngine` passed; clang-format dry-run and
  `git diff --check` clean.

# 2026-12-27: R278 address R274-R277 audit findings (exception safety, cache bounds, parity coverage)

- Protected the new cluster OpenMP shape loops (`buildClusterSpinMatrices`
  ell=2/scalar spin, `buildClusterSeparablePairPotential`,
  `buildClusterDerivativePairPotential`, `buildClusterPairWavePotential`)
  with per-thread catch and first-exception rethrow after the region, so
  invalid/non-SPD widths throw cleanly instead of terminating inside an
  OpenMP parallel region. Added invalid-basis tests for pair-wave and
  ell=2 spin assembly.
- Bound `clusterKetBuffersCached` to at most 2 entries and 256 MiB
  (tracking actual buffer bytes; evicts old entries on insert) instead of
  the previous 8-entry bound that could retain ~1 GB for large A=6 bases.
  Validate `basis.particles`/`dim` before the cache lookup so invalid calls
  cannot bypass `ketBuffers` validation on a hit; add exact `sameBasis`
  checks (new `MetricMap::sameBasis`) on both ket-buffer and
  `SeparableSetup` cache hits to eliminate hash-collision stale reuse.
- Extended the serial-vs-OpenMP parity test to A=6 n=16 spin, A=6 ell=2
  spin, A=5/A=6 pair-wave sources and an `EngineCluster` H0 solve at n=64
  that exercises the parallel hPrim combination loop.
- Full gates: `check-all --parallel 12` passed (98/98 default inside
  140.1 s, 4/4 heavy, 23/23 legacy Python, reference data OK);
  clang-format dry-run and `git diff --check` clean.

# 2026-12-27: R277 move two-runner congruence/source contractions onto BLAS

- Replaced the serial doubled loops in `EngineSupport::retainedCongruence`
  with two CBLAS `dgemm` calls (`prim * C`, then `C^T * temp`) before the
  existing symmetry average.
- Replaced `Perturbation::buildSources` retained-space contractions with
  CBLAS `dgemv`: SourceTerm ket projection `C z` / bra pullback `C^T outc`
  (keeping the rank-mismatch fallback) and dense-source matrix-vector
  accumulation. Numerical definitions and public records are unchanged.
- Verified that `canonicalize` and retained/explicit eigen-solves already
  call threaded OpenBLAS CBLAS/LAPACKE kernels; documented that
  `OPENBLAS_NUM_THREADS` isolates their thread count in `docs/testing.md`.
  Remaining O62 follow-ups are the serial prefix of
  `buildExplicitSectorMatrices`, threshold tuning and the A=6
  reduced valence-exchange ket-list investigation.
- Full gates: `check-all --parallel 12` passed (98/98 default in
  151.4 s, 4/4 heavy, 23/23 legacy Python, reference data OK);
  clang-format dry-run and `git diff --check` clean.

# 2026-12-27: R276 port OpenMP shape-row parallelism to cluster builders

- Added OpenMP shape-row loops (same `kParallelMinShapes = 16`
  threshold) to `buildClusterSpinMatrices` (both ell=2 and scalar/linear
  spin loops plus symmetrization), `buildClusterSeparablePairPotential`,
  `buildClusterDerivativePairPotential` and
  `buildClusterPairWavePotential`; `EngineCluster` hPrim combination
  loops use a 4096-element threshold. Pair builders use an OpenMP max
  reduction for the selected-component mixing diagnostics; every output
  element remains owned by one shape-pair iteration.
- Added a serial-vs-OpenMP-4 parity check in `TestTwoRunnerEngine` for
  A=5 n=16 spin/separable/derivative matrices.
- Microbenchmark (`GAUSSCODE_TWO_RUNNER_BENCHMARK=1`, 4 vs 1 threads,
  `OPENBLAS_NUM_THREADS=1`):
  - cluster A=5 n=16: spin full `16.7 -> 7.2` ms, separable
    `95.7 -> 31.3` ms, derivative `108.0 -> 36.9` ms (~2.3-3x);
  - cluster A=6 n=16: spin full `168.2 -> 63.6` ms, separable
    `1745 -> 581` ms, derivative `2009 -> 668` ms (~2.7-3x);
  - explicit A=4 320: `~9.0 -> 2.9 s` full, W1 separable `2.50 -> 0.72`
    s, W1 derivative `2.65 -> 0.77` s.
- Checks: `TestTwoRunnerEngine` passed; clang-format dry-run and
  `git diff --check` clean.

# 2026-12-27: R275 cache shared cluster pair blocks, ket setup and explicit separable setup

- Added thread-safe bounded caches for cluster `ClusterPairBlocks`
  (`clusterPairBlocksCached`), full-permutation `KetBuffers` used by
  `ClusterSpin` operators (keyed by `basisFingerprint`), and
  `explicitClusterWeights` (keyed by A/component). Replaced repeated
  `spatialWeights(A)` calls in the cluster pair builders with the cached
  pair-block permutation count.
- Made the explicit `SeparableSetup` cache keyed by
  `(basisFingerprint, twoS, twoT, orbitalL, withPairBlocks)` with a
  bounded cache returning `shared_ptr<const SeparableSetup>`, so
  `EngineAnalytic` H0 and W1 separable/derivative/many-body source
  assembly reuse the same rotated widths, permutation matrices and pair
  blocks. Public value-return APIs are unchanged.
- Added a cache identity/data parity check to `TestTwoRunnerEngine`.
  Checks: `TestTwoRunnerEngine`, `TestClusterStates`,
  `TestClusterSolves` passed; clang-format dry-run and `git diff --check`
  clean.

# 2026-12-27: R274 remove two-runner dead work and record microbenchmark baseline

- Explicit A=2..4: added an internal `energyOnly` path to
  `buildExplicitSectorMatricesImpl`/`buildExplicitSpinPrimitive` used by
  `EngineAnalytic`; it skips unused central/spin, point-proton and
  zero-trap rho slots (and their permutation-matrix precomputation), while
  public `explicitSectorStates` wrappers keep the full default.
- Cluster A=5/6: added selected-component APIs (`component >= 0`) for
  `buildClusterSpinMatrices`, `buildClusterSeparablePairPotential`,
  `buildClusterDerivativePairPotential` and
  `buildClusterManyBodyPotential`; `EngineCluster` now builds only the
  selected component and no longer allocates full `(nint*n)^2` matrices
  or computes unused cluster central/spin matrices. The selected
  separable/derivative paths retain the off-diagonal component-mixing
  rejection (and avoid full block accumulation when the pair blocks are
  component-diagonal).
- Common-range separable pair assembly computes the singlet/triplet
  spatial factor once when both ranges match (explicit and cluster).
- Manual microbenchmark harness: `GAUSSCODE_TWO_RUNNER_BENCHMARK=1`
  on `TestTwoRunnerEngine` (no production output/record change). On this
  Mac, `OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1`, 320-shape bases:
  - explicit A=3 energy-only vs full: `586.8` vs `737.0` ms at
    `omega0=0`, `494.5` vs `554.2` ms at `omega0=20` (~10-20% saving);
    A=4 ~`2.55-2.64 s` both (within run-to-run noise; W1 setup dominates).
    W1 separable/derivative source calls were ~`62/63` ms (A=3) and
    ~`680/731` ms (A=4).
  - cluster A=6 n=16: selected spin `16.6` vs full `229.9` ms (~14x);
    A=5 n=16 ell=1: `1.5` vs `15.4` ms (~10x). Selected sep/deriv stay
    ~`2.0/2.27 s` (A=6) because the spatial kernel dominates; full-matrix
    storage/work still drops by 16x (A=5) and 36x (A=6). Many-body is
    unchanged (shared `multiForceMatrices` dominates).
- Added selected-component parity/invalid-component and explicit
  energy-only parity checks to `TestTwoRunnerEngine`; updated
  `docs/testing.md` and O62. Checks: targeted `TestTwoRunnerEngine`,
  `TestClusterStates`, `TestClusterSolves`, `TestClusterSeparable`;
  clang-format dry-run and `git diff --check` clean.

# 2026-12-27: R273 calibrate DerivativePair against CG_3H_4He_PT1_Benchmarks

- Added the PT1 reference benchmark document
  `docs/CG_3H_4He_PT1_Benchmarks.txt` and standalone calibration script
  `scripts/calibrate_pt1_derivative_pair.py`.
- Calibration mapping (no production kernel change needed): reference
  Appendix A physical fm^-2 basis widths, fixture `kernel_force`
  range `1.0` (physical coordinates), `overlap_tolerance=1e-11`,
  exact reference `K=41.4674518` via `mN=hbarC^2/K`, H0
  `PairSeparable(g=-16.95832788, R=1.77479439)`, W1
  `PairSeparable(c01=-1.3930374381259465, R)` and W1
  `DerivativePair(c2=1.4061181964865463, c2, R)`; A=3 sector
  `0,1,1,1,1`, A=4 sector `0,0,0,0,1`. The reference `gP*P` W1 term is
  not represented natively; its reference `MP` is `~1e-17`.
- Native vs reference (script default `1e-8` relative tolerance):
  - A=3 N=320: E0 delta `+5.31e-12`, M0 `-8.76e-11`, M2
    `-1.29e-10`, E1c0 `+1.22e-10`, E1c2 `-1.82e-10`, E1 `-5.96e-11`,
    EPT1 `-5.42e-11` MeV/fm^-2 (max relative `7.45e-11`).
  - A=4 N=620: E0 delta `-6.16e-11`, M0 `-1.84e-12`, M2
    `+8.98e-12`, E1c0 `+2.56e-12`, E1c2 `+1.26e-11`, E1 `+1.52e-11`,
    EPT1 `-4.64e-11` (max relative `1.52e-11`).
- Updated `docs/testing.md` (benchmark specification and reproduction),
  `docs/README.md` and `docs/open-items.md` O63.
- Checks: `python3 scripts/calibrate_pt1_derivative_pair.py` passed
  (`calibration OK`); `python3 -m py_compile` clean; no C++ build/test
  changes (no production source modified); `git diff --check` clean.

# 2026-12-27: R272 freeze new force-term work; reject unsupported L>0 two-runner sectors

- Recorded user directive: stop pursuing new force-term features and
  iron out pitfalls in the existing force terms and systems; the only
  planned new force term is Coulomb (filed as O67 design pending; O65
  advanced W1/SD parked; remaining O63 families on hold).
- Fixed a silent validation pitfall exposed while checking the trapped
  3n L=1 path: `RunnerServices::makeRunCases` parsed/validated A=3/4
  `L=1/L=2` sectors but dropped `L` into the row label, while
  `EngineAnalytic` hardcoded `orbitalL=0`, so the run would silently
  compute an L=0 result. Added explicit rejection of `sector.L != 0` in
  the two-runner easy/expert request builder; legacy direct L=1/L=2
  paths are unchanged. Added `TestTwoRunnerCli` checks for explicit
  `--sector 1,...`, fixture sector L=1, and easy `--check`.
- Updated `docs/manual.md`, `docs/testing.md`, `docs/open-items.md` and
  `docs/worklog.md`.
- Checks: targeted `TestTwoRunnerCli` and `TestTwoRunnerEngine` passed;
  full `check-all` passed (98/98 default, 4/4 heavy, 23/23 legacy
  Python, reference data OK); clang-format dry-run and `git diff --check`
  clean.

# 2026-12-27: R271 address R270 audit findings (L=1 anchor, P/F parity, docs)

- Extended `independentPositionPairWave` in `TestExplicitMomentum` to
  linear primitives (degree-aware Gauss-Hermite orders, normalized linear
  shape scale, Cartesian component selection) and added permanent A=3
  linear-linear position-space checks for `3P0`, `3P2`, `3D2` and the
  generic lp=1,l=3 `3P2-3F2` P/F channel in the quartet spin sector
  (all components, relative errors <= 3.2e-10).
- Added an end-to-end table-driven A=3 L=1 anchor in
  `TestPerturbativeLevels`: fine-grid retained linear table H0 matches
  analytic separable H0 to 1.11e-6 MeV on the 48-node grid, and the
  coarse T2 fixture values are pinned (`E0=14.882728564425` MeV, W1
  table-driven `E0=14.882728564425`, `E1=-0.640975939074` MeV).
- Marked `directLinearS0A3Quadrature`/`directPairWaveA3Quadrature` as
  R270 consistency checks rather than independent normalization
  references; the independent guards are the A=3/4 analytic separable
  parity test and the position-space linear/P-F reference.
- Fixed documentation wording: O63 distinguishes legacy contact force
  content from the R270 kernel normalization, A=5 S scalar primitives vs
  P ell=1 linear primitives, `CoreForceSet.h` inventory comment, and the
  CG note "linear-primitive table paths". Deferred non-physical audit
  items (duplicate-flag scope, `DerivativePair` record/CSV provenance,
  shared-helper refactor) remain unchanged.
- Checks: `TestExplicitMomentum` and `TestPerturbativeLevels` passed;
  full `check-all` passed (98/98 default, 4/4 heavy, 23/23 legacy
  Python, reference data OK); clang-format dry-run, `git diff --check`,
  and `docs/build_note.sh` clean.

# 2026-12-27: R270 correct explicit A=3/4 L=1 linear table kernel normalization

- Independent A=3/4 L=1 parity gate (physical widths `B/R_ref^2` and
  matched `separableTable`) comparing `explicitPairWavePrimitiveLinearLinear`
  / `momentumExplicitLinearPairOperator` with the analytic
  `explicitSeparablePairPotential` confirmed two missing normalizations:
  - the Gaussian moment of two linear primitive factors needs the factor
    2 on the mean-product terms (`coeffPP`/`coeffCross`/`coeffQQ`), with
    the spectator contraction unchanged (the same correction as the R269
    A=5 cluster table kernel);
  - the normalized-linear harmonic factor is `3/(4 pi)`, not `3/(2 pi)`.
    R225 fixed `separablePairSpatial` to `3/(4 pi)` but the explicit
    table path retained the old doubled overall factor.
- Corrected `cpp/src/ExplicitTensor.cpp`; updated the direct-quadrature
  helpers in `TestExplicitMomentum` to the same convention and added
  permanent A=3/4 analytic-vs-table L=1 parity checks (scalar and linear
  relative errors <= 1.2e-14 on the anisotropic test bases). The A=2 3P0
  calibration is unchanged; the trapped-3n analytic separable-pair
  benchmark path is unchanged and does not need re-running.
- Updated `docs/forces.md`, `docs/testing.md`, `docs/solver.md`,
  `docs/open-items.md`, `docs/CG_FewBody.tex` and `docs/worklog.md`.
- Checks: `TestExplicitMomentum`, `TestPerturbativeLevels`,
  `TestExplicitSector`, `TestTargetForces --section a5a6` and
  `TestCluster --section separable` passed; full `check-all` passed
  (98/98 default, 4/4 heavy, 23/23 legacy Python, reference data OK);
  clang-format dry-run, `git diff --check`, and `docs/build_note.sh`
  clean.

# 2026-12-27: R269 analytic W1 DerivativePair (S^(2) c2) in the two-runner core

- Added the kernel-independent `OperatorFamily::DerivativePair` /
  `DerivativePairOperator` model, `DerivativePairForce` + validation, and
  the `profile = core` parser for `kind=DerivativePair placement=W1`
  fields `derivative_singlet_strength`/`derivative_triplet_strength`
  (MeV fm^2), common `range_fm`, `regulator`, `source`; rejects legacy
  `channel`/`strength`/`table=` fields and non-W1 placement while leaving
  the legacy table `DerivativeContact` rejected in `profile=core`.
- Added shared runner plumbing: `makeDerivativePairTerm`,
  service-layer translation/order, expert single-use
  `--derivative-pair C2S,C2T,R` (label `derivative-w1`) with generic
  non-repeatable metadata enforcement, capability
  `EngineCapabilities::derivativePair` and the `pair.derivative` family
  (`operators: pair.separable,pair.derivative[,manybody.scalar]`),
  source id `pair.derivative:w1`, and warn-only range checks
  `derivative_w1`/`w1_h0` (stderr warnings + record token
  `range_warnings=...` only when `DerivativePair` is present and a
  warning fires; no hard rejection).
- Implemented analytic coordinate-space `S^(2) = (kappa^2 d/dkappa +
  3kappa/2) S^(0)` kernels: explicit A=2..4 scalar sectors with the
  physical `1/R_ref^2` factor (`explicitSectorDerivativePairPotential`);
  cluster A=5 S/A=6 L=0 scalar and A=5 P `ell=1` linear-primitive kernels
  (`buildClusterDerivativePairPotential`, differentiating the full linear
  expression including `N^-1`, `v_k`, `v_l`; unnormalized cluster factor
  `3/(2 pi)`, component-diagonal checked/sliced in the cluster engine).
  W1 dense source integration wired into `EngineAnalytic`/`EngineCluster`.
- Fixed the legacy A=5 cluster linear table kernel
  (`buildClusterLinearPairWavePotential`) missing factor 2 in the Gaussian
  moment's mean-product terms (`2(mean products)+contraction`). The A=5 P
  analytic `S^(0)` parity gate now matches the legacy linear table kernel,
  matched momentum-table contact conversion matches for A=5 P and A=5
  S/A=6 L=0, and width-derivative finite differences confirm `S^(2)` for
  those plus explicit A=2..4 scalar sectors. The A=5 P contact-table
  dense target regression anchor in `TestTargetForces` moved from
  `-3.211203` to `-3.071880` MeV with this correction.
- Added dedicated Set-0 core contact fixtures
  `examples/force-sets/set0/{deuteron,triton,alpha,a5,a6}-core-c2.inv`
  and `core-c2-golden.txt` (7 rows; common 1.7 fm ranges; no warning
  token), leaving `set0-core.inv` and `core-golden.txt` unchanged.
- Added `TestTwoRunnerEngine` parity/finite-difference/component/
  linearity/stop/boundary tests and `TestTwoRunnerCli` parser, capability,
  warning/record, expert single-use, malformed-input and golden-CSV
  checks; updated `docs/manual.md`, `docs/forces.md`, `docs/testing.md`,
  `docs/open-items.md` (O63 partial), `docs/two-runner-plan.md`,
  `examples/force-sets/README.md`, `docs/CG_FewBody.tex` implementation
  status/index and `docs/build_note.sh` label allowlist.
- Checks: `cmake --build build --parallel 12 --target check-all` passed
  (98/98 default, 4/4 heavy, 23/23 legacy Python, reference data OK);
  clang-format dry-run, `git diff --check`, and `docs/build_note.sh`
  (PDFs and label check) clean.

# 2026-12-27: R268 document A=5 P analytic projector and runner layer map

- Added the A=5 P linear-primitive analytic S^(0)/S^(2) projector and
  derivative derivation, component-independence/`component=0` convention,
  explicit `\mathcal W_{kl}` prefactor, primitive-index and
  fixed-normalization clarifications to `docs/CG_FewBody.tex`.
- Recorded the current two-runner runner/service/engine layer and source
  map plus cross-term range-warning ownership in
  `docs/two-runner-plan.md`, with a pointer in `docs/forces.md`.

# 2026-12-27: R267 document analytic coordinate-space derivative contacts

- Added the normalized coordinate-space S-/P-wave two-derivative contact
  kernels, matching formulas, amputated/linear/quadratic amplitude
  prescriptions, conditional-moment rules, A=5 P projector derivation,
  spin-isospin/permutation assembly, first-order energy/response
  contractions and verification checklist to `docs/CG_FewBody.tex` and
  `docs/physics.tex`.

# 2026-12-27: R266 two-runner audit fixes and link-closure split

- Fixed `examples/force-sets/set0/a5a6-core-golden.txt` provenance wording
  and made `TestTwoRunnerEngine` read the committed rows and verify them
  (rank/response/E0/E1/E2/cumulative) against the legacy
  `PerturbativeSector` cluster driver, in addition to its engine-vs-legacy
  and full default-P row/source-split parity checks.
- Split legacy dependencies out of mixed objects so the two-runner link
  closure drops `PerturbativeSector.cpp.o` and `TablePotential.cpp.o`:
  moved the `PerturbativeSystem`/response-shape SVM entry points to
  `ResponseShapeSvm.cpp`, the table/Stage-B spec SVM entry points to
  `SvmSpec.cpp`, shared checkpoint/shape/SVM helpers to
  `SvmInternal.h/.cpp`, and `tableContentDigest` to `Momentum.cpp`.
  `ResponseSvm.cpp` and `Svm.cpp` keep the view/spatial paths used by the
  two-runner engines. A linker map of `gausscode-easy` confirms neither
  legacy object is pulled.
- Hardened `CoreForceSet` and documented its `profile = core` Set-0
  subset: W1 `SeparablePair` `vc`/`vsigma` and common H0
  `a_fm`/`re_fm` targets (with fixture `PhysConst`) are supported,
  optional `pieces = incremental` is accepted, expected `force_set`
  mismatches are reported before profile handling, and per-channel
  target/support fields and other cgv2-only fields produce explicit
  `profile=core` errors. Added direct value/error tests in
  `TestTwoRunnerCli`.
- Added explicit finite/nonzero direction validation for A=5 P bases in
  `EngineCluster`; fixed expert A=5 `--channel S` case-label updates after
  cluster option parsing; added expert A=5 S/A=6 L=0 golden parity and
  negative component/channel/trap checks, plus an A=5 P zero-direction
  engine rejection test.
- Updated `docs/testing.md` (including the R265 `TestTwoRunnerGolden`
  relocation/labels and R266 coverage), `docs/manual.md`,
  `docs/forces.md` and `examples/force-sets/README.md`.
- Checks: full `cmake --build build --parallel 12 --target check-all`
  passed (98/98 default, 4/4 heavy, 23/23 legacy Python, reference data
  OK); clang-format dry-run and `git diff --check` clean.

# 2026-12-27: R265 decouple two-runner services from cgv2

- Added `cpp/inc/gausscode/CoreForceSet.h` and `cpp/src/CoreForceSet.cpp`:
  a gausscode-owned reader for the two-runner `profile = core` Set-0
  derivative-free schema (H0 `NNCommon`, W1 `SeparablePair`, scalar
  3NF/4NF, optional A=2 many-body disable flags, pair-observables
  record). It rejects standard/non-core profiles, non-Set-0 core files,
  contacts, W1 tables and unknown kinds with explicit errors while
  preserving the existing `profile=core` diagnostics.
- `RunnerServices.cpp` now uses `CoreForceSet`/`readCoreForceSetInventory`
  and `corePairObservablesRecord`; removed the `cgv2/ForceSet.h` include,
  the `cgv2/inc` service include directory and the
  `target_link_libraries(gausscode_services PUBLIC cgv2_force_sets)` link.
  `gausscode-easy`/`gausscode-expert` now link only gausscode libraries;
  `cgv2/` and `gausscode-cgv2` remain in place for legacy
  Set-1/Set-2/state-export compatibility.
- Rewrote `TestTwoRunnerGolden` without cgv2 headers or the
  `gausscode-cgv2` binary: it reads the temporary zero-contact
  inventories through `OperatorInventory` and regenerates the baseline
  through `sectorSpecFromInventory`/`PerturbativeSector`, checking both
  the legacy baseline and the engine rows/source splits. Moved the target
  and test out of `cgv2/CMakeLists.txt` into the top-level CMake file
  (`shared;slow;golden;two-runner` labels).
- Added `TestTwoRunnerCli` checks that the core reader rejects a
  `DerivativeContact` term and a `profile=core` Set-1 inventory.
- Filed O66 for retiring `cgv2/`, `gausscode-cgv2`, cgv2 tests/docs and
  remaining callers after two-runner parity/caller migration; updated
  `docs/open-items.md`, `docs/README.md`, `docs/forces.md`,
  `docs/manual.md` and `docs/two-runner-plan.md`.
- Checks: full `cmake --build build --parallel 12 --target check-all`
  passed (default, heavy, legacy Python and `check_examples.py` OK);
  clang-format dry-run and `git diff --check` clean.

# 2026-12-27: R264 derivative-free A=5/6 Set-0 cluster engine and audit fixes

- Added `EngineSupport.h/.cpp` (shared core operator validation, retained
  congruence and `PerturbativeRow` construction), `EngineCluster.cpp`
  (`analytic-set0-cluster` for A=5 S/P with **P default** and A=6 L=0
  using analytic `ClusterSpin`/`Cluster` primitives without the legacy
  `PerturbativeSector` driver), and `Set0CoreEngine.cpp`
  (`makeSet0CoreEngine` dispatching A=2..4 to the analytic engine and
  A=5/6 to the cluster engine). Engines remain energy-only with explicit
  `n/a` radii (O64); cluster runs require a positive trap and reject
  A=5/6 reference/response SVM and response candidates explicitly.
- Added `makeClusterEngine`/`makeSet0CoreEngine` factories and CMake
  targets `gausscode_engine_support`, `gausscode_engine_cluster` and
  `gausscode_engine_set0`; both runners now use the combined Set-0
  engine.
- Audit fixes from R263 folded in:
  - clarified `EngineCapabilities::maxParticles` as the engine solve
    limit; combined engine reports `maxParticles=6`, `cluster=true`,
    standalone analytic reports 4/false and cluster reports 6/true;
    `validateSupport` scopes match each backend.
  - centralized the capability block/verdict in
    `printRunnerCapability`/`runnerCapabilitySupported`; easy and expert
    check/explain share it, easy explain now includes the `cluster:` line
    and no longer hardcodes `capability: ok`.
  - resolved `n-alpha` alias asymmetry: legacy fixture system lines map
    to canonical `a5`, but user-supplied system keys must use `a5` (the
    old job-key spelling is rejected with the canonical name in the
    error).
  - normalized A=5 records/explain to channel P via
    `runnerClusterChannelToken` (even when a direct caller left
    `clusterChannel` empty).
  - added expert `--component`/`--channel` metadata and parsing through
    the shared cluster option helper; A=5/6 expert `solve`/`perturb`
    now run the same cluster engine, and component remains required.
- Added A=5/A=6 derivative-free cluster golden rows
  `examples/force-sets/set0/a5a6-core-golden.txt`; `TestTwoRunnerEngine`
  checks A=5 P/S and A=6 L=0 (plus component variation, H0 many-body,
  stop levels and invalid options) against the legacy cluster driver,
  and `TestTwoRunnerCli` checks easy CSV rows, default P job behavior,
  expert A=5 parity, capabilities and record/explain fields.
- Updated `docs/forces.md`, `docs/manual.md`, `docs/open-items.md`
  (O65 tracks remaining advanced W1/SD/response-candidate work),
  `docs/two-runner-plan.md`, `examples/force-sets/README.md` and the
  `a5/a6-core.job` comments.
- Checks: full `cmake --build build --parallel 12 --target check-all`
  passed (default, heavy, legacy Python and `check_examples.py` OK);
  clang-format dry-run and `git diff --check` clean.

# 2026-12-27: R263 derivative-free A=5/6 Set-0 profile and capability boundary

- Added derivative-free Set-0 core inventories and jobs
  `examples/force-sets/set0/a5-core.inv`, `a6-core.inv`,
  `a5-core.job` and `a6-core.job` (H0 NNCommon + W1 separable pair and
  scalar 3NF/4NF; no derivative contacts/tables). The two-runner
  canonical A=5 system name is `a5` (legacy `n-alpha` fixture system
  lines and job-key spellings map to `a5`; the old `gausscode`,
  `gausscode-cgv2` and fixture naming remain unchanged for compatibility,
  leaving proton-alpha variants for later).
- Extended easy metadata/job keys and CLI flags with `system`
  choices `a5`/`a6`, `--component`/`component` and
  `--channel`/`channel` (`P|S`, **P the default** for A=5 because Pauli
  blocking favors the P wave; S optional; A=6 starts with L=0 and rejects
  any channel). `component` is required for A=5/6 runs (A=5 0..3,
  A=6 0..5) and `component`/`channel` are rejected for A=2..4; SD
  channels report a deferred error. `RunRequest` carries
  `clusterComponent`/`clusterChannel`; A=5/6 records emit
  `channel=P|S|L0 component=N` (also printed by `--explain` for future
  solved runs), and A=5/6 fixture/system canonicalization uses `a5`.
- Added the typed `EngineCapabilities::cluster` boundary
  (`clusterMinParticles=5`, `clusterMaxParticles=6`,
  `cluster=false` in the analytic engine). `validateSupport` validates
  A=2..6 operator contexts; `validate`/`solve` still reject A=5/6 with
  the explicit `A=5/6 Set-0 cluster engine is not implemented in this
  slice` message. `capabilities` for A=5/6 validates operators and prints
  the capability block including `cluster: unsupported (A=5..6)` and
  `capability: unsupported (A=<A> Set-0 cluster engine is not implemented
  in this slice)`, returning exit code 2; runs/check/explain reject with
  the same explicit cluster-engine message.
- Filed high-priority **O65**: advanced W1 tensor/OPE/p-wave sources and
  A=5/A=6 SD channels are deferred until the derivative-free A=5/6 Set-0
  cluster engine lands; the dependent L=2 candidate-shape response SVM
  (`--response-candidates`) remains the explicit boundary error and is
  deferred with them. Updated `docs/open-items.md`, `docs/README.md`,
  `docs/forces.md`, `docs/manual.md`, `docs/two-runner-plan.md` and
  `examples/force-sets/README.md`; terminology is derivative-free
  throughout the current docs.
- Tests: extended `TestTwoRunnerEngine` (cluster capability fields,
  A=5/6 capability context, explicit cluster rejection, cluster-option
  rejection on A=4) and `TestTwoRunnerCli` (a5/a6 core inventories and
  jobs, capability report/exit-2 contract, missing/out-of-range
  component, default P/A=5 S/A=6 L0, SD deferral, component/channel
  rejection on A=2..4, metadata/parser coverage, direct
  `prepareCoreRun` defaults and A=5/6 record fields).
- Checks: full `cmake --build build --parallel 12 --target check-all`
  passed (default, heavy, legacy Python and `check_examples.py` OK);
  clang-format dry-run and `git diff --check` clean.

# 2026-12-26: R262 type BasisService and unify basis metadata/parsing

- Added typed `BasisService.h`/`BasisService.cpp` (`BasisRequest`/
  `BasisResult`, `executeBasisService`) and rewrote `BasisCli.cpp` as a
  thin metadata-driven adapter: basis options now parse through the
  single `RunnerMetadata` table, eliminating the duplicated parser/help
  and drift (including the `--overlap_tolerance` alias, `--levels`
  semantics, and multi-value `--traps`). Help is generated from the same
  metadata via `runnerCommandOptionsHelp`.
- Split `gausscode_basis_service` out of `gausscode_services`; basis-only
  apps (`gausscode`, `gausscode-basis`, etc.) no longer link the cgv2
  force-set adapter through `gausscode_services`. `gausscode_runner`
  links both basis service and runner services.
- Updated basis command metadata required-field text for import
  (`widths`, matching direction/L1/L2 files), added L=2 import tests,
  byte-for-byte expert-vs-`gausscode-basis` parity, typed service direct
  test, `--traps` multi-value parsing and alias smoke.
- Updated `docs/manual.md`, `docs/forces.md`,
  `examples/force-sets/README.md`.
- Checks: full `cmake --build build --parallel 12 --target check-all`
  passed (98 default tests, 4 heavy tests, 23 legacy Python tests and
  `check_examples.py` OK); `TestBasisCli` and runner tests passed;
  clang-format dry-run and `git diff --check` clean.

# 2026-12-26: R261 add BasisService-backed gausscode-expert basis command

- Moved the shared basis generation/import implementation (`BasisCli.cpp`)
  from `gausscode_apps` into `gausscode_services`; `gausscode_apps` now
  links the service, so `gausscode-basis`, `gausscode basis` and the new
  `gausscode-expert basis` command share one parser/service path with no
  duplicate implementation or new service binary.
- Added expert metadata command `basis` with generation/import option
  metadata (including L=0/L=1/L=2 `--orbital-l`, `--l1-*`, `--l2-*`,
  sector, shapes, seed, traps, import paths). `RunnerCommands` routes
  `gausscode-expert basis` (including `basis --help`) through the shared
  basis service; `RunnerExpert` delegates with the existing CLI.
- `TestTwoRunnerCli` now exercises expert `basis --help`, L=0 generation,
  L=1 generation/sector/directions, L=2 generation/sector, and L=1 import
  with `l1Basis`.
- Updated `docs/manual.md`, `docs/forces.md`,
  `examples/force-sets/README.md` documenting the expert basis command
  and L=1/L=2 coverage.
- Checks: full `cmake --build build --parallel 12 --target check-all`
  passed (98 default tests, 4 heavy tests, 23 legacy Python tests and
  `check_examples.py` OK); `TestBasisCli` and runner tests passed;
  clang-format dry-run and `git diff --check` clean.

# 2026-12-26: R260 fix response-SVM output and robustness findings

- Addressed the R259 audit findings:
  - `response_svm_kets` is forced to `0` whenever `response_svm` is off
    (fixed the non-SVM CSV regression where it reported the full response
    dimension); golden core rows now assert `response_svm=off` and
    `response_svm_kets=0`.
  - `ResponseSvm.h`/`ResponseSvm.cpp` add a narrow `ResponseSvmView`
    overload (`space`/`reference`/`sources`/`responseKets`/
    `overlapTolerance`) so `EngineAnalytic` no longer constructs a partial
    `PerturbativeSystem`; existing `PerturbativeSystem` overloads delegate
    to the view implementation (including `compareWithFull` gating).
  - Response SVM with no W1 sources now reports `converged` with zero
    selected kets and zero E1/E2 instead of throwing
    `selectResponseSvm: malformed system`.
  - Response option defaults are compared numerically for tolerance
    defaults when `response_svm=no` is omitted; added help/docs warning
    to set `--response-svm-max-kets` on realistic bases.
- Expanded tests: disabled-response `response_svm_kets=0` golden/CLI
  checks, default `maxKets=0` E2 parity, no-W1-source response SVM,
  invalid negative/zero response controls, response job keys, combined
  reference+response SVM, and numeric default-tolerance job keys.
- Updated `docs/manual.md`, `docs/forces.md`,
  `examples/force-sets/README.md`.
- Checks: full `cmake --build build --parallel 12 --target check-all`
  passed (98 default tests, 4 heavy tests, 23 legacy Python tests and
  `check_examples.py` OK); response/runner/SVM targeted subsets passed;
  clang-format dry-run and `git diff --check` clean.

# 2026-12-26: R259 retained response-ket SVM (Phase 4B)

- Implemented retained response-ket SVM in `EngineAnalytic` for A=3/4:
  `ResponseSvmRunOptions` carries `maxKets`, `gainTolerance` and
  `pivotTolerance`; the engine builds the selection view from the
  retained space/reference/W1 sources, runs `selectResponseSvm` from
  `ResponseSvm.h`, feeds the selected kets into the E2 solve, and records
  the row status/kets/count. A=2, `stop_at` other than W2 and
  `--response-candidates` are rejected; candidate-shape SVM remains the
  explicit Phase 4C boundary.
- `EngineCapabilities` now reports `responseSvm=true` for A=3/4 with
  `responseShapeSvm=false`; capability/check/explain print
  `response_svm: A=3..4` (or unsupported A=2) and
  `response_candidate_svm: unsupported (boundary only)`.
- Added metadata/CLI options and easy job keys:
  `--response-svm`, `--response-svm-max-kets`,
  `--response-svm-gain-tolerance`, `--response-svm-pivot-tolerance`;
  snake_case aliases and `requires` dependencies on `response-svm`.
  Records now emit `response_svm=on|off` plus `response_svm_status`,
  `response_svm_kets` and `response_svm_cases` when enabled.
- Tests: `TestTwoRunnerEngine` (retained selection, max-ket cap, stop/A=2
  rejection, candidate boundary, capabilities); `TestTwoRunnerCli`
  (easy/expert response-SVM parity, record/capability fields, option
  dependencies, A=2 and candidate rejection).
- Docs updated: `docs/manual.md`, `docs/forces.md`,
  `examples/force-sets/README.md`.
- Checks: full `cmake --build build --parallel 12 --target check-all`
  passed (98 default tests, 4 heavy tests, 23 legacy Python tests and
  `check_examples.py` OK); clang-format dry-run and `git diff --check`
  clean. Existing reference SVM/legacy SVM behavior unchanged.

# 2026-12-26: R258 reference-SVM provenance follow-ups

- Addressed the R257 audit follow-ups:
  - `SvmResult::checkpointResumed` is set only when `readCheckpoint`
    actually succeeds; `EngineAnalytic` uses it for
    `ReferenceSvmDiagnostic::resumed` and the record emits
    `reference_svm_resumed=yes` only for a real resume.
  - `svmOptionsHash` now covers `maxShapes`, `batchSize` and
    `stagnationWindow` (while keeping `maxBatches` changeable on resume
    for continuation, preserving the existing SVM CLI behavior).
  - Record checkpoint paths are percent-encoded (`%20` etc.) so spaces
    do not break the token record; added `reference_svm_cases` and, for
    multiple cases, `reference_svm_details` per-case diagnostics.
  - Default-valued `svm_*` job keys are tolerated while reference SVM is
    off; non-default keys still require `reference_svm=yes`.
  - Added performance guidance for `--svm-max-shapes` in help/docs.
- Expanded `TestTwoRunnerCli`: path-with-space checkpoint encoding,
  actual resume flag (including missing checkpoint), changed-cap
  checkpoint rejection, `reference_svm_cases`, and default-valued SVM
  job keys with reference SVM off.
- Checks: full `cmake --build build --parallel 12 --target check-all`
  passed (98 default tests, 4 heavy tests, 23 legacy Python tests and
  `check_examples.py` OK) after keeping `maxBatches` resumable (the first
  gate run caught that TestSvmCore intentionally raises `maxBatches` on
  resume; the hash now covers shape/batch/stagnation controls instead).
  Targeted `TestTwoRunnerEngine`, `TestTwoRunnerCli`,
  `TestTwoRunnerGolden`, `TestSvmApp`, `TestSvmCore`,
  `TestSvmReference`, `TestSvmL1` passed; clang-format dry-run and
  `git diff --check` clean.

# 2026-12-26: R257 reference SVM end-to-end and response-SVM boundary

- Added `ReferenceSvmRunOptions`, `ResponseSvmRunOptions` and
  `ReferenceSvmDiagnostic` to `OperatorModel.h`; `RunRequest` carries the
  reference/response SVM options and `RunResult` carries reference-SVM
  diagnostics. `EngineCapabilities` reports `referenceSvm` A=3..4 and
  `responseSvm=false`; `Engine::validate` rejects A=2 reference SVM,
  response-SVM requests and invalid SVM options.
- Extracted `trialSvmGenerator` into `Svm.h`/`Svm.cpp` and routed the
  native trial stream of `SvmCli` through it; the analytic engine runs
  `explicitReferenceSvm` for A=3/4 before perturbation, uses the
  accepted basis for the H0/response build, and records status, accepted/
  rejected counts, batches, energies, shapes, seed and checkpoint
  provenance.
- Added shared runner metadata/options for both profiles: `--reference-svm`
  (`reference_svm`), `--svm-max-shapes`, `--svm-batch-size`,
  `--svm-max-batches`, `--svm-tolerance`, `--svm-seed`,
  `--svm-checkpoint`, `--svm-resume`, plus the response boundary
  `--response-svm` and `--response-candidates`; multi-word flags have
  temporary snake_case aliases and job keys for easy. Metadata `requires`
  rules enforce reference/checkpoint/response dependencies; added
  `UInt64` metadata type for seeds.
- `RunnerServices` applies SVM options from job/CLI values, reports
  `reference_svm`/`response_svm` capability lines, and extends records
  with `reference_svm=on|off` plus status/count/energy/shape/seed/
  checkpoint/resume fields and `response_svm=off|requested`.
- Tests: extended `TestTwoRunnerEngine` (A=3 reference SVM, A=2 and
  response rejection, diagnostics/shape/energy guards) and
  `TestTwoRunnerCli` (metadata requires/aliases, easy and expert A=3
  reference SVM with checkpoint/resume, job-key SVM overrides, easy/expert
  parity, A=2 rejection, response boundary rejection, capability lines).
- Updated `docs/manual.md`, `docs/forces.md`,
  `examples/force-sets/README.md`.
- Checks: full `cmake --build build --parallel 12 --target check-all`
  passed (98 default tests, 4 heavy tests, 23 legacy Python tests and
  `check_examples.py` OK); clang-format dry-run and `git diff --check`
  clean. Legacy `gausscode-svm` behavior preserved; full Set-0 rows and
  O63/O64 boundaries unchanged.

# 2026-12-26: R256 close two-runner audit follow-ups

- Addressed the remaining R254/R255 audit findings:
  - `gausscode-easy capabilities` accepts `--particles A` as an A-context
    when no basis is supplied; `deuteron-core.inv --particles 2` now
    validates the A=2 contact-free inventory without a basis, and
    `--basis`/`--particles` must agree when both are given. The
    `many_body_ranks` line is omitted for A=2 capability output.
  - `TestTwoRunnerGolden` now also compares engine source names and
    source-split submatrices against the legacy zero-contact driver on
    the inventory-based terms (filtering the temporary zero-strength
    contact source groups from the legacy metadata).
  - `RunnerCommands` prints command help when `--help`/`-h` appears after
    a job file (while skipping option values), and `gausscode-easy job`
    now requires a FILE instead of reading stdin implicitly.
  - Expanded `TestTwoRunnerCli`: per-system core capabilities (including
    `deuteron-core.inv --particles 2` and mismatch rejection), job-mode
    full flag overrides, actual-command expert snake_case alias smoke,
    expert A=5 preflight rejection, easy A=5 run preflight rejection,
    `job FILE --help`, and missing-FILE rejection.
- Updated `docs/manual.md`, `docs/forces.md` and
  `examples/force-sets/README.md`.
- Checks: full `cmake --build build --parallel 12 --target check-all`
  passed (98 default tests, 4 heavy tests, 23 legacy Python tests and
  `check_examples.py` all OK; this closes the R254/R255 full-gate
  verification gap); clang-format dry-run and `git diff --check` clean.
  No numerical reference rows or legacy runner behavior changed.

# 2026-12-26: R255 core provenance inventories and golden contract test

- Added per-system contact-free core inventories
  `examples/force-sets/set0/{deuteron,triton,alpha}-core.inv` preserving
  `example-set0-core-{deuteron,triton,alpha}` parameter-set provenance;
  updated `set0/{deuteron,triton,alpha}-core.job` to use them. Shared
  `set0/set0-core.inv` remains the generic core example for R251 tests
  and capabilities.
- Added `cpp/tests/TestTwoRunnerGolden.cpp`: regenerates the temporary
  zero-strength derivative-contact baseline from default
  `deuteron.inv`/`set0.inv` through `gausscode-cgv2` and compares its
  numeric columns (energies/ranks/response; radii ignored per O64) with
  the committed `set0/core-golden.txt`. Updated `TestTwoRunnerCli` to
  check per-system core parameter sets in core jobs.
- Updated `examples/force-sets/README.md`, `docs/manual.md` and
  `docs/forces.md` for per-system core provenance and golden
  regeneration.
- Checks: targeted CTest `TestTwoRunnerEngine`, `TestTwoRunnerCli`,
  `TestTwoRunnerGolden`, `TestCgv2ForceSet`, `TestCgv2GoldenRows`,
  `TestCgv2Cli`, `TestSet0Cli`, `TestSet0Examples`, `TestJobSchema`
  passed; `legacy/scripts/check_examples.py` OK (reference data within
  acceptance); clang-format dry-run and `git diff --check` clean. Full
  Set-0 inventories/rows untouched; O63/O64 boundaries unchanged.

# 2026-12-26: R254 harden two-runner metadata, capabilities and layering

- Addressed the R251-R253 audit findings:
  - `RunnerMetadata.h/.cpp` moved into `gausscode_cli`; canonical CLI
    flags are kebab-case (`--force-set`, `--two-mt`, `--stop-at`,
    `--overlap-tolerance`, `--pair-h0`, `--pair-w1`, `--term-w1`) with
    temporary snake_case aliases; job keys remain snake_case. Added
    option types/defaults/choices, per-command applicability, conflicts,
    required fields, repeatability, strict boolean inline rejection and
    numeric/choice validation; per-command `--help` filters options and
    expert no longer advertises dead job keys.
  - `Engine.h`/`EngineAnalytic.cpp`: added typed `EngineCapabilities`
    body-rank range and `validateSupport`/`validate` methods; capabilities
    and `--check`/`--explain` use them. A>4, A=2 many-body and bodyRank
    2/5+ are rejected before solving; capabilities report engine name,
    per-A operator families and rank range.
  - Split `gausscode_model`, `gausscode_engine_api`,
    `gausscode_engine_analytic`, `gausscode_services` and
    `gausscode_runner` targets; moved force-set/fixture input adapters
    into `RunnerServices.cpp` so the runner headers depend only on
    `OperatorSet`/`RunRequest`/metadata. Deduplicated single-value
    parsers and pair/many-body term builders shared by both runners.
  - `writeRunnerRecord` now derives profile from `RunnerProfile`, emits
    `force_set=-` for explicit runs, and `writeRunnerOutput` accepts an
    optional stream; job mode accepts command flags as overrides.
- Updated `TestTwoRunnerEngine` (rank/particle validation),
  `TestTwoRunnerCli` (metadata/completeness/aliases/conflicts/choices,
  capability rejection, canonical flags, legacy alias smoke, expert
  preflight rejection), `docs/manual.md`, `docs/forces.md`.
- Checks: `TestTwoRunnerEngine`, `TestTwoRunnerCli` passed;
  clang-format dry-run and `git diff --check` clean (full gate rerun in
  the following split). No legacy runner behavior changed.

# 2026-12-26: R253 add metadata two-runner framework and Set-0 core slice

- Added `cpp/inc/gausscode/RunnerMetadata.h`, `cpp/src/RunnerMetadata.cpp`:
  shared command/option/job-key metadata and parser/usage generator for
  `easy` (`job`, `run`, `capabilities`) and `expert` (`solve`, `perturb`)
  profiles; `--help` works at top level and per command.
- Added shared services `cpp/inc/gausscode/RunnerServices.h`,
  `cpp/src/RunnerServices.cpp` (`operatorSetFromForceSet`, run-case and
  request builders, one record builder, shared CSV/table output) and
  `RunnerCommands.*`; no duplicate parser/record/output paths between
  runners.
- Added `gausscode-easy` (`cpp/app/GausscodeEasy.cpp`,
  `cpp/src/RunnerEasy.cpp`): Set-0 core (`profile=core`,
  `set0/set0-core.inv`) `job`/`run`/`capabilities`, A=2 no-many-body
  option handling, explicit `n/a` radii and `radii=not-computed`
  records, rejection of contact/standard inventories and radius-dependent
  options/job keys.
- Added `gausscode-expert` (`cpp/app/GausscodeExpert.cpp`,
  `cpp/src/RunnerExpert.cpp`): explicit analytic `solve` (default H0
  stop) and `perturb` (default W2) with separable pair and repeatable
  scalar 3NF/4NF terms, same shared output/record path.
- `cpp/inc/gausscode/Csv.h`, `cpp/src/Csv.cpp`, `cpp/src/TableOutput.cpp`:
  `PerturbativeRow::radiiComputed` controls explicit `n/a` radii in CSV
  and table output (default true keeps legacy behavior unchanged).
- Added `examples/force-sets/set0/{deuteron,triton,alpha}-core.job`,
  `set0/core-golden.txt` (numeric golden rows from temporary
  zero-strength-contact inventories per O63), and updated
  `examples/force-sets/README.md`, `docs/manual.md` (two-runner CLI
  parameters), `docs/forces.md` (capability map).
- `CMakeLists.txt`: `gausscode_runner` now holds the runner framework and
  links `cgv2_force_sets`; added `gausscode-easy`/`gausscode-expert`
  binaries and `TestTwoRunnerCli` (`cpp/tests/TestTwoRunnerCli.cpp`).
- Checks: `TestTwoRunnerCli`, `TestTwoRunnerEngine`, `TestSet0Cli`,
  `TestSet0Examples`, `TestCgv2ForceSet`, `TestCgv2GoldenRows`,
  `TestCgv2Cli` and `TestCli` passed; reference-data check
  (`python legacy/scripts/check_examples.py`) OK (reference data within
  acceptance); clang-format dry-run and `git diff --check` clean. Full
  Set-0 inventory, legacy
  `gausscode`/`gausscode-cgv2` behavior and golden rows remain untouched;
  radii deferred under O64, derivative contacts under O63.

# 2026-12-26: R252 add kernel-independent operator model and Set-0 analytic engine

- `cpp/inc/gausscode/OperatorModel.h`: `OperatorTerm`/`OperatorSet`
  (`PairSeparable`, `ManyBodyScalar` with bodyRank 3/4), `RunRequest`/
  `RunResult`, `RunCase`, placement/stop enums; public model carries no
  legacy kernel types.
- `cpp/inc/gausscode/Engine.h`, `cpp/src/EngineAnalytic.cpp`: initial
  `analytics-set0-core` engine using existing analytic core primitives
  (`explicitSectorStates`, `explicitSeparablePairPotential`,
  `explicitSectorManyBodyOperator`, `buildSources`,
  `perturbSecondOrder`) with the reference L=0 block only (no
  `PerturbativeSector` driver/table path), energy-only; radii explicitly
  not computed (O64). W1 supports separable pair + scalar 3NF/4NF; A=3
  4NF zero/absent preserved; W2 placement rejected in the first slice.
- `cpp/inc/gausscode/Csv.h`: `PerturbativeRow` gains `radiiComputed`
  (default true for legacy rows), plus non-serialized source split
  diagnostics.
- `CMakeLists.txt`: new `gausscode_runner` static library and
  `TestTwoRunnerEngine`; `cpp/tests/TestTwoRunnerEngine.cpp` compares
  A=2 deuteron (1S0/3S1), A=3 triton (3NF active/4NF zero) and A=4 alpha
  (3NF+4NF) energies/ranks/response/source splits against the existing
  Stage-A driver on committed toy bases, plus H0/W1 stop and W2
  rejection; radii marked not computed.
- Checks: `TestTwoRunnerEngine` passed; `clang-format --dry-run
  -Werror` and `git diff --check` clean. No legacy behavior/CSV changes.

# 2026-12-26: R251 add shared force-set core profile and set0-core inventory

- `cgv2/inc/cgv2/ForceSet.h`, `cgv2/src/ForceSet.cpp`: added
  `ResolvedForceSet::coreProfile` and an explicit `profile = core`
  inventory line (default `standard`). The core profile supports Set 0
  only, accepts a contact-free W1 inventory, rejects `DerivativeContact`
  terms/W1 tables, and leaves default Set 0/1/2 contact validation
  strict. `cgv2/tests/TestCgv2ForceSet.cpp` covers reading
  `set0-core.inv`, rejecting a contact in core profile, rejecting Set 1
  core, and requiring contacts in standard profile.
- Added `examples/force-sets/set0/set0-core.inv` (Set 0, H0 NNCommon +
  scalar 3NF, W1 separable pair + scalar 3NF/4NF, no derivative
  contacts/tables). Existing `set0/set0.inv` remains untouched.
- `docs/two-runner-plan.md`: recorded the shared core profile, new
  analytic engine (not a `PerturbativeSector` wrapper), deferred radii
  with explicit `n/a`/`radii=not-computed` (O64), and API/runtime-clean
  old-kernel boundary for the first slice.
- `docs/open-items.md`: added O63 (high priority derivative-contact
  analytic redesign) and O64 (deferred radii/proton/charge-radius);
  `docs/README.md` range updated to O01–O64; marked
  `docs/cgv1-app-split-plan.md` superseded by the two-runner plan.
- Checks: `TestCgv2ForceSet` passed; `clang-format --dry-run -Werror`
  and `git diff --check` clean; Markdown relative-link check 0 missing.
  No numerical changes.

# 2026-12-26: R250 add two-runner restructuring plan

- Added `docs/two-runner-plan.md`: two runners (`gausscode` high-level,
  `gausscode-expert` low-level; temporary high-level name
  `gausscode-easy`), B-lite `OperatorTerm`/`OperatorSet` +
  `RunRequest`/`RunResult`, metadata-driven command/option profiles,
  replaceable analytic/legacy/next engine ports, thin Set-0 core first
  slice with 3NF/4NF first-class, W1 derivative contacts disabled in
  `set0-core` (full Set-0 preserved), zero-strength-contact baseline
  procedure for golden rows, and reference-SVM initial scope with
  response-SVM boundary.
- Indexed `docs/two-runner-plan.md` in `docs/README.md` and marked
  `cgv1-app-split-plan.md` as superseded for the next phase.
- No code or numerical changes. Checks: Markdown relative-link check
  (0 missing), `docs/two-runner-plan.md` has no lines >100 columns,
  `git diff --check` clean.

# 2026-12-26: R249 trapped unitary tetraneutron benchmark (TetraneutronBenchmark.txt)

- Ran the trapped unitary 4n benchmark in `docs/TetraneutronBenchmark.txt`
  (nonlocal rank-one singlet separable 2NF `R=1 fm`,
  `g2=-41.4710733 MeV`, `Kmass=41.4710733 MeV fm^2`, lowest
  `L^pi=0^+` 2+2 fixed-spin sector). Mapped to Set-2 H0
  `SeparablePair singlet=-41.4710733 triplet=0 range=1.0` with
  zero-strength spin-local basis force (`range=2.0`), sector
  `0,0,0,4,1` (`L=0,S=0,J=0,T=2,parity=+`), `two_mt=-4`,
  `stop_at=H0`, and a temporary fixture with `mN=938.91799983344` to
  match `Kmass`. Bases came from committed `examples/force-sets/bases/alpha_*.txt`
  trial widths scaled to `qref=16x` for `x>=0.1`, with 1280/1920 shapes
  of the unscaled `qref=1` multi-scale family at `x<=0.02`.
- Matched trap `x=1`: `E0=974.570223 MeV`, `eps4=5.875000003` vs exact
  `5.875` (`47/8`); table CG `E4int=974.570255041` (difference
  `-0.032 keV`). Finite frequencies with `overlap_tolerance=1e-12`
  (default `1e-8` drops diffuse directions; at `x=0.1`, 640 shapes gave
  `+6.29 keV` at `1e-8` vs `+0.43 keV` at `1e-12`):
  `(x, gausscode E4int [MeV], dE vs CG [keV])`:
  `(1, 974.570223, -0.032)`, `(0.98, 953.016545, -0.032)`,
  `(0.95, 920.730291, -0.029)`, `(0.9, 867.049141, -0.024)`,
  `(0.8, 760.259781, -0.023)`, `(0.75, 707.210006, -0.022)`,
  `(0.6, 549.907635, -0.021)`, `(0.5, 447.128939, -0.015)`,
  `(0.25, 203.023432, -0.035)` (all 640 shapes); `(0.1, 72.836581,
  +0.083)` (1280); `(0.02, 12.976729, +5.881)` (1920); `(0.01,
  6.302027, +7.104)` and `(0.005, 3.089437, +10.247)` (1280).
  Weaker traps need larger bases (benchmark CG uses 4023/6023 shapes;
  1280-shape runs at `x=0.002` were still `+125 keV` high).
- Direct `x=0.25` 640-shape H0 timing (`OPENBLAS_NUM_THREADS=1`):
  13.83/5.09/3.17 s at 1/4/8 OpenMP threads, unchanged energy.
- Docs: indexed `TetraneutronBenchmark.txt` in `docs/README.md`,
  `README.md` and the `docs/testing.md` benchmark reproduction section;
  committed `docs/TetraneutronBenchmark.txt` with the indices and
  reproduction notes. No code or reference-data changes. Checks:
  Markdown relative-link check (0 missing) and `git diff --check` clean.

# 2026-12-26: R248 optimize remaining H0 assembly setup and combination loops

- `cpp/src/ExplicitSpin.cpp`: `prepareSeparableSetup` gained a
  `withPairBlocks` switch so many-body assembly skips unused pair blocks;
  `buildExplicitSpinPrimitive` builds one shared setup for pair and
  many-body assembly. Hoisted `subsetFrames(A, bodyRank)` out of the
  shape-pair/permutation loops (once per term), parallelized the pair and
  many-body final symmetrization loops, and parallelized the
  `buildExplicitSpinPrimitive` `N*N` Hamiltonian/proton combination loops
  using the same `kParallelMinShapes = 16` threshold.
- Direct 640-shape H0 timing after R248 (OPENBLAS_NUM_THREADS=1):
  triton 1/4/8 threads 10.95/8.12/8.01 s (R247: 12.16/8.62/8.33);
  alpha 46.76/17.70/13.60 s (R247: 59.31/22.12/16.99).
- `docs/open-items.md`: O62 updated to leave only non-shared setup
  (`prepareSeparableSetup`), canonicalize/LAPACK eigensolves,
  `buildExplicitSectorMatrices` serial prefix, and threshold tuning.
- Gates: `TestPerturbativeLevels`, `TestPpiH0`, `TestSet0A3A4` passed
  (3/3 in 52.53 s); full `check-all --parallel 12` passed (default 95/95
  in 137.59 s, heavy 4/4 in 114.85 s, legacy 23/23 in 22.991 s,
  reference data OK 43.3 s); `clang-format --dry-run -Werror` and
  `git diff --check` clean. No CSV/record changes.

# 2026-12-26: R247 parallelize H0 pair/3NF assembly and adopt direct OpenMP timing

- `cpp/src/ExplicitSpin.cpp`: added one universal shape threshold
  (`kParallelMinShapes = 16`, under `_OPENMP`) and
  `#pragma omp parallel for schedule(dynamic, 1) if(n >= kParallelMinShapes)`
  over the shape-row loop in `explicitSeparablePairPotential` and
  `explicitSectorManyBodyMatrix`; each output element is written by one
  row iteration (diagonal twice in the same iteration).
- `TestPerturbativeLevels`: added 24-shape A=3/A=4 serial-vs-OpenMP-4
  parity checks for both H0 assembly functions.
- `docs/testing.md`: added "OpenMP timing" protocol (direct binary runs
  with explicit `OMP_NUM_THREADS=1/4/8`, `OPENBLAS_NUM_THREADS=1`,
  repeated wall/user/sys timings, `stop_at=H0`). Direct 640-shape H0
  timings (OPENBLAS_NUM_THREADS=1): triton sequential 11.19 s -> 10.41 s
  (4 threads) / 10.30 s (8) before, 12.16 -> 8.62 / 8.33 after; alpha
  57.11 -> 54.19 / 53.90 before, 59.31 -> 22.12 / 16.99 after. Threshold
  sweep alpha n=8/16/32: 0.075/0.075, 0.098/0.073, 0.208/0.108 s
  (1 vs 4 threads).
- `docs/open-items.md`: added O62 (`cgv2` prefix) for remaining serial
  `buildExplicitSpinPrimitive` N*N assembly, `prepareSeparableSetup`,
  canonicalize/LAPACK eigensolves, `buildExplicitSectorMatrices` serial
  prefix, and threshold tuning; updated `docs/README.md` range to O01–O62.
- Gates: `TestPerturbativeLevels`, `TestPpiH0`, `TestSet0A3A4` passed;
  full `check-all --parallel 12` passed (default 95/95 in 142.15 s,
  heavy 4/4 in 107.59 s, legacy 23/23 in 21.697 s, reference data OK
  41.9 s); `clang-format --dry-run -Werror` on changed C++ files,
  `git diff --check` and Markdown link check clean. No CSV/record changes.

# 2026-12-26: R246 commit and document benchmark specifications

- Committed the two external benchmark sources under `docs/`:
  `TrineutronBenchmark.txt` (trapped unitary 3n specification and HO
  reference table) and `SU4_CG_2NF_3NF_Benchmarks.txt` (SU(4)-invariant
  normalized separable 2NF+3NF CG benchmarks for triton/alpha).
- Documented both in `docs/README.md` (index and reading order),
  root `README.md` (documentation list), and `docs/testing.md`
  "Committed benchmark specifications", including the R225 3n L=1
  reproduction (`triton_l1_320/640` vs `9.379206842`/`4.659993088` MeV)
  and the 320-shape A=4 alpha check: harder `-30.100800265` vs
  `-30.100820276`, zero-3NF `-35.508104240` vs `-35.508110170`, and
  range-matched `-37.417399120` vs `-37.417407784` MeV (+0.020,
  +0.0059 and +0.0087 keV), with the Kmass/temporary-fixture
  `mN=938.91799983344` and range-matched basis note.
- Checks: `cmake --build build --target gausscode` passed; Markdown
  relative-link check (0 missing) and `git diff --check` clean. No code
  or solver changes.

# 2026-12-26: R245 add realistic A=4 alpha L=0/L=1/L=2 examples and bases

- Committed deterministic A=4 alpha trial bases under
  `examples/force-sets/bases/`: `alpha_{160,320,640}.txt` (L=0),
  `alpha_l1_{160,320,640}.txt` (fixture sector `1 0 2 0 -1`) and
  `alpha_l2_{160,320,640}.txt` (fixture sector `2 0 4 0 1`); seed 817,
  zero spin-local base force and `traps 0.0`.
- Added realistic examples
  `examples/force-sets/realistic/alpha_l0_640.job` (L=0 S=0 J=0 T=0
  parity=+, free space), `alpha_l1_640.job` (L=1 S=0 J=1 T=0 parity=-,
  trap 5.0) and `alpha_l2_640.job` (L=2 S=0 J=2 T=0 parity=+, trap
  5.0), all with `two_mt = 0`, Set-0 inventory, 640-shape bases and the
  commented force-override/stop-level cookbook; 160/320-shape alpha
  bases are available as overrides.
- Extended `TestCgv2Cli` realistic coverage for all three alpha jobs,
  named sectors, `two_mt = 0`, and all nine alpha bases (160/320/640
  for L=0/L=1/L=2); synced `examples/force-sets/README.md`,
  `examples/README.md`, `docs/manual.md`, `docs/forces.md`,
  `docs/testing.md`, `docs/ui.md` and `cgv2/README.md`.
- Checks: `TestCgv2Cli` and `TestSet0/1/2Examples` passed (4/4 in
  88.73 s); `TestGausscodeUi` passed (85 tests in 62.510 s); direct
  `--format table` runs for all three alpha L=0/L=1/L=2 jobs passed;
  `clang-format --dry-run -Werror` on `TestCgv2Cli.cpp`,
  `git diff --check` and the Markdown relative-link check (0 missing)
  clean. No solver, CSV or record changes.

# 2026-12-25: R244 add realistic L=0/deuteron examples and override cookbook

- Added `examples/force-sets/bases/triton_640.txt` (640-shape L=0 trial
  base, seed 513, zero base force/traps; matching 320-shape `triton.txt`).
- Added realistic examples
  `examples/force-sets/realistic/deuteron_160.job` (A=2 L=0 channel
  path, 160-shape deuteron base, trap 0.5) and
  `triton_l0_320.job`/`triton_l0_640.job` (3H L=0 named sector
  `L=0, S=1/2, J=1/2, T=1/2, parity=+`, `two_mt = -1`, free space).
- Added commented force-parameter override examples (pair `pair_h0_*`
  a/r_e target keys with the exactly-two-of-a/r_e/R note, H0 `term`,
  W1 `term_w1`, `no_h0_3nf`/`no_w1_3nf`/`no_w1_4nf`) to the realistic
  L=0/L=1/L=2 jobs, plus the `stop_at = H0` note that the summary still
  lists the full H0+W1 inventory.
- Extended `TestCgv2Cli` realistic coverage for the L=0 320/640 jobs
  and A=2 deuteron job (`job --check`/`--explain`, no-sector check);
  synced `examples/force-sets/README.md`, `examples/README.md`,
  `docs/manual.md`, `docs/forces.md`, `docs/testing.md`, `docs/ui.md`
  and `cgv2/README.md`.
- Checks: `TestCgv2Cli` and `TestSet0/1/2Examples` passed (4/4 in
  38.49 s); `TestGausscodeUi` passed (85 tests in 34.197 s); direct
  `--format table` runs for `deuteron_160.job`, `triton_l0_320.job`
  and `triton_l0_640.job` passed; `clang-format --dry-run -Werror` on
  `TestCgv2Cli.cpp`, `git diff --check` and the Markdown relative-link
  check clean. No solver, CSV or record changes.

# 2026-12-25: R243 commit realistic A=3 L=1/L=2 example jobs and bases

- Committed deterministic direction-bearing triton trial bases under
  `examples/force-sets/bases/`: `triton_l1_320.txt`, `triton_l1_640.txt`
  (seed 513, `--orbital-l 1`, fixture sector `1 1 3 3 -1` for 3n L=1)
  and `triton_l2_320.txt`, `triton_l2_640.txt` (seed 513,
  `--orbital-l 2`, fixture sector `2 1 3 1 1` for 3H L=2); all use
  zero spin-local base force and `traps 0.0`.
- Added `examples/force-sets/realistic/triton_l1_640.job` (3n L=1 trap,
  named sector, `two_mt = -3`) and `triton_l2_640.job` (3H L=2 trap,
  named sector, `two_mt = -1`), using the Set-0 inventory and the
  640-shape bases; the matching 320-shape bases are noted for
  convergence comparisons. Both pass `job --check` and full
  `--format table` runs.
- Extended `TestCgv2Cli` to check both realistic jobs, both 320-shape
  bases, named sectors and `two_mt` via `--check`/`--explain`; synced
  `examples/force-sets/README.md`, `examples/README.md`,
  `docs/manual.md`, `docs/forces.md`, `docs/testing.md`, `docs/ui.md`
  and `cgv2/README.md`.
- Checks: `TestCgv2Cli` passed (38.15 s); `TestGausscodeUi` passed
  (85 tests in 37.596 s); direct `--check`/`--format table` runs for
  both realistic jobs passed; `clang-format --dry-run -Werror` on
  `TestCgv2Cli.cpp`, `git diff --check` and the Markdown relative-link
  check (0 missing) clean. No solver, CSV or record changes.

# 2026-12-25: R242 fix A=5/6 example cgv2 commands and L=1/L=2 docs

- The A=5/6 force-set example jobs (`examples/force-sets/set{0,1,2}/
  {a6,nalpha}.job`) now include active `component = 0`, so direct
  `gausscode-cgv2 job <file> --check`/`--explain`/`--format table` runs
  succeed; cgv1 still runs them with the documented unknown-key warning.
  Updated `TestCgv2Cli` to run all 15 committed jobs directly through
  cgv2 without a hidden component override and to check `--explain`;
  synced `examples/force-sets/README.md`, `docs/manual.md`,
  `docs/testing.md` and `cgv2/README.md`.
- Replaced the ambiguous current-doc `L=1/2` shorthand with `L=1 or
  L=2` in `README.md`, `docs/*.md` (excluding historical worklog
  entries) and `cgv2/README.md`, and fixed `README.md`'s `--sector`
  wording to include L=1. Source comments were left for a separate
  comment-only pass.
- Checks: `TestCgv2Cli` and `TestSet0/1/2Examples` passed (4/4 in
  37.66 s); direct cgv2 `--check` for all six A=5/6 jobs passed;
  `clang-format --dry-run -Werror` on `cgv2/tests/TestCgv2Cli.cpp`,
  `git diff --check` and the Markdown relative-link check (0 missing)
  clean. No solver, CSV or record changes.

# 2026-12-25: R241 clarify cgv2 many-body summary is inventory

- Added a `many-body inventory:` heading and indented term/source lines
  to `writePerturbativeSummary` so terms listed at `stop_at = H0` (for
  example W1 3NF/4NF) are clearly inventory contents rather than an
  assertion that they were evaluated. `job --explain` retains its
  `manybody:` lines; optional audit polish was left untouched.
- Updated `docs/manual.md` (sample and explanation), `docs/forces.md`,
  `docs/testing.md`, and the `TestReport`/`TestCgv2Cli` assertions.
- Checks: `TestReport` and `TestCgv2Cli` passed (2/2 in 39.38 s);
  clang-format dry-run on changed C++ files, `git diff --check`, and the
  Markdown relative-link check (0 missing) clean. No CSV, record or
  numerical changes.

# 2026-12-25: R240 show resolved many-body terms in cgv2 summary/explain

- Extended `PerturbativeSummaryContext` with
  `PerturbativeSummaryManyBody` entries and updated
  `writePerturbativeSummary` to list resolved H0/W1 3NF/4NF terms by
  placement, body rank, label, full-precision kappa/strength and source.
  `gausscode-cgv2` passes the resolved `ResolvedForceSet` terms to the
  summary and `job --explain` prints matching `manybody:` lines; CSV,
  record and `manybody` command behaviour are unchanged.
- Updated `docs/manual.md`, `docs/forces.md`, `docs/testing.md` and the
  `TestReport`/`TestCgv2Cli` assertions. This commit also includes the
  pending R239 documentation retirement batch (archive moves, index/link
  updates and `archive/README.md`).
- Checks: `TestReport` and `TestCgv2Cli` passed (2/2 in 34.26 s);
  clang-format dry-run on changed C++ files and `git diff --check` clean.
  No CSV, record or numerical changes.

# 2026-12-25: R239 retire implemented plans and assessments to docs/archive

- Archived the completed/superseded plans and assessments:
  `docs/force-set-refactor-plan.md` (implemented O44),
  `docs/cli-ui-plan.md` (implemented O47/O55),
  `docs/test-suite-split-plan.md` (implemented R165/R167/R168) and
  `docs/refacCGv1.md` (assessment superseded by the cgv1 app split) to
  `docs/archive/`; deleted the unreferenced tracked backup
  `docs/CG_FewBodyBAK.tex`.
- Updated `docs/archive/README.md`, `docs/README.md` (index, status
  legend for `design`/`frozen`, reading order), root `README.md`,
  `docs/forces.md`, `docs/ui.md`, `docs/testing.md`,
  `docs/a6-all-component-plan.md`, `docs/cgv2.md` (archive link and stale
  `cpp/app` path) and `docs/open-items.md` pointers. Marked `ui.md`
  frozen/deprecated and kept `cgv1-app-split-plan.md`/`cgv2.md`/
  `a6-all-component-plan.md` active/reference.
- Documentation-only change; included with the next code-related commit
  (R240). No code, tests or reference data changed in this split.

# 2026-12-25: R238 named sector syntax

- Shared `parseSector` in `Cli.cpp` now accepts both the legacy
  positional `L,twoS,twoJ,twoT,parity` form and the named
  `L=0, S=1/2, J=1/2, T=1/2, parity=+` form (case-insensitive keys,
  arbitrary field order, whitespace trimming, parity `+`/`-`/`+1`/`-1`,
  integer/fraction/decimal half-integers; duplicate/unknown/missing
  fields and invalid couplings rejected). Added `sectorNamedText` in
  `Sector.h/.cpp`; removed the duplicate cgv2 local parser so
  `gausscode`/`gausscode-cgv2` share one implementation.
- cgv2 templates and `job --explain` emit the canonical named form;
  `template --sector` canonicalizes input; `JobSchema` metadata and
  usage/help text updated; force-set example comments and docs
  (`manual.md`, `cgv2.md`, `forces.md`, `testing.md`, `ui.md`,
  `README.md`, `cgv2/README.md`) synced.
- Python UI `a3.py` now parses both sector forms and writes the named
  form; its tests cover named base jobs and parity rejection.
- Checks: `TestJobSchema`, `TestLegacyApp`, `TestCgv2Cli`, `TestBasisCli`
  passed (4/4 in 35.02 s); `TestCli`, `TestReport`, `TestJobFile`,
  `TestSet0/1/2Examples` passed (7/7 in 73.34 s); Python UI tests passed
  (85 tests in 37.90 s); clang-format dry-run on changed C++ files and
  `git diff --check` clean. No solver or numerical changes.

# 2026-12-25: R237 summary negative-zero and width hardening

- Normalize rounded negative zero in the cgv2 `--format table` summary
  through a summary-local `summaryFixed6` helper (`-0.000000` becomes
  `0.000000`); the wide grid keeps its existing numeric formatting.
- Extended `TestReport` with <=100-column line-width assertions for the
  compact and legacy summaries and a small-negative-value regression
  covering negative-zero normalization; updated the `TestReport` gate
  description in `docs/testing.md`.
- Checks: `TestReport` and `TestCgv2Cli` passed (2/2 in 37.84 s);
  clang-format dry-run on changed C++ files and `git diff --check` clean.
  No solver, CSV or record changes.

# 2026-12-25: R236 add cgv2 table summary and wide output formats

- `gausscode-cgv2` `--format` and job key `format` now accept
  `csv|table|wide`: `table` prints a compact vertical summary modeled on
  the `gausscode_ui` summary (per-channel blocks with E0/E1/E2/
  E_cumulative and radii/deltas, formatted pair H0/W1 and H0 a/r_e,
  optional proton/charge radii and response-SVM status, compact
  provenance footer), `wide` preserves the aligned grid, and `csv` stays
  the default. The `gausscode`/cgv1 `csv|table` behavior is unchanged.
- Added `PerturbativeSummaryContext`/`writePerturbativeSummary` and
  pair-strength/observable formatting helpers in `TableOutput`; updated
  `JobSchema` metadata/template (`format = table   # csv|table|wide`),
  force-set example job comments, and docs (`manual.md`, `cgv2.md`,
  `forces.md`, `testing.md`, `cgv2/README.md`, `README.md`).
- Checks: `TestReport`, `TestJobSchema`, `TestCgv2Cli` passed; targeted
  CTest suite
  `TestCgv2{Cli,GoldenRows,Invariants,Adapter,Capabilities,ForceSet,StateExport}`,
  `TestSet0/1/2Examples`, `TestExampleJobs`, `TestReport`, `TestJobSchema`
  passed (14/14 in 40.69 s); clang-format dry-run on changed C++ files
  and `git diff --check` clean. No solver, CSV, record or numerical
  changes.

# 2026-12-25: R235 rename force-set toy-base directory

- `git mv examples/force-sets/fixtures examples/force-sets/toy-bases`;
  the five committed tiny hand-authored bases keep their file names, and
  the directory now explicitly marks them as toy inputs. `bases/` remains
  the realistic-base directory.
- Updated all 15 `examples/force-sets/setN/*.job` files (basis paths and
  toy-basis comments), `cpp/src/JobSchema.cpp` template defaults, C++
  tests, Python UI basis discovery/roles (`committed toy basis`,
  `committed toy bases N/5 ok`) and its tests, plus current docs and
  READMEs. Historical worklog entries are preserved.
- Checks: targeted build; CTest
  `TestCgv2{Cli,GoldenRows,Invariants,Adapter,Capabilities,ForceSet,StateExport}`,
  `TestSet0/1/2Examples`, `TestSvmApp`, `TestLegacyApp`,
  `TestJobSchema`, `TestExampleJobs` passed (15/15 in 38.00 s);
  `python3 scripts/tests/test_gausscode_ui.py` passed (85 tests in
  32.78 s); clang-format dry-run on changed C++ files and
  `git diff --check` clean.
- No solver, numerical, or job-key behavior change.

# 2026-12-25: R234 comment existing job-file examples

- Expanded comments in all 15 `examples/force-sets/setN/*.job` files and
  all 5 `examples/jobs/*.job` files without changing active keys or
  values. Comments cover `system`, `basis` (including realistic-base
  override pointers), `inventory`, `force_set`, `omega0` trap rules,
  `levels`, A=2 `no_w1_*` flags, A=3/4 `sector`/`two_mt`, A=5/6
  `channel`/`component`, Set-1 `nn_table_w1`, optional run/output keys
  and dense `term`/`nn_table`/`separable_pair`/`eigen`/memory/profile
  options, plus `job --keys` and `job --explain` pointers.
- Updated `examples/force-sets/README.md` and `examples/jobs/README.md`
  to mention the realistic-basis override pattern and commented examples.
- Tests: `TestExampleJobs`, `TestSet0/1/2Examples`, `TestCgv2Cli` and
  `TestJobFile` passed (7/7 in 35.64 s including ExportFixtures).
- Documentation/example-only change; no solver or output changes.

# 2026-12-25: R233 move cgv2 CLI source into cpp/app

- `git mv cgv2/app/GausscodeCgv2.cpp cpp/app/GausscodeCgv2.cpp`; all
  executable sources now live under `cpp/app/`. The `gausscode-cgv2`
  target remains in `cgv2/CMakeLists.txt` with the relative source path
  and keeps the established binary path `build/cgv2/gausscode-cgv2`.
- `cgv2/` remains the force-set library and tests module
  (`inc/cgv2`, `src`, `tests`). No numerical or CLI behavior change.
- Docs synced: `AGENTS.md`, `cgv2/README.md`, `docs/cgv2.md` (layout
  tree and paths), `docs/solver.md` module map,
  `docs/cgv1-app-split-plan.md`, `docs/open-items.md` O54 path note and
  the R233 worklog entry. Historical worklog entries are preserved.
- Also included the pending docs-only O60/O61 residual-risk notes from the
  prior documentation pass.
- Checks: `TestCgv2Cli` passed (0 failures); `check-all --parallel 12`
  passed (default 95/95 in 139.97 s, heavy 4/4 in 113.31 s, legacy 23/23
  and reference data OK 46.6 s); clang-format dry-run on the moved file
  and `git diff --check` clean.

# 2026-12-25: Document non-blocking R232 migration risks (O60/O61)

- Added O60 (R232 residual risks: mode-specific direct/legacy help,
  legacy pt-report header, partial `GausscodeMain` record/output
  decomposition, structural metadata parser-coverage test, text-sniff
  legacy/force-set routing, and `gausscode-legacy` binary visibility) and
  O61 (deferred nn2b-table compatibility / Set-1 W1 table policy) to
  `docs/open-items.md`; updated the open-items range in `docs/README.md`.
- `docs/cgv1-app-split-plan.md` gains a "Residual non-blocking risks"
  section and O60/O61 pointers; `docs/manual.md` documents the help/report
  limitations.
- Documentation-only change; no code or tests; included with the next
  code-related commit (R233).

# 2026-12-25: R232 audit fixes for the R226-R231 migration

- Decomposed the cgv1 orchestration into `gausscode_apps`
  (`GausscodeMain.cpp` shared parsing/routing/output, new
  `GausscodeDirectHandler.cpp` for direct memory/dispatch/display and
  `GausscodeLegacyHandler.cpp` for legacy inventory/validation/solve/
  pt-report), leaving `gausscode_cli` as metadata/parsers/fixture I/O;
  apps link `gausscode_apps`, tests link only the small CLI library.
- cgv2 key metadata is authoritative: `applyJobKey` rejects non-metadata
  keys before the parser chain and reports metadata keys without a parser;
  `TestCgv2Cli` drives every metadata key through a dummy job override to
  verify a parser branch exists. `job --keys` now rejects unexpected
  arguments with a clear message.
- Legacy routing sniffs inventory content (`force_set =` vs
  `prescription =`) so force-set inventories are rejected even without a
  `force_set` job key; mode routing runs before the basis requirement.
- App UX: basis/SVM/cgv1 usage and parse diagnostics use the invoked
  program name; tests check app help output. Docs updated:
  `docs/forces.md` standalone apps/routing and O58/O59 pointers,
  `docs/manual.md`, `docs/testing.md` (current 95-test gate row and
  R232 app checks), `docs/solver.md` library/module map, `docs/cgv2.md`
  metadata authority, `docs/cgv1-app-split-plan.md` status, O58/README.
- Targeted tests passed: `TestCgv2Cli`, `TestJobSchema`, `TestBasisCli`,
  `TestSvmApp`, `TestDirectApp`, `TestLegacyApp`, `TestJobFile`.
  Full migration gates passed: `check-all --parallel 12` default 95/95 in
  143.01 s, heavy 4/4 in 110.50 s, legacy 23/23 in 23.537 s, reference
  data OK 47.8 s; clang-format dry-run on changed C++ files and
  `git diff --check` clean; GCC/OpenMP-off portability build of apps and
  app tests passed.

# 2026-12-25: R231 gausscode-legacy test/reference app

- Added thin `cpp/app/GausscodeLegacy.cpp` target `gausscode-legacy`
  using the shared Legacy mode: requires an inventory, rejects dense jobs
  (pointer to `gausscode-direct`) and force-set jobs (pointer to
  `gausscode-cgv2`), and preserves legacy prescription/table-driven/PPI/W2
  paths for tests/reference only. The permanent `gausscode` facade remains
  in-process and behavior-compatible; O59 tracks retirement evaluation.
- Tests: new `TestLegacyApp` compares a tiny su4-study H0 legacy job CSV
  between the facade and `gausscode-legacy` and checks routing
  rejections; `TestLegacyApp` passed (0 failures).
- Docs: `docs/manual.md`, `docs/testing.md`, `docs/open-items.md`
  (O58 moved to done, O45 back to highest active follow-up),
  `docs/README.md`, `docs/cgv1-app-split-plan.md` and `docs/worklog.md`
  updated.
- Full migration gates passed after R231: `check-all --parallel 12`
  default 95/95 in 143.23 s, heavy 4/4 in 108.01 s, legacy 23/23 in
  21.996 s, reference data OK 43.3 s; clang-format dry-run on all changed
  C++ files and `git diff --check` clean.

# 2026-12-25: R230 gausscode-direct app and facade routing

- Moved the cgv1 app orchestration into
  `cpp/src/GausscodeMain.cpp`/`cpp/inc/gausscode/GausscodeMain.h` in
  `gausscode_cli` as `runGausscodeMain(args, mode, programName)` with
  Facade/Direct/Legacy modes. `cpp/app/Gausscode.cpp` is now a thin
  permanent facade; new `cpp/app/GausscodeDirect.cpp` target
  `gausscode-direct` rejects inventory/perturbative jobs and basis/SVM
  subcommands with pointers to the dedicated apps/cgv2/legacy.
- Routing: no inventory -> direct; inventory -> cgv2/legacy pointer in
  direct mode; facade preserves the legacy cgv1 behavior unchanged.
- Tests: new `TestDirectApp` compares dense-job CSV bytes from the facade
  and `gausscode-direct`, checks inventory-job rejection and basis/SVM
  routing; `TestCli`/targeted tests pass.
- Docs: `docs/manual.md`, `docs/testing.md` and `docs/worklog.md`
  updated.
- Checks: `TestDirectApp` passed (0 failures); clang-format clean. Full
  migration gates run before landing the split series.

# 2026-12-25: R229 gausscode-svm app

- Extracted `runSvmCommand` from `cpp/app/Gausscode.cpp` into
  `cpp/src/SvmCli.cpp`/`cpp/inc/gausscode/SvmCli.h` in `gausscode_cli`.
  Added thin `cpp/app/GausscodeSvm.cpp` target `gausscode-svm`; the
  frozen `gausscode svm` path remains a compatibility alias calling the
  same entry point with the original error prefix.
- Tests: new `TestSvmApp` compares accepted fixture bytes from
  `gausscode-svm` and `gausscode svm` and checks rejection status;
  `TestSvm`/targeted tests pass.
- Docs: `docs/manual.md`, `docs/testing.md` and `docs/worklog.md`
  updated.
- Checks: `TestSvmApp` passed (0 failures); clang-format clean. Full
  migration gates run before landing the split series.

# 2026-12-25: R228 gausscode-basis app

- Extracted `runBasisCommand` from `cpp/app/Gausscode.cpp` into
  `cpp/src/BasisCli.cpp`/`cpp/inc/gausscode/BasisCli.h` in
  `gausscode_cli`. Added thin `cpp/app/GausscodeBasis.cpp` target
  `gausscode-basis`; the frozen `gausscode basis` path remains a
  compatibility alias calling the same entry point with the original
  error prefix.
- Tests: new `TestBasisCli` compares generated fixture bytes from
  `gausscode-basis` and `gausscode basis` for L=0 and L=1 sector cases and
  checks rejection status; `TestBasisGen`/targeted tests pass.
- Docs: `docs/manual.md`, `docs/testing.md` and `docs/worklog.md`
  updated.
- Checks: `TestBasisCli` passed (0 failures); clang-format clean. Full
  migration gates run before landing the split series.

# 2026-12-25: R227 shared gausscode_cli library and front-end policies

- Added `gausscode_cli` static library (`cpp/inc/gausscode/Cli.h`,
  `JobSchema.h`, `FixtureIo.h`; `cpp/src/Cli.cpp`, `JobSchema.cpp`,
  `FixtureIo.cpp`): shared scalar parsers/converters (`parseDouble`,
  `parseInt`, `splitComma/Words`, `parseTerm`, `particleCount`,
  `parseSector`, `parseSeparablePair`, force-set/solver/format parsers),
  cgv2 job-key metadata seed/prompts, per-front-end key policies
  (`isCgv1NativeJobKey`, `isCgv1PythonOnlyJobKey`, `isPhysConstJobKey`,
  `isCgv2KnownJobKey`) and shared fixture/basis I/O (`FixtureSpec`,
  `writeFixtureFile`, `headBasis`, `geomGrid`, `parseSeedFlag`,
  `readNumbersFile`, `checkWidthMatrix`, `basisFromWidthsFile`,
  `applyDirectionsFile`).
- `cpp/app/Gausscode.cpp` now uses the shared library and policy helpers;
  `cgv2/app/GausscodeCgv2.cpp` uses shared metadata/template/suggestion
  helpers instead of the local R226 copies. cgv1 and cgv2 option structs
  remain separate; cgv1 warning/provenance and cgv2 strict rejection
  policies are preserved.
- Tests: new `TestJobSchema` covers metadata, policies, suggestions,
  template text and shared parsers; `TestJobFile` and `TestCgv2Cli`
  pass with unchanged behavior.
- Checks: targeted `TestJobSchema`, `TestJobFile`, `TestCgv2Cli`
  passed; clang-format clean. Full migration gates run before landing the
  split series.

# 2026-12-25: R226 cgv2 force-set job-file ergonomics

- `cgv2/app/GausscodeCgv2.cpp`: added `template SYSTEM [--force-set N]
  [--sector S] [--out FILE]` (commented runnable force-set-only template,
  default set 0, default example basis/inventory paths, A=3/4 sector and
  A=5/6 component lines), `job --explain` (resolved values with
  job/fixture/default provenance, pair records and capability verdict,
  no solve/write), `job --keys [SYSTEM]` and a key-metadata seed table
  (R227 `gausscode_cli` input). Unknown job keys now include alias/edit-
  distance suggestions (`trap` -> `omega0`, `stop` -> `stop_at`,
  `protons` -> `two_mt`) plus the known-key list; `stop_at` validates
  `H0|W1|W2` with an explicit allowed-value message.
- Tests: `cgv2/tests/TestCgv2Cli.cpp` adds template (including A=4 L=1
  sector override, default set, rejections and `job --check` round trip),
  `job --keys`, `job --explain`, alias suggestions and stop_at error
  checks; existing job tests unchanged.
- Docs: `docs/cgv2.md`, `docs/manual.md` and `docs/worklog.md` updated.
- Checks: `TestCgv2Cli` passed (0 failures); clang-format clean on
  changed C++ files. Full migration gates are run before landing the
  split series (R226-R231).

# 2026-12-25: cgv1 app split plan self-consistency revisions (O58/O59)

- Revised `docs/cgv1-app-split-plan.md`: O58 is the umbrella
  "cgv2-first CLI migration and cgv1 app split"; R226 is phase 0 cgv2
  job-file ergonomics (force-set-only templates, `job --explain`,
  diagnostics) and is not an app split. The cgv1 app is feature-frozen
  and behavior-frozen while decomposed; `gausscode_core` stays
  numerically unchanged; new `gausscode_cli` holds shared key
  metadata/parsers, per-front-end policies and fixture/basis I/O.
- Decisions: `gausscode` remains a permanent thin in-process
  compatibility facade; O59 evaluates its retirement after the
  O58/R231 migration; `gausscode-legacy` is test/reference-only; the
  Python UI is frozen and deprecated; `gausscode basis` remains the
  temporary basis-generation path until R228. W2 note: cgv2 has no
  explicit W2 placement (`--stop-at W2` is the iterated W1 term);
  explicit W2 is a direct first-order expectation if ever needed, so
  legacy W2/N2LO/PPI/table-driven paths stay test/reference-only.
- `docs/open-items.md`: expanded O58, added O59 and marked O55
  frozen/deprecated; `docs/README.md` and `docs/ui.md` synced.
- Documentation-only change; no code or tests. R226 is not started.

# 2026-12-25: cgv1 app split plan and UI freeze (O58)

- Filed `docs/cgv1-app-split-plan.md` as the active highest-priority plan
  (O58): cgv2-first force-set CLI, shared CLI/job schema, extraction of
  `gausscode-basis`/`gausscode-svm`/`gausscode-direct`/`gausscode-legacy`,
  frozen cgv1 app as reference/compatibility facade, unchanged
  `gausscode_core`, and frozen Python UI. Immediate split R226 is
  cgv2-only job-file ergonomics (`template`, `job --explain`, diagnostics).
- `docs/open-items.md`: added O58 at the top of Highest priority and moved
  O45 below it; `docs/README.md` indexes the plan and lists O01-O58;
  `docs/ui.md` records the UI freeze.
- Documentation-only change; no code or tests. R226 is not started.

# 2026-12-25: R225 fix L=1 separable pair harmonic normalization

- Root cause of the 3n trap benchmark mismatch: `separablePairSpatial`
  and `separableSubsetSpatial` in `cpp/src/ExplicitSpin.cpp` returned
  the L=1 linear Wick bracket without the 3/(4 pi) harmonic factor used
  by the normalized linear primitives in `Orbital.cpp` [eq:linear]
  (`linearOverlap`/`linearKinetic`/`linearRho`). `shapeScale` carries
  sqrt(4 pi/3) per side, so the L=1 separable pair and many-body matrix
  elements were 4 pi/3 too strong. For the unitary 3n benchmark
  (`hbar^2/m_N=41.4710733 MeV fm^2`, `R=1 fm`, `g2=-41.4710733 MeV`,
  singlet-only unlike-spin S-wave, no 3NF, `L^pi=1^-`, `S=1/2`,
  `T=3/2`) this gave `E3int=-82.816748 MeV` at x=0.02 instead of the
  reference `+9.379206842 MeV`.
- Fix: multiply the L=1 branches of `separablePairSpatial` and
  `separableSubsetSpatial` by 3/(4 pi), matching the normalized-linear
  convention and correcting both the separable singlet/triplet pair
  path and the scalar many-body L=1 path.
- Tests: `cpp/tests/TestExplicitSector.cpp` updates
  `directL1ManyBodyReference` to include the 3/(4 pi) harmonic factor
  and adds `directL1SeparablePairReference`, an independent
  `Projector::directElement` pair reference using the public
  spin-isospin pair projectors. `explicitSeparablePairPotential` matches
  it for A=3 (S,T)=(1/2,1/2) and (1/2,3/2) to 2.2e-16; the A=4 L=1
  many-body b=2/b=3 checks match to 5.6e-17/8.7e-19.
- Benchmark rerun on `build/basis/triton_l1_320.txt` and
  `build/basis/triton_l1_640.txt` with
  `--sector 1,1,3,3,-1 --separable-pair -41.4710733,1.0,0.0,1.0`:
  x=0.02 (hw=3.317685864 MeV) `E3int=9.396118` (320) / `9.390001`
  (640) MeV vs `9.379206842`; x=0.01 (hw=1.658842932 MeV)
  `E3int=4.670005` (320) / `4.669524` (640) MeV vs `4.659993088`.
  These are intrinsic energies (no COM added), and the 320->640 trend
  approaches the benchmark.
- Docs: `docs/solver.md` R68 addendum and the `docs/testing.md`
  `TestExplicitSector` bullet record the R225 normalization and direct
  references.
- Gates: targeted `TestExplicitSector`, `TestPerturbativeLevels`,
  `TestSet0A3A4`, `TestSet2A3A4`, `TestCli`, `TestCgv2Cli` passed;
  full `check-all --parallel 12` passed (default 90/90 in 145.19 s,
  heavy 4/4 in 110.73 s, legacy 23/23 in 21.983 s, reference data OK
  43.4 s); `clang-format --dry-run -Werror` on changed C++ files and
  `git diff --check` clean; GCC/OpenMP-off portability build of all new
  apps and app tests passed.

# 2026-12-25: R224 audit fixes for S/T/L validation, H0 stop and OpenMP tests

- `cpp/src/ExplicitSpin.cpp`: `solveExplicitSpinSector` now rejects a
  non-positive or non-finite matter-radius expectation with a clear
  `Pauli-forbidden or zero-norm explicit sector` error instead of
  returning `r_m = 0` (the dense 320-shape `0,3,3,3,1` case had produced
  a zero-radius spurious state).
- `cpp/src/PerturbativeSector.cpp`: restored the cheap
  `needTensor`/`allowedRank2Spins` validation before the R222 H0 early
  return, and added the same clear zero-radius guard in
  `solvePerturbativeSystemWithResponse` before `radiusCorrection`.
- `cpp/tests/TestPerturbativeLevels.cpp`: added a systematic A=3 S/T/L
  matrix (78 valid sectors across L=0..2, S/T=1/2|3/2, all valid J and
  twoMT) comparing dense vs cgv2 H0 and OpenMP 1 vs 4; includes an A=4
  S=2,T=2,L=0 parity+ representative, explicit zero-norm guard checks
  (including the committed 320-shape basis) and Stage-B H0-stop
  assertions (empty W1 sources, unchanged reference E0/radius).
- `cpp/tests/TestCluster.cpp`: added H0-stop assertions for A=5/6 cluster
  Stage A, coupled SD and Stage-B paths, plus OpenMP serial-vs-parallel
  checks for the cluster linear and scalar-quadratic pair-wave
  primitives; `TestExplicitMomentum`/`TestExplicitTensor` add quadratic
  and `explicitTensorPrimitive` OpenMP parity checks and restore the
  original thread count.
- Docs: `docs/manual.md` documents the Pauli-forbidden/zero-norm guard;
  `docs/testing.md` records the R224 sector/zero-norm/OpenMP coverage.
- Tests/gates: targeted `TestPerturbativeLevels` (78 A=3 sectors + A=4
  representative + guards + Stage-B H0), `TestExplicitMomentum`,
  `TestExplicitTensor` and direct `TestCluster` all passed (3/3 ctest
  gate plus 0-failure full TestCluster); `OMP_NUM_THREADS=4` runs of
  `TestExplicitMomentum` and `TestExplicitTensor` passed; full
  `check-all --parallel 12` passed (default 90/90 in 151.91 s, heavy
  4/4 in 110.01 s, legacy 23/23 in 22.230 s, reference data OK 43.4 s);
  `clang-format --dry-run -Werror` on changed C++ files, markdown link
  check and `git diff --check` clean.

# 2026-12-25: R223 OpenMP for explicit-sector and table primitives

- `cpp/src/ExplicitSpin.cpp`: add `#pragma omp parallel for
  schedule(dynamic, 1)` over bra shapes in
  `buildExplicitSectorMatrices`; each thread writes distinct
  symmetric pair entries and the serial symmetrization still follows.
- `cpp/src/ExplicitTensor.cpp`: parallelize the outer bra-shape /
  transition loops in `explicitPairWavePrimitiveLinearLinear`,
  `explicitPairWavePrimitiveQuadratic`, the cluster linear and
  scalar-quadratic pair-wave primitives, and `explicitTensorPrimitive`;
  move per-kernel scratch (`skvals`, `sumBy`) into iteration-local
  storage and keep row-disjoint `acc` writes.
- `cpp/tests/TestExplicitMomentum.cpp`: R223 compares the L=1
  linear-linear primitive at `omp_set_num_threads(1)` and `(4)` to
  `1e-12` relative tolerance.
- Docs: `docs/kernels.md` documents the additional OpenMP loops;
  `docs/testing.md` notes the R222/R223 test coverage.
- Benchmark: `gausscode-cgv2 job build/3n_trap_l1.job --format table`
  (640 shapes, omega0=16.5884, stop_at H0) dropped from 42.27 s after
  R222 (serial reference assembly) to 12.24 s with R223 (16 threads,
  user 95.61 s), with unchanged E0=-68.38654441735227 MeV and
  r_m=1.1170349631944032 fm; cgv1 dense direct-H0 640 levels=1 is
  10.51 s (user 52.62 s).
- Gates: full `check-all --parallel 12` passed (default 90/90 in
  155.49 s, heavy 4/4 in 105.92 s, legacy 23/23 in 21.449 s,
  reference data OK 41.8 s); `clang-format --dry-run -Werror` on
  changed C++ files, `OMP_NUM_THREADS=4 ./build/TestExplicitMomentum`,
  markdown link check and `git diff --check` clean.

# 2026-12-25: R222 skip unused W1/W2 and response work for stop_at=H0

- `cpp/src/PerturbativeSector.cpp`: when `spec.stop ==
  PerturbationStop::H0`, the Stage-A A=2..4 builder still constructs and
  validates the reference block and W1/W2 groups (preserving
  `w2DeferredTerms`), then returns with the reference-only retained
  space, empty W1 sources, `responseKets = 0` and empty response
  vectors instead of assembling W1/W2 table operators and L=2 response
  channels. Cluster and Stage-B builders likewise skip W1/W2 source
  construction after their validated reference/response setup.
- `cpp/tests/TestPerturbativeLevels.cpp`: L=1/2 stop-level coverage now
  asserts an H0 system has empty W1 sources, one reference block, zero
  response vectors, and the same reference E0/matter radius as the full
  system.
- Docs: `docs/manual.md` and `docs/cgv2.md` record that `--stop-at H0`
  builds only the validated reference block.
- Tests: targeted `TestPerturbativeLevels`, `TestPerturbation` and
  `TestCgv2Cli` passed; the combined full landing gate is recorded under
  R223.

# 2026-12-24: R221 remove A=3 UI Z and L restrictions

- `scripts/gausscode_ui/a3.py`: `a3 new`/`a3 interactive` now accept
  `Z=0..3` (`two_mt=2Z-3`: -3/-1/+1/+3 for 3n/3H/3He/3p), `L=0..2`,
  `S=1/2|3/2`, `J=1/2..7/2` (default stretched `J=L+S`), and
  `T=1/2|3/2`; `Z=0/3` require `T=3/2` and default to it in `a3 new`
  when `--t` is omitted. Added `--j`; interactive auto-promotes T when
  Z becomes 0/3 and auto-adjusts J to stretched J=L+S when L/S change
  makes the current J invalid. Base-job parsing accepts L=0..2, any
  valid J and `two_mt=-3,-1,1,3`, and rejects inconsistent sector/two_mt.
- `scripts/gausscode_ui/__main__.py`, `interactive.py`, `__init__.py`,
  `deps.py`: help/docstrings default and field text updated for the
  expanded A=3 surface; `interactive.py` applies form-level sector
  validation and companion-field updates through the optional
  `validate_field`/`field_updates` hooks.
- Docs: `docs/ui.md` documents Z=0..3, L=0..2, J default/override,
  interactive auto-adjust rules, the L=1 3n basis example and that UI
  L>0 jobs still need a direction-bearing basis; `docs/manual.md`,
  `docs/forces.md`, `docs/testing.md` and `docs/cli-ui-plan.md` updated
  for the new A=3 UI options/tests.
- Tests: `TestGausscodeUi` 85 tests pass, including Z=0..3/L=0..2/J
  generation, 3n L=1 (`sector=1,1,3,3,-1`, `two_mt=-3`), interactive
  T/J auto-adjust, L=1 base-job editing and inconsistent sector
  rejection. Native smoke: UI-generated 3n L=1 job on a 32-shape
  direction-bearing basis passed `gausscode-cgv2 job --check`
  (`capability: ok`, context `orbitalL=1;twoMT=-3`) and H0 solve.
- Gates: `ctest --test-dir build -R '^TestGausscodeUi$'` passed
  (30.30 s); `py_compile`, markdown link check and `git diff --check`
  clean (Python/docs-only split).

# 2026-12-24: R220 fitted H0 3NF default in shared Set-0/1 inventories

- Applied the fitted H0 scalar 3NF to the shared Set-0/1 example
  inventories `examples/force-sets/set0/set0.inv` and
  `examples/force-sets/set1/set1.inv` (used by the Set-0/1 triton and
  alpha jobs): `term label=3nf-h0 kind=Scalar3NF placement=H0
  kappa_fm2=1.0 strength=12.1012896718457 regulator=none
  source=fit-B3H-8.4818MeV`. The free-space 3H H0 target is
  `E0 = -8.4818 MeV`; `kappa = (2/R_H0)^2 = 1.0 fm^-2` matches the 2NF
  `R_H0 = 2.0 fm`. The calibration is H0-only; the example W1 terms are
  unrefitted and the full W2 result remains overbound.
- Updated cgv2 tests and golden rows for the shared Set-0/1 A=3/4
  outputs and `manybody` output, routed A=2 tests through the per-system
  `deuteron.inv` inventories, and used per-system `nalpha.inv`/`a6.inv`
  for A=5/6 adapter/CLI tests; refreshed `TestCgv2ForceSet` fitted-term,
  ordering and disable expectations.
- Docs: `forces.md`, `manual.md`, `cgv2.md`, `testing.md`, `ui.md` and
  `examples/force-sets/README.md` document the fitted default, fitter
  usage and H0-only caveat; carried the R218 UI-manual L=2 3H trap
  example and concrete `build/` paths into this code commit.
- Tests/gates: targeted `TestFitH03nf`, `TestGausscodeUi`,
  `TestSet0Examples`, `TestSet1Examples` and the five affected
  `TestCgv2*` tests passed 9/9; full `check-all --parallel 12` passed
  (default 90/90 in 141.19 s, heavy 4/4 in 111.65 s, legacy 23/23 in
  22.74 s, reference data OK 43.8 s); `clang-format --dry-run -Werror`
  on changed C++ files, `py_compile`, markdown link check and
  `git diff --check` clean.

# 2026-12-24: R219 reproducible H0 3NF fitter

- Added `scripts/fit_h0_3nf.py`, a standard-library Python driver around
  native `gausscode-cgv2 run --stop-at H0 --term 3,KAPPA,STRENGTH`:
  derives `force_set` and `kappa = 4/R_H0^2` from the inventory
  (`--force-set`/`--kappa` override), brackets then bisects one
  `Scalar3NF` strength to a target `e0_mev` (default free-space 3H
  `-8.4818 MeV`, sector `0,1,1,1,1`, `two_mt=-1`), and prints the fitted
  value plus a ready-to-paste `3nf-h0` inventory term; no physics or
  fixture parsing in Python.
- Added `scripts/tests/test_fit_h0_3nf.py` (fake binary) covering
  inventory-derived force set/kappa, positive fit output, override and
  negative-direction fit, missing range/binary errors; registered as
  `TestFitH03nf` (`shared;fast;cli`) in `CMakeLists.txt`.
- Actual Set-0 fit on the committed 320-shape triton basis:
  `kappa_fm2=1.0`, `strength=12.1012896718457`,
  `E0=-8.48179999957391 MeV`.
- Gates: `TestFitH03nf` 3/3 passed; `py_compile` and `git diff --check`
  clean (Python/CMake-only split; full `check-all` run recorded under
  R220).

# 2026-12-24: R218 UI manual 3H trap L=2 example

- `docs/ui.md`: replaced the tutorial's L=1 basis focus with an L=2
  trial-basis example and added an "Example: 3H in a trap at L=2"
  section with native `gausscode-cgv2 run` and job-file commands
  (`--two-mt -1`, `--trap 5.0`, sector `2,1,3,1,1`, job key `omega0`),
  using concrete `build/3h_l2.job` / `build/a3.job` paths rather than
  temporary/placeholder job files, noting shape count comes from the
  fixture and UI `a3` forms remain L=0-only.
- Documentation-only change; left uncommitted per policy.

# 2026-12-24: R217 address R213-R216 audit findings

- Native fixture reader: sector L>0 direction validation now checks the
  selected `l1Basis`/`l2Basis` reference block when present instead of
  always requiring nonzero primary-block directions; a v6 fixture with a
  zero-direction primary L=0 block and valid L=1 block is valid.
- cgv2 CLI: `capabilities` with `--basis` now applies the same L>0
  reference-basis direction validation as `run`/`job --check`; shared
  helper selects primary/l1/l2 reference basis.
- UI: `basis create`/`refresh` declare `--orbital-l`/`--sector` and
  forward them; `basis import` declares required `--widths` and forwards
  it; help/docstrings and `docs/ui.md` command heading/tutorial (including
  `gausscode-cgv2 run ... --sector`) updated.
- Docs: clarified cgv1 perturbative runs remain L=0 while cgv2 accepts
  L=0,1,2; updated trap/reference and solver `explicitSectorStates`
  wording; moved R215 note to `TestBasisGen`; added `basis import` to
  `manual.md` command summaries.
- Tests: `TestCgv2Cli` checks capabilities zero-direction rejection;
  `TestBasisGen` checks v6 zero-primary/l1 reference import;
  `TestGausscodeUi` 83 tests pass.
- Gates: targeted `TestBasisGen` + `TestCgv2Cli` 2/2 passed (32.83 s);
  `TestGausscodeUi` 83 tests passed (29.06 s); full
  `check-all --parallel 12` passed (default 89/89 in 140.39 s, heavy
  4/4 in 110.01 s, legacy 23/23 in 22.44 s, reference data OK 43.5 s);
  `clang-format --dry-run -Werror` on changed C++ files clean;
  `py_compile`, markdown link check and `git diff --check` clean.

# 2026-12-24: R216 UI basis wrapper for realistic/imported bases

- `scripts/gausscode_ui/basis.py`: `basis list` now includes committed
  realistic bases under `examples/force-sets/bases/` with role
  `committed realistic`; `basis check` checks the committed realistic
  deuteron/triton bases; `basis import` wraps native
  `gausscode basis import` with `--out`/`--dir`/`--binary` and verbatim
  forwarding of `--widths`/`--directions`/`--sector`/`--l1-*`/`--l2-*`
  options, refusing existing output.
- `scripts/gausscode_ui/__main__.py` adds the `basis import` parser and
  forwarding path and documents `--orbital-l`/`--sector` pass-through
  for `basis create`; `docs/ui.md` updates roles, commands, and the
  L=0/L=1 tutorial (UI `a3` still accepts L=0 only; native cgv2 takes
  L=1/2 via `--sector`).
- Tests: `TestGausscodeUi` 83 tests (new import forwarding/refusal/error
  and realistic list/check/create pass-through cases); `py_compile`,
  markdown link check and `git diff --check` clean (Python-only, no
  C++ change).

# 2026-12-24: R215 native L>0 trial basis generation

- `BasisGen`: `trialShapes` gains optional `orbitalL` (default 0); for
  spin-local A=3,4 with L=1/2 it fills deterministic unit global
  directions from a separate seeded stream, while L=0 keeps zero
  directions. Invalid L/A combinations reject.
- `gausscode basis`: add `--orbital-l 0|1|2` and generated `--sector`;
  L>0 requires spin-local trial A=3,4, `--sector` implies the matching
  L when `--orbital-l` is omitted, mismatch/import/generation cases
  reject, and the written fixture carries the requested sector and
  nonzero directions. Existing import L>0 direction validation now
  checks the selected l1/l2 block when present.
- Tests/docs: `TestBasisGen` adds L=1/L=2 direction and CLI/sector
  checks; `TestCgv2Cli` runs a generated L=1 trial base; `manual.md`
  and `testing.md` document the generation flags.
- Gates: targeted `TestBasisGen` + `TestCgv2Cli` 2/2 passed (33.15 s);
  full `check-all --parallel 12` passed (default 89/89 in 146.68 s,
  heavy 4/4 in 117.25 s, legacy 23/23 in 24.31 s, reference data OK
  47.4 s); `clang-format --dry-run -Werror` on changed C++ files clean;
  `git diff --check` clean.

# 2026-12-24: R214 native cgv2 A=3/4 central L>0 reference sectors

- `PerturbativeSector.*`: use `PerturbativeSectorSpec::orbitalL` as the
  A=3/4 reference L (0/1/2); pass it to `buildReferenceSpace`, insertion
  matrices, separable-pair and many-body W1 sources; dispatch W1 table
  pair terms to L=0/L=1/L=2 `ExplicitMomentum` operators; set
  `dWaveProbability` to 1 only for an L=2 reference; keep the L=0 path
  unchanged. L>0 uses the reference block alone as response space and
  rejects tensor/pair-wave W1 groups and non-S-wave pair terms
  (`L'=L` central-only).
- `cgv2`: allow A=3/4 orbitalL 0/1/2 in capability checks and CLI
  (`--sector` L=0/1/2); `--orbital-l` remains A=5-only. Select the
  reference basis from `l1Basis`/`l2Basis`/primary, use it for rows and
  state export, set `basis2` to the reference basis for L>0, and
  validate nonzero directions in `adaptForceSet` (also covers
  `job --check`). For A=3/4 L>0 Set-1 table blocks are restricted to
  `1S0`/`3S1`; cgv1 `OperatorInventory` capability checks are aligned.
- Tests: `TestPerturbativeLevels` adds A=3/4 L=1/2 H0/E1/E2/radius/
  `twoMT`/stop/rejection cases; `TestCgv2Capabilities` and
  `TestCgv2Adapter` add L>0 capability/oracle/direction cases;
  `TestCgv2Cli` adds A=3/4 L=1/2 capabilities/run/job/state-export,
  Set-1 S-wave, zero-direction and L=3 rejection cases.
- Docs/register: `cgv2.md`, `forces.md`, `manual.md`, `solver.md`,
  `testing.md`, `cgv2/README.md`, O54 and O57 (parked L'≠L response);
  UI text/docs now say the UI supports L=0 only while native cgv2
  accepts L=0..2 via `--sector`. This code split also includes the
  pending R213 dedicated Python UI manual (`docs/ui.md` and links).
- Gates: targeted 10/10 tests passed (`TestPerturbativeLevels`,
  `TestExplicitSector`, `TestOperatorInventory`, all seven `TestCgv2*`)
  in 107.93 s; `TestGausscodeUi` 82 tests in 68.99 s; full
  `check-all --parallel 12` passed (default 89/89 in 160.34 s, heavy
  4/4 in 123.01 s, legacy 23/23 in 23.96 s, reference data OK 45.4 s);
  `clang-format --dry-run -Werror` on changed C++ files clean;
  `py_compile`, markdown link check and `git diff --check` clean.

# 2026-12-24: R213 dedicated Python UI manual

- Added `docs/ui.md` as the dedicated `gausscode_ui` manual: scope and
  requirements, quick start, command reference (`describe`, `run`,
  `deuteron new`, `a3 new`, `interactive`/`a3 interactive`, `basis`),
  summary labels/pair formatting, generated-job defaults and stop-H0
  W1 prompt rules, A=3 isospin/many-body rules, H0 target rules,
  system/set reset behavior, basis tutorial, and testing notes.
- Corrected the interactive system-switch reset description: switching
  system resets the whole form to the new system's template/defaults
  (keeping only the force set), including inventory, basis, trap, stop
  level, overlap tolerance, many-body/target fields, base-only keys and
  run directory.
- Replaced the long UI section in `docs/manual.md` with a short pointer
  and command list; indexed `docs/ui.md` in `docs/README.md`,
  `README.md`, `docs/codestyle.md` and `examples/force-sets/README.md`;
  updated `docs/cli-ui-plan.md` supported-systems wording and manual
  pointer; noted R213 in `docs/testing.md` and O55.
- Per documentation-only policy this batch was left uncommitted;
  included with the R214 code split.
- Also corrected the stale `scripts/gausscode_ui/deps.py` module
  docstring (`deuteron` and `triton` are supported); comment-only.
- Gates: `cmake --build build --target gausscode`; internal markdown
  link check; `py_compile` on the comment-only docstring edit;
  `git diff --check` clean (no behavior changes).

# 2026-12-24: R212 interactive stop default H0 and skip W1 prompts

- UI stop-level default changed to `H0` for `deuteron`/`a3`
  `initial_state`, `state_from_job` fallback, and `new_values` when the
  template has no `stop_at`; form/CLI help updated.
- `manybody.fields(stop_at)` hides `W1 3NF`/`W1 4NF` fields when
  `stop_at == H0`; `manybody.apply_values` skips W1 placement while at
  H0 (omitting state-derived `term_w1`/`no_w1_*` keys, preserving base
  keys); choosing W1/W2 in the change menu reveals them again.
- Tests updated/added for H0 defaults, skipped W1 prompts, W1 prompts
  present at stop W1, W1 key omission at H0 (`TestGausscodeUi` 82 tests).
- Docs: manual dry/wet stop-level and A=3 many-body prompt text,
  cli-ui-plan, testing, open-items O55.
- Gates: `TestGausscodeUi` 82 tests in 28.28 s; `py_compile` and
  `git diff --check` clean (no C++ changes).

# 2026-12-24: R211 commit realistic bases, UI defaults and basis tutorial

- Committed realistic spin-local force-set bases under
  `examples/force-sets/bases/`: `deuteron.txt` (160 isotropic X/R widths
  `0.05..30` via native `basis import`, sha256 `89cadb59f0c8...`) and
  `triton.txt` (native trial family, 320 shapes, seed 513, sha256
  `125c012a6d91...`). Both have zero base force `force spin-local 2.0 0.0
  0.0`, `traps 0.0`, `overlap_tolerance 1e-08`.
- UI defaults (`deuteron.DEFAULT_BASIS`, `a3.DEFAULT_BASIS`,
  `initial_state` and `new_values`) now point to the committed bases;
  `state_from_job` still preserves an explicit base-job basis, and the
  tiny `examples/force-sets/fixtures/` files remain for the committed
  example jobs/tests.
- Added the manual tutorial "Tutorial: realistic force-set bases for A=2
  and A=3" covering native trial generation, A=2 import limitation/grid,
  `basis list/check/create/refresh`, generated A=3 sector handling and
  legacy/dense fixture separation; updated examples README,
  cli-ui-plan, testing, open-items O55.
- Tests updated for the new default basis paths/overlap display
  (`TestGausscodeUi` 82 tests in 29.39 s); `py_compile` and
  `git diff --check` clean (no C++ changes).

# 2026-12-24: R210 show fixture default overlap tolerance in interactive form

- Added `deps.fixture_overlap_tolerance(path)` (display-only read of the
  fixture `overlap_tolerance` line; missing/invalid fallback `1e-8`) and
  `FormState.overlap_default` in deuteron/A=3; `interactive` displays the
  concrete default (e.g. `[1e-8]`) instead of `(fixture default)` and
  refreshes it when the `basis` field is edited. Empty input still omits
  the job key.
- Tests: committed fixture `1e-8`, custom `2.5e-9`, missing/line-less
  fallback `1e-8`, basis-edit refresh, custom-fixture base-job prompt
  (`TestGausscodeUi` 82 tests).
- Docs: manual interactive section, cli-ui-plan, testing, open-items
  O55.
- Gates: `TestGausscodeUi` 82 tests in 29.01 s; `py_compile` and
  `git diff --check` clean (no C++ changes).

# 2026-12-24: R209 numeric H0/W1 3NF/4NF controls and manybody query

- Native cgv2: added `ReadOptions::disableH0ThreeNf`/`disableH0FourNf`;
  `no_h0_3nf`/`no_h0_4nf` job keys and `--no-h0-3nf`/`--no-h0-4nf` flags
  remove H0 3NF/4NF after `term`/`term_w1` overrides (symmetric with W1).
  Added `gausscode-cgv2 manybody --inventory FILE [--basis FILE]`
  printing `h0_3nf`/`h0_4nf`/`w1_3nf`/`w1_4nf` as
  `kappa_fm2,strength_MeV` or `none` (applying `--term`/`--term-w1` and
  disable flags when supplied). Tests in `TestCgv2ForceSet`/`TestCgv2Cli`.
- UI: added `manybody.py` shared helper and four numeric A=3 prompts
  `H0 3NF/4NF`, `W1 3NF/4NF` as `kappa,strength` or `no`; defaults come
  from the native `manybody` query for the inventory and any `--job BASE`
  `term`/`term_w1`/`no_*` overrides (committed A=3: H0 default `no`, W1
  show inventory values). Numeric values are written as `term`/`term_w1`
  lists; `no` writes `no_h0_*`/`no_w1_* = yes`. `a3 new` gets
  `--h0-3nf/--h0-4nf/--w1-3nf/--w1-4nf KAPPA,STRENGTH|none`; numeric
  flags query the inventory to preserve unspecified terms, `none`-only
  flags need no query. Deuteron/A=2 hides the fields and keeps its
  template keys.
- Docs: manual many-body/A=3/cgv2 sections, cgv2.md, forces.md,
  cli-ui-plan, testing, open-items O55, module docstring.
- Gates: `TestCgv2ForceSet`, `TestCgv2Cli` passed; `TestGausscodeUi` 81
  tests in 25.14 s; full `check-all --parallel 12` passed in 365.18 s
  (default 89/89 149.34 s, heavy 4/4 112.85 s, legacy 23/23 23.301 s);
  clang-format dry-run on changed C++ files, `py_compile` and
  `git diff --check` clean.

# 2026-12-24: R208 refresh run directory on interactive "Again"

- Added `default_run_dir(set_number, now=None)` to `deuteron.py`
  (`runs/setN-deuteron-<timestamp>`) and `a3.py`
  (`runs/setN-triton-<timestamp>`), used by `initial_state`.
- `interactive.py`: `_fresh_run_dir(state, form)` produces a new
  timestamped default and appends `-2`, `-3`, ... while the path exists
  or equals the previous run directory; on `Again with changed
  parameters? [y/N]` = `y` the state run directory is refreshed before
  entering the change-field menu (which can still edit it).
- Tests: again-refresh change-menu display and existing/previous-path
  collision suffix (`TestGausscodeUi` 78 tests).
- Docs: manual interactive paragraph, cli-ui-plan, testing, open-items
  O55.
- Gates: `TestGausscodeUi` 78 tests in 26.86 s; `py_compile` and
  `git diff --check` clean (no C++ changes).

# 2026-12-24: R207 unified interactive system prompt (deuteron default)

- `gausscode_ui.py interactive` now prompts `system [deuteron]: ` before
  the form; Enter keeps deuteron, `a3`/`triton` selects A=3. The
  change-field menu includes `system` (switching resets template,
  inventory, basis and target defaults while keeping the force set);
  `interactive --job BASE` accepts deuteron or triton jobs and defaults
  the prompt to the job's system. `a3 interactive` remains the explicit
  A=3 shortcut without the prompt.
- Tests: unified prompt default deuteron, choose a3, change-menu switch,
  triton base-job prompt default (`TestGausscodeUi` 77 tests).
- Docs: manual interactive section, cli-ui-plan, testing, open-items
  O55, module docstring.
- Gates: `TestGausscodeUi` 77 tests in 25.88 s; `py_compile` and
  `git diff --check` clean (no C++ changes in this split).

# 2026-12-24: R206 A=3 triton/3He UI and canonical isospin convention

- Added A=3 support to `gausscode-ui`: `a3 new` and `a3 interactive` over
  `examples/force-sets/setN/triton.job` templates, `setN/setN.inv`
  inventories and `fixtures/triton.txt`; `describe`/`run` now accept
  `system = triton`. Fields: `Z` (protons 1=3H, 2=3He; writes
  `two_mt = 2Z - 3`), integer `L` (cgv2 Stage A supports L=0 only),
  `S=1/2|3/2`, `T=1/2|3/2` (default 1/2), writing `sector =
  L,twoS,twoJ,twoT,parity` with `J=S` and parity `+` for L=0; same H0
  target defaults/prefill, conditional `R`, set-change reset and
  dependency header (label `A=3`). `a3 interactive --job` accepts only
  triton jobs and reads `two_mt`/`sector`.
- `scripts/gausscode_ui/a3.py` holds A=3 templates/validators/state;
  `interactive.py` now takes a form module (default `deuteron`) and
  extra sector fields; `deps.SUPPORTED_SYSTEMS` includes `triton`;
  `render.dependency_header` accepts a label.
- Canonical isospin convention documented in C++ headers: `Sector.h`
  (`M_T=+1/2` proton, `-1/2` neutron, `M_T=(Z-N)/2=Z-A/2`,
  `twoMT=2M_T`, `Z=(A+twoMT)/2`, A=3 ±1 = 3He/3H) with `[eq:point-proton]`
  citation, cross-referenced in `PerturbativeSector.h` and `Cluster.h`.
  Synced `docs/cgv2.md` (`Z=(A+twoMT)/2` formula), manual A=3 section,
  cli-ui-plan, testing, open-items O55, module docstring.
- Tests: `TestA3` covers `a3 new` defaults/sectors/Z mapping/invalid
  L/Z/S/T, target defaults/explicit skip/missing binary, `a3
  interactive` defaults and Z change, triton base-job parsing and
  deuteron rejection, set-change state, triton `describe`/`run`, and
  updated unsupported-system test (`TestGausscodeUi` 74 tests).
- Gates: `TestGausscodeUi` 74 tests in 22.49 s; `py_compile`,
  `git diff --check`, `clang-format --dry-run --Werror` on the three
  changed headers clean; comment-only native build gate
  `cmake --build build --target gausscode` passed; real
  `gausscode-cgv2 job --check` and `stop_at=H0` triton run smoke with
  `a3 new --z 2` succeeded in a temporary directory (removed).

# 2026-12-24: R205 audit fixes for basis command and R203 carry-over

- `scripts/gausscode_ui/basis.py`/`__main__.py`: `basis list` now lists
  any regular file in the managed native directory (committed/legacy
  keep `*.txt`), adds `--no-hash`, aligns the role column to 22 chars,
  and `format_generated` reports `created` (including `refresh` on a
  missing file) or `refreshed` with previous hash. `basis check` rejects
  `SYSTEM`+`--out`; `create`/`refresh` reject `--out`+`--dir`.
- `main` uses `parse_known_args` only for `basis create/refresh` and
  restores standard `parse_args` diagnostics (subcommand usage and
  `unrecognized arguments`) for all other commands/top-level options.
- Docs: manual basis section and interactive field wording (conditional
  `R`), cli-ui-plan, testing, open-items O55.
- Tests: default `basis check` test now uses fake binary + temp dir (no
  `build/` dependency); added `--out` check/missing tests, any-suffix
  discovery, `--no-hash`, ambiguity rejections, refresh-missing
  `created`, top-level `--bogus` diagnostic, clearing `a` to trigger `R`,
  and active `R` change-menu listing (`TestGausscodeUi` 68 tests).
- Gates: `TestGausscodeUi` 68 tests in 20.51 s; `py_compile` and
  `git diff --check` clean.

# 2026-12-24: R204 basis management command over native gausscode basis

- Added `scripts/gausscode_ui/basis.py` and `gausscode_ui.py basis
  list|check|create|refresh`: discovers committed force-set example
  fixtures (`examples/force-sets/fixtures`), native bases under
  `build/basis` (default; `--dir` overrides) and, with `--all`, read-only
  legacy CTest fixtures under `build/fixtures`/`build/fixtures/heavy`,
  reporting roles, bytes and SHA-256 hashes (no fixture parsing).
  `check` verifies the native `build/gausscode` binary, the five
  committed examples and an optional SYSTEM/`--out` fixture (missing
  required inputs exit 2 with hints). `create`/`refresh` run native
  `gausscode basis SYSTEM --out FILE` from the repository root, default
  `build/basis/<system>.txt` (`n-alpha` -> `nalpha.txt`), forward unknown
  native options verbatim, refuse overwrite on `create`, and report
  old/new hashes on `refresh`.
- Documented basis ownership (committed R120 tiny examples, legacy CTest
  `ExportFixtures`/`ExportHeavyFixtures`, native `gausscode basis`) in
  manual "Basis management", cli-ui-plan, testing, open-items O55,
  examples/force-sets/README and module docstring.
- Tests: `TestBasis` with a fake native binary and temp directories
  covers list roles/hashes/`--all`/`--full-hash`, check present/missing/
  missing-binary hints, create default/`--out`/parent creation/existing
  refusal, refresh old/new hash, forwarded native options, native failure
  output and usage errors (`TestGausscodeUi` 66 tests).
- Gates: `TestGausscodeUi` 66 tests in 20.06 s; `py_compile` and
  `git diff --check` clean; real `build/gausscode basis deuteron --shapes
  4` smoke via `basis create`/`check`/`list` in a temporary directory
  (removed).

# 2026-12-24: R203 conditional fixed-range R prompt in interactive form

- `scripts/gausscode_ui/interactive.py`: `R` is now prompted only when
  exactly one of `a`/`r_e` is set for that common/Set-2 channel pair or
  `R` already has a value (from `--job BASE`). With the prefilled native
  `a`/`r_e` defaults `R` is not asked; clearing one with `none` makes
  the `R` prompt appear (`a`+`R`/`r_e`+`R` workflow preserved). The
  change-field menu and review hide an inactive unset `R` via the
  dynamic `_target_fields`/`_range_active` list.
- Tests: updated scripted prompt counts and added checks for no `R`
  prompt with prefilled defaults, conditional common/Set-2 `R` prompts
  after clearing `r_e`, `none` clearing, explicit `a`+`R` base jobs, and
  menu/review hiding (`TestGausscodeUi` 61 tests).
- Docs: manual interactive paragraph, cli-ui-plan, testing, open-items
  O55, worklog.
- Gates: `TestGausscodeUi` 61 tests in 19.17 s; `py_compile` and
  `git diff --check` clean.

# 2026-12-24: R202 native default H0 targets and prefilled UI targets

- C++/cgv2: added `defaultH0PairTargets(ForceSet)` and
  `pairDefaultTargetsRecord(ForceSet)` in `ForceSet.h`/`.cpp` using the
  Nijmegen PWA 1995 values (fm): `a_1S0 = -23.739`, `r_e,1S0 = 2.680`,
  `a_3S1 = 5.420`, `r_e,3S1 = 1.753`. Sets 0/1 average
  `1/a = (1/a_1S0 + 1/a_3S1)/2` (`a = 14.04720563349528 fm`) and
  `r_e = (r_e,1S0 + r_e,3S1)/2 = 2.2165 fm`; Set 2 uses per-channel
  values. Added `gausscode-cgv2 defaults --force-set 0|1|2` printing
  job-style keys (no inventory/basis) and the capabilities/
  `job --check` `pair_default_targets:` line.
- UI: `deps.query_cgv2_defaults` runs the native `defaults` query and
  `deuteron.native_default_targets` validates set-specific keys.
  `interactive` prefills empty target fields after the binary check,
  keeps explicit `--job BASE` targets as a set, re-queries and prefills
  on set change, and falls back to inventory strengths when all target
  fields are cleared with `none`. `deuteron new` queries and writes the
  set defaults when no target flags are given (requires the binary;
  `--binary PATH` overrides), skips the query with explicit target flags,
  and accepts `--no-default-targets` to keep template strengths without
  a build. Fake binaries handle `defaults`; tests cover common/Set-2
  prefill, set-change re-query, `none` clearing, explicit base targets,
  `new` defaults, explicit-target skip, `--no-default-targets`, and
  missing-binary errors.
- Docs: manual (defaults command, constants and SU(4) definitions,
  capabilities line, prefilled targets and `--no-default-targets`),
  cgv2.md/README, forces/open-items O56, testing, cli-ui-plan, worklog.
- Gates: `TestCgv2ForceSet`, `TestCgv2Cli` passed; `TestGausscodeUi` 58
  tests in 17.10 s; full `check-all --parallel 12` passed in 354.83 s
  (default 89/89 150.79 s, heavy 4/4 118.55 s, legacy 23/23 25.471 s,
  reference data OK); clang-format dry-run, `git diff --check` and
  `docs/build_note.sh` label check clean.

# 2026-12-24: R201 symmetric g/R <-> a/r_e observables and precedence contract

- cgv2 CLI: `pair_observables:` is now printed for every resolved H0 pair
  in `capabilities`/`job --check` (strengths or targets; `pair_targets:`
  only when targets were used), and every run record carries the
  `pair_observables=` token. Precedence documented and tested: same-term
  target/strength mixing rejected; job `pair_h0_*` overrides replace the
  inventory H0 pair (strengths or targets) entirely; partial job targets
  fail the exactly-two rule and never fall back to inventory `R`/`g`;
  there are no strength job keys.
- UI: `run` reads `pair_observables=` from `out.rec` and each summary
  channel block gains `H0 a/r_e: a = <a> fm, r_e = <r_e> fm` (or
  `1S0 ...; 3S1 ...` for Set 2); no line when the record token is absent.
  Form remains targets-only.
- Tests: `TestCgv2Cli` strength-based/target-based observables and partial
  job-target rejection; `TestCgv2ForceSet` override replacement of
  inventory targets and no-fallback partial overrides; `TestGausscodeUi`
  common/Set-2 record tokens and fake-record run summary.
- Gates: `TestCgv2ForceSet`, `TestCgv2Cli` passed; `TestGausscodeUi` 53
  tests in 14.24 s; full `check-all --parallel 12` passed in 346.42 s
  (default 89/89 154.65 s, heavy 4/4 116.80 s, legacy 23/23 23.300 s,
  reference data OK); clang-format dry-run, `git diff --check` and
  `docs/build_note.sh` label check clean.

# 2026-12-24: R200 R199 audit fixes: attractive-only branch, a=0, provenance, clamp

- Core `resolveSeparableTargets`: the `r_e = 0` case now follows the branch
  rule (only a repulsive solution exists, so the default attractive branch
  rejects it; `repulsiveBranch = true` returns it), the repulsive-only
  error text drops the nonexistent `set branch=repulsive` suggestion
  (`targets have only a repulsive-branch solution (g > 0)`), and any
  `a_fm = 0` target is rejected as a free pair (`strength = 0`, `r_e`
  undefined; specify strengths directly).
- cgv2: Set-2 target terms with a common `range_fm` now store it in
  `PairScatteringTargets.rangeFm` and `pairTargetsRecord` emits a leading
  `R=<fm>;` segment; `pairObservablesRecord` clamps round-off magnitudes
  `<= 1e-12 fm` to `0.0` (tested with the `g = K/R^2` zero-effective-range
  point). Tests updated/added for the new rejections and provenance.
- Docs: `scripts/oneoff/README.md` no longer says the formulas are
  note-only (they are cited by `SeparableScattering.h` since R199);
  manual/cgv2.md/README/forces/open-items/testing updated for
  attractive-only targets, `a = 0` rejection, common-range provenance and
  the display clamp.
- Gates: `TestSeparableScattering`, `TestCgv2ForceSet`, `TestCgv2Cli`
  passed; `TestGausscodeUi` 51 tests in 13.00 s; full
  `check-all --parallel 12` passed in 337.37 s (default 89/89 151.92 s,
  heavy 4/4 112.83 s, legacy 23/23 22.904 s, reference data OK);
  clang-format dry-run, `git diff --check` and `docs/build_note.sh`
  label check clean.

# 2026-12-24: R199 scattering-length/effective-range H0 targets and independent pair ranges

- Core: added `cpp/inc/gausscode/SeparableScattering.h`/`.cpp` with the
  forward `a`/`r_e` formulas (citing `Physics [eq:sep-pair-a]`/`[eq:sep-pair-re]`)
  and `resolveSeparableTargets` (exactly two of `{a, r_e, R}`, attractive
  branch default, explicit repulsive branch, feasibility errors), plus
  `TestSeparableScattering` (`shared;fast`): Wolfram reference values,
  round-trips including repulsive/near-unitary points, fixed-R
  inversion, special and infeasible cases. Removed the two labels from
  the `docs/build_note.sh` note-only allowlist.
- cgv2 schema/reader/records: `PairStrength` now carries per-channel
  `singletRangeFm`/`tripletRangeFm`; `PairScatteringTargets` provenance;
  `ReadOptions::physConst` (default constants) and `PairTargetOverrides`.
  `NNCommon` accepts common `a_fm`/`re_fm` (+ optional `range_fm`);
  Set-2 H0 `SeparablePair` accepts per-channel
  `singlet_*`/`triplet_*` `{a,re,range}_fm` and independent
  `singlet_range_fm`/`triplet_range_fm`; W1 targets and target/strength
  mixing are rejected; W1 requires a common range. Targets resolve at
  the reader boundary with K from the fixture `physconst`. Equal ranges
  keep the existing `pair_h0`/`pair_w1` strings; unequal ranges use
  `singlet:..,triplet:..,range_s:..,range_t:..`. New `pair_targets=`
  record token and `pair_targets:`/`pair_observables:` capability lines.
- CLI/seam: fixture read precedes inventory so constants are available;
  `pair_h0_*` job keys and `--pair-h0-*-fm` flags override the H0 pair;
  `ForceSetPairMaterial`/materialization/adapter pass per-channel ranges
  (Backend `SeparablePairForce` already supported them); cgv1 legacy
  inventory initializers updated.
- UI: interactive dynamic H0 target fields (common `H0 a/r_e/R (fm)` for
  Sets 0/1; per-channel `H0 1S0`/`H0 3S1` for Set 2; empty/none unsets;
  set change clears targets), `deuteron new` target flags
  (`--a/--re/--R`, `--singlet-*`, `--triplet-*`), pair display for
  `range_s`/`range_t` (`g_s = .., R_s = ..; g_t = .., R_t = ..`).
- Tests: `TestSeparableScattering`; `TestCgv2ForceSet` target/range
  forms, overrides, rejections, constants dependence, provenance;
  `TestCgv2Cli` target job keys vs flags, record/CSV, Set-2 independent
  ranges; `TestGausscodeUi` 51 tests (target fields, Set-2 channel
  fields, set-change clearing, new flags, unequal pair formatting).
- Docs: manual, forces (O56), cgv2.md, cgv2/README, testing, open-items
  (O49 label citation, O56), build_note allowlist, worklog.
- Gates: targeted 11/11 passed (75.67 s); full `check-all --parallel 12`
  passed in 329.61 s (default 89/89 146.24 s, heavy 4/4 112.80 s, legacy
  23/23 23.342 s, reference data OK 42.9 s); clang-format dry-run and
  `git diff --check` clean; `docs/build_note.sh` label check OK.

# 2026-12-24: R198 close O49 with one-off Wolfram Language scattering checks

- Added one-off Wolfram Language validation scripts under `scripts/oneoff/`
  (standalone, not part of CTest/CMake or `check-*`, documented in
  `scripts/oneoff/README.md`):
  - `sep_pair_scattering_symbolic.wl` derives `a` and `r_e` from the
    momentum-space Lippmann-Schwinger T matrix of the normalized Gaussian
    separable pair projector (`eq:sep-pair-projector` with `K = hbar^2/m_N`)
    and reproduces `Physics [eq:sep-pair-a]` / `[eq:sep-pair-re]` exactly;
    it also checks coordinate/momentum normalization, the Born limit, the
    unitary threshold denominator `K + g R^2`, and the per-channel
    `g -> g_s, g_t` substitution (all PASS).
  - `sep_pair_scattering_numeric.wl` evaluates the PV loop integral
    numerically at small `k` (singularity subtracted) and fits
    `k cot(delta_0)` for `a`/`r_e`; matches the closed forms for the
    committed Set 0/1/2 pair values, a repulsive point, a near-unitary
    point, alternate `hbarC`/`mN` constants and a scaling pair (relative
    errors down to `~1e-17`–`1e-23`), and checks `a` with a
    coordinate-space zero-energy finite-difference solve (`~1e-4` at
    `npts=400`); 26 PASS checks, 0 failures, runtime ~6.9 s.
- Closed O49 in `docs/open-items.md` (`done`, details above); the two
  equation labels remain in the `docs/build_note.sh` note-only allowlist
  because no production code computes them yet.
- Gates: both scripts run under `wolframscript` and exit 0; no test files,
  CMake targets or C++ code changed; `git diff --check` clean.

# 2026-12-24: R197 rename summary label E_cum_MeV -> E_cumulative_MeV

- Renamed the UI force-set summary label for `cumulative_mev` from
  `E_cum_MeV` to `E_cumulative_MeV` (`render.SUMMARY_LABELS`, tests, docs);
  CSV headers and values unchanged.
- Gates: `TestGausscodeUi` 47 tests; `check-fast --parallel 12` passed
  48/48; `py_compile` and `git diff --check` clean; no C++ changes.

# 2026-12-24: R196 physics-symbol labels in the UI summary and form

- `render.summary_text` now maps CSV columns to physics display labels:
  force-set `channel`, `E0_MeV`, `E1_MeV`, `E2_MeV`, `E_cum_MeV`,
  `r_m_fm`, `Δr_m_fm`, `r_p_fm`, `r_ch_fm`, `Δr_ch_fm`, `pair_H0`,
  `pair_W1` under a `stop level:` header; dense `channel`, `h0_MeV`,
  `E_MeV`, `r_m_fm`, `r_ch_fm`, `force`, `R_fm`, `g_MeV`. Pair records
  are formatted for display with symbols and units: `common:<g>,range:<R>`
  -> `g_s = g_t = <g> MeV, R = <R> fm`; `singlet:<gs>,triplet:<gt>,
  range:<R>` -> `g_s = <gs> MeV, g_t = <gt> MeV, R = <R> fm` (verbatim
  numbers, raw fallback on unknown tokens). Values stay verbatim; CSV
  headers, record tokens and job keys keep lowercase machine names.
- Interactive form labels: `force set`, `inventory`, `basis`,
  `trap (ħω0, MeV)`, `stop level`, `overlap tolerance`, `run directory`;
  old short aliases (`set`, `trap`, `stop-at`, `overlap-tolerance`,
  `run dir`) still accepted in the change-field menu; validation messages
  use `stop level`/`overlap tolerance`.
- Tests: `TestGausscodeUi` 47 tests (physics labels in both summaries,
  pair formatting common/singlet-triplet/fallback, updated interactive
  prompts and review labels).
- Docs: `manual.md`, `cli-ui-plan.md`, `testing.md`, O55 detail, worklog.
- Gates: `TestGausscodeUi` 11.36 s; `check-fast --parallel 12` passed
  48/48; `py_compile` and `git diff --check` clean; no C++ changes.

# 2026-12-23: R195 MeV unit labels in the UI summary

- `render.summary_text` now prints `_MeV` labels (`e0_MeV`, `e1_MeV`,
  `e2_MeV`, `cumulative_MeV`, `h0_MeV`, `energy_MeV`, `strength_MeV`) via
  a `_summary_label` helper; values stay verbatim from the CSV and CSV
  headers keep the lowercase `_mev` names (golden/reference format
  unchanged). Covers both force-set and dense summaries.
- Tests: `TestGausscodeUi` expected summary layouts updated (46 tests).
- Docs: `manual.md` (label capitalization note), O55 detail, worklog.
- Gates: `TestGausscodeUi` 11.60 s; `check-fast --parallel 12` passed
  48/48; `py_compile` and `git diff --check` clean; no C++ changes.

# 2026-12-23: R194 relative binary path in the interactive review

- The interactive review `binary` line and the missing-binary error now
  use `display_path` (repo-relative inside the repository, absolute
  outside), completing the R193 screen-filename rule; `describe`, options,
  probe command and the generated job dependency header already did.
- Test: `TestGausscodeUi` `test_review_and_missing_binary_use_relative_paths`
  (binary under a repo-relative build directory and a missing binary
  message; 46 tests total).
- Docs: `manual.md`, O55 detail, worklog.
- Gates: `TestGausscodeUi` 11.03 s; `check-fast --parallel 12` passed
  48/48; `py_compile` and `git diff --check` clean; no C++ changes.

# 2026-12-23: R193 interactive set reset and relative screen filenames

- Interactive form: changing `set` now resets the base values to the new
  committed template as well as rewriting `force_set` and the default
  inventory, dropping base-only keys (for example `nn_table_w1` from a
  set-1 base when switching to set 0, which previously left the probe
  failing with no way to remove the key); keeping the set unchanged
  preserves a custom inventory and the base's extra keys.
- Relative filenames on screen: `deps.display_path` (repo-relative inside
  the repository, absolute outside) is used for the `describe` manifest,
  options, probe command, problem lines, the `run` `saved:` block and the
  interactive run-dir display (stored absolute); the `next:` hint uses
  `./scripts/gausscode_ui.py` at the repository root and an absolute
  launcher otherwise with a relative job path. Problems are structured
  (`deps.Problem` message + path) so compact and full rendering do not use
  string surgery. Saved `manifest.txt` keeps absolute paths and full
  hashes; the native `job=` record is unchanged.
- `describe` options are printed one `  key = value` line per option under
  an `options:` heading (path-valued keys compacted when absolute under
  the repository).
- Tests: `TestGausscodeUi` 45 tests (set-change reset and custom-inventory
  preservation, relative run-dir display and review problems, per-line
  options with compact path values, relative problem paths on screen vs
  absolute in saved manifests, relative preflight errors, `next:` hint
  forms, relative/absolute `saved:` formatting).
- Docs: manual, `cli-ui-plan.md`, `testing.md`, O55 detail, worklog.
- Gates: `TestGausscodeUi` 10.97 s; `check-fast --parallel 12` passed
  48/48 in 56.28 s ctest (61.81 s wall); `py_compile` and
  `git diff --check` clean; no C++ changes.

# 2026-12-23: R192 UI audit fixes, job-mode option rejection and per-line summary

- C++ job-mode option rejection: `gausscode-cgv2 job` and cgv1
  `gausscode job` now reject unknown `--options` (only `--format`,
  `--check` (cgv2) and `--help`/`-h` are accepted; previously
  `JobFile::loadCli` ignored them as extra job paths and ran the job).
  `gausscode job --help` prints usage. Tests: `TestCgv2Cli` (`--bogus`),
  `TestJobFile` (`--bogus` with no csv output, `job --help`).
- Python UI audit fixes (`scripts/gausscode_ui/`):
  - probe guard in `deps.build_plan`: exit-0 probe stdout must be a
    capabilities block (first `force_set:`, last `capability:`); a cgv1
    binary passed via `--binary` is reported as an unsupported binary
    (never ok); native `--check` failures keep their message.
  - `interactive --job` preserves non-form keys of the base job (for
    example `nn_table_w1`), drops `csv`/`record`, rejects dense base jobs
    and base jobs with `state`.
  - `deuteron new --out` write errors report exit 2 (no traceback).
  - `Run?` prompt loops locally: invalid input or `?` no longer re-runs
    the probe or reprints the review; preflight-failure wording.
  - `run.execute` appends `run: exit N`, `result: ok|failed`,
    `csv: written|missing` to `manifest.txt`; manifest preflight line is
    `preflight: ok|failed`.
  - summary prints one `label: value` line per quantity with values
    copied verbatim from the CSV (no rounding), one block per channel,
    blank line between blocks, `stop_at:` header; added
    `delta_matter_radius_fm`, `point_proton_radius_fm`,
    `delta_charge_radius_fm`.
  - console `describe` manifest compact: repo-relative paths and
    12-character SHA-256 prefix (with `...`), compact probe command;
    saved `manifest.txt` keeps absolute paths and full hashes.
- Tests: `TestGausscodeUi` 40 tests (probe guard, base-job preservation,
  dense/state base rejection, missing `--out` directory, `Run?`
  no-reprobe, manifest run results, exact summary layout/verbatim
  values, compact describe vs full manifest, `job --bogus`).
- Docs: manual (job sections unknown options, UI manifest/summary/
  interactive rules), `cli-ui-plan.md`, `testing.md`, `forces.md`,
  `open-items.md` (O54/O55; remaining minor follow-ups recorded),
  worklog.
- Gates: `TestCgv2Cli`, `TestJobFile`, `TestGausscodeUi` passed; full
  `check-all --parallel 12` passed in 349.08 s (default 88/88 148.87 s,
  heavy 4/4 120.50 s, legacy 23/23 25.689 s, reference data OK 49.7 s);
  clang-format dry-run and `git diff --check` clean.

# 2026-12-23: R191 deuteron-first Python UI layer

- Added `scripts/gausscode_ui.py` (executable stdlib-only launcher) and
  `scripts/gausscode_ui/`: `job.py` (JobFile-compatible discovery reader),
  `deps.py` (path discovery/hashes, cgv2/cgv1 backend rule, `job --check`
  probe, hints), `render.py` (manifest, dependency header, summary through
  `gausscode_report.py`), `run.py` (single-job run glue: run dir,
  job/manifest snapshots, log, absolute csv/record overrides), `deuteron.py`
  (committed `setN` templates, form fields/validation), `interactive.py`
  (form/review/change-field/run loop) and `__main__.py` (`describe`, `run`,
  `deuteron new`, `interactive`, all with `--help`).
- Rules: deuteron only; `inventory` selects cgv2 (with `job --check`
  probe), otherwise dense cgv1 (file checks only); `state` rejected for
  now; job path cwd then repo root, job-relative paths resolve against
  repo root and child cwd is repo root; default run dir
  `runs/<parent>-<stem>-<timestamp>/` (git-ignored), `--out` resolved
  against caller cwd and refused unless `--force`; csv/record redirected
  into run dir; exit 0/2. `deuteron new` and interactive start from the
  committed deuteron templates (no A=2 schema flags in Python) and write a
  dependency comment header; interactive shows defaults, `?` help, `q`
  quit, probe failure returns to the numbered change-field menu, generated
  job becomes `<run dir>/job.txt`.
- Tests: `scripts/tests/test_gausscode_ui.py` (35 tests, fake binaries
  only) and CTest `TestGausscodeUi` (`shared;fast;cli`); covers `--help`,
  reader parity, discovery/hashes/backend rule/probe/output-hint rules,
  run argv/cwd/overrides/refusal/failure, new options/header/overwrite,
  summary schemas and scripted interactive sessions.
- Docs: `manual.md` "Python UI (`gausscode_ui`)", `cli-ui-plan.md` UI
  section + non-goals update, `testing.md`, `README.md` tooling pointer,
  O55 register entry, `.gitignore` `runs/`.
- Trial: `gausscode_ui.py run` on committed set0/1/2 deuteron jobs
  reproduces the known rows (set0 E0 -1.732014, E1 -4.810164/-2.463046,
  E2 -1.679524/-0.456060; set1 E1 -7.103065/-4.755948, E2 -3.765263/
  -2.137299; set2 E0 -3.394389/+0.799636, E1 -7.057974/-1.728102,
  E2 -2.356730/-0.533783); interactive session smoke passes.
- Gates: TestGausscodeUi 7.77 s; check-fast --parallel 12 passed 48/48 in
  56.38 s ctest (62.26 s wall); git diff --check clean; no C++ changes.

# 2026-12-23: R190 native `gausscode-cgv2 job` command

- Added `gausscode-cgv2 job FILE [key=value ...] [--format csv|table]
  [--check]` (`cgv2/app/GausscodeCgv2.cpp`), reading cgv1-style job
  files through `gausscode::JobFile`: shared keys `system`, `basis`,
  `inventory`, `force_set`, `omega0` (single trap), `levels` (must be
  1), `overlap_tolerance`, `no_w1_3nf`, `no_w1_4nf`, `nn_table_w1`,
  `term`/`term_w1` (whitespace-separated lists), `sector`, `two_mt`,
  `stop_at`, `channel`, `csv`, `record`, `format`, plus cgv2-only
  `particles`, `orbital_l`, `component`, `state`; `system` is required
  and must match the fixture, `basis`/`inventory` are required; unknown
  keys (including cgv1-only keys and physical-constant keys) and
  `two_t` are rejected; `key=value` overrides beat the file and
  `--format` beats both.
- `--check` runs the same validation as `run` up to `adaptForceSet`
  (capability + adapter/materialization checks and the `state`
  single-channel rule) without solving or writing csv/record/state; its
  printed capabilities block is byte-identical to `capabilities` on
  success with the verdict on the last line (exit 0/2). The record line
  gains `job=<path>` in job mode and `job=-` in flag mode.
- Tests (`TestCgv2Cli`): CSV parity with `gausscode job` for all 15
  committed `examples/force-sets/set{0,1,2}/*.job` files (A=2..4 as-is,
  A=5/6 with the explicit `component=0`), `--check` equals capabilities
  and writes nothing, `--check` rejects the Set-2 bad-fixture
  materialization error and A=2 `state`, key/flag equivalence
  (stop_at, overlap_tolerance, sector, two_mt, omega0, term/term_w1
  lists, nn_table_w1, component/orbital_l, particles, state, channel
  rejection), override/`--format` precedence, unknown/constant/`two_t`/
  levels/omega0/system/missing-key rejections, `job` usage.
- Docs: `manual.md` (job section, key table, precedence, `--check`,
  record `job=`), `forces.md` (O54), `cgv2.md`, `cgv2/README.md`,
  `testing.md`, `open-items.md` (O54 detail; O50 stale
  `cluster_component` corrected to `component`).
- Gates: `TestCgv2Cli` 28.23 s; full `check-all --parallel 12` passed
  in 356.32 s (default 87/87 152.63 s, heavy 4/4 122.28 s, legacy 23/23
  26.614 s, reference data OK 50.6 s); clang-format dry-run and
  `git diff --check` clean.

# 2026-12-22: R189 Perturbation stop levels H0/W1/W2

- Added `PerturbationStop { H0, W1, W2 }` to `PerturbativeSectorSpec`/
  `PerturbativeSystem` (`perturbationStopName`/`parsePerturbationStop`,
  default `W2`; copied by `buildPerturbativeSystem` for the explicit,
  cluster and Stage B builders).
- Solver (`solvePerturbativeSystemWithResponse`): `H0` computes the
  reference E0/residual/stationarity and reference radii only (no W1
  source evaluation or response solve; E1 = E2 = 0, zero `psi1`,
  `responseDimension = 0`, zero delta radii, no W2 fields); `W1` runs
  the first-order solve and keeps E1, `psi1`, `e1Split` and the
  first-order radius deltas while zeroing E2Direct/E2Iter/E2,
  `sourceSplit` and the W2 fields (`cumulative = E0 + E1`); `W2` is the
  unchanged full second-order result.
- CLI: `--stop-at H0|W1|W2` on cgv1 `gausscode` perturbative runs (job
  key `stop_at`) and `gausscode-cgv2 run`; record field
  `stop_at=H0|W1|W2` in both CLIs. Perturbative-only; `H0`/`W1` rejected
  with `--response-svm`/`--response-candidates` (cgv1); cgv2
  `capabilities` rejects `--stop-at`. CSV columns and state contract
  unchanged (47 columns); cgv2 `--state` with `H0` writes a v2
  reference-only state (no `psi1`), `W1`/`W2` keep v3.
- Tests: `TestCgv2Invariants` (`checkPerturbationStops`: A=3 triton
  H0/W1/W2, dense/CG W1 parity, A=4 alpha and A=5 cluster H0 stops);
  `TestCgv2Cli` (row/record checks, H0/W1 state headers, invalid level,
  capabilities rejection); `TestCgv2Adapter` (stop passthrough);
  `TestSet0Cli` (`--stop-at`, job `stop_at`, dense and response-SVM
  rejections).
- Docs: `manual.md` (perturbative options, stop-level paragraph, cgv2
  CLI options/record/`--state`, job keys), `forces.md`, `cgv2.md`,
  `cgv2/README.md`, `testing.md`, O54 detail.
- Gates: full build OK; targeted tests 19/19 in `66.80 s`; full
  `check-all --parallel 12` passed end to end in `315.30 s` (~5m 15s):
  default 87/87 `139.55 s`, heavy 4/4 `107.23 s`, legacy 23/23
  `21.682 s`, reference data OK `42.7 s`; clang-format dry-run and
  `git diff --check` clean.

# 2026-12-22: R188 Re-check P2/P3: R181 coverage gaps and R165 worklog heading

- P2 R176: `gausscode_report.py --compare --sort`/`--plot` reviewed and the
  21 script tests pass (`TestGausscodeReport`, `TestGausscodeRun`);
  `gausscode job --format` precedence probed (job key, `--format`,
  `format=` override, invalid value) and covered by `TestReport`;
  `fixed6` uses a 512-byte buffer with fallback; the
  `perturbativeReferenceExport` Stage B/orbitalL changes are covered by
  R176/R182/R187 tests. No findings.
- P2 R181: two coverage gaps fixed in `TestCgv2Cli`: full-row parity for
  the A=5 P-wave (`--channel P` vs `--orbital-l 1`) and for an explicit
  A=3 `--sector 0,3,3,3,1` override, plus a record/row check of the
  overridden sector (`sector=0,3,3,3,1`, channel label `T=3/2`). SD
  table coverage was already unit-tested in `TestCgv2Capabilities`.
  `TestCgv2Cli` now runs 8.76 s.
- P2 R122/R123: CLI/job force-set `--term-w1`/`term_w1` override
  precedence probed; Set-1 manifest, upfront Stage-B rejection and the
  A=2 algebra (`internalAlgebra(2)` rejected, `particlePermutationLabels`
  used for A=2 paths) re-checked; targeted `TestSet0/1Cli`,
  `TestSpinLocal`, `TestSet0/1Inventory`, `TestReport`, `TestCli` pass
  8/8 in `68.60 s`. No findings.
- P3: R162 state-export validation reviewed (sound; tests pass); R172
  gate infrastructure exercised by every gate run; R183/R184 probes at
  HEAD still reject missing `strength=` and Set-0 H0 `SeparablePair`;
  R124/R141/R163 doc-only fixes consistent (16/47-column wording,
  terminology, split-plan status). Restored the missing R165 worklog
  heading (its bullets had been folded into the R166 entry).
- Gates: build OK; `TestCgv2Cli` passed (`8.76 s`); cgv2 suite 7/7 in
  `21.92 s`; clang-format dry-run and `git diff --check` clean.
  Test/doc-only change; full `check-all` from R187 still covers the
  production code.

# 2026-12-22: R187 Re-check fix: R182 state-export semantics

- Re-check of the R182 state-export changes: a hand-built combined-basis
  v3 export (`basisBlocks` L0/L2/alpha-core with `map.rank == 1`) plus
  `psi1` (`psi1Dimension == map.rank`) now validates and round-trips, so
  the `psi1Dimension == map.rank` rule is coherent for combined maps.
- Pinned the reader behavior for pre-R182 v3 text carrying a multi-block
  `psi1` (`psi1_dimension 2` over a rank-1 map): it is rejected with
  `psi1Dimension must equal the exported map rank`, while single-block
  exports are unaffected; documented in `StateExport.h` and
  `docs/cgv2.md`.
- `supportsStateExport = true` scope checked: matches the Stage A
  single-reference-block perturbative export exposed by the CLI (Stage B
  rejected; multi-block psi1 sliced to the reference block by R182).
- Gates: targeted run 8/8 (`TestCgv2*` + `TestSet0Cli`) in `28.27 s`;
  full build OK; full `check-all --parallel 12` (end of the R185–R187
  re-check batch) passed end to end in `322.41 s` (~5m 22s): default
  87/87 `124.64 s`, heavy 4/4 `121.87 s`, legacy 23/23 `25.518 s`,
  reference data OK `46.4 s`; clang-format dry-run and `git diff --check`
  clean.

# 2026-12-22: R186 Re-check fix: close the R146 leftovers

- cgv1 perturbative `--sector`: `gausscode n-alpha|a6 --inventory ...
  --sector L,twoS,twoJ,twoT,parity` was silently ignored (probe showed
  rows identical to no `--sector`). The perturbative cluster path now
  rejects an explicit `--sector`/`sector` with a clear message; fixture
  `sector` lines stay SU(4) metadata only (as for A=5 P). `TestSet0Cli`
  adds a temporary `n-alpha` fixture and checks the rejection message;
  manual/forces updated.
- Comments: `PerturbativeSector.h` no longer says `clusterComponent` is
  unused for `SD` (the selected-component coupled L=0+L=2 response and
  Stage B both read it; `D` is dense/SVM only). Added limitation notes
  to `Sector.h` (kinematic labels, no M_T field; `twoMT` is the
  perturbative observable projection) and `Cluster.h` (component order
  and magnetic labels, selected-component only, all-component A=6 O45).
- O50 closure: SVM/basis sector lines carry no `M_T` because those
  spaces are M-independent and the physical projection is the separate
  `--two-mt`/`two_mt` run option (R178 superseded the R146
  sixth-`--sector`-field serialization); noted in the O50 detail.
- Gates: `TestSet0Cli` passed; `gausscode` target build OK; probes: the
  A=5 `--sector` run now exits non-zero with `do not take --sector`, the
  A=3 perturbative `--sector` still runs; clang-format dry-run and
  `git diff --check` clean. Full `check-all` at the end of the
  R185–R187 re-check batch.

# 2026-12-22: R185 Re-check fix: restore the A=6 Stage B regression anchor

- Re-check of the unchecked R166 fixes found that the merged `pt_stageb6`
  section replaced the pre-R166 `pt_stageb6_ref` absolute pins with a
  `buildReferenceGroup` cross-check that shares
  `buildClusterStageBSystem` with `buildPerturbativeSystem` (a
  common-mode drift would pass), and no other absolute anchor for the
  A=6 values existed in the repo.
- Re-ran the merged A=6 Stage B inputs and restored the three removed
  absolute pins: `rg.groundEnergy` `288.76591188662189` (relative 1e-8),
  `rg.dWaveProbability` `1.6958005297031496e-06` (absolute 1e-12),
  `rg.matterRadiusFm` `1.1171793708259192` (relative 1e-8). Current
  values match the pins; the R166 cross-checks remain alongside them.
- Gates: `TestCluster --section pt_stageb6` passed in `55.67 s`
  (section exception to the 40 s target); clang-format dry-run and
  `git diff --check` clean; test-only change. Full `check-all` at the
  end of the R185–R187 re-check batch.

# 2026-12-22: R184 Audit fix: adapter twoMT authority and contact table blocks

- Implementation audit of cgv2 (`ForceSet`, `Capabilities`,
  `SectorAdapter`, `StateExport`, CLI, shared materialization seam)
  found two library-level gaps; both fixed here (other audit notes —
  CLI strictness, multi-trap fixtures, A=6 component coverage, stale
  docs — were not selected).
- M1: `adaptForceSet` was only assigning `base.twoMT` when
  `context.twoMT` was set, so a caller-preseeded `base.twoMT` bypassed
  the capability check and the recorded context. The adapter is now
  authoritative (`base.twoMT = context.twoMT`), clearing stale values.
  `TestCgv2Adapter` checks that preseeded valid and invalid values
  (`twoMT=1`, `twoMT=0` on A=3) are cleared and the clean spec matches
  the no-`M_T` oracle.
- M2: a `DerivativeContact` whose attached table lacked its channel
  block was accepted by the reader/schema and would act as a silent
  zero operator. The reader, `validateForceSetSchema` and the shared
  `materializeForceSet` seam now reject a table without a non-empty
  `1S0`/`3S1` block for the contact's channel. `TestCgv2ForceSet` adds
  programmatic schema cases for both channels.
- Docs: `docs/cgv2.md` schema-validation list and F3 audit-hardening
  note; `cgv2/README.md` F1/F3 bullets.
- Gates: full build OK; cgv2 suite 7/7 in `24.80 s`; full `check-all
  --parallel 12` passed end to end in `298.28 s` (~4m 58s): default
  87/87 `117.46 s`, heavy 4/4 `108.26 s`, legacy 23/23 `23.264 s`,
  reference data OK `45.5 s`; clang-format dry-run and `git diff --check`
  clean. No numerical changes; committed inventories unchanged.

# 2026-12-22: R183 Audit fix: strict cgv2 force-set schema rules

- Goal-map audit of `docs/cgv2.md` found schema rules stated in the
  plan but not enforced by the cgv2 reader: missing `strength=` was
  silently defaulted to 1.0, `NNCommon`/H0 `SeparablePair` kinds were
  not bound to their sets (equal-strength `SeparablePair` accepted as
  Set 0/1 H0, `NNCommon` accepted as Set 2 H0), and `channel=` was
  silently ignored on `SeparablePair` and many-body terms.
- Reader fixes (`cgv2/src/ForceSet.cpp`): `strength=` is now required
  explicitly on `NNCommon`, `DerivativeContact`, `Scalar3NF` and
  `Model4NF` (missing rejected; `strength=0.0` stays a present value);
  `NNCommon` only accepted for Set 0/1 H0 and H0 `SeparablePair` only for
  Set 2; `channel=` rejected on `SeparablePair` and many-body terms.
  Committed inventories, `NNTablePotential` (`strength=1` if supplied)
  and `SeparablePair` `vc`/`vsigma` inputs are unchanged.
- Tests (`TestCgv2ForceSet` section 5): rejections for each missing
  `strength=` kind, both kind/set mismatches and both `channel=`
  cases, plus a positive explicit-zero-strength inventory checking
  zero-valued H0/W1 pair, contacts and many-body terms are retained and
  the disable flags still remove terms.
- Docs: `docs/cgv2.md` inventory-schema and schema-validation sections
  state the strict rules; `cgv2/README.md` F1 bullet notes them.
  Other audit items (multi-trap CLI, A=6 component coverage, doc drift)
  were not selected for this split.
- Gates: full build OK; cgv2 suite 7/7 in `25.89 s`; set/example tests
  17/17 in `46.76 s`; full `check-all --parallel 12` passed end to end
  in `317.69 s` (~5m 18s): default 87/87 `131.44 s`, heavy 4/4
  `112.66 s`, legacy 23/23 `23.931 s`, reference data OK `45.6 s`;
  clang-format dry-run and `git diff --check` clean. CLI probes confirm
  the three audit cases now exit 2 and the committed Set 0 inventory is
  unchanged.

# 2026-12-22: R182 Audit fixes: capability and state-export semantics

- Capability: `cgv1BackendCapabilities().supportsStateExport` is now
  true for the Stage A single-reference-block perturbative export
  (`perturbativeReferenceExport`/`writeStateFile`), the CLI `--state`
  path checks `checkStateExportCapability()`, and the stale
  "retrieval path is not wired" comments in `Capabilities.h`,
  `cgv2/README.md` and `docs/cgv2.md` were rewritten; coupled Stage B/
  multi-block maps remain rejected by the exporter.
- State export: `perturbativeReferenceExport` slices `psi1` to the
  reference block (block 0, length `referenceStates.rank`; requires
  block-0 offset 0 and dimension rank for multi-block spaces) so L=2
  response components with no exported map are dropped;
  `validateStateExport` requires `psi1Dimension == map.rank`; the CLI
  uses the R174 explicit-sector tokens (`explicit-sector`/
  `highest-weight`) for A=3/4 (R180 had introduced `explicit-spin-isospin`/
  `spin-local`), records the lowest allowed `twoJ` for A=5 P-wave, and
  `StateExport.h` documents the convention-token vocabulary, the
  highest-weight coefficient vs observable-`twoMT` distinction, the
  landed v3 features and the v2/v3 reader.
- `twoMT` precondition: the physical `M_T` combination assumes an
  isospin-scalar force set. All schema-valid Set 0/1/2 contributions are
  isospin-scalar today (`forceSetCharacter(...).isospin == Scalar`), so
  the audit guard is documented in `Capabilities.h`/
  `PerturbativeSector.h` (and next to the capability check) and pinned
  by a `TestCgv2Capabilities` assertion rather than a dead rejection
  branch; a future Tz-conserving term kind must add the explicit
  rejection.
- Independent `M_T` test: `TestCgv2Invariants` now evaluates the proton
  projector directly in a `|T,M_T>` space (8-argument
  `buildExplicitSectorMatrices(..., twoMS, twoMT, true)` canonicalized and
  contracted with the reference vector) and compares it with the
  highest-weight combination: helion `M_T=+1/2` (Z=2 normalization) and
  multiplicity-one intermediate sectors A=3 `(S,T)=(3/2,3/2)` with
  `twoMT=±1` and A=4 `(S,T)=(0,1)` with `twoMT=0` (direct r_pp equals the
  combination and, for A=4, r_m). The A=3 `T=1/2` `M_T=-1/2` direct
  contraction is not usable because the spin-isospin multiplicity basis
  is M-dependent (4-dimensional per `(M_S,M_T)`), so the triton `M_T=-1/2`
  remains covered by the exact legacy-parity test.
- Docs: `AGENTS.md` code scope (`cgv2/app/`), root `README.md` layout,
  `docs/manual.md` `--state` paragraph (highest-weight coefficients,
  observable `--two-mt`, P-wave `twoJ`, capability gate), `docs/cgv2.md`
  structure/F4/O51 notes, `cgv2/README.md`, `docs/testing.md`,
  `docs/open-items.md` O51/O54 details.
- Gates: full build OK; cgv2 suite 7/7 in `21.16 s`; full `check-all
  --parallel 12` passed end to end in `294.70 s` (~4m 55s): default
  87/87 `115.03 s`, heavy 4/4 `110.60 s`, legacy 23/23 `22.179 s`,
  reference data OK `43.0 s`; clang-format dry-run and `git diff --check`
  clean. No cgv1 numerical changes (only a comment in
  `PerturbativeSector.h`).

# 2026-12-22: R181 Audit fixes: CLI provenance parity and option contract

- Audit of R177–R180 (git-range review plus cgv1/cgv2 CLI probes)
  found the cgv2 CLI row provenance and record line did not match the
  cgv1 force-set path, option restrictions were partly dead or missing,
  and export/capability semantics needed closure (addressed here and in
  R182).
- Provenance: added `OrderingSummary::compact()` (record form without
  `"; "`; `str()` keeps the display form) and made `orderingRecord()`
  return it; added `w1TableFingerprint()` and
  `cgv2::tableProvenance()` (incremental pieces, Set-1 W1 table
  fingerprint, `tableCoverage` consumed/ignored blocks following the
  cgv1 system/channel rule). The CLI now fills `pieces`,
  `w1_table_sha256`, `consumed_blocks` and `ignored_blocks` in the
  47-column rows; all R181 parity rows match cgv1 field for field.
- Record: one line of space-separated `key=value` tokens with no
  whitespace in values; adds `inventory_tables`,
  `inventory_tables_sha256`, `traps`, `levels=1`, `sector` (A=3/4),
  `overlap_tolerance`, the compact `ordering`, Set-1 `pieces`/
  `tensor_mode`/`d_wave_probability`/`nn_tables`/`w1_table_sha256`/
  `h0_table_sha256`/`consumed_blocks`/`ignored_blocks`,
  `reference_blocks`, `physconst`, `code_version` and `code_commit`.
- Option contract: `validateForceSetCapabilities` rejects orbitalL != 0
  and cluster channels for A=2..4 (A=6 already requires L=0); the CLI
  rejects `--sector` for A=5/6 (previously unreachable dead check),
  `--two-t` in `run`, and defaults the `capabilities` twice-T to the
  ground-state value (A=3: 1, A=4: 0) when no fixture/sector/`--two-t`
  is given; removed the unused `Options::sector` field, stale comment,
  unused `<cstdio>` include and bare `term` identifier.
- Tests: `TestCgv2ForceSet` pins the compact record form and
  `w1TableFingerprint`; `TestCgv2Capabilities` covers the A=2..4 mode
  rejections and `tableProvenance` (committed tables and an SD-block
  copy for the mode-dependent coverage); `TestCgv2Cli` adds full-row
  parity against the cgv1 CLI (`CGV1_BINARY`) for Sets 0/1/2 across
  A=2..6, stdout CSV, `--trap`, `--term-w1`, record field checks with a
  space-free-line invariant and the option-rejection cases.
- Docs: `docs/manual.md` cgv2 CLI section (parity, option restrictions,
  SD fixture limitation, record fields), `docs/cgv2.md`, `cgv2/README.md`,
  `docs/forces.md`, `docs/testing.md`, O54 detail.
- Gates: full build OK; cgv2 suite 7/7 in `22.97 s`; `check-fast
  --parallel 12` 47/47 in `52.22 s` ctest (`54.48 s` wall); clang-format
  dry-run and `git diff --check` clean. No cgv1 changes.

# 2026-12-22: R180 cgv2 CLI state export (O54)

- `gausscode-cgv2 run --state FILE`: for single-channel A=3..6 runs,
  builds a v3 `StateExport` via `perturbativeReferenceExport(system, &lv,
  orbitalL)` with the basis matching `referenceStates.map.basisHash`
  (physical B/R^2 explicit basis or fixture cluster basis), context
  labels from the fixture sector or cluster component, sector/cgv2
  conventions, and reference/psi1 fields; writes the file with
  `writeStateFile` and appends `state_file=... state_sha256=...` to the
  record. A=2 multi-channel and non-`run` commands reject `--state`;
  mismatched basis hashes throw.
- `TestCgv2Cli` covers A=3 twoMT state round-trip (v3 header, twoMT 1,
  psi1 dimension, channel match, record pointer/hash), A=5 cluster state
  metadata (`clusterComponent 1`, `Cluster.h`), and A=2 rejection.
- Docs: `manual.md` cgv2 section (`--state`, record fields),
  `docs/cgv2.md` O51/R180 note (generic `supportsStateExport` remains
  conservative false; multi-block/Stage B export remains follow-up),
  `cgv2/README.md`, `docs/forces.md`, `docs/open-items.md` (O54 done,
  O51 detail), `docs/testing.md` (TestCgv2Cli state coverage and
  check-fast count/timing).
- Gates: full build OK; cgv2 suite 7/7 in `19.46 s`; `check-all
  --parallel 12` passed end to end in `298.72 s` (~4m 59s): default
  87/87 `116.12 s`, heavy 4/4 `112.95 s`, legacy 23/23 `22.074 s`,
  reference data OK `43.7 s`. clang-format dry-run and `git diff --check`
  clean; no cgv1 numerical changes in R180.

# 2026-12-22: R179 Thin gausscode-cgv2 CLI core (O54)

- Added `cgv2/app/GausscodeCgv2.cpp` and target `gausscode-cgv2`
  (built to `build/cgv2/gausscode-cgv2`, added to gate dependencies):
  `capabilities --inventory FILE [options]` prints force_set, ordering,
  pair records, operator character, quantum context and capability result
  (exit 0/2); `run --inventory FILE --basis FILE [options]` materializes
  through `readForceSetInventory`/`adaptForceSet`, solves Stage A
  Set 0/1/2 runs and emits 47-column CSV (or `--format table`),
  optional `record: mode=cgv2 ...` line; supports `--force-set`,
  `--no-w1-3nf`/`--no-w1-4nf`, `--nn-table-w1`, `--term`/`--term-w1`,
  `--particles`, `--orbital-l`, `--channel SD`, `--component`,
  `--two-mt`, `--two-t`, `--sector`, `--trap`, `--overlap-tolerance`;
  `--state` rejected until R180.
- Added `TestCgv2Cli` (`cgv2;fast;cli`): capabilities ok/rejected
  contexts, A=2/A=3/A=5 golden-row CSV/record/table checks, `--two-mt`
  charge-radii/context check, error exits; registered in cgv2 CMake
  (OpenMP pin, gate dependencies).
- Docs: `docs/manual.md` "cgv2 CLI", `docs/cgv2.md`/`cgv2/README.md`
  (thin CLI supersedes F4/F5 library-only wording), `docs/forces.md`,
  `docs/testing.md`, `README.md`, O54 (active) and docs index.
- Gates: full build OK; cgv2 suite 7/7 in `20.32 s`; `check-fast
  --parallel 12` 47/47 in `55.94 s` ctest (`58.30 s` wall);
  clang-format dry-run and `git diff --check` clean.

# 2026-12-22: R178 A=3/4 M_T backend amendment (O50)

- cgv1 backend: `PerturbativeSectorSpec::twoMT` / `PerturbativeSystem::twoMT`
  (Stage A explicit A=3/4 only; A=2/5/6, Stage B/tables and invalid
  |twoMT|/parity rejected). `buildExplicitSectorMatrices` gained a
  `directProton` mode that fills unnormalized proton/neutron projector
  matrices in the highest-weight space (legacy `proton` insertion
  unchanged); `buildPerturbativeSystem` combines them by isospin symmetry
  for the physical M_T (`Z=(A+M_T)/2`; alpha twoT=0 uses 1/Z, Z=0 skips
  the proton radius) so the reference map/H0 stay M-independent.
- cgv1 CLI/job: `--two-mt M` and job key `two_mt` (A=3/4 explicit
  perturbative Stage A only), record field `two_mt=M` when set; CSV
  columns unchanged.
- cgv2: `cgv1BackendCapabilities().supportsExplicitMT = true`;
  `adaptForceSet` passes `context.twoMT`; `perturbativeReferenceExport`
  copies it into the export context.
- Tests: `TestCgv2Adapter` capability expectations + A=3 M_T oracle
  parity (-1/+1) with radii; `TestCgv2Invariants` legacy parity at
  twoMT=-1, charge symmetry for 3He, alpha twoMT=0 r_pp=r_m, twoMT
  export context, invalid labels; `TestSet0A3A4` A=3/4 M_T parity and
  charge symmetry; `TestSet0Cli` `--two-mt 1`/job `two_mt=1`/record and
  `--two-mt 0`/Stage B rejections.
- Docs: manual (perturbative options, A=3/4 M_T paragraph, job keys),
  forces (A=3 note, O50 pointer), cgv2.md/README (`supportsExplicitMT`,
  backend amendment), testing.md, O50 detail.
- Gates: full build OK; affected tests 12/12 in 32.38 s; clang-format
  dry-run and `git diff --check` clean; full check-all at end of batch
  (R180).

# 2026-12-22: R177 Independent cgv2 invariant tests

- Added `cgv2/tests/TestCgv2Invariants.cpp` (`cgv2;slow;invariants`,
  `TestCgv2Invariants`): through-adapter oracle-free checks for the
  section-1 cases (set0 A=3, set2 A=4, set0 A=5 component 1) covering
  symmetric H0, reference eigen residual/norm, response orthonormality,
  `C^T N C = I`, perturbation arithmetic (`e2 = e2Direct + e2Iter`,
  cumulative, norm split, source split symmetry, `psi1 ⊥ reference`,
  residuals), W1 lambda-scaling linearity/zero control, SU(4)
  degeneracy/sensitivity (triton [21] partners and alpha (2,0)/(0,2),
  including the (1,1) spectrum containment check), many-body kernel
  symmetry/PSD/zero control, the exact single-shape trap limit for A=3
  and A=4, and `perturbativeReferenceExport` psi1 consistency/round-trip.
- Registered in `cgv2/CMakeLists.txt` (OpenMP pin list updated); docs
  updated (`docs/testing.md` label/test list, `docs/cgv2.md` testing
  strategy, `cgv2/README.md`).
- Gates: full build OK; cgv2 suite 6/6 in `15.62 s` (`TestCgv2Invariants`
  `0.21 s`); clang-format dry-run and `git diff --check` clean. No
  production code or reference-data changes.

# 2026-12-22: R176 Address two audits of R168–R175

- cgv2 O51: `perturbativeReferenceExport` now rejects coupled Stage B
  (`referenceBlock != 0`) systems, takes `orbitalL` (setting
  `context.orbitalL` and parity `(-1)^orbitalL`) and documents that the
  remaining S/T/J/convention labels are caller-filled; v3 combined basis
  and `psi1` are documented as metadata on top of the single `MetricMap`
  (multi-block maps/Stage B remain follow-up). Tests cover Stage B
  rejection and orbitalL=1 export/round-trip; docs updated
  (`docs/cgv2.md`, `cgv2/README.md`, O51).
- O47: `scripts/gausscode_report.py` applies `--sort` to `--compare`
  delta rows and passes the filtered/sorted rows to `--plot` (before
  `--columns` selection); tests added. `gausscode job FILE --format
  csv|table` / `--format=VALUE` is now accepted (CLI overrides job
  key/override), `TestReport` covers flag/override/invalid value, and
  manual/usage updated. Removed dead `resolve_basis` from
  `scripts/gausscode_run.py`; new scripts made executable; TableOutput
  `fixed6` falls back to `formatDouble` on truncation; explicit-sector
  `discardedResidual = 0` documented.
- Gates/infra: `check-set0/1/2` and `-full` now run with `-j$N`
  (`check-set0` 3/3 `2.77 s`, `check-set0-full` 6/6 `6.09 s` ctest at
  12 jobs); docs/register refreshed (README tools pointer, `forces.md`
  O47 done, O51/O52/O53 current counts, `testing.md` measured table R175
  check-all, split-plan status/R176 note).
- Gates: build OK; targeted CLI/script/cgv2 tests pass; `check-all
  --parallel 12` passed end to end in `293.16 s` (~4m 53s): default 85/85
  `114.54 s`, heavy 4/4 `109.58 s`, legacy 23/23 `22.080 s`, reference
  data OK `43.2 s`. clang-format dry-run and `git diff --check` clean.

# 2026-12-22: R175 cgv2 O51 state format v3 and perturbative export

- Extended `cgv2::StateExport` with state file v3 (v2 files stay
  byte-identical for exports without the new fields and remain readable):
  optional `basisBlocks` (label/particles/dim/shapes/components, widths,
  directions) describing combined cluster L=0/L=2 bases and the
  `alpha-core` reference basis (particles 4, dim 3) with
  `combinedBasisConvention`, validated against the primary basis and
  summed to `map.inputShapes`; optional perturbative first-order
  response fields `psi1Dimension`/`psi1Scale`/`psi1Direction` stored as a
  nonnegative scale times a normalized direction.
- Added `perturbativeReferenceExport(system, level)` (reference eigenstate
  RetainedState from `referenceStates`, c = C z, retained residual, E0,
  plus attached `psi1` when a solved level is given).
- Extended `parseStateExportText`/`readStateFile` for v3 (repeated block
  records, duplicate/missing/unknown checks, block compatibility and
  psi1 validation) and added round-trip/validation/perturbative-export
  tests to `TestCgv2StateExport`; updated `docs/cgv2.md`,
  `cgv2/README.md`, O51 and the testing check-fast test count.
- Gates: build OK; `TestCgv2StateExport` passes; `check-all --parallel
  12` passed end to end in `290.27 s` (~4m 50s): default 85/85 `114.52 s`,
  heavy 4/4 `108.39 s`, legacy 23/23 `21.713 s`, reference data OK
  `42.1 s`. clang-format dry-run and `git diff --check` clean.

# 2026-12-22: R174 cgv2 O51 state reader and explicit-sector retrieval

- Added `parseStateExportText`/`readStateFile` to `cgv2/StateExport`
  (strict v2 reader: header/duplicate/missing/unknown/invalid-number
  checks, map dimensions and basis-fingerprint checks, then
  `validateStateExport`; `stateExportText(parseStateExportText(text))`
  reproduces the canonical text).
- cgv1 backend amendment: `solveExplicitSpinSector` and
  `solveExplicitSector` accept an optional trailing
  `std::vector<RetainedState> *states`; A=3/4 explicit solves append
  retained states (map + basisHash, z, c = C z, energy, retained
  eigenproblem residual, system/channel/index/h0) for state export.
- Tests in `TestCgv2StateExport`: reader round-trip from text and file,
  malformed/missing/duplicate/unknown/invalid-field rejections, A=3
  explicit-sector retrieval checks (normalized z, c = C z, residual,
  energy, map basisHash) plus export/parse round-trip. Docs updated
  (`docs/cgv2.md`, `cgv2/README.md`, O51; supportsStateExport remains
  conservative false).
- Gates: full build OK; `TestCgv2StateExport`, `TestCgv2GoldenRows`,
  `TestExplicitSector` pass; `check-fast --parallel 12` 46/46 in
  `49.70 s` ctest; clang-format dry-run and `git diff --check` clean.

# 2026-12-22: R173 O47 Python job runner

- Added `scripts/gausscode_run.py`: presets a2/deuteron, a3/triton,
  a4/alpha, a5/nalpha, a6 -> examples/jobs/*.job, job paths and `--job`
  override; trailing key=value passthrough; binary and basis preflight
  (missing fixture prints `ctest --test-dir build -R ExportFixtures`);
  per-run output dir with output.csv, optional record.txt, job.txt,
  command.txt, run.log and batch summary.json; `--dry-run`,
  `--threads`, `--workers`, `--fail-fast`; OPENBLAS_NUM_THREADS=1
  default and OMP_NUM_THREADS=1 under --workers unless --threads.
- Added `TestGausscodeRun` (`shared;fast;cli`) using a fake binary and
  temp job files; docs updated (manual "Python job runner (O47)",
  testing.md, cli-ui-plan done, O47 done, docs index).
- Gates: TestGausscodeRun (9 tests) and TestGausscodeReport pass;
  check-fast --parallel 12 passed 46/46 in 49.63 s ctest (54.52 s
  target wall); git diff --check clean; no C++ or reference-data
  changes.

# 2026-12-22: R172 Parallelize check-fast (R168 audit fix)

- R168 pinned every native test to `OMP_NUM_THREADS=1`; the serial
  `check-fast` target then ran single-threaded and took `165.20 s` ctest
  for 45/45 tests (the R168 worklog `62.0 s` measurement predated the
  pin). `check-fast` now runs `ctest -j$N -LE "slow|heavy"` like the
  other gates; measured `46.48 s` ctest and `48.29 s` ctest (`53.26 s`
  target wall with `--parallel 12`) for 45/45 tests at 12 jobs, including
  the R170/R171 report gates.
- Updated `docs/testing.md`, split plan (R172 audit-fix section,
  acceptance criteria), O53 detail. No C++ or reference-data changes;
  `git diff --check` clean.

# 2026-12-22: R171 O47 Python CSV report

- Added `scripts/gausscode_report.py` (standard library core, no solver
  or legacy imports): header-name CSV reader for 16/47-column rows,
  `--columns`, repeatable `--filter COL=V[,V]` (text or numeric match),
  repeatable numeric-aware `--sort COL[:asc|desc]`, `--format
  text|markdown` aligned tables, `--compare` on key columns with
  `d_<column>` deltas and max-abs summary, multi-file stacking with a
  `source` column, `--list-columns`, optional matplotlib `--plot`, and
  exit-2 error handling.
- Added `scripts/tests/test_gausscode_report.py` and CMake test
  `TestGausscodeReport` (`shared;fast;cli`) using committed
  `examples/deuteron.csv`/`a6_convergence.csv` and synthetic 47-column
  rows; docs updated (manual "Python report (O47)", testing.md,
  cli-ui-plan status, O47, docs index).
- Gates: `TestGausscodeReport` passes (10 tests); `check-fast
  --parallel 12` passed 45/45 in `165.20 s` ctest — the serial fast
  suite is now single-threaded due to the R168 per-test OpenMP pin, so
  the check-fast target itself will be parallelized in R172 (parallel
  run here: `46.48 s`, 45/45). `git diff --check` clean; no C++ or
  reference-data changes.

# 2026-12-22: R170 O47 native table output

- Added `gausscode/TableOutput.h` / `TableOutput.cpp` with deterministic
  fixed-width renderers for `LevelRow` and `PerturbativeRow` (six fixed
  decimals, optional columns only when present, `-` for missing cells,
  dense `force:` footer, perturbative `provenance:` footer with
  force-set/prescription fields and truncated table hashes).
- Added `--format csv|table` to solve commands and job key
  `format = csv|table`; default stays CSV (header/rows/CRLF
  byte-identical), `--csv PATH` always writes CSV to the file while
  `--format table` prints the table to stdout; `--record`/`--pt-report`
  unchanged.
- Added `TestReport` (`shared;fast;cli`) covering renderer layout,
  optional/missing cells, provenance/force footers, byte-identical CSV,
  table/CSV combination, job key and invalid values, and perturbative
  table/CSV value parity; docs updated (`manual.md`, `forces.md`,
  `testing.md`, README, cli-ui-plan status, O47 active).
- Gates: `TestReport`, `TestJobFile`, `TestSet0/1/2Cli` pass; `check-all
  --parallel 12` passed end to end in `306.60 s`: default 83/83
  `121.71 s`, heavy 4/4 `115.38 s`, legacy 23/23 `22.161 s`, reference
  data OK `43.3 s`. clang-format dry-run and `git diff --check` clean. No
  numerical or reference-data changes.

# 2026-12-22: R169 O45 all-component A=6 design note

- Added `docs/a6-all-component-plan.md` (O45): audit of the
  selected-component cluster perturbative driver (`sliceComponent`
  rejection, CLI `clusterComponent = 0`, Stage A/B component use),
  component/multiplet structure (A=6 0..2 (1,0), 3..5 (0,1); A=5 four
  (1/2,1/2) components), recommendation of the component-loop driver
  over one shared full-matrix build with multiplet symmetry checks
  (exact for component-diagonal H0/W1, including SU(4)-degenerate H0
  with component-diagonal W1), deferred full component-space
  degenerate driver for cross-component W1, validation plan (`pt_all6`
  section, full-H0 spectrum check, SU(4) limit, A=5, rejection, CLI
  round-trip), CLI/record/CSV design (channel-string identity
  preferred; `all` record fields only in all mode), staging and open
  decisions D1-D5.
- Set O45 to active pending review; linked the note from
  `docs/README.md` and `docs/force-set-refactor-plan.md` sec. G.
- Documentation-only change committed as explicitly planned; no
  production code changes. O45 implementation parked until review;
  next planned steps are O47 (R170-R172) and cgv2 O51 (R173-R174).

# 2026-12-22: R168 Gate follow-ups

- Extended the gate dependencies to `check-set0/1/2` and
  `check-set0/1/2-full`; registered and closed O53. Recorded the agreed
  autonomous sequence: R168 gate polish -> R169 O45 design note (parked
  pending review) -> R170-R172 O47 CLI UI -> R173-R174 cgv2 O51.
- Moved the OpenMP pin from a global `cmake -E env OMP_NUM_THREADS=1` on
  `check-default` to per-test `ENVIRONMENT` entries appended for
  top-level native tests and the five cgv2 tests; `ExportFixtures`,
  `ExportHeavyFixtures` and heavy-labelled tests keep the default
  environment, so `check-default` is plain `ctest -j$N -LE heavy`.
  `ExportFixtures` now runs in ~15.6 s instead of ~25 s.
- Gate invocations with `--parallel 12` rebuild stale test programs in
  parallel and cut the Makefile dependency-check overhead from ~9.6 s to
  ~2.3 s (documented in README/testing/codestyle/split plan).
- Gates: `check-default` 82/82 at 12 jobs in `116.40 s` and `115.43 s`
  ctest (wall `118.85 s` and `117.60 s`) vs R167 `129.0–129.4 s`;
  `check-fast` 43/43 in `62.00 s` ctest (`64.48 s` wall, steady state;
  the first post-commit run relinked 58 executables and took `92.41 s`
  total with ctest `86.98 s` under transient load); `check-all
  --parallel 12` passed end to end in `299.50 s` (~5m 00s): default
  82/82 `117.81 s`, heavy 4/4 `111.67 s`, legacy 23/23 `22.572 s`,
  reference data OK `43.4 s`. `TestSectionManifest` passed.
  `git diff --check` clean; CMake/docs only (no C++ changes), no
  production or reference-data changes.

# 2026-12-22: R167 Gate integration: check-default, check-all, 12-job default

- Renamed `check-full` to `check-default`; `check-full` remains an alias
  (echoes an alias notice and depends on `check-default`). Updated
  README, `docs/testing.md`, `docs/codestyle.md`, the split plan and O52;
  R165/R166 worklog entries keep the historical name.
- Added `GAUSSCODE_CTEST_JOBS` (default 12) for `check-default`
  (`OMP_NUM_THREADS=1 ctest -j$N -LE heavy`), `check-heavy`
  (`ctest -j$N -L heavy`) and `check-all`.
- Added `check-all`, the sequential complete landing gate
  (`check-default`, `check-heavy`, legacy unittest suite,
  `legacy/scripts/check_examples.py`), defined only when the Python
  fixture dependencies are found.
- Gate targets (`check-fast`, `check-default`, `check-heavy`,
  `check-all`) now build every test-program dependency first (59 targets
  in the local fdv2-enabled build: 51 test registrations, `gausscode`,
  `TestPhysConstFdv2Build`, `ExportNNBuild` and the five cgv2 tests;
  56 without the fdv2 opt-in). Touching `TestKernel.cpp` rebuilt it
  before CTest started.
- Gates: `check-default` 82/82 at 12 jobs in `129.44 s` ctest and (via
  the `check-full` alias) `128.99 s`; 8 jobs `134.13 s`; target wall
  `138.58 s` including ~9.6 s Makefile dependency check (R166 4-job
  baseline `184.0 s`). The first 12-job run also rebuilt the
  version-stamped library and tests (65 objects, 59 links), so its
  `371.70 s` wall is not a timing sample. `check-fast` 43/43 in
  `57.52 s` ctest (`67.35 s` wall). `check-all` passed end to end in
  `316.32 s` (~5m 16s): default 82/82 `127.58 s`, heavy 4/4 `111.73 s`,
  legacy 23/23 `22.537 s`, reference data OK `43.9 s`.
  `TestSectionManifest` passed in the default-suite runs; `git diff
  --check` clean; no C++ changes (clang-format dry-run not applicable).
  No production or reference-data changes.

# 2026-12-22: R166 Address test-split audit findings

- Restored the A=6 Stage B in-process cross-check: merged
  `TestClusterPtStageB6Ref` back into `TestClusterPtStageB6`, removed the
  pinned reference values, and documented the retained single ~52 s
  section as the exception to the ~40 s target.
- Added explicit executable `DEPENDS` to `check-target`/`check-svm`/
  `check-cluster` and `check-target-all`/`check-svm-all`/`check-cluster-all`.
- Strengthened `cmake/CheckTestSections.cmake`: verifies exact executable
  and section arguments, unique manifest test names, single registration,
  and rejects orphan/duplicate CTest entries for the three executables.
- Updated `docs/test-suite-split-plan.md` phase/section counts, timing
  expectations (~6m 17s full gate, 82-test default suite), `check-full`
  OMP environment documentation, `docs/testing.md`, `docs/codestyle.md`
  and O52; default native suite `check-full` passes 82/82 in `184.0 s`.
- Test-only/CMake/docs change; shared numerical behavior and reference
  data unchanged. Gates: `check-full` 82/82 in `184.0 s`; `check-fast`
  43/43 in `61.65 s`; `check-target` 79.14 s, `check-svm` 89.72 s,
  `check-cluster` 218.81 s; aggregate custom targets `check-target-all`
  71.95 s, `check-svm-all` 82.24 s, `check-cluster-all` 149.30 s all
  passed; manifest, clang-format dry-run and `git diff --check` clean.
  R165 heavy 4/4 (`117.3 s`), legacy 23/23 (`25.3 s`) and reference-data
  check (`50.4 s`) remain unaffected.

# 2026-12-22: R165 Split monolithic native tests into section-filtered CTest entries

- Added `cpp/tests/TestSections.h` (`--section`/`--list-sections` parsing,
  section timing helper) and `cmake/CheckTestSections.cmake` with the
  `TestSectionManifest` CTest gate; split `TestTargetForces`, `TestSvm`
  and `TestCluster` into section-filtered CTest entries sharing one
  binary per test (27 section entries; aggregate oracles remain
  `check-target-all`, `check-svm-all`, `check-cluster-all`).
- Added CMake `check-fast`, `check-full` (`OMP_NUM_THREADS=1 ctest -j4
  -LE heavy`), `check-heavy`, `check-target`, `check-svm`, `check-cluster`
  targets; kept existing Set/CLI labels and fixture requirements.
- Validation: split section tests and aggregate oracles all pass;
  `TestSectionManifest` passes; default native CTest 83/83 in
  `201.70 s` (~3m 22s) with `check-full` (baseline `490.6 s` serial);
  heavy 4/4 in `117.27 s` with `check-heavy`; legacy unittest 23/23 in
  `25.336 s`; reference-data check OK in `50.4 s`; aggregate oracles
  `TestTargetForces`, `TestSvm` and `TestCluster` all pass; clang-format
  dry-run and `git diff --check` clean.
- Updated `docs/test-suite-split-plan.md` status/outcome/post-implementation
  audit, `docs/testing.md` labels/targets/measured times, `docs/codestyle.md`
  full-gate commands, `README.md` build/test commands, and closed O52.
- Documentation-plan batch R163/R164 is included with this code split.

# 2026-12-22: R164 Absorb test-split plan feedback refinements

- Updated `docs/test-suite-split-plan.md`: Phase 0 now benchmarks
  `ctest -j4` on the existing monoliths before splitting and updates the
  normal full-gate command if parallel-safe; rollout reordered to
  benchmark -> `TestTargetForces` pilot -> `TestSvm` -> `TestCluster`
  -> fixtures/parallel tuning -> validation; wall-time targets scoped to
  native default (~2–3 min) versus full gate (~4–5 min); coverage check
  strengthened with a `--list-sections`/CTest-entry script, split-test
  isolation and aggregate oracle; parallel-baseline caveat added to the
  critical audit.
- Added open item O52 in `docs/open-items.md`, updated the `docs/README.md`
  register range/reading order, and linked the plan there.
- Documentation-only change; left uncommitted per policy. `git diff
  --check` clean; native build not required for docs-only edits.

# 2026-12-22: R163 Draft test-suite split plan and critical audit

- Added `docs/test-suite-split-plan.md`: section-filtered single-binary
  approach for `TestCluster`, `TestSvm` and `TestTargetForces`, with
  pilot ordering, labels, fixture/parallel-safety phases, acceptance
  criteria and a critical audit of the plan.
- Linked the plan from `docs/README.md`.
- Documentation-only change; left uncommitted per policy. `git diff
  --check` clean; native build not required for docs-only edits.

# 2026-12-22: R162 Address residual CG-v2 audit findings

- Extended `validateStateExport` with structural/physical checks:
  orbitalL 0..2, S-L `twoJ` triangle, parity/orbitalL consistency,
  positive map scale and ascending positive spectrum, overlap tolerance
  in `(0,1)`, nonnegative diagonal floor, non-empty single-line
  system/channel, nonnegative index/residuals; `writeStateFile` now checks
  flush and close status. Added matching rejection tests, strict-basis
  directions test, A=3 twoMT export test, and direct seam rejection tests
  for `iterateTensor`/`force.separablePair` plus adapter iterateTensor.
- Documented the `ForceSetMaterialize` contamination rejection contract
  in its public header and clarified `OperatorCharacter.rotation`,
  `isospin` and `separatesLS` semantics (total-J scalar; conservative
  table L/S separation).
- Updated `docs/cgv2.md`, `cgv2/README.md` and `docs/open-items.md` O51
  with the R162 validation scope and seam/character notes.
- Gates: all five `TestCgv2*` targets and native `gausscode` target
  passed; clang-format dry-run and `git diff --check` clean.

# 2026-12-22: R161 Address CG-v2 audit follow-ups and status docs

- Fixed `forceSetCharacter` parity combination so even/odd contributions
  produce `Mixed` instead of the odd-only-table edge case reporting
  `Odd`; added a 3P0-only table force-set test.
- Fixed the `CHECK_CLOSE` relative-tolerance double scaling in
  `TestCgv2GoldenRows` and `TestCgv2Adapter`, restoring the intended
  2e-5 golden tolerance and 1e-9/1e-8 oracle tolerances.
- Extended `validateStateExport` with normalized `z` and `c = C z`
  checks; added tests for both, A=5/6 export metadata, and quoted/
  escaped record paths. Documented the strict full-`Basis` directions
  requirement and that convention tokens name rather than encode the
  permutation/spin-isospin conventions.
- Extended the shared `ForceSetMaterialize` seam to reject contaminated
  base runs (`tables`, `iterateTensor`, `force.nn`/`nnTable`,
  `force.separablePair`) for both the cgv1 translator and cgv2 adapter,
  and rejected base `force.separablePair` in the adapter capability
  check.
- Clarified `checkStateExportCapability` as a query-only helper (no
  current adapter state-retrieval path), updated `docs/cgv2.md` stale
  F1-F3 status text and the current structure/flow section, updated
  `cgv2/README.md`, `docs/open-items.md` O51, and added cgv2 targets to
  `docs/testing.md`.
- Gates: all five `TestCgv2*` targets plus `TestOperatorInventory` and
  `TestSet0/1/2Inventory` passed; full native default CTest 58/58, heavy
  4/4, legacy unittest 23/23, `legacy/scripts/check_examples.py` OK
  (0 error), clang-format dry-run and `git diff --check` clean.

# 2026-12-22: R160 Correct CG-v2 state export capability and metadata

- Corrected `cgv1BackendCapabilities().supportsStateExport` to false and
  added conservative `checkStateExportCapability`; `StateExport` is a
  serializer for caller-provided retained states, not a claimed
  adapter/backend state-retrieval path.
- Extended `StateExport` to state format v2 with complete `MetricMap`
  metadata (`selected`, tolerance/floor, `ids`, `scale`, `spectrum`, `C`),
  computed basis fingerprint, explicit permutation/spin-isospin/cluster
  convention tokens and `validateStateExport` dimension/value/hash checks;
  `stateExportRecord` quotes and escapes paths with whitespace/quoting
  characters.
- Set `MetricMap::basisHash` in the dense, spin-local and cluster problem
  builders so retained states carry a verified basis fingerprint; expanded
  `TestCgv2StateExport` with A=5 metadata, validation rejections, spaced
  paths, capability and hash checks.
- Updated `docs/cgv2.md` (O51 section/status and directory layout),
  `cgv2/README.md`, and `docs/open-items.md` O48/O51; O51 remains open
  for explicit/perturbative retrieval, combined cluster/alpha-core basis
  metadata, a reader round-trip and coordinate-space evaluation.
- Gates: all five `TestCgv2*` targets passed; full native default CTest
  58/58, heavy 4/4, legacy unittest 23/23, `legacy/scripts/check_examples.py`
  OK (0 error), clang-format dry-run and `git diff --check` clean.

# 2026-12-22: R159 Address CG-v2 F3/F4 audit findings (adapter and character)

- Hardened the F3 adapter: `checkAdapterCapability`/`adaptForceSet` now
  reject table-contaminated base configurations (`base.tables`,
  `base.force.nn`/`nnTable`) instead of letting them mix with the
  force-set perturbation assembly; added rejection tests.
- Fixed `operatorCharacter(TableTerm)` to derive parity from present
  table blocks (`3P0`/odd-`l` scalar/pw -> odd, mixed even/odd -> mixed)
  and documented the isospin-scalar assumption from `NNTable` channel
  content; added odd/mixed parity tests.
- Narrowed capability validation exception handling to
  `std::invalid_argument`, removed the unreachable duplicate force-set H0
  branch in `cpp/src/OperatorInventory.cpp` after the neutral seam early
  return, and corrected cgv2 test speed labels (`TestCgv2Adapter` and
  `TestCgv2GoldenRows` are `slow`).
- Updated the `docs/cgv2.md` symmetry/F3/F5 notes. Gates:
  `TestCgv2Adapter`, `TestCgv2Capabilities`, `TestOperatorInventory` and
  `TestSet0/1/2Inventory` passed; clang-format dry-run and
  `git diff --check` clean.

# 2026-12-22: R158 CG-v2 F5 golden rows and promotion decision

- Added `TestCgv2GoldenRows`: freezes 18 Set 0/1/2 golden rows through the
  cgv2 F3/F4 adapter path on the committed `examples/force-sets` fixtures
  and bases across A=2..6 (A=2 1S0/3S1 channels, A=5/6 selected
  components), checking E0/E1/E2 and matter radii.
- F5 decision: keep cgv1 `gausscode_core` as numerical oracle/backend;
  keep cgv2 as the canonical library-only Set 0/1/2 force-set front end
  (no cgv2 CLI); do not retire cgv1 legacy modules. Adapter uses the same
  cgv1 kernels/perturbation engine through the neutral materialization
  seam; no separate cgv2 solver/memory model (18-row golden test ~8 s).
- Updated `docs/cgv2.md` F5 status/decision and `cgv2/README.md` F1-F5
  summary.
- Gates: `TestCgv2GoldenRows` passed; final audit after F3-F5: native full
  default CTest 58/58, heavy 4/4, legacy unittest 23/23,
  `legacy/scripts/check_examples.py` OK (0 error), clang-format dry-run and
  `git diff --check` clean.

# 2026-12-22: R157 CG-v2 F4 quantum context and state export

- Added O50 library features: required `clusterComponent` for A=5/6,
  optional `twoMT` context/admissibility validation, `quantumContextRecord`
  and conservative capability rejection of A=3/4 explicit `twoMT` pending
  a backend amendment; exposed proton/neutron observable character.
- Added O51 coefficient-level state export (`StateExport`, deterministic
  text state file with basis/context/sector metadata and SHA-256 record
  pointer) and set `BackendCapabilities::supportsStateExport`.
- Added `TestCgv2StateExport` and extended `TestCgv2Adapter` capability
  tests; updated `docs/cgv2.md`, `cgv2/README.md`, `docs/open-items.md`.
- Gates: all four `TestCgv2*` targets passed; clang-format dry-run and
  `git diff --check` clean.

# 2026-12-22: R156 CG-v2 F3 adapter parity and capability contract

- Added the neutral cgv1 materialization seam
  `gausscode::ForceSetMaterialization`/`materializeForceSet` and routed
  the cgv1 force-set translator through it; existing Set 0/1/2 outputs
  unchanged.
- Added cgv2 F3 `SectorAdapter` (`ResolvedForceSet` + `QuantumContext` ->
  `PerturbativeSectorSpec`), conservative capability/quantum-context
  contract (`OperatorCharacter`, `ObservableCharacter`, `QuantumContext`,
  `BackendCapabilities`, `CapabilityResult`, `checkForceSetContext`), and
  oracle-parity test `TestCgv2Adapter` for A=2, A=3 explicit, A=5/6
  selected-component and SD smoke paths.
- Updated `docs/cgv2.md`, `cgv2/README.md`, `docs/open-items.md` O48,
  and included the pending R155 F1-F5 plan in the staged commit.
- Gates: `TestCgv2ForceSet`, `TestCgv2Capabilities`, `TestCgv2Adapter`
  passed; affected cgv1 Set inventory/CLI/examples/A2/A3A4/A5A6 and
  `TestOperatorInventory` passed; clang-format dry-run and
  `git diff --check` clean.

# 2026-12-22: R155 Save cgv2 F1 -> F5 phased plan

- Expanded the `docs/cgv2.md` implementation staging into the full
  F1 -> F5 plan: F1/F2 committed status; F3 adapter parity with the
  approved neutral materialization seam and shared conservative
  capability contract; F4 library-only interface with O50 quantum
  numbers/observable character (A=3/4 `twoMT` capability-rejected until
  backend amendment) and O51 wavefunction output; F5 freeze/promotion
  decision. Recorded the library-only F4 decision (no cgv2 CLI).
- Per documentation-only policy uncommitted; gates: native `gausscode`
  target build and `git diff --check` clean.

# 2026-12-22: R154 Align workflow documentation and gate policy

- Resolved workflow-doc inconsistencies: clarified AGENTS/codestyle
  comment-only commit handling, added the `cgv2/` code-scope exception,
  aligned the codestyle/testing gate matrix (scoped output tests,
  reference-data checks, clang-format, GCC/OpenMP-off portability, docs
  updates), clarified worklog-vs-archive history, updated memo length and
  status/line-length rules, and added a plan amendment for the O48
  neutral materialization seam from cgv1.
- Updated `docs/README.md` open-items range/prefix, reading order and memo
  policy; updated `docs/cgv2.md` and O48 details for the approved F3 seam;
  aligned `docs/testing.md` with `docs/codestyle.md`.
- The pending documentation batch (R145–R154) is committed at the user's
  explicit request; gates: native `gausscode` target build and
  `git diff --check` clean.

# 2026-12-22: R153 Document cgv1 fdv2-style refactoring assessment

- Added `docs/refacCGv1.md` as a discussion/assessment note covering the
  current cgv1/cgv2/legacy structure, the shared `gausscode_core`
  backend, what fdv2-style refactoring means, the incremental/prospective
  assessment, corrected risk-by-slice table, staged recommendations and
  audit corrections (including the corrected A=5/6 branch count of 42 and
  the distinction between F3 basic parity and symmetry/M_T extension).
  The note includes both the full refactoring assessment and the full
  audit report alongside the condensed summary.
- Linked the note from `docs/README.md` and the fdv2 lessons section of
  `docs/cgv2.md`.
- Per documentation-only policy uncommitted; gates: native `gausscode`
  target build and `git diff --check` clean.

# 2026-12-22: R152 Document current cgv2/cgv1/legacy structure

- Added "Current structure and shared backend" to `docs/cgv2.md`:
  three-tree roles, `gausscode_core` contents linked by cgv2, current
  F1/F2 direct use of core utility types (no operator/perturbation calls
  yet), planned F3 mapping to `PerturbativeSectorSpec` without
  `OperatorInventory` internals, legacy oracle/fixture role, and no
  cgv2 solver/basis/CLI.
- Per documentation-only policy uncommitted; gates: native `gausscode`
  target build and `git diff --check` clean.

# 2026-12-22: R151 Record cgv2 wavefunction output open item

- Added cgv2-marked open item O51 in `docs/open-items.md` for
  coefficient-level wavefunction output: separate state file plus record
  pointer/hash for `RetainedState` `z`/`c`, map/basis hash, energy and
  residuals, with full basis, permutation/spin-isospin, sector/component
  and `M_T` metadata; conservative F3
  `BackendCapabilities::supportsStateExport`; no CSV column changes;
  A=3/4 explicit-sector and perturbative reference/`psi1` export gaps
  noted; coordinate-space evaluation deferred.
- Added a "Wavefunction output (O51, open)" design note in
  `docs/cgv2.md` and a pointer in `cgv2/README.md`.
- Per documentation-only policy uncommitted; gates: native `gausscode`
  target build and `git diff --check` clean.

# 2026-12-22: R150 Record cgv2 symmetry/conservation inquiry design

- Recorded the approved symmetry/conservation inquiry design for cgv2:
  fold the minimal capability contract into O48 (F3 adapter) and O50
  (M_T/quantum numbers). Use `OperatorCharacter` derived from pair,
  many-body, contact/table force contributions and table block metadata;
  a `QuantumContext` extending `SystemContext` with explicit `twoMT` and
  required `clusterComponent`; conservative `BackendCapabilities` with
  structured `CapabilityResult` rejection; and minimal separate
  proton/neutron observable character. Generic `SymmetryProfile`/
  `coupledSectors`/Wigner-Eckart machinery remains a candidate after the
  O25 spike; provenance is record-only and CSV columns stay unchanged.
- Adapter boundary: F3 exposes only capabilities the cgv1 backend can
  guarantee and rejects unsupported contexts; any cgv1 backend change
  requires a separate plan amendment. Currently cgv1
  `PerturbativeSectorSpec` has `clusterComponent` but no explicit
  `twoMT`, so A=3/4 `twoMT` and M_T-dependent proton/neutron observables
  are capability-blocked in cgv2 until such an amendment (or O50 records
  the limitation).
- Updated `docs/cgv2.md` (authority tiers, A=5/6 component policy,
  capability-validation context, new "Symmetry and conservation inquiry"
  section, F3 staging), `cgv2/README.md`, `docs/open-items.md` O48/O50
  (cgv2-prefixed) and `docs/README.md`.
- Per documentation-only policy uncommitted; gates: native `gausscode`
  target build and `git diff --check` clean.

# 2026-12-22: R149 Record terminology rule against bare "term"

- Added a `docs/codestyle.md` rule: avoid an unqualified `term` as an
  identifier or prose noun when the specific kind is known; write
  `forceTerm`, `pairTerm`, `manyBodyTerm`, `contactTerm`, `tableTerm`,
  etc. Compound type names with the kind in the prefix (`InventoryTerm`,
  `ForceTerm`, `PairTerm`, `ManyBodyTerm`, `ContactTerm`, `TableTerm`)
  remain fine, "operator contribution" names a placement-neutral summand,
  and existing external CLI/inventory spellings (`--term`, `--term-w1`,
  `term_w1`, inventory `term` line) remain fixed.
- Per the documentation-only policy this edit remains uncommitted.
- Gates: native `gausscode` target build and `git diff --check` clean.

# 2026-12-22: R148 Record cgv2 open-item marking rule and plan register pointer

- Added the workflow rule to `AGENTS.md` and the `docs/open-items.md`
  header: cgv2-related open items are marked with the `cgv2` prefix
  (renamed O48 heading from CG-v2 to cgv2; O50 already marked).
- Added a pointer from `docs/cgv2.md` to `docs/open-items.md` for open
  items/status and the cgv2 prefix convention.
- Per the documentation-only policy these edits remain uncommitted.
- Gates: native `gausscode` target build and `git diff --check` clean.

# 2026-12-22: R147 Correct cgv2 SD orbitalL capability wording

- Checked this morning's documentation and doc-comment changes for
  cgv1/cgv2/legacy scope and factual consistency. R144's wording that
  A=5/A=6 `clusterChannel = "SD"` ignores `orbitalL` matching the cgv1
  snapshot is inaccurate: capability validation ignores `orbitalL` for
  A=5 with SD but still requires `orbitalL=0` for A=6, matching the cgv1
  capability snapshot; the SD response itself uses the L=0 reference.
  Corrected the comment in `cgv2/inc/cgv2/Capabilities.h` and the
  `TestCgv2Capabilities` comment; no behavior change.
- No other cgv1/cgv2 scope mixups found in the morning doc changes.
  Noted that `docs/cgv2.md` still carries the pre-decision
  `clusterComponent` default 0 and `SystemContext` has no component/M_T
  fields (tracked in R146/O50), and that `docs/cli-ui-plan.md` is
  explicitly scoped to the native cgv1 CLI/tooling.
- Per the documentation-only policy this correction and the pending
  R146/R145 edits remain uncommitted.
- Gates: native `gausscode` target build and `git diff --check` clean.

# 2026-12-22: R146 Record cgv2 M_T/quantum-number plan and audit

- Recorded the preceding physics/CLI discussion for the cgv2 force-set
  layer: A=5/6 SD response is the selected-component L=0 reference plus
  the quadratic L=2 response (W1 L0<->L2 sources; W2 cross terms
  deferred); the per-system J/T/M_T flexibility table was answered. User
  directive for cgv2: add M_T, expose good L/J/S quantum numbers through
  the CLI/run context, reject inaccessible/not-good values, and document
  L/J/S limitations in headers or cpp.
- User decisions for cgv2: A=3/4 explicit sectors use
  `--sector L,twoS,twoJ,twoT,parity[,twoMT]` (optional sixth field;
  fixture `sector` line optional 7th token; job key `sector`), with the
  five-field form keeping the highest-weight default; A=5/6 M_T is
  exposed only through required `--cluster-component N` (job
  `cluster_component`, no silent default; A=5 components 0..3 =
  up-p/up-n/down-p/down-n, A=6 0..2 = (S,T)=(1,0) M_S=1,0,-1 and 3..5 =
  (0,1) M_T=+1,0,-1); committed examples use n-alpha component 1
  (M_T=-1/2) and a6 component 0 (T=0, J=1). Reject `twoMT` for A=2 and
  A=5/6 and `--cluster-component` on dense/SU(4)/direct-SVM paths; reject
  or validate A=5/6 perturbative `--sector` (currently silently ignored).
- cgv2 plan audit corrections: `SystemContext` currently carries only
  `{particles, orbitalL, clusterChannel}` and `docs/cgv2.md` still says
  `clusterComponent` defaults to 0; the cgv2 capability/run context must
  carry the component/M_T selection explicitly and reject invalid or
  unsupported values. The cgv1 backend remains the reusable numerical
  oracle/F3 adapter target, with these audit constraints to carry into
  that adapter/backend work: do not change CSV columns (fixed 16/47
  contract; record-only provenance), separate `hasTwoMT` from the value
  and preserve the default triton neutron-projector/charge-conjugation
  path bit-for-bit, explicit A=3 M_T=+1/2 uses the actual proton
  projector and Z=2/N=1 charge radius (A=4 T=0 unchanged), propagate
  `twoMT` through all highest-weight spin-isospin spaces and L=2/coupled
  builders and `PerturbativeSystem`, serialize optional M_T in SVM/`basis`
  sector lines, fix the stale `PerturbativeSector.h` clusterComponent
  comment (used in SD/Stage B), add limitation comments to `Sector.h`,
  `ExplicitSpin.h`, `PerturbativeSector.h`, `Cluster.h`, and update
  `docs/cgv2.md`, `manual.md`, `forces.md`, `solver.md` with the cgv2
  adapter/backend splits; update affected tests, force-set jobs and CLI
  fixtures.
- Status: plan/audit only, no code changes; cgv2 implementation/adapter
  splits pending. The symmetry-inquiry API discussion remains a separate
  follow-up record.
- Per the documentation-only policy this record and the pending R145 edits
  remain uncommitted.
- Gates: native `gausscode` target build and `git diff --check` clean.

# 2026-12-22: R145 Clarify documentation-only commit policy

- Clarified in `AGENTS.md`, `docs/codestyle.md` and `docs/cgv2.md` that
  a documentation-only change means a batch with no code change;
  documentation accompanying code commits with that split, and advance
  documentation edits may stay uncommitted and be included in the next
  code-related commit.
- Per the policy these documentation-only edits remain uncommitted.
- Gates: native `gausscode` target build and `git diff --check` clean.

# 2026-12-22: R144 Tighten CG-v2 F2 capability validation and coverage

- `validateForceSetCapabilities` now runs `validateForceSetSchema` before
  capability checks, so direct calls reject schema-invalid inputs (for
  example Set 0/2 with a W1 table) instead of relying on callers.
- Documented that A=5/A=6 `clusterChannel = "SD"` ignores `orbitalL` and
  uses the L=0 reference, matching the cgv1 snapshot; added coverage for
  this behavior.
- Added missing-table and D-wave named block (`DS`/`D3D1`) acceptance and
  rejection tests, and changed `TestCgv2Capabilities` labels to
  `cgv2;fast;capability`. Removed an unused include.
- Gates: `TestCgv2ForceSet` and `TestCgv2Capabilities` passed; native
  `gausscode` build, clang-format dry-run and `git diff --check` passed.

# 2026-12-22: R143 Add CG-v2 F2 capability validation

- Added `cgv2/inc/cgv2/Capabilities.h` and
  `cgv2/src/Capabilities.cpp` implementing `SystemContext` and
  `validateForceSetCapabilities`: A=2..6 mode rules (A=5 S/P/SD, A=6
  L0/SD), required `1S0`/`3S1` W1 contacts for every mode, A=2 3NF/4NF
  rejection, and the current Set-1 W1 table block capability matrix
  (named, scalar and pw blocks with malformed/out-of-coverage rejection).
- Added `cgv2/tests/TestCgv2Capabilities.cpp` covering all valid
  Set 0/1/2 modes, invalid systems/modes, A=2 many-body rejection,
  missing contacts and Set-1 table block acceptance/rejection; wired the
  source into `cgv2_force_sets` and registered the test in
  `cgv2/CMakeLists.txt` with labels `cgv2;fast;inventory`.
- Updated `cgv2/README.md`, `docs/cgv2.md` and `docs/open-items.md`:
  F1/F2 status, committed directory tree, planned F3 adapter layout,
  and O48 changed to active for remaining F3 adapter parity.
- Gates: `TestCgv2ForceSet` and `TestCgv2Capabilities` passed; native
  `gausscode` target build, clang-format dry-run and `git diff --check`
  passed.

# 2026-12-22: R142 Commit accumulated workflow, physics-note and audit docs

- Committed the pending documentation, tooling and code-comment updates
  from R139-R141 at the user's request: docs-only commit policy, the
  LaTeX `docs/physics.tex` note and `Physics [eq:...]` code citations,
  two-note label/build checks, cgv1/cgv2/legacy terminology, UI/runner
  plan clarifications, cgv2 status, register O47/O48/O49 updates and
  build-script failure handling.
- Gates: native `gausscode` target build, `docs/build_note.sh` (both
  notes compiled, label check OK), clang-format dry-run on touched
  C++/cgv2 comments and `git diff --check` passed; `TestCgv2ForceSet`
  remains green from R137.

# 2026-12-22: R141 Apply UI, directory and terminology audit fixes

- Applied cgv1/cgv2/legacy terminology in `docs/cgv2.md`,
  `cgv2/README.md` and `docs/cli-ui-plan.md`: cgv1 is the current native
  C++ implementation, cgv2 the experimental tree, and legacy the frozen
  Python reference under `legacy/`.
- Updated `cgv2/README.md` to state that scalar 3NF/4NF physics is
  implemented in cgv1 and F2/F3 are parked under O48; updated
  `docs/cli-ui-plan.md` scope notes (solve/job only; `svm`/`basis`/
  `ExportNN` out of scope), runner preset note (smoke jobs; force-set
  jobs via `--job`), and frozen-Python wording.
- Updated `docs/README.md`, `README.md` and `docs/codestyle.md` for the
  two-note label convention (`CG_FewBody [eq:...]`,
  `Physics [eq:...]`). Updated `docs/open-items.md` O47/O44 wording and
  added O47/O48 to the planned-order note; added O49 for numerical
  validation of the separable-Gaussian a/r_e formulas.
- Hardened `docs/build_note.sh` pdflatex failure reporting for both
  passes while still building both notes and checking unique labels.
- Gates: native `gausscode` target build, `docs/build_note.sh` (both
  notes compiled, label check OK), clang-format dry-run on touched
  C++/cgv2 comments and `git diff --check` passed. Per policy these
  documentation/tooling changes remain uncommitted.

# 2026-12-22: R140 Record cgv2 directory layout and physics.tex note

- Added the planned `cgv2/` directory layout (committed F1 tree and
  illustrative F2/F3 additions) to `docs/cgv2.md`, retaining the
  no-`cgv2/app`/no-`cgv2/docs` notes and deferred adapter naming.
- Created `docs/physics.tex` as a physics-only LaTeX companion to
  `docs/CG_FewBody.tex`: units/channel conventions, normalized separable
  Gaussian pair projector, channel singlet/triplet form, common-range
  central/spin-spin form, linear transform between central/spin-spin and
  singlet/triplet strengths, SU(4)-common limit, scattering length
  `eq:sep-pair-a`, effective range `eq:sep-pair-re`, and scalar separable
  3NF/4NF forms `eq:sep-many-force` (subset geometry, normalized Gaussian
  and subset-summed rank-one projector). The note contains no codebase,
  inventory or implementation references.
- Added `Physics [eq:...]` citations in the relevant C++/cgv2 comments
  (`Interaction.h`, `OperatorInventory.h/.cpp`, `cgv2/ForceSet.h/.cpp`)
  for the separable projector/channel/spin forms, singlet-triplet
  transform and many-body projector. Updated `docs/build_note.sh` to
  compile both notes, enforce unique labels across them and check
  citations including `cgv2/`; updated `docs/codestyle.md` for the
  two-note convention.
- Linked `physics.tex` from `docs/README.md` and `README.md` and pointed
  the `CG_FewBody.tex` abstract to `docs/physics.tex`. Replaced the
  initial Markdown draft. Per the docs-commit policy these edits remain
  uncommitted.
- Gates: native `gausscode` target build, `docs/build_note.sh` (both
  notes compiled, label check OK) and `git diff --check` passed.

# 2026-12-22: R139 Disallow documentation-only commits without request

- Updated `AGENTS.md`, `docs/codestyle.md` and the `docs/cgv2.md`
  planning guideline: documentation-only changes are not committed
  unless the user explicitly asks for a documentation commit; batch them
  with the accompanying code/feature/plan change or leave them
  uncommitted in the working tree.
- Per the new rule this workflow-doc edit is left uncommitted.
- Gates: native `gausscode` target build and `git diff --check` clean
  (documentation-only change).

# 2026-12-22: R138 Decouple future work in open-items from cgv2 experiment

- Parked O48 (cgv2 F2/F3) pending a decision to continue the
  experimental cgv2 track; F1 remains committed in R137.
- Removed cgv2 dependency/ownership wording from O46 (Set 3) and O25
  (A=7/8 and symmetry spikes), keeping the `docs/cgv2.md` future-spike
  notes as reference only and independent of the cgv2 experiment.
- Synced the `docs/cgv2.md` branch-status wording.
- Gates: native `gausscode` target build and `git diff --check` clean
  (documentation-only update).

# 2026-12-22: R137 Commit cleaned CG-v2 F1 force-set core

- Cleaned and committed the `cgv2/` F1 scaffold with the root
  `add_subdirectory(cgv2)` hook: fixed the `PairTerm` range access in
  schema validation, reduced `ContactChannel` and parsing/naming to
  `1S0`/`3S1` only, and required exactly one of each contact in
  `validateForceSetSchema`.
- Updated `TestCgv2ForceSet` for the two-contact Set 0/1/2 examples,
  rejected legacy `SD` contacts, checked missing required contacts and
  corrected duplicate-contact/schema checks; removed an unused helper.
- Updated `cgv2/README.md` to link the canonical compact plan
  `docs/cgv2.md`, describe the F1 scope and list F2/F3 as next stages.
  Updated `docs/cgv2.md` branch status and registered F2/F3 as O48.
- Gates: `cmake --build build --target TestCgv2ForceSet`,
  `ctest --test-dir build -R TestCgv2ForceSet` passed; clang-format
  dry-run and `git diff --check` clean; native `gausscode` target build
  passed.

# 2026-12-22: R136 Record CLI UI and job-runner design plan

- Added `docs/cli-ui-plan.md` recording the agreed UI direction: keep
  C++ as the source of truth and canonical CSV/record output, add a
  native `--format csv|table` renderer (default CSV unchanged), add a
  standalone Python CSV analysis report (`scripts/gausscode_report.py`),
  and add one thin Python job-runner dispatcher
  (`scripts/gausscode_run.py`) with a2/deuteron, a3/triton, a4/alpha,
  a5/nalpha and a6 presets mapped to committed example jobs.
- Documented the split between native rendering, Python analysis and
  job orchestration; the fdv2 output/script lessons; preservation of
  legacy CSV as compatibility oracle; no legacy `fewbody_cg` imports;
  preflight/run-directory/thread/batch behavior; staged C++ -> report ->
  runner implementation; and deferred JSON/generic `--output`.
- Registered O47 and linked the plan from `docs/README.md` and
  `README.md`.
- Gates: native `gausscode` target build and `git diff --check` clean
  (documentation/planning-only update).

# 2026-12-22: R135 Recast CG-v2 memo as compact tiered plan

- Recast `docs/cgv2.md` (877 -> 581 lines) around authority tiers:
  binding Set 0/1/2 physics/schema/validation, binding invariants with a
  deferred API, and candidate architecture/spikes. Separated
  `ResolvedForceSet` from run configuration without mandating a universal
  `CalculationSpec`, replaced the generic feature-policy grammar with
  typed `SetDefinition` records and composition helpers, softened the
  absolute A-branch rule to declared system/capability specializations,
  and labeled the A=5/A=6 capability matrix as the current backend
  snapshot.
- Compressed the candidate architecture into a responsibility sketch and
  pending-interface table; made direct projected-matrix evaluation the
  first symmetry path and removed mandatory tensor/Wigner-Eckart
  machinery. Phrased Set 3's no-solver-branch result as an expectation
  verified by its spike, and added explicit spike-charter requirements.
- Archived the full fdv2 review at
  `docs/archive/cgv2-fdv2-review.md`, kept a short adopted/rejected
  lessons summary with a link, updated the docs/archive indexes, and added
  parked spike entries O46 (Set 3) and O25 pointer details (A=7/8,
  O(d)/O(3d)).
- Extended the CG-v2 testing strategy with independent analytic/invariant
  tests beyond legacy oracle parity. The uncommitted `cgv2/` scaffold and
  root CMake hook remain untouched.
- Gates: native `gausscode` target build and `git diff --check` clean
  (substantive documentation/plan update).

# 2026-12-22: R134 Add normative CG-v2 target architecture and profile grammar

- Consolidated the CG-v2 architecture discussion into `docs/cgv2.md`:
  added the five-layer target architecture and responsibilities, concrete
  `ForceSetProfile` feature-policy grammar with Set 0/1/2/3 profiles,
  schema-vs-capability validation split, mandatory extension seams versus
  deferred implementation choices, explicit O(d)/O(3d) symmetry/operator
  semantics, and future-goal walkthroughs with feasibility gates for
  Set 3, A=7/8 and symmetry-adapted CG.
- Marked the suggested layout/staging outline as non-normative so type
  names and file layout stay deferred while the mandatory seams remain
  binding. Recorded that R133 synced the 1S0/3S1-only contact removal onto
  this branch, making the current implementation the aligned oracle.
- Gates: native `gausscode` target build and `git diff --check` clean
  (substantive plan/documentation update).

# 2026-12-22: R133 Sync 1S0/3S1-only Set 0/1/2 contacts onto fresh

- Ported the R130 force-set contact changes from `dev` onto `fresh` so the
  branch carrying the CG-v2 plan matches its 1S0/3S1-only physics contract:
  force-set schema/capability validation now requires only `1S0` and `3S1`
  `DerivativeContact` channels for every Set 0/1/2 system/mode; removed
  `csd-w1`/`cp0-w1` from committed force-set example inventories and
  updated `examples/force-sets/README.md`.
- Updated the Set-0/1/2 inventory/capability/CLI/A2/A3A4/A5A6 tests and
  explicit E2 pins to Set0 -0.096758195/-0.206882333, Set1
  -0.203024502/-0.631032707, Set2 -0.227455483/-0.791280969 MeV.
  `docs/forces.md` and `docs/manual.md` already matched between branches;
  `cgv2/` and the root `add_subdirectory(cgv2)` hook stay uncommitted.
- Gates: affected native tests (all Set inventory/A2/A3A4/A5A6/Cli/Examples
  plus `TestOperatorInventory` and `TestCli`) passed;
  `legacy/scripts/check_examples.py` passed; clang-format dry-run and
  `git diff --check` clean.

# 2026-12-22: R132 Record fdv2 architecture review in CG-v2 memo

- Added the `Reference architecture: critical lessons from fdv2`
  section to `docs/cgv2.md`, documenting the `nn2b`/`nd3b` patterns
  worth borrowing (rule-driven provider/resolver/materialization,
  raw-operator to solver-space adapters, composable wrappers, stateless
  applies/context/runner ownership, pluggable solver, standalone tests)
  and the structures not to inherit as the core (fixed A=2/3 partial-wave
  layouts, momentum-space-only primitives, EFT orders as force-set
  semantics, stringly channel dispatch, fixed dense 3N layouts).
- Recorded the hybrid decision: fdv2-inspired profile/adapter discipline
  plus `cgv2`'s generic SystemSpec/BasisSpec/SymmetryProvider/
  BlockOperator/backend registry.
- Gates: native `gausscode` target build and `git diff --check`.

# 2026-12-22: R131 Physics-first CG-v2 plan and doc-commit policy

- Rewrote `docs/cgv2.md` as a detailed physics-first Set 0/1/2 plan:
  explicit pair/many-body/contact/trap operators, canonical singlet/triplet
  strengths, `1S0`/`3S1`-only Set contacts with `3P0`/`SD` excluded from
  the sets (while distinguishing Set-1 W1 table blocks), per-system
  A=2/3-4/5-6 realizations, overrides/provenance, legacy boundary,
  validation rules and oracle-parity tests. Added the planning guideline
  that implementation details may be deferred while the physics contract
  stays explicit.
- Updated `AGENTS.md` and `docs/codestyle.md` so tiny documentation-only
  edits are not committed standalone; small doc edits must be batched
  with the adjacent code/feature/plan split or a substantive docs update.
- Gates: native `gausscode` target build and `git diff --check` clean
  (documentation/planning change).

# 2026-12-22: R130 Remove 3P0/SD contacts from Set 0/1/2 W1

- Restricted the force-set schema and capability validation to the
  `1S0` and `3S1` `DerivativeContact` channels for every Set 0/1/2
  system/channel mode; `3P0` and `SD` contacts remain legacy-prescription
  capabilities. Removed `csd-w1`/`cp0-w1` terms from committed force-set
  example inventories and updated `examples/force-sets/README.md`.
- Updated Set-0/1/2 inventory, capability, CLI, SD-response and explicit
  A=3/4 tests; refreshed explicit E2 pins to
  Set0 -0.096758195/-0.206882333, Set1 -0.203024502/-0.631032707,
  Set2 -0.227455483/-0.791280969 MeV.
- Synced `docs/forces.md` and `docs/manual.md` with the 1S0/3S1-only set
  definitions and manual links. `cgv2/` work and the root
  `add_subdirectory(cgv2)` hook remain uncommitted.
- Gates: targeted Set inventory/A2/A3A4/A5A6/Cli/Examples tests passed;
  `TestOperatorInventory`, `TestCli` and
  `legacy/scripts/check_examples.py` passed; `git diff --check` and
  clang-format dry-run clean.

# 2026-12-22: R129 Link Force sets section to manual and sync manual

- Added manual links throughout the `docs/forces.md` Force sets section:
  intro pointers to force-set schema/perturbative options, a `manual`
  column on the force-set capability matrix, links for derivative
  contacts, trap, Set-1 table, disable flags, CLI/job overrides and
  A=5,6 components, and updated the earlier capability table links for
  force-set rows.
- Updated `docs/manual.md` with back-links to `forces.md` set definitions
  and capability matrix, clarified the A=2 `1S0`/`3S1` contact wording,
  and linked the Set-1/Momentum-space and force-set capability notes.
- Gates: native `gausscode` target build and `git diff --check` clean
  (documentation-only change).

# 2026-12-22: R128 Define Set 0/1/2 derivative contacts as 1S0/3S1 only

- Updated `docs/forces.md` and `docs/manual.md` so every predefined
  Set 0/1/2 W1 uses only the `1S0` and `3S1` `DerivativeContact` terms
  for all systems/channel modes; removed the requirement for `3P0`/`SD`
  contacts in A=3/4, A=5 P and SD-response modes and documented those
  channels as legacy-path capabilities. Updated the force-set Set tables,
  capability matrices, A=3/A=5/A=6 notes, A=2 wording, derivative-contact
  section and inventory term-kind note.
- Synced the active CG-v2 plan (`docs/cgv2.md`) contact matrix and
  adapter note to the same `1S0`/`3S1`-only predefined-set definition.
  Follow-up needed if the existing implementation/examples should also
  enforce/reject the old 3P0/SD contact requirements.
- Gates: native `gausscode` target build and `git diff --check` clean
  (documentation-only change).

# 2026-12-22: R127 Save CG-v2 clean force-set plan under docs

- Added `docs/cgv2.md` recording the revised fresh-start plan with directory
  and namespace `cgv2`: clean Set 0/1/2 data model, parser/override rules,
  schema and capability validation, adapter to `PerturbativeSectorSpec`,
  record/manifest contract, staged F1-F5 test plan, and explicit legacy
  exclusions. Indexed it in `docs/README.md`.
- Note: uncommitted WIP F1 scaffold under `cgv2/` and the temporary root
  `add_subdirectory(cgv2)` hook remain outside this documentation commit.
- Gates: native `gausscode` target build and `git diff --check` clean
  (documentation-only change).

# 2026-12-22: R126 Update Set 0/1/2 docs and retire legacy target Set 1/2 text

- Clarified in `docs/forces.md` and `docs/manual.md` that Set 0/1/2 are
  the `force_set` schema and that legacy `prescription` paths are separate
  compatibility interfaces, not aliases for Set 1/2. Relabeled legacy
  per-system/PPI descriptions, removed ambiguous target-set wording, and
  documented the Set 0/1/2 capability scope.
- Retired the old R101 target-force Set 1/Set 2 description in
  `docs/testing.md` and replaced it with the current Set 0/1/2 acceptance
  matrix; updated stale target Set 1/2 wording in `docs/solver.md`,
  `README.md`, and `docs/README.md`. `TestTargetForces`, production PPI
  and table-driven gates remain documented as legacy regression coverage.
- Gates: native `gausscode` target build and `git diff --check` clean
  (documentation-only change).

# 2026-12-22: R125 Scope codestyle gates to affected tests

- Updated `docs/codestyle.md` so ordinary changes run affected native
  tests and format checks only; legacy tests run only when `legacy/`
  paths change; output-affecting changes run the affected CLI/record/
  report tests and update the CLI docs; full native/legacy/reference-data
  gates remain for shared numerical behavior or generated-output changes.
- Noted using the repository `.venv/bin/python` when present for legacy
  dependencies. Gates: native `gausscode` target build and
  `git diff --check` clean (documentation-only change).

# 2026-12-22: R123 Audit fix: Set-1 provenance, Stage-B guard, report, A=2 algebra

- Force-set table manifests now contain only designated
  `NNTablePotential` terms (`inventory_tables=table-w1:<sha>` for Set 1;
  `none` for Set 0/2), excluding contact source tables while legacy
  records keep every attached table.
- Rejected force-set `--iterate-tensor` up front with a clear Stage-B
  error; stored mode-specific W1 table coverage on the CLI `TableW1Source`
  and extended `--pt-report` to print `table W1` provenance and per-block
  coverage when no legacy `TablePotentialSet` is present.
- Removed the placeholder `internalAlgebra(2)` data: `internalAlgebra` is
  now A=3,4 only and the A=2 explicit/channel paths use the new
  `particlePermutationLabels` helper for permutation labels and pair
  count. Updated `TestSpinLocal`, Set-0/1 inventory/CLI tests, and docs.
- Gates: targeted Set-0/1/SpinLocal/ExplicitSector/OperatorInventory
  tests passed; full native CTest `-LE heavy` 53/53 and `-L heavy` 4/4
  passed; legacy Python `unittest` 23/23 and
  `legacy/scripts/check_examples.py` passed (using `.venv/bin/python`;
  the system Python lacks `threadpoolctl`); `git diff --check` and
  clang-format dry-run clean.

# 2026-12-22: R124 Audit fix: stale CSV column and generated-PDF docs

- Updated living documentation for the 47-column perturbative CSV (README,
  `docs/solver.md`, `docs/testing.md`), distinguishing the 41 legacy
  columns from the six appended force-set provenance columns.
- Updated README, `docs/README.md`, and `docs/testing.md` to describe
  `docs/CG_FewBody.pdf` as a local generated artifact built by
  `docs/build_note.sh` and ignored by Git rather than a committed link.
- Gates: native `gausscode` target build check and `git diff --check`
  clean (documentation-only change).

# 2026-12-22: R122 Audit fix: consistent force-set CLI many-body overrides

- Added `--term-w1` and job key `term_w1`, and `InventoryReadOptions`
  `h0ManyBodyTerms`/`w1ManyBodyTerms`. For force-set inventories `--term`
  replaces the H0 `Scalar3NF`/`Model4NF` list and `--term-w1` replaces the
  W1 list before disable flags and validation, keeping an existing
  same-body-rank label (otherwise `3nf-h0`/`4nf-h0`/`3nf-w1`/`4nf-w1`)
  and requiring body rank 3 or 4. Legacy inventories keep the existing
  `--term` reference-force semantics and reject `--term-w1`. Updated CLI
  usage and `docs/manual.md`/`docs/forces.md`/plan override documentation.
- Added `TestSet0Inventory` override/supply/partial/rank checks and
  `TestSet0Cli` triton baseline vs W1 override, missing-term supply, H0
  override ordering, job-key `term_w1`, and legacy/rank rejection gates.
  Gates: `TestSet0Inventory`, `TestSet0Cli`, `TestSet1Inventory`,
  `TestSet2Inventory`, `TestOperatorInventory` passed; `git diff --check`
  and clang-format dry-run clean.

# 2026-12-22: R121 Sync forces/manual to completed force-set implementation

- Rewrote the `docs/forces.md` target-set notes as the final O44 set
  definitions (Set 0/1/2 operator content, optional H0 and required W1
  many-body terms with `--no-w1-3nf/--no-w1-4nf`, Set-1 standalone W1
  table, Set-2 separable H0/W1), added the A=2 capability column and
  force-set capability matrix, updated A=2–6 per-system force-set notes
  and register pointers, and noted trap/A=2 two-row behavior.
- Updated `docs/manual.md` with the A=2 perturbative command, the
  force-set schema section and inventory skeleton, set table, capability
  bullets, record/CSV fields, A=5,6 force-set prescription notes,
  Set-1 W1 table documentation, legacy-only `FittedShift`/Stage B
  distinction, and updated inventory term-kind notes. No code changes.

# 2026-12-22: R120 Force-set split 7: committed example tiers and completion

- Added committed force-set example tiers under `examples/force-sets/`:
  shared tiny A=2–6 spin-local fixtures, small analytic contact table,
  per-system inventories (complete applicable contact sets; Set 1 adds
  `set1/nn_w1.txt` standalone S-wave W1 table), and five jobs per set
  (`deuteron/triton/alpha/nalpha/a6`) runnable from the repository root.
  Added `examples/force-sets/README.md` and pointers in `examples/README.md`.
- Added `TestSet0Examples`, `TestSet1Examples`, `TestSet2Examples`
  (`setN;examples;fast;cli`) running all five jobs per set with temporary
  CSV/record outputs and checking 47-column rows, `force_set`,
  `status=ok`, and Set-1 W1 table record fields. The legacy
  PPI/table-driven paths and old catch-all tests remain intact for
  legacy compatibility; all-component A=6 perturbation remains future
  work per the accepted interface resolution.
- Updated manual/forces/testing docs and the force-set plan status.
  Gates: all 15 example jobs pass; `TestSet0/1/2Examples`,
  `check-set0/1/2` (fast labels), and Set-N test suites pass;
  `git diff --check` clean; changed C++ formatted.

# 2026-12-22: R119 Force-set split 6: Set-2 explicit and cluster golden rows

- Verified Set-2 `SeparableSingletTriplet` H0 wiring through
  `spec.separableH0` in the A=3,4 explicit driver and A=5,6 selected-
  component/SD-response cluster drivers (set from the H0 `SeparablePair`
  term); W1 `SeparablePair` remains independent (`spec.w1` group field).
  Added `TestSet2A3A4` golden triton/alpha rows (triton E0 -8.710961067,
  E1 -12.680092516, E2 -0.227495460; alpha -23.871965571/-25.433730951/
  -0.791374018 MeV) with independent W1 scaling and required W1
  many-body terms; added `TestSet2A5A6` A=5 S/A=6 L0 selected-component
  golden rows (n-alpha S 124.582671289/-54.478256476/-8.219201022; a6
  L0 149.595578710/-89.268181130/-4.394109321 MeV) plus A=5 SD-response
  H0 parity smoke. Updated manual/forces/testing docs.
- Gates: full build clean; `TestSet2A3A4`, `TestSet2A5A6`,
  `TestSet2A2`, `TestSet2Cli`, `TestSet2Inventory` passed; regression
  Set-0/1 tests passed; `git diff --check` clean; changed C++ formatted.

# 2026-12-22: R118 Force-set split 5: Set-1 standalone W1 table source

- Added `TableW1Source` (`TablePotential.h`) and
  `tableW1SourceFromInventory`, stored as `PerturbativeSectorSpec::tableW1`
  for validated Set-1 force-set inventories (no H0 table). Added the
  per-system/channel first-cut W1 table block capability matrix
  (A=2 S-wave, A=3/4 named/pw/scalar, A=5/6 S/L0 S-wave, A=5 P full,
  A=5/6 SD S-wave+SD/L0<->L2, malformed/out-of-coverage rejection) and
  appended W1 table blocks through the factored explicit/cluster table
  group builders.
- Added Set-1 record/CSV provenance in the CLI: `nn_tables=w1:<sha>`,
  `w1_table_sha256=<sha>`, empty `h0_table_sha256=`, `pieces=incremental`,
  W1 `consumed_blocks`/`ignored_blocks`, and CSV `pieces`/sha/block
  columns; `--nn-table-w1` supply/override path verified.
- Added `TestSet1Cli` (`set1;fast;cli`), `TestSet1A3A4` golden rows
  (triton E0 -6.654347842, E1 -12.364468559, E2 -0.204341572; alpha
  -21.848213356/-25.282226718/-0.633987749 MeV), and `TestSet1A5A6`
  selected-component golden rows (n-alpha S 161.179669559/-55.551869550/
  -26.811220538; a6 L0 191.409466952/-116.313263075/-12.520024297 MeV)
  plus SD-response table-source smoke and capability rejections. Updated
  manual/forces/testing docs.
- Gates: full build clean; all Set-1 tests passed; Set-0/2 regression
  and `TestTargetForces` passed; `git diff --check` clean; changed C++
  formatted.

# 2026-12-22: R117 Force-set split 4: A=2 channel path and separable Set-0/1 H0

- Added A=2 support to the explicit spin-isospin kernel: `internalAlgebra(2)`
  permutation labels, `inverseDeterminant` d=1, A=2! prefactor, and L=0-only
  capability guard; extended `PerturbativeSector` A=2 reference/build/solve
  and radii (point-proton equals matter, Z=1 charge radius) and memory
  estimates. Set 0/1 inventory `NNCommon` now maps to the SU(4)-common
  separable Gaussian H0 (`spec.separableH0`, equal singlet/triplet
  strength/range) with a zero-strength spin-local basis force, matching
  the target force definition; Set 2 keeps the H0 `SeparablePair` mapping.
- Added force-set capability validation (`validateForceSetCapabilities`):
  per-A contact completeness and channel matrix (A=2 only 1S0/3S1; A=3/4
  all four; A=5/6 per S/P/SD modes), A=2 rejects 3NF/4NF, SD/3P0 contacts,
  tensor/pair-wave groups and non-S-wave table blocks (the L=0 explicit
  kernel rejects L>0). CLI deuteron perturbative runs now loop the 1S0/3S1
  channel cases per trap, use force-set separable H0 and require a
  force-set inventory (legacy dense deuteron unchanged).
- Added `TestSet0A2`, `TestSet2A2` (`set0|set2;slow;a2`) with golden
  channel energies/radii and independent dense-deuteron H0 parity, plus
  `TestSet0Cli`, `TestSet2Cli` (`set0|set2;fast;cli`) deuteron CLI gates.
  Updated `TestSet0A3A4` for the separable Set-0 H0 (new pins E0
  -36.641608043/-80.524644824 MeV) and `TestSet0A5A6` to the separable H0.
  Updated manual/forces/testing docs.
- Gates: full build clean; `TestSet0A3A4`, `TestSet0A5A6`, `TestSet0A2`,
  `TestSet2A2`, `TestSet0Cli`, `TestSet2Cli` passed; legacy
  `TestOperatorInventory`/`TestSet0/1/2Inventory` regression checked;
  `git diff --check` clean; changed C++ formatted.

# 2026-12-21: R116 Force-set split 3: W1 separable-pair source realization

- Added `SectorOperatorGroup::separablePair` (W1 only), exposed
  `explicitSeparablePairPotential` (the shared explicit A=3,4 kernel),
  and mapped inventory `SeparablePair` W1 terms to the group field in
  `sectorSpecFromInventory` with canonical singlet/triplet/range
  provenance. Wired explicit A=3,4 Stage A and Stage B dense sources,
  plus A=5,6 selected-component S/P and coupled `SD` response sources
  through a shared `clusterSeparablePairComponentMatrix` helper (with
  explicit cross-component rejection). Direct W1 `Scalar3NF` mapping in
  `sectorSpecFromInventory` was also added.
- Added `TestSet0A3A4` (`set0;slow;a3a4`) with triton/alpha golden rows
  (E0 -5.137711208/-16.611703081, E1 -9.432693801/-19.355326798, E2
  -0.242990473/-0.718800810 MeV), pair-only direct expectation parity
  and zero-strength control; added `TestSet0A5A6` (`set0;slow;a5a6`)
  covering A=5/6 selected-component and SD-response pair sources,
  direct expectations, independent W1 scaling and component bounds.
  Updated manual/testing docs.
- Gates: full build clean; `TestSet0A3A4` and `TestSet0A5A6` passed;
  `TestOperatorInventory`/`TestSet0Inventory` regression checked;
  `git diff --check` clean; changed C++ formatted.

# 2026-12-21: R115 Force-set split 2: inventory/schema foundation

- Added force-set metadata (`forceSet`, `h0Model`, `parameterSet`,
  `noW1ThreeNf`/`noW1FourNf`), the `SeparablePair` inventory kind with
  canonical `singletStrengthMev`/`tripletStrengthMev` fields, and
  `pairForceRecord`/`manyBodyPlacements` helpers. The reader dispatches
  `force_set` vs legacy `prescription` (mutually exclusive), requires
  `parameter_set`/`h0_model`, accepts canonical or `vc`/`vsigma` pair
  input (converted once), rejects `strength=` on `SeparablePair`, and
  rejects `FittedShift`/W2/H0 tables in the new schema. Added
  `applyW1DisableFlags` and `InventoryReadOptions` for `--no-w1-3nf`,
  `--no-w1-4nf`, `--force-set` match and `--nn-table-w1` override/supply.
- Added CLI/job keys `force_set`, `no_w1_3nf`, `no_w1_4nf`, `nn_table_w1`;
  force-set H0 basis-force wiring in the perturbative CLI; force-set
  ordering record (`force_set/h0_model/iterated/w1/w2/3nf/4nf/iteration`)
  and run-record fields (`parameter_set`, `three_nf`, `four_nf`,
  `pair_h0`, `pair_w1`); appended 6 force-set columns to the perturbative
  CSV (41 -> 47). Legacy rows keep empty new columns.
- Added `TestSet0Inventory`, `TestSet1Inventory`, `TestSet2Inventory`
  (`setN;fast;inventory`) covering schema/reader/validation, W1-only
  disable semantics, Set-1 W1 table and override, Set-2 `vc`/`vsigma`
  conversion, ordering records and 47-column CSV provenance. Updated
  `docs/manual.md`, `docs/forces.md`, `docs/testing.md`.
- Gates: full build clean; `ctest -L set0/1/2 -LE "slow|heavy"` passed
  (3/3 Set-N inventory tests); `TestOperatorInventory` passed; `TestCli`
  passed; `git diff --check` clean; changed C++ formatted.

# 2026-12-21: R114 Force-set split 1: labels, check targets, job examples

- Added CTest labels for existing tests (ownership `shared`, speed
  `fast`/`slow`/`heavy`, capability `inventory`/`cli`, setup labels),
  extended `gausscode_add_test` with `LABELS`, and added custom targets
  `check-set0/1/2` (fast `-L setN -LE "slow|heavy"`) and
  `check-set0/1/2-full`. Added `TestExampleJobs` (`examples;fast;cli`)
  and `.gitignore` exception for committed `examples/jobs/`.
- Added committed job examples `examples/jobs/{deuteron,triton,alpha,nalpha,a6}.job`
  and `examples/jobs/README.md` covering A=2–6; `TestExampleJobs` runs
  all five through `gausscode job` from the repo root with temp
  `csv`/`record` overrides, checks CSV system rows and `status=ok`
  records, and cleans up. Updated `examples/README.md` and
  `docs/testing.md` with labels/check-target/example documentation.
- Gates: `cmake -S . -B build`, built `TestExampleJobs`/`gausscode`,
  `ctest --test-dir build -L examples -LE slow --output-on-failure`
  passed (2/2: ExportFixtures 9.59 s + TestExampleJobs 4.42 s);
  `cmake --build build --target check-set0` passes with no Set-0 tests
  yet; `git diff --check` clean.

# 2026-12-21: R113 Add harmonic trap and cluster/table capability notes to plan

- Updated `docs/force-set-refactor-plan.md` to address the remaining
  implementation notes: the `separablePair` W1 source must be consumed
  by both A=5/6 cluster perturbative paths (selected-component and
  coupled-L2/SD response) via a shared helper; added the per-A/channel
  Set-1 W1 table block capability matrix; documented that the retained
  harmonic-oscillator trap remains part of H0 for all Set 0/1/2 and
  systems A=2-6 with existing optional-positive trap rules.

# 2026-12-21: R112 Record contact matrix and CMake/test details in plan

- Updated `docs/force-set-refactor-plan.md` to freeze the per-A first-cut
  W1 `DerivativeContact` capability matrix (A=2 S-wave only; A=3,4 all
  four; A=5/6 channel-specific S/P/SD contacts), add concrete CMake
  label/check-target/TestExampleJobs implementation details, state that
  pair-force CLI overrides are intentionally absent in the first cut
  (parameter file authoritative), and state that no all-component A=6
  perturbative CLI mode is exposed initially.

# 2026-12-21: R111 Address remaining plan audit issues

- Updated `docs/force-set-refactor-plan.md` for the blocking and medium
  audit items: added the first-cut A=2 W1 capability (S-wave 1S0/3S1
  allowed; SD/3P0 contacts and non-S-wave table blocks rejected), fixed
  the Set-1 pair/table label collision (`pair-w1`/`table-w1` up to
  `inventory_tables` labels), added representative required
  `DerivativeContact` lines to the inventory skeleton, corrected the
  staging A=2 wording, and extended the A=5,6 component policy to W1
  table/contact sources.

# 2026-12-21: R110 Apply realization and test-label corrections to plan

- Updated `docs/force-set-refactor-plan.md` after the second plan audit:
  added the per-A H0/reference/W1 realization matrix (explicit/cluster
  spin-isospin references for W1, pure SU4 spatial only for H0-only/
  legacy checks), explicit `forceSet` internal dispatch, standalone
  `TableW1Source` + table-only `appendTableGroups` overload, required W1
  derivative-contact semantics, H0-vs-W1 `SeparablePair` mapping, A=2
  channel-diagonal clarification, A=5/A=6 component ranges, new
  Set-0/1/2 test binaries and labels, and `--force-set 0|1|2` CLI
  selection.

# 2026-12-21: R109 Expand force-set refactor plan with resolved interfaces

- Expanded `docs/force-set-refactor-plan.md` per the plan audit:
  resolved the new-schema/legacy-prescription split, `SeparablePair`
  term fields and placement validation, new-schema `FittedShift` rejection,
  W1 separable-pair `SectorOperatorGroup` representation, A=2 two-channel
  reference/source design, W1-only incremental table path, exact
  many-body/pair record and 47-column CSV additions, A=5,6 component
  policy, initial existing-test label assignments and concrete staging.
- Added the Set-1 W1 table record fields (`nn_tables=w1:<sha>`,
  `w1_table_sha256`, empty `h0_table_sha256`, `pieces=incremental`) and
  clarified the Set-1 heading as Set-0 structure plus independent W1
  table and explicit parameters.

# 2026-12-21: R108 Move force-set plan to docs root and add amendment checklist

- Moved `docs/archive/force-set-refactor-plan.md` to
  `docs/force-set-refactor-plan.md` and updated the documentation index,
  archive index, O44 pointer and plan-relative links.
- Accepted the ten-item amendment checklist in the plan: blocking items
  1-8 (term kinds/placement validation, `force_set` vs legacy
  `prescription`, W1 separable-pair source, W1-only table, A=2 channel
  path, parameter-file schema, `FittedShift` coexistence, multi-placement
  record/CSV) and first-split items 9-10 (existing-test labels/check
  targets, A=5,6 component policy).
- Renamed the planned Set-2 H0 model label to
  `SeparableSingletTriplet` to distinguish it from the standalone
  separable-pair term kind.

# 2026-12-21: R107 Record force-set refactor plan in docs

- Added `docs/archive/force-set-refactor-plan.md` recording the agreed
  force-set architecture: Set 0 (SU(4) common separable 2NF H0,
  independent separable central+spin-spin W1, optional H0/W1 3NF/4NF
  with independent parameters and W1-only disable flags, no table W1),
  Set 1 (Set 0 + independent incremental nn2b-table W1, explicit
  independent parameters), and Set 2 (separable central+spin-spin 2NF
  in H0 and independent W1 pair terms, common range per placement,
  A=2 central+spin-spin support), plus parameter-file input, committed
  job examples for A=2–6, module shape and layered `set0`/`set1`/`set2`
  test hierarchy.
- Registered the active refactor as O44 and linked the plan from the
  archive and documentation indexes.

# 2026-12-21: R106 Note scattering length for the separable SU(4) 2NF

- `docs/CG_FewBody.tex`: wrote \(\widehat P_{ij,R}=
  |\varphi_R\rangle\langle\varphi_R|\) explicitly and added the
  zero-energy S-wave scattering length of the separable 2NF,
  \(a=\sqrt{\pi/2}\,R^3g/(K+gR^2)\), in the convention
  \(k\cot\delta_0=-1/a+r_e k^2/2\). With the default parameters
  \(R=1.77479439\) fm and \(g=-16.95832788\) MeV this gives
  \(a=+9.94345\) fm (for \(g=-17.0\) MeV, \(+9.85958\) fm); the SU(4)
  force gives the same value in the 1S0 and 3S1 pair channels. Added the
  Set 1 3H/4He H0 usage note (separable 2NF + scalar 3NF; the 4He
  variant without 4NF in H0 omits the b=4 projector).
- Rebuilt the note with `docs/build_note.sh` (label check OK, 27 pages)
  and built the native `gausscode` target.

# 2026-12-21: R105 Placement-only H0/W1/W2 terminology

- Removed EFT-order labels and `order` fields from the native C++ tree:
  `InventoryTerm` and `ForceTerm` no longer store an order; placement is
  `H0`, `W1` or `W2` only. `applyOrdering` applies placement defaults
  (`NNTablePotential` requires an explicit placement);
  `validateInventory` keys double-counting on
  `(kind, channel, shifts, placement)` and requires `FittedShift` to
  target a fitted non-shift term in a strictly earlier placement.
  `OrderingSummary`/`orderingRecord` drop order suffixes; `orderName` is
  removed.
- `NNTable` loses `order`: the writer and `ExportNN` no longer emit an
  `order` header, while the reader accepts and ignores a legacy `order`
  line. Table-driven sets use H0/W1/W2 slots (0/1/2) with no order-header
  checks; `tableDifference` no longer uses order numbers. Committed table
  fixtures are renamed to `_h0`/`_w1`/`_w2` (including
  `mmwly_600_ope_h0` and `pionlessG_600_h0_48`) with legacy headers
  stripped and manifest hashes refreshed (`ope_600_all` included).
  Production `PpiProduction` fields/labels are renamed (`pairH0`,
  `threeBodyW1ShiftMev`, `nn-singlet-h0`, `nn-triplet-h0`, `3nf-h0`,
  `3nf-w1`, `c2s-w1`, `c-w2-*`); numerical fit anchors are unchanged
  (H0 3NF 36.506591799 MeV, W1 shift -8.976018381 MeV, E0+E1 -8.4818
  MeV).
- CLI/outputs/tests: `--term b,kappa,g` drops the order token; the
  perturbative CSV now uses `e_h0_mev`/`e_w1_mev`/`e_w2_mev`,
  `delta_e_w1_mev`/`delta_e_w2_mev` and
  `h0_table_sha256`/`w1_table_sha256`/`w2_table_sha256`; the record uses
  `h0=table h0_table_sha256=... nn_parameters_h0=...`,
  `nn_tables=h0:...,w1:...,w2:...`, `nn_parameters=h0:...` and no
  `nn_order`; report/fallback labels use `nn-h0`/`nn-w1`/`nn-w2` and
  `H0`/`W1`/`W2`. Tests are updated for placement-only validation,
  labels, fixture paths and record fields.
- Living docs (`README.md`, `forces.md`, `manual.md`, `solver.md`,
  `testing.md`), live open-items rows and `CG_FewBody.tex` now use
  explicit H0/W1/W2 placement terminology; the PDF was rebuilt with
  `docs/build_note.sh` (label check OK, 27 pages). Historical worklog,
  archive and resolved records remain snapshots.
- Gates (GNU 15.2.0 + OpenMP default build): default CTest 35/35
  (431.29 s), heavy CTest 4/4 (123.94 s), legacy unittest 23/23
  (28.93 s), `.venv/bin/python legacy/scripts/check_examples.py` OK
  (99.6 s, max |dE| = max |dr| = 0), GCC/OpenMP-off portability build
  built all targets with only pre-existing ignored-pragma/sign warnings
  and tests `TestOperatorInventory`, `TestProductionBasis` and
  `TestTargetForces` passed (94.90 s); clang-format dry-run on changed
  C++ files and `git diff --check` clean.

# 2026-12-21: R104 NLO scalar 3NF shift in W1

- `PpiProduction.h/.cpp`: added `threeBodyNloShiftMev` and the W1
  `FittedShift` `3nf-lo-nlo` of the fitted LO scalar 3NF `3nf-lo`
  (same `kappa = Lambda^2 = 4.109103140 fm^-2`), with
  `delta g3 = -8.976018381 MeV` fitted on the declared N=80 production
  basis so that `E0 + E1 = -8.4818 MeV` at NLO (E0 is the LO pair +
  LO 3NF reference; E1 includes all production W1 two-body terms and the
  NLO 3NF shift). Source provenance
  `gausscode-triton-binding-nlo-fit-B3-8.4818MeV`; the production
  inventory is now 17 terms (H0 unchanged, W1 adds `3nf-lo-nlo`, W2
  unchanged; production fixture remains the LO H0 force).
- `TestProductionBasis`: pins the new fit constant, 17-term inventory
  record, `3nf-lo-nlo` kind/placement/source/base-kappa inheritance,
  N=80 NLO anchor (using direct W1 pair/many-body expectations on the
  retained LO state), and updated N=4/6 rows: E0 -5.809210/-6.050136,
  E1 -1.980615/-1.287847, E2 5.320861/4.555672 MeV.
- `TestTargetForces`: adds A=3/4 NLO scalar 3NF W1 source/level pins
  (E0/E1/E2 A3 8.392803/-0.073517/-0.000015, A4
  7.014299/-0.273550/-0.000714 MeV) and checks `3nf-lo-nlo(NLO)` in the
  production ordering record.
- Docs: `docs/forces.md` adds the NLO scalar 3NF W1 row to target Set 1
  and Set 2 (A=3,4 explicit; A=5,6 cluster W1 L=0 block) and documents
  the production fit; `docs/manual.md` updates many-body projector,
  A=5/6 target placement and production preset text; `docs/testing.md`
  adds the target acceptance rows and production rows; `docs/solver.md`,
  `docs/open-items.md` (O26/R104) and README synchronized. Strict PT
  placement: the LO 3NF remains iterated in H0, while the declared NLO
  3NF is only a W1 perturbation.
- Gates (GNU 15.2.0 + OpenMP default build): default CTest 35/35
  (429.39 s; TestProductionBasis 4.57 s, TestTargetForces 73.56 s),
  heavy CTest 4/4 (192.21 s), legacy unittest 23/23 (42.27 s),
  `check_examples.py` OK (79.8 s, max |dE| = max |dr| = 0),
  GCC/OpenMP-off portability build of `gausscode` +
  `TestProductionBasis`/`TestTargetForces` and both tests passed (only
  pre-existing ignored-pragma/sign warnings); clang-format dry-run and
  `git diff --check` clean.

# 2026-12-21: R103 CG_FewBody note terminology and implementation sync

- `docs/CG_FewBody.tex`: removed stale “proposed / not yet implemented”
  wording for the separable Gaussian 3NF/4NF and tensor/S-D source
  sections; documented current implementation files and tests
  (`Projector`, `MultiForce`, `ExplicitSpin`, `ClusterSpin`,
  `PerturbativeSector`, `OperatorInventory`; `TestProjector`,
  `TestPpiH0`, `TestCluster`, `TestOperatorInventory`,
  `TestTargetForces`).
- Added the “Placement and order terminology” paragraph and a strict
  perturbation-theory paragraph in Sec.~Basis and perturbation theory:
  LO/NLO/N2LO are strict-PT placements in H0/W1/W2; a 3NF/4NF at LO may
  be iterated nonperturbatively in H0, while a declared NLO 3NF/4NF is
  in W1 and enters through E1/E2; `ForceTerm.order` is provenance only
  and inventory placement (`Scalar3NF`, `Model4NF`, `FittedShift`) sets
  H0/W1/W2. Also changed “proposed response kets” to “candidate response
  kets” and added `sec:perturbation`.
- Rebuilt `docs/CG_FewBody.pdf` with `docs/build_note.sh`: label check OK
  (3 note-only labels), 27 pages, no LaTeX warnings.

# 2026-12-21: R102 Default GNU g++ and OpenMP build

- `CMakeLists.txt`: before `project()`, select GNU `g++` (searching
  `/opt/local/bin`, `/opt/homebrew/bin`, `/usr/local/bin`) when
  `CMAKE_CXX_COMPILER` and environment `CXX` are unset; report the
  selected compiler. OpenMP stays ON by default: GNU/other compilers use
  `find_package(OpenMP)` (`-fopenmp`, libgomp); Apple clang keeps the
  existing explicit libomp branch. Fresh default configure selected
  GNU 15.2.0 (`/opt/local/bin/g++`) with OpenMP `-fopenmp`
  (`/opt/local/lib/gcc15/libgomp.dylib`); full build succeeded and
  `TestTargetForces`, `TestProductionBasis`, `TestOperatorInventory`,
  `TestPerturbation` passed under GCC/OpenMP.
- Docs: README and `docs/testing.md` build/options text updated for the
  GNU g++/OpenMP defaults and compiler override.

# 2026-12-21: R101 Phase 3 target-force regression matrix and gates

- Added `cpp/tests/TestTargetForces.cpp` (registered in `CMakeLists.txt`
  as the 35th default CTest): consolidated Set 1/Set 2 acceptance matrix
  pinned across A=3–6 and channels: A=3/4 SU(4) separable LO+3NF+4NF,
  spin-local central+spin+3NF+4NF energies/radii/proton radii,
  derivative-contact and nn2b-table H0 rows, 4NF H0-only shift, A=3/4
  separable singlet/triplet H0+3NF/4NF, A=3 PPI-style W1 contact source
  names/energies/radii, A=5/A=6 SU(4) LO+3NF+4NF, spin-local and
  contact-table dense S/P/D/SD rows, direct separable H0+3NF/4NF dense
  S/P/D/SD with `clusterSpinReferenceStates`/`clusterOrbitalReferenceStates`
  and SVM initial-energy parity, table-driven Stage A/B zero-tensor
  parity with W1 source, production PPIG400 inventory record/source
  check.
- Fixed the TestCluster R100 SD 3P0 inventory test to reset
  `orbitalL=0` for `clusterChannel="SD"`; fixed the GCC
  `-Wmissing-field-initializers` warning in `TestPerturbation.cpp` for
  the new `Interaction::separablePair` field.
- Docs: added the target-force acceptance matrix to `docs/testing.md`,
  updated `docs/solver.md` for PpiProduction/OPE 3P0/L=1 policy and
  `TestTargetForces`, synchronized `docs/forces.md`/`docs/manual.md`/
  `docs/open-items.md`/README and updated test-time reference table.
- Full gates on the final tree: default CTest 35/35 (387.57 s), heavy
  CTest 4/4 (122.22 s; label 113.00 s), legacy unittest 23/23 (31.19 s),
  `check_examples.py` OK (55.4 s, max |dE| = max |dr| = 0);
  GCC/OpenMP-off portability build succeeded and `TestTargetForces`/
  `TestProductionBasis` passed there (only pre-existing pragma/sign/range
  warnings); clang-format dry-run and `git diff --check` clean.

# 2026-12-21: R100 O33 production PPI fit and EFT/operator coverage

- `PpiProduction.h/.cpp` (new core module): `ppiProductionFit()` records
  the PPIG400 Gaussian power-2 fit (cutoff 400 MeV, `hbarC=197.3269804`,
  `mN=939`) to the legacy nnscat/chengdu_data PWA LECs for 1S0/3S1/3P0
  through N2LO; the fitted LO contacts are converted by
  `(hbar c)^3/mN` and mapped exactly to `SeparablePairForce` at
  `R = 2 hbarC/Lambda = 0.986634902 fm` (`g_s = -40.489485162 MeV`,
  `g_t = -56.114488569 MeV`). One scalar separable 3NF is fitted to
  `B(3H) = 8.4818 MeV` with projector
  `kappa = (400 MeV/hbarC)^2 = 4.109103140 fm^-2` on the declared
  production trial basis `trialShapes(3, spin-local range R, 80 shapes,
  seed 38603)` (`g3 = 36.506591799 MeV`).
- `ppiProductionInventory(grid, angularOrder)` builds and validates the
  complete ordered `ppi-inspired` inventory: H0 NNSinglet/NNTriplet +
  Scalar3NF; W1 OPE central/tensor/3P0, NLO constant shifts of singlet/
  triplet separable strengths, NLO Q^2/SD/3P0 derivative contacts; W2
  full N2LO 1S0/3S1/SD/3P0 contact kernels. All terms carry provenance
  source/regulator strings.
- `OperatorInventory`: `OPE` accepts `channel=3P0` and maps the attached
  table's `p30` block to an L=1 `pairWaveTerms` source
  (`lp=l=1,s=1,j=0,t=1`), matching the R97 DerivativeContact mapping;
  malformed OPE channels remain rejected. `TestOperatorInventory` covers
  both mappings. `TestCluster` checks a `3P0` DerivativeContact reaches
  the cluster A=5 P and SD inventory source paths.
- Committed production fixture `cpp/tests/fixtures/ppi/triton_ppig400.txt`
  (schema v4, sector 0 1 1 1 1, spin-local fixture with `separable_pair`
  and `term` 3NF line, 12 trial shapes). `TestProductionBasis` section 5
  pins fit/conversion anchors, inventory record/contact polynomial,
  fixture H0 row, N=80 binding fit row and N=4/6 NLO/N2LO perturbative
  rows (~3.4 s total).
- L=1 reference policy (O42) documented in forces/manual/solver: the
  separate `--l1-reference` H0 is deliberately S-wave-only; ignored
  P/D/F/scalar/`pw:` LO blocks are reported, warn when nonzero and fail
  with `--nn-require-coverage`; no component-aware P-wave L=1 reference
  H0 is planned, while dynamical L=1 response and Stage A/B pair-wave
  sources still consume 3P0/pw/scalar blocks.
- O33 closed (broader cutoff refits, production 4NF and uncertainty
  estimates remain O26 calibration follow-ups).
- Checks: `TestOperatorInventory`, `TestProductionBasis`, `TestPpiH0`,
  `TestPerturbativeLevels` pass; clang-format dry-run and
  `git diff --check` clean. Full gates follow with Phase 3.

# 2026-12-21: R99 Direct separable singlet/triplet pair H0 at A=5,6

- `Interaction.h/.cpp`: moved `SeparablePairForce` from `ExplicitSpin.h`
  to the shared force header, added `validateSeparablePairForce` and an
  optional `Interaction::separablePair` field independent of the base
  range/strength/spin parameters.
- `ExplicitSpin.cpp`: explicit A=3,4 sector H0 consumes `force.separablePair`
  as a fallback (allowing combined separable + NN-table/scalar-term H0),
  and `alphaGrounds` builds the A=4 spin-local alpha reference with the
  separable pair plus terms/table/trap-matched widths.
- `Solver.cpp`: A=5,6 `clusterSpinProblem` (S and A=5 P) and
  `clusterOrbitalProblem` (D/SD) add the analytic separable pair H0;
  `solveNalpha`/`solveA6`/`solveClusterOrbital`/reference/SVM paths
  consume it automatically. `spinProblem` rejects the direct separable
  field where only the explicit-sector path is defined.
- `PerturbativeSector.cpp`: cluster S/P/SD drivers accept
  `spec.force.separablePair` when `spec.separableH0` is unset, while
  table-driven H0 rejects both (plain `SeparablePairForce` H0 semantics).
- `Fixture.cpp` / `Gausscode.cpp`: optional `separable_pair <gs> <rs>
  <gt> <rt>` fixture line (validated, duplicate/malformed rejected);
  `--separable-pair GS,RS,GT,RT` on solve/SVM/basis commands and job key
  `separable_pair`; rejected with `--inventory` (PPI inventories define
  H0); CSV/record label `+sep`, `force_sha256` includes the four
  values, and SVM checkpoint option hashes include them.
- Tests (`TestCluster`): validation/additivity, A=5,6 direct dense
  L=0/P/D/SD primitive and reference parity with 3NF/4NF terms, NLO
  singlet/triplet finite-difference derivative vs direct expectation and
  PPI W1 `FittedShift` parity, equal-strength SU(4) limits at explicit
  A=3/4 and A=5/6 alpha reference, fixture round-trip/malformed lines,
  CLI dense S/P/D/SD, job-file byte parity and record provenance.
  (`TestSvm`): direct A=5,6 L=0/P(A=5)/D/SD API SVM parity and CLI SVM
  for all channels with `force.separablePair`.
- Docs: `forces.md` capability/target tables and `manual.md` force,
  CLI, basis, SVM and job-key sections updated.
- Targeted checks: `TestCluster` (133.7 s), `TestSvm` (77.1 s),
  `TestExplicitSector`, `TestExplicitMomentum`, `TestJobFile`,
  `TestPerturbativeLevels`, `TestOperatorInventory`, `TestPpiH0` passed;
  clang-format dry-run and `git diff --check` clean.
- Remaining O33 item: PPI production fits (Phase 2).

# 2026-12-21: R98 Documentation sync after R95–R97

- Synced `docs/forces.md` capability tables and force-model rows with the
  post-R95/R96/R97 state: A=5,6 PPI perturbative separable singlet/triplet
  2NF and shifts, scalar 3NF shifts, cluster table-driven Stage A/B
  (R93/R96), `DerivativeContact channel=3P0` mapping (R97), and
  table/PPI A=5,6 contact/OPE entries; updated stale “3P0 rejected”
  solver notes and the manual perturbative table wording.
- Remaining O33 item: PPI production fits only.
- Checks: documentation-only change; `git diff --check` and clang-format
  not applicable to Markdown.

# 2026-12-21: R97 3P0 L=1 derivative contact (O33 partial)

- `OperatorInventory.cpp`: `makeGroup` now maps `DerivativeContact`
  `channel=3P0` on the attached unit table `p30` block to an
  `ExplicitTensorTerm{lp=1,l=1,s=1,j=0,t=1}` in
  `SectorOperatorGroup::pairWaveTerms` instead of rejecting with the
  stale "needs L=1 channels" error. This works with the existing
  explicit-sector Stage A/B pair-wave kernels (A=3,4), the A=5 P-channel
  cluster linear kernel, and the cluster SD scalar-quadratic cross path;
  `tableCoverage`/`p30` table I/O and the analytic `CP0 p' p` EFT contact
  block already existed.
- Tests (`TestOperatorInventory`): 3P0 derivative-contact inventory is
  accepted by `validateInventory`/`sectorSpecFromInventory`, checked to
  produce one `pairWaveTerms` term with 3P0 quantum numbers on the unit
  table p30 block, and driven through `perturbSector` with finite
  E0/E1/E2 and `cp0` source name.
- Not done: PPI production fits (remaining O33 item).
- Checks: `TestOperatorInventory` and `TestPerturbativeLevels` pass;
  clang-format dry-run and `git diff --check` clean.

# 2026-12-21: R96 A=5,6 cluster Stage B coupled reference (O30)

- `PerturbativeSector.cpp`: added `buildClusterStageBSystem` for A=5,6
  table-driven `clusterChannel="SD"` Stage B: selected single-component
  L0 reference block (spin-local zero basis force + scalar many-body +
  LO S-wave pair table) combined with the retained five-component L=2
  orbital block from `clusterOrbitalReferenceStates` (LO table QQ blocks
  in L2), LO table L0<->L2 scalar-quadratic cross blocks retained by
  `C0^T M C2`, dense diagonalization of the two-block H0, nondegenerate
  coupled ground state, `dWaveProbability`, `referenceBlocks=2`,
  `referenceBlock=-1`, block rho matrices (X/R stored), certified gap and
  dense W1/W2 sources via `DenseSourceTerm` (pairTerms on L0/L2 + cross,
  pairWave/tensor on L2 + cross, scalar many-body on L0; NLO/N2LO table
  groups appended, W2 deferred count zero). `buildReferenceGroup` adds
  the A=5,6 branch; `buildPerturbativeSystem` dispatches
  `iterateTensor=true` cluster specs to Stage B.
- `Svm.cpp`: `runStageBReferenceSvm` accepts A=5,6 and evaluates the
  cluster coupled reference group with candidate L0/L2 basis updates
  (two-block maps/l2Rank/dWave/radius/checkpoint path).
- `Gausscode.cpp`: cluster perturbative runs accept `--iterate-tensor`
  with `--channel SD` (promoted to SD when omitted) and table-driven
  inventory; `svm n-alpha|a6 --inventory --channel SD --iterate-tensor`
  builds a cluster Stage B spec; CLI record/CSV report
  `tensor_mode=iterated`, `reference_blocks=2`, `l2_shapes/l2_rank`.
- Tests (`TestCluster`): A=5/6 cluster Stage B API (`buildPerturbativeSystem`,
  `solvePerturbativeSystem`, `buildReferenceGroup`: tensorMode iterated,
  2 blocks, dense W1/W2 sources, certified gap, dWave/radii parity,
  rejection without tables/D channel), CLI `n-alpha --channel SD
  --iterate-tensor` CSV/record checks. (`TestSvm`): A=5/6 cluster Stage B
  SVM API parity vs `buildReferenceGroup`, candidate L2 appends, CLI
  Stage B SVM fixtures/records. TestCluster (109.7 s) and TestSvm (60.9 s)
  pass.
- Remaining O30 gap: none (O30 closed).
- Full gates on the final tree: native default CTest 34/34 (286.5 s),
  heavy 4/4 (114.9 s), legacy unittest 23/23 (21.4 s with
  `../.venv/bin/python` from `legacy/`), `check_examples.py` OK (41.2 s,
  max |dE| = max |dr| = 0); clang-format dry-run and `git diff --check`
  clean.

# 2026-12-21: R95 PPI-inspired cluster inventory

- `ClusterSpin.*`: added `buildClusterSeparablePairPotential` for A=5,6:
  analytic position-space separable singlet/triplet Gaussian pair
  projectors in the explicit cluster basis (L=0 and L=2, plus A=5 L=1
  linear with the cluster `3/(2 pi)` overall convention), matching
  `SeparablePairForce` strengths/ranges and the existing cluster
  table kernels (`buildClusterPairWavePotential` L0,
  `buildClusterQuadraticQuadraticPairWavePotential` L2,
  `buildClusterLinearPairWavePotential` A=5 L1).
- `ExplicitMomentum.cpp`: fixed the cluster quadratic-quadratic
  permutation rotation (transpose the generic explicit-sector
  `permutationRotation` to the ketBuffers `J^T P J` convention), making
  the analytic separable L2 H0 and the momentum-table QQ kernel agree to
  rounding (relative difference 1.8e-18 on the test basis).
- `Solver.*`: `clusterOrbitalProblem` and `clusterOrbitalReferenceStates`
  accept an optional `SeparablePairForce *`; the L=0 and L=2 blocks add
  the analytic separable pair potential, so the cluster SD perturbative
  response block includes the PPI separable H0.
- `PerturbativeSector.*`: cluster S/P/SD drivers consume
  `spec.separableH0` (exclusive with table H0), add the analytic
  separable pair potential to the L=0/P H0 (and A=5 L=1 P), and keep
  scalar many-body H0 terms and separable NN/3NF/4NF `FittedShift`
  sources. `Gausscode.cpp` accepts `ppi-inspired` cluster perturbation
  inventories for A=5,6 instead of rejecting them.
- Tests (`TestCluster`): analytic separable L0/L2 parity against the
  cluster table kernels for A=5,6 (L0 rel 6.7e-18, L2 rel 1.8e-18),
  zero-strength/ell validation, A=5 S/P/SD and A=6 L=0/SD PPI API
  E0/E1/source checks including direct separable-shift expectation, and
  CLI n-alpha PPI S/SD CSV rows.
- Remaining O30 gap: cluster Stage B.
- Targeted checks: `TestCluster` passed (0 failures; 49.9 s including
  PPI parity rows; `TestExplicitMomentum`, `TestPpiH0`, `TestSvm` also
  pass). Full gates follow with R96.

# 2026-12-21: R94 A=5,6 cluster L=2/SD reference SVM

- `Svm.h/.cpp`: `SvmOptions::clusterChannel` ("D"/"SD") and
  `SvmOptions::l2Basis`; `runClusterL2ReferenceSvm` evaluates
  `clusterOrbitalReferenceStates` for each candidate basis pair, scores
  the retained eigenvalue/subspace objective, appends candidate shapes to
  both L=0 and L=2 bases with deterministic fallback L=2 directions,
  supports optional L=2 candidate batches, stores `l2Basis` in v2
  checkpoints and includes the cluster channel in the options hash;
  `SvmResult` reports `l2Basis`, `l2Rank` and the target-state matter
  radius. Particle overload gains an optional `l2Generator` parameter.
- `Gausscode.cpp`: `svm n-alpha|a6 --channel D|SD` dispatch, initial
  `l2Basis` from fixture v5 or primary basis, generic `--nn-table`
  coverage for D/SD, v5 output fixture with accepted `l2Basis`, record
  fields `svm_channel`, `cluster_channel`, `l2_shapes`, `l2_rank`.
- Tests (`TestSvm`): A=5/A=6 D/SD API acceptance vs
  `clusterOrbitalReferenceStates`, direct `solveClusterOrbital`
  energy/radius parity, fallback L=2 directions, checkpoint restore
  preserving `l2Basis`, and CLI `svm n-alpha|a6 --channel D|SD` v5
  output/record checks. `TestSvm` passes (0 failures, 11.7 s).
- Remaining O30 gap: cluster Stage B and the PPI-inspired cluster
  inventory.
- Full gates on the final tree: native default CTest 34/34 (177.8 s),
  heavy 4/4 (118.1 s), legacy unittest 23/23 (32.6 s with
  `../.venv/bin/python` from `legacy/`), `check_examples.py` OK (66.7 s,
  max |dE| = max |dr| = 0); clang-format dry-run and `git diff --check`
  clean.

# 2026-12-21: R93 A=5,6 cluster perturbative SD response

- `Solver.*`: added `clusterOrbitalReferenceStates` exposing the R92
  primitive coupled orbital problem as retained `ExplicitSectorStates`
  (trap included, same component-major layout, per-basis map hash).
- `PerturbativeSector.*`: added `clusterChannel="SD"` full L=0-reference
  / L=2-response driver: reference block uses the legacy nondegenerate
  single-component L=0 H0; response block 1 uses the R92 quadratic L=2
  retained space (spin-local/table H0, trap, A=6 scale/floor); `pairTerms`
  and `manyBodyTerms` act on the reference block, W1 `pairWaveTerms` /
  `tensorTerms` build L=0<->L=2 primitive sources through
  `buildClusterScalarQuadraticPairWavePotential` sliced to
  `clusterComponent` and routed block 1<-0 with per-block basis hashes;
  W2 cross terms are counted in `w2DeferredTerms`; `rhoBlocks` carry both
  block rho operators for first-order radii. Table-driven NLO/N2LO groups
  use `appendClusterTableGroups(..., coupledL2=true)` and generic blocks
  enter W1/W2. `--channel D` remains dense-only for perturbation.
- `Gausscode.cpp`: perturbative `n-alpha`/`a6` accept `--channel SD`,
  reject inventory `--channel D` with a pointer to the dense solver,
  report SD row labels (`A=5 cluster SD`, `A=6 cluster SD`), and include
  generic higher-block table coverage in SD mode.
- Tests (`TestCluster`): A=5/A=6 SD blockCount/map dimension checks, E0
  parity with the L0 driver, pair-source E1 against the sliced
  `buildClusterPairWavePotential` expectation, A=5 selection-zero / A=6
  nonzero cross E2, deferred W2 cross count/direct zero, table-driven SD
  source names/linearity, and CLI `n-alpha|a6 --channel SD --inventory`
  CSV rows.
- Remaining O30 gap: cluster Stage B criterion and L=2 reference SVM.
- Checks: TestCluster passes (0 failures, 29.0 s); clang-format dry-run
  and `git diff --check` clean. Full rebuilt gates follow with R94.

# 2026-12-21: R92 A=5,6 cluster L=2 pair-wave kernels and D/SD orbital solve

- `ClusterSpin.h` / `ExplicitTensor.cpp`: added `clusterNNTableTerms`
  (named/pw/scalar partial-wave table collection, shared convention with
  the A=5 linear kernel) and `buildClusterScalarQuadraticPairWavePotential`
  for A=5,6 scalar L=0 <-> quadratic L=2 cluster transitions with explicit
  L=2 component 0..4 in the phased real basis; uses `pairSpectralKernel`
  false and `clusterPairTransitionBlocks` (no shapeScale/permutation
  weight), validates widths/directions and returns the component*shapes
  layout.
- `ExplicitMomentum.cpp`: added `buildClusterQuadraticQuadraticPairWavePotential`
  adapting the general A=2..4 quadratic-quadratic kernel to A=5,6 cluster
  pair transition blocks: arbitrary complex Cartesian quadratic weights,
  raw complex output in the solid-harmonic weight basis, `pairNorm = 1`
  (unnormalized cluster convention), explicit cluster weights via
  `clusterPairTransitionBlocks`, SPD/symmetric width and finite direction/
  weight validation, component*shapes output layout. `Cluster.*` adds
  `clusterPairTransitionBlocksCached` (process-local read-only cache) so
  the 25 component kernel calls per solve share the cluster transition
  blocks; scalar-quadratic and quadratic-quadratic kernels use it.
- `Solver.*`: added `clusterOrbitalProblem` / `solveClusterOrbital` for the
  dense A=5,6 L=2 (`D`) and coupled L=0/L=2 (`SD`) cluster orbital sectors:
  assembles the five solid-harmonic L=2 components from
  `buildClusterSpinMatrices(..., ell=2)`, the L=0 spin-local/table block,
  scalar many-body terms (L=0 block only), scalar-quadratic and
  quadratic-quadratic table blocks mapped to the phased real L=2 basis
  (`conj(pb)*pk`), A=6 primitive scale F and 1e-8 floor, and the trap via
  the retained rho operator. `alphaGrounds` now only attaches the NN table
  in the explicit A=4 path when an S-wave 1S0/3S1 block exists (so pure
  D-wave tables do not break the alpha reference).
- `Gausscode.cpp`: accepts `--channel D|SD` for `n-alpha`/`a6` (and the a6
  job `channel` key), validates the nonperturbative spin-local dispatch,
  rejects D/SD with `--inventory` (A=6 perturbative remains L=0 only), and
  updates the usage text.
- Tests (`TestCluster`): `clusterNNTableTerms` nonempty; A=5 scalar-quadratic
  selection zero; A=6 scalar-quadratic nonzero only in the S=1,T=0 block
  with component-0 diagonal and component-3 (0,2) blocks and zero S=0,T=1
  blocks; scalar-quadratic linearity; phased quadratic-quadratic
  Hermiticity and linearity; D/SD direct-solve shifts; zero-direction,
  channel and force rejections; CLI `n-alpha|a6 --channel D|SD` CSV rows.
- Remaining O30 gap: cluster perturbative L=2/coupled S-D/Stage B driver
  and L=2 reference SVM.
- Numerical checks on the one-shape anisotropic test basis: A=5 scalar-
  quadratic max 3.33e-23 (selection zero), quadratic-quadratic max
  8.82e-08, phased symmetry 3.1e-25, D 200.616277 / SD 178.699937 MeV;
  A=6 scalar-quadratic max 1.95e-08 (S=1,T=0 block only, components
  0..2), quadratic-quadratic max 7.58e-08, symmetry 5.7e-25, D 225.515074
  / SD 211.538154 MeV. TestCluster passed (0 failures, 25.4 s in CTest).
  Full gates on the final tree: native default CTest 34/34 (144.4 s),
  heavy 4/4 (115.8 s), legacy unittest 23/23 (40.0 s with
  `../.venv/bin/python` from `legacy/`), `check_examples.py` OK (74.7 s,
  max |dE| = max |dr| = 0); clang-format dry-run and `git diff --check`
  clean.

# 2026-12-21: R91 A=5,6 quadratic L=2 cluster primitive matrices

- `ClusterSpin.*`: `buildClusterSpinMatrices(..., ell=2)` computes the
  unnormalized quadratic-global-vector cluster matrices for A=5,6 (Y_20
  solid harmonic, physical fm^-2 widths, directions required): scalar
  overlap/kinetic/rho/central from explicit cluster weights and
  `quadraticOverlap`/`quadraticKinetic`/`quadraticRho` + pair-local
  shifted inverse; spin block from `clusterPairBlocks(SpinSpin)` times
  the same pair-local quadratic moments. Kinetic carries the K factor,
  rho is fm^2, central/spin are dimensionless V/g factors consistent
  with ell=0/1.
- Tests (`TestCluster`): A=5,6 ell=2 finite/symmetric blocks, SPD
  overlap via canonicalize, and exact 16x scaling under direction
  doubling. TestCluster passes.
- Checks: clang-format dry-run and `git diff --check` clean.

# 2026-12-21: R90 A=5 linear cluster pair-wave weight fix

- Audit of the R88 generic `buildClusterLinearPairWavePotential` found an
  extra `spatialWeights(A)` factor multiplying `clusterPairTransitionBlocks`.
  Those blocks already include the explicit 1/A! cluster permutation/spin
  overlap (same convention as R77 `buildClusterPairWavePotential` and
  `buildClusterSpinMatrices`), so the linear table kernel double-counted
  the permutation weight (extra factor 4*w_q for A=5). Removed the extra
  weight; existing A=5 P 3P0/pw/scalar tests still pass (nonzero 3P0 E1
  changed from 0.856 to 45.656 in the test table).
- Checks: TestCluster passes; clang-format dry-run and `git diff --check`
  clean.

# 2026-12-21: R89 Final audit after R88

- Documentation sync: corrected the perturbative-placement glossary and
  A=5,6 notes to reflect the single-component spin-local cluster driver
  (R87), A=5 P higher partial-wave table kernel/perturbative sources
  (R88), and the remaining O30 gap (quadratic L=2 cluster sector for
  coupled S-D/total-L=2, A=6 L>0 and Stage B); register updated (R88
  committed at `09746d9`).
- Full rebuilt gates on the R88 tree: default CTest 34/34 (129.4 s),
  heavy 4/4 (123.4 s), legacy Python unittest 23/23 (21.7 s with
  `.venv/bin/python`; system Python lacks threadpoolctl), committed
  reference-data check `check_examples.py` OK (41.5 s, deuteron 6 rows,
  charge radii 6 rows, a6 convergence 36 rows, max |dE|/|dr| 0).
  clang-format dry-run and `git diff --check` clean. No code, CSV,
  fixture, note or label changes in this audit.

# 2026-12-20: R88 A=5 P-channel higher partial-wave cluster tables (Phase C.3 partial)

- `Cluster.*`: `ClusterPairTransitionBlocks`/`clusterPairTransitionBlocks`
  evaluate general |s ms'><s ms| P^t pair spin-isospin transitions in the
  explicit A=5,6 cluster internal basis; tests verify the 1S0 projector
  and the sum of the three 3S1 diagonal spin transitions against
  `clusterPairBlocks`.
- `ExplicitTensor.*`: generic `buildClusterLinearPairWavePotential`
  overload accepting explicit partial-wave terms (lp,l,s,j,t), reusing
  the linear angular coefficients/pair spectral kernel with cluster
  pair-transition blocks in the unnormalized physical convention. The
  3-argument A=5 P entry collects all named blocks (1S0/3S1/3P0/SD/DS/
  D3D1), generic pw blocks and scalar:<l> decompositions.
- Direct H0 `clusterSpinProblem` A=5 P now consumes these blocks; the
  A=5,6 cluster perturbative driver accepts `pairWaveTerms` for A=5 P
  (table-driven groups and direct groups) and rejects them for A=5 S/A=6
  L0; CLI table coverage marks all consumed blocks for A=5 P.
- Tests (`TestCluster`): transition-projector sums ~1e-18, A=5 P
  3P0/pw/scalar symmetry/linearity/explicit-term parity, nonzero p30
  solve shift, and a 3P0 perturbative W1 source check.
- Remaining O30 gap: the A=5,6 quadratic L=2 cluster primitive sector
  needed for coupled S-D/total-L=2 at A=5 and L>0 at A=6 (and Stage B).
- Checks: TestCluster passes; clang-format dry-run and `git diff --check`
  clean.

# 2026-12-20: R87 A=5,6 spin-local cluster perturbative driver (Phase C.2)

- `ClusterSpin.*`: public `buildClusterManyBodyPotential` for A=5,6
  scalar separable projector terms in the cluster basis (irrep-factor
  normalization matching `clusterSpinProblem`).
- `PerturbativeSector`: `SectorOperatorGroup::manyBodyTerms` plus L=0
  1S0/3S1 `pairTerms` and table-driven W1/W2 tables in a new A=5,6
  cluster branch; component-sliced H0/operators (`clusterComponent`,
  default 0) avoid the internal cluster degeneracy and reject
  cross-component operators; A=5 S/P (`orbitalL`) and A=6 L=0; radius
  reported from the canonical cluster rho operator. `ExplicitSectorStates`
  now carries the optional canonical rho block.
- Inventory/CLI: SU4-study and table-driven inventories supported for
  A=5,6 spin-local fixtures; PPI-inspired, Stage B, `--response-candidates`
  and tensor/S-D/3P0/L>0 W1/W2 terms rejected; CLI `n-alpha`/`a6`
  perturbative rows label the cluster channel and write the normal
  41-column CSV/record.
- Tests (`TestCluster`): A=5 S/P and A=6 L=0 E0 against full cluster
  eigenvalues, W1 source/W2 direct expectation/source names, canonical
  matter radius, S-wave table W1 source, SU4-study inventory mapping
  (3NF shift + 4NF W1) and CLI n-alpha inventory run. TestCluster passes.
- Docs updated forces/manual/solver/testing; checks: TestCluster passes;
  clang-format dry-run and `git diff --check` clean.

# 2026-12-20: R86 A=5,6 spin-local cluster reference SVM (Phase C.1)

- `Solver.*`: public `clusterSpinReferenceStates` exposes the canonical
  spin-local cluster H0 (physical fm^-2 widths, trap included, A=5 ell
  0/1, A=6 ell 0) as `ExplicitSectorStates` for SVM scoring.
- `Svm.cpp` / CLI: `explicitReferenceSvm` accepts A=5,6 spin-local
  cluster states; `svm n-alpha`/`svm a6` accept spin-local fixtures and
  scalar terms/L=0 1S0/3S1 `--nn-table`, with `--channel S|P` for A=5
  and proper spin-local NN coverage labels. `trialShapes` supports A=5,6
  physical widths and starts with anisotropic pair-deformed shapes
  (isotropic cluster widths have zero antisymmetrized overlap).
- Tests (`TestSvm`): API A=5 S, A=5 P and A=6 L=0 cluster SVM accepted
  candidates match `clusterSpinReferenceStates` and `solveNalpha`/
  `solveA6`; CLI `basis import --kind spin-local` -> `svm` lowering runs
  for A=5 and A=6; TestSvm passes.
- Docs updated: forces capability table/notes, manual SVM options, solver
  and testing notes. Checks: TestSvm passes; clang-format dry-run and
  `git diff --check` clean.

# 2026-12-20: R85 O33 scalar many-body W1/W2 sources and Taylor verification (Phase B)

- `ExplicitSpin`: public `explicitSectorManyBodyOperator` wrapper around
  the scalar separable subset-projector primitive matrix.
- `PerturbativeSector`: `SectorOperatorGroup::manyBodyTerms`; Stage A
  assembles block-0 sources for E1/E2Iter and W2 direct expectations;
  Stage B assembles dense diagonal L=0/L=2 retained blocks.
- `OperatorInventory`: accepts perturbative `Model4NF` (order >= 1) and
  `FittedShift` of `Scalar3NF`/`Model4NF` (base kappa inherited when the
  shift kappa is zero, otherwise must match); rejects mismatched kappa.
- `Perturbation`: new `retainedHamiltonianSample` for exact dense
  `H(x) = H0 + x W1 + x^2 W2` complex samples, sharing the branch
  selection with `retainedModelSample`.
- Tests: `TestPpiH0` checks L=0 many-body matrices against an independent
  `Projector::directElement` reference (A=3/4 ~1e-16), linearity, A=4
  4NF W1 source `C^T M C z0` and W2 direct split, A=3 3NF FittedShift
  with inherited kappa, and full-H(x) Taylor/Cauchy-circle plus
  finite-difference checks on 2- and 3-shape alpha bases. `TestOperatorInventory`
  covers 4NF W1/W2 driver acceptance and record; `TestPerturbativeLevels`
  checks Stage B scalar many-body parity with Stage A; `TestCli` runs an
  alpha SU4 inventory with 4NF in W1.
- Checks: TestPpiH0, TestOperatorInventory, TestPerturbativeLevels,
  TestCli pass; clang-format dry-run and `git diff --check` clean.

# 2026-12-20: R84 A=5,6 3NF+4NF H0 parity tests (Phase A)

- `TestCluster`: the scalar many-body parity check now includes both a
  3NF and a 4NF term for A=5/A=6 and the alpha reference; the combined
  A=5/A=6 target smoke and CLI `--term` run include both terms. This
  exercises the target Set 1/2 direct-H0 3NF/4NF path explicitly.
- Checks: TestCluster passes; clang-format dry-run and `git diff --check`
  clean.

# 2026-12-20: R83 Perturbation terminology glossary in forces.md

- Added `docs/forces.md` section "Glossary: orders and perturbation
  placement" defining LO/NLO/N2LO order labels versus H0/H0-only/direct
  H0, W1/W2 perturbations and injection, order-vs-placement records, and
  Taylor/NTE verification scope, with links to `manual.md` and
  `solver.md`. Wrapped the adjacent Set 1 note to the prose width policy.
- Checks: docs-only native `gausscode` build passed, `git diff --check`
  clean, `docs/forces.md` 240 lines; no note/label or code changes.

# 2026-12-20: R82 Final audit after A=5 P-channel NN tables

- Full gates on the R81 state: default CTest 34/34 (115.9 s), heavy
  4/4 (151.5 s), legacy 23/23 (34.1 s), `check_examples.py` OK
  (87.1 s), GCC 15.2.0 OpenMP-off build plus TestCluster/
  TestExplicitMomentum/TestSvm/TestCli/TestExplicitSector/
  TestPerturbativeLevels/TestOperatorInventory/TestPpiH0 pass (9/9,
  149.2 s including ExportFixtures), clang-format dry-run and
  `git diff --check` clean; no reference datasets or note/labels changed.
- `docs/forces.md` and `docs/manual.md` record A=5 P-channel S-wave
  1S0/3S1 table support; remaining O30 work is S-D/3P0/L>0 cluster
  table channels and the A=5,6 perturbative/SVM driver.

# 2026-12-20: R81 A=5 P-channel NN table (O30 follow-up)

- `ClusterSpin.h` / `ExplicitTensor.cpp`: added
  `buildClusterLinearPairWavePotential(5, basis, table)` for the L=0
  1S0/3S1 NN-table blocks between A=5 linear primitives. It reuses the
  existing projection-cache/linear-side coefficients and converts the
  normalized linear-convention spectral contraction to the unnormalized
  cluster convention (false spectral kernel, factor 3/(2pi), no
  shapeScale). Fixed static helper array sizes in ExplicitTensor.cpp
  (`invertSpdSmall`, `pairFrameInverseBlocks`, `linearSideCoeffs`) to
  support d=4.
- `Solver.cpp`: `clusterSpinProblem` now accepts NN tables on the A=5
  L=1 path and dispatches to the linear cluster potential.
- Tests: `TestCluster` verifies A=5 P-channel linear table symmetry,
  1S0/3S1 additivity, finite contact solve shift, and CLI P-channel
  `--term` + `--nn-table` run; docs forces/manual/solver/testing
  updated. Remaining O30 gaps are S-D/3P0/L>0 cluster table channels and
  the perturbative/SVM driver.
- Gates: targeted TestCluster passes; clang-format dry-run and
  `git diff --check` clean.

# 2026-12-20: R80 Final audit and docs sync after A=5 P-channel spin-local

- Corrected `docs/forces.md` target-set notes to remove P-channel
  spin-local from the remaining O30 gaps (now P-channel NN tables,
  S-D/3P0 contacts and L>0 cluster channels remain); `docs/manual.md`
  reflects the S/P spin-local capability and the remaining limitations.
  Updated `docs/testing.md` default-set runtime note to ~108 s.
- Full gates on the R79 state: default CTest 34/34 (108.3 s), heavy
  4/4 (147.5 s), legacy 23/23 (31.2 s), `check_examples.py` OK
  (85.9 s), GCC 15.2.0 OpenMP-off build plus
  TestCluster/TestExplicitMomentum/TestSvm/TestCli/TestExplicitSector/
  TestPerturbativeLevels/TestOperatorInventory/TestPpiH0 pass (9/9,
  136.9 s including ExportFixtures), clang-format dry-run and
  `git diff --check` clean. No reference datasets or note/labels changed.

# 2026-12-20: R79 A=5 P-channel spin-local cluster kernel (O30 follow-up)

- `ClusterSpin.*`: `buildClusterSpinMatrices` takes `ell=0/1`; the L=1
  A=5 path uses the linear-primitive local Gaussian Wick factor
  `local * (u^T C v - update (C u.n)(C v.n))` per permutation/pair in the
  sigma.sigma block and `spatialMatrices`/`spatialOperators` slots 4..7
  for norm/kinetic/rho/central.
- `Solver.cpp`: `clusterSpinProblem` accepts `ell=1` for A=5 (rejects NN
  tables there for now) and uses the L=1 many-body block for scalar
  terms; `solveNalpha` now handles `S`, `P` and `both` spin-local rows
  with the same (h0, S before P, index) ordering as the SU(4) path.
- Tests: `TestCluster` checks A=5 P-channel central parity against the
  SU(4) local P path, nonzero spin-dependent shift, and S/P combined row
  ordering; docs forces/manual/solver/testing updated. P-channel NN
  tables, S-D/3P0 and L=2 cluster channels remain O30 gaps.
- Gates: targeted TestCluster passes; clang-format dry-run and
  `git diff --check` clean.

# 2026-12-20: R78 A=5,6 direct-H0 NLO semantics and target-set validation (O30 phase 4)

- Target semantics: for A=5,6 the target NLO pieces are direct dense-H0
  terms (spin-local `V_c+V_sigma sigma.sigma`, scalar 3NF/4NF `--term`
  projectors, and L=0 1S0/3S1 NN-table blocks/derivative contacts), not
  a perturbative W1/W2 driver. `docs/forces.md` Set 1/Set 2 cells and
  notes and `docs/manual.md` now state this explicitly; O30 remains open
  for P-channel spin-local, S-D/3P0 and L>0 table channels, and an
  A=5,6 perturbative/SVM driver.
- Validation: `TestCluster` adds a combined A=5/A=6 target smoke with
  spin-local central+spin-spin, scalar 3NF and `eftContactTable` S-wave
  NN blocks in one H0, plus the CLI path (`basis import --kind
  spin-local` -> `n-alpha --channel S --term 3,0.4,-2 --nn-table ...`)
  checking the CSV force label and relative energy against the API.
  `Memory.cpp` now accounts for spin-local many-body terms in the A=4
  alpha reference estimate; symmetric anisotropic test widths keep the
  fixture import validation happy (A=6 splitting updated to 4.008387
  MeV in the docs).
- Audit: fixed a test-only width symmetry bug in the new cluster basis
  helper; the earlier LAPACK `dsyevr` workspace-size fix remains covered
  by repeated runs. No CSV/fixture/legacy reference changes.
- Gates: default CTest 34/34 (127.6 s), heavy 4/4 (142.3 s), legacy
  23/23 (28.5 s), `check_examples.py` OK (79.4 s), GCC 15.2.0
  OpenMP-off build plus TestCluster/TestExplicitMomentum/TestSvm/
  TestCli/TestExplicitSector/TestPerturbativeLevels/
  TestOperatorInventory/TestPpiH0 pass (9/9, 135.9 s incl
  ExportFixtures), clang-format dry-run and `git diff --check` clean;
  targeted TestCluster passes (5.0 s).

# 2026-12-20: R77 A=5,6 cluster NN tables and many-body terms (O30 phase 3)

- `ClusterSpin.h/.cpp`: added `buildClusterPairWavePotential(A, basis,
  table)` for A=5,6: contracts the table's L=0 1S0 and 3S1 blocks (named
  or generic `pw:0,0,...`) with `clusterPairBlocks` projectors over the
  full permutation list and the unnormalized l=0 spectral kernel, matching
  the physical cluster convention. Handles either missing block and
  validates the table grid.
- `Solver.cpp`: `clusterSpinProblem` now adds scalar many-body
  `force.terms` (multiForceMatrices divided by the cluster irrep factor
  4/9, block-diagonal in cluster components) and the cluster NN-table
  potential. `alphaGrounds` for spin-local A=5,6 with terms/NN routes the
  A=4 physical->X/R alpha reference through `explicitSectorStates` (with
  a one-table `TablePotentialSet` when needed), preserving consistent
  alpha subtraction. `Memory.cpp` allows terms/NN on the cluster
  spin-local path and keeps the A=3,4 many-body rejection.
- Tests (`TestCluster`): table potential symmetry, 2x linearity and
  1S0/3S1 block additivity; A=6 `eftContactTable` S-wave contact solve
  changes the relative energy finitely; scalar 3NF terms on the
  spin-local A=5/A=6 path reproduce the SU(4) local path including the
  alpha reference to 1e-7 relative. TestCluster passes (4.0 s).
- Audit: direct spin-local A=5/6 now accepts the previously rejected
  many-body and NN-table inputs; the perturbative driver, SVM, P-channel
  spin-local and L=1/L=2 table channels remain explicit O30 gaps.
  Docs forces/manual/solver/testing updated; manual 296 lines.
- Gates: `TestCluster` passes; `TestSvm`/`TestCli` pass in the split
  audit; clang-format dry-run and `git diff --check` clean.

# 2026-12-20: R76 A=5,6 spin-local cluster solver (O30 phase 2)

- `ClusterSpin.h/.cpp`: added `buildClusterSpinMatrices` for A=5,6
  physical fm^-2 cluster bases. Norm/kinetic/rho/central use
  `spatialMatrices` with `explicitClusterWeights`; the sigma.sigma block
  sums the full permutation list and pairs with the physical local
  Gaussian factor `det(S)^(-3/2)(1+(4/R^2)n^T S^-1 n)^(-3/2)` times the
  `clusterPairBlocks` internal blocks. The explicit cluster blocks are
  scalar within the (S,T) multiplets (A=5 all four components equal;
  A=6 three S=1,T=0 plus three S=0,T=1 components).
- `Solver.cpp`: `clusterSpinProblem` canonicalizes the spin-local
  cluster matrices (A=6 uses the repeated spatial primitive scale and
  1e-8 floor); `solveNalpha` (channel S only) and `solveA6` dispatch
  `spin-local` forces to it; `alphaGrounds` converts physical alpha
  reference widths to X/R and calls the existing A=4 spin-local path.
  `Memory.cpp` estimates the cluster spin dimension; `Gausscode.cpp`
  allows `basis import --kind spin-local` for physical A=5,6 fixtures.
- Audit fix (pre-existing, found under MallocScribble while testing the
  new path): `denseLowest` and `lowestEigenvalue` passed a 1-element
  eigenvalue buffer to `LAPACKE_dsyevr`; the LAPACK reference wrapper
  writes/touches the full W array of length rank, corrupting adjacent
  freed heap blocks for rank > levels. Both now allocate rank doubles
  and copy/return the requested prefix; TestCluster passes repeatedly
  under MallocScribble after the fix.
- Tests: `TestCluster` checks A=5/6 central-limit parity with the SU(4)
  local path (including alpha reference), A=5 spin block degeneracy,
  A=6 (S,T) splitting 4.008387 MeV matching the matrix expectation, and
  scalar 4x4/6x6 internal spin blocks. Manual CLI smoke:
  `basis import n-alpha --kind spin-local` -> `n-alpha --channel S`
  wrote finite CSV/record with force=spin-local and memory preflight.
- Audit: the spin-local A=5/6 path keeps the SU(4) path unchanged for
  separable/local forces; many-body terms, NN tables, P-channel
  spin-local and perturbative/SVM paths are explicitly rejected for now
  (Phase 3/4). Docs forces/manual/solver/testing updated; O30 remains
  open for P-channel, table channels and perturbative driver.
- Gates: `TestCluster` passes (2.3 s) repeatedly under MallocScribble;
  TestSvm passes; clang-format dry-run and `git diff --check` clean.

# 2026-12-20: R75 A=5,6 cluster pair spin-isospin operator foundation (O30)

- `Cluster.h/.cpp`: added `ClusterPairOperator` (`Identity`, `SpinSpin`,
  `Project1S0`, `Project3S1`) and `clusterPairBlocks(A, op)`, returning
  the explicit internal blocks
  `(1/A!)<chi_a|O_pair sgn(q) U_q|chi_b>` for every permutation q in
  `spatialWeights(A)` order, lexicographic pair p and cluster components
  a,b. The implementation uses the sparse core+valence amplitudes of
  `clusterInternalStates` and bit-swap/permutation maps; no dense 4^A
  state loop is used in the matrix assembly.
- `TestCluster`: checks A=5/6 identity blocks equal
  `explicitClusterWeights(q) delta_ab` for every q,p,a,b (<=1e-17), all
  spin/projector blocks are finite, and the q=identity summed
  `sigma_i.sigma_j` diagonal reproduces the total-spin relation
  `(2 S(S+1)-3A/2)/A!` (A=5 -6/120; A=6 -5/720 for S=1 and -9/720 for
  S=0) to <=1e-17. `TestCluster` passes in 2.2 s.
- Audit: the blocks preserve the SU(4) component permutation structure
  (same diagonal identity weights for all components, cross overlaps
  zero), and the projector terms use the same (1 +/- S_swap)(1 +/- T_swap)/4
  convention as `SpinLocal.cpp`; no production force path is wired yet.
  Docs updated in `solver.md`/`testing.md`; O30 remains open.
- Gates: native build and `TestCluster` pass; clang-format dry-run and
  `git diff --check` clean.

# 2026-12-20: R74 Sync force capability map and CLI manual

- `docs/forces.md` (198 lines): added A=2 deuteron coverage (SU(4)
  separable/local 2NF, optional trap, NN table, spatial SVM; no
  spin-local or perturbative driver), corrected the alpha Stage B
  description to the maximal partner spin S'=2 with five L=2 transforms
  J'=0..4 (6 reference blocks including L=0; triton has 5), documented
  L=0/1/2 primitive sectors and the Stage A/Stage B pair-wave diagonal
  blocks, and updated open gaps/register pointers (O21 active, O30/O33
  open, O42/O43 closed).
- `docs/manual.md` (285 lines): documented A=2/trap/sector/channel/
  inventory scope, Stage B aliases and table-driven/maximal-spin/v5
  `l2Basis` fallback rules, corrected the SD/DS contact momentum
  convention, clarified NN-table coverage and explicit-sector rejection,
  added basis-import `--traps` and spin-local v5/v6 requirements, SVM
  option constraints and the `stage_b` job-key alias.
- Checks: native `gausscode` build passed, `git diff --check` and prose
  width checks clean; no note/label changes and no code changes.

# 2026-12-20: R73 Test/doc hardening and force capability map/manual

- Docs/capability: saved the interaction capability map as
  `docs/forces.md` (models, retained HO trap, A=3/4/5/6 support table,
  per-system notes, target force sets, pair-wave coverage); renamed
  `docs/physics.md` to `docs/manual.md` (capability-by-capability CLI
  parameters, now 263 lines vs 172 for `forces.md`, prose wrapped at
  ~80 columns) and updated all links; added pointers in `docs/README.md`
  and `README.md`; added the CLI-change update rule to `AGENTS.md` and
  `docs/codestyle.md` and listed the two new memos as living documents.
- Independent reference (`TestExplicitMomentum`): added a position-space
  separable pair-wave reference with no production angular reduction: the
  momentum-space separable Gaussian kernels transform to relative-pair
  form factors, and the 9D Gaussian-times-polynomial integral is evaluated
  by Gauss-Hermite quadrature after conditioning the 3x3 role covariance
  on the spectator (conditional independence of bra/ket pair coordinates).
  Matches the production kernels for A=3 scalar->quadratic channels
  (SD/DS, 3P0/3P1/3P2, 3D2, 3P2-3F2, 3D3-3G3, 1P1 zero) to <=1.22e-9
  relative and quadratic-quadratic channels (D3D1, 3P0/3P2, 3D2,
  3P2-3F2, both DS orientations) to <=7.08e-10 relative; it also checks
  the imaginary residual after the L=2 phase. The direct double-sphere
  quadrature helpers share the production Wick/Gaunt reduction, which is
  why this independent reference was needed; `solver.md` and
  `testing.md` state the distinction.
- Rotational consistency (`TestExplicitMomentum`): added A=3/4 gates for
  the R72 quadratic-quadratic kernel on D3D1, 3P0/3P1, 3D2, P2-F2 and
  DS/SD term sets (off-diagonal channels supplied in both orientations):
  Hermiticity <=2.4e-15, reality after J-coupling (max imaginary
  <=4.4e-17), M_J independence <=5.4e-16, and vanishing off-diagonal
  J blocks <=3.0e-14 relative to the largest matrix element.
- Test/tolerance fixes: replaced the vacuous A=4 quadratic-quadratic
  tolerance `2e-3 * max(1, scale)` with `1e-8 * scale`; A=2 now uses a
  relative `1e-8 * scale` tolerance; the A=4 D3D1 match is labelled an
  aliasing/regression check; removed stale block labels, fixed A=2 block
  indentation and added the boundary comment in `TestSvm` for the restored
  disk-vs-in-memory NN-table parity check (1e-10 relative).
- Production validation: `coupledPairWaveRetained` now rejects a J-coupled
  pair-wave matrix whose imaginary part exceeds
  `1e-9 * max(1, max|real|)` instead of silently projecting to real;
  TestPerturbativeLevels still passes.
- Audit correction: retracted finding A. The nonzero `<L=0|V|L=2>` matrix
  element for triplet `lp=l` blocks is legitimate physics (rank-2
  spin-orbital coupling of 2S_1/2 and 4D_1/2 through P-wave pair times
  P-wave spectator components), not a bug; `ExplicitTensor.h` and
  `docs/forces.md` now state the `s=0`/scalar vanishing versus triplet
  `lp=l` selection rules.
- Workflow: `AGENTS.md` and `docs/codestyle.md` now direct the agent to
  commit each completed split locally (no push without an explicit
  request), superseding the previous leave-uncommitted rule.
- Gates: default CTest 34/34 (128.5 s), heavy 4/4 (126.7 s), legacy
  23/23 (24.8 s), `check_examples.py` OK (47.0 s), GCC 15.2.0
  OpenMP-off build (gausscode, ExportNN and affected tests; only ignored
  `#pragma omp` warnings) and TestExplicitMomentum/TestSvm/TestCli/
  TestExplicitSector/TestPerturbativeLevels/TestOperatorInventory/
  TestPpiH0 pass (148.5 s including ExportFixtures), clang-format
  dry-run and `git diff --check` clean; no note/label changes.

# 2026-12-20: R72 O43 Stage B quadratic-quadratic pair-wave kernels and cache hardening

- `ExplicitMomentum.h/.cpp`: added `explicitPairWavePrimitiveQuadraticQuadratic`
  for general quadratic-quadratic pair partial-wave transitions between L=2
  quadratic bases with arbitrary `(lp,l,s,j,t)` terms and complex Cartesian
  weights. Generalized the degree-4 monomial/Gaunt projection cache per
  single-sphere harmonic l and generalized CG/spin transitions; validated
  against the existing D3D1 weighted primitive for A=2/3/4 and against
  independent double-sphere quadrature for A=2/3/4 P/F/D3D1 terms.
- `PerturbativeSector.cpp`: added `coupledPairWaveRetained` to map the
  quadratic-quadratic kernel through all J'-coupled L=2 transforms, and
  added the diagonal L=2(J') blocks (all transforms) to Stage B W1/W2 dense
  matrices in addition to the existing L=0<->L=2(J_ref) cross blocks. New
  TestPerturbativeLevels T6e confirms the W2 `scalar:0` diagonal contributes
  on an L=2-admixed reference and vanishes on pure L=0.
- `Svm.cpp`: `resolveNNTable` now caches disk tables by content SHA-256 and
  catches rewrites with equal size/timestamp; TestSvm exercises an in-place
  same-size/same-timestamp rewrite.
- Tests: `TestExplicitMomentum` adds quadratic-quadratic D3D1 primitive match
  and direct double-sphere quadrature for A=2/3/4 (P/F/D3D1), in addition to
  the R71 all-component checks; `TestCli` compares explicit L=2 solves of a v5
  fixture without primary directions against the equivalent v4 fixture; docs
  and O43 closed.
- Gates: default CTest 34/34 (146.1 s), heavy 4/4 (134.0 s), legacy
  23/23 (36.5 s), `check_examples.py` OK (79.6 s), GCC 15.2.0 OpenMP-off
  build and TestExplicitMomentum/TestSvm/TestCli/TestExplicitSector/
  TestPerturbativeLevels/TestOperatorInventory/TestPpiH0 pass, clang-format
  dry-run and `git diff --check` clean; no note/label changes.

# 2026-12-20: R71 Post-R70 audit fixes (R64a-R70)

- High/medium fix: `ExplicitTensor.cpp::explicitPairWavePrimitiveQuadratic`
  discarded the imaginary part of the angular coefficient before applying
  the L=2 component phase, making components c=2,4 identically zero. It now
  accumulates the complex coefficient and applies the phase at the end;
  TestExplicitMomentum extends the A=3 direct double-sphere quadrature to
  all five quadratic and all three linear components (c=2,4 now nonzero and
  match direct quadrature to ~1e-14).
- CLI explicit L=1/L=2 solves now select the separate v6 `l1Basis` / v5
  `l2Basis` when present instead of the primary L0 block (v3/v4 unchanged);
  memory estimate uses the selected basis. TestCli compares a v6 L1 solve
  without primary directions to the equivalent v4 L1 fixture and covers
  width-only L1 candidates.
- `Svm.cpp`: spatial SVM rejects `SvmOptions::referenceOrbitalL != 0`;
  explicit L1 references validate finite/nonzero directions and width-only
  candidates reject non-finite directions before deterministic fallback.
  TestSvm adds spatial rejection, disk `force.nnTable` cache invalidation,
  width-only L1 candidate and L1 checkpoint direction tests.
- `ExplicitSpin.cpp`: L=1/L=2 shape normalization rejects non-finite
  directions and non-finite q; TestExplicitSector adds bad-direction
  rejection and A=4 L=1 many-body direct Projector reference checks
  (body rank 2 and 3).
- Tests/docs: Stage B pair-wave zero-tensor Stage A/B E0/E1/E2Iter/E2
  equality in TestPerturbativeLevels T6c/T6d; fix `scaleGroup` to scale
  `pairWaveTerms`; update stale R57 coverage counts and comments
  (`PerturbativeSector.h`, `TablePotential.h`, `ExplicitSpin.cpp`,
  top-level CLI help, README). O43 registers the remaining Stage B
  quadratic-quadratic pair-wave limitation and low audit findings; R71
  row added.
- Gates: default CTest 34/34 (138.5 s), heavy 4/4 (143.2 s), legacy
  23/23 (39.0 s), `check_examples.py` OK (77.4 s), GCC 15.2.0 OpenMP-off
  build and TestExplicitMomentum/TestSvm/TestCli/TestExplicitSector/
  TestPerturbativeLevels/TestOperatorInventory/TestPpiH0 pass, clang-format
  dry-run and `git diff --check` clean; no note/label changes.

# 2026-12-20: R70 L=1 reference H0 S-wave-only limitation and coverage (O42 close)

- `TablePotential.h/.cpp`: `tableCoverage(table, orbitalL=0)` keeps the
  full Stage C consumption for `orbitalL=0` (legacy callers and v3/v4/v5
  paths unchanged) and adds `orbitalL=1` for the separate L=1 reference
  H0: only the LO named S-wave blocks 1S0/3S1 are consumed; SD/DS/D3D1,
  3P0, `scalar:<l>` and `pw:` blocks are reported as ignored. Invalid
  orbital L values throw.
- `Gausscode.cpp`: `svm --inventory --l1-reference` passes `orbitalL=1`
  to `tableCoverage`, so non-zero ignored P/D/F/scalar/pw blocks warn and
  appear in the record `ignored_blocks` list while `consumed_blocks`
  reports `1S0,3S1`. The L=1 reference H0 remains S-wave-only.
- Tests: `TestOperatorInventory` checks the `orbitalL=1` consumed/
  ignored split and invalid-argument rejection; `TestCli` runs a
  table-driven `svm --l1-reference --inventory` with a 3P0/scalar LO
  table, checks the record consumption fields, stderr warnings and
  schema-v6 L=1 output fixture.
- Docs: `TablePotential.h`, `README.md`, `docs/solver.md`,
  `docs/testing.md` document the S-wave-only L=1 H0 limitation and the
  ignored-block reporting; O42 closes with this documented limitation
  (a total-J/component-aware P-wave L=1 H0 would require a new design
  item).
- Gates: default CTest 34/34 (133.0 s), heavy 4/4 (124.2 s), legacy
  23/23 (36.7 s), `check_examples.py` OK (75.7 s), GCC 15.2.0 OpenMP-off
  build and TestOperatorInventory/TestCli pass, clang-format dry-run and
  `git diff --check` clean; no note/label changes.

# 2026-12-20: R69 Pair-wave quadrature tests (O42)

- `TestExplicitMomentum`: added an independent A=3 double-sphere direct
  quadrature reference for `explicitPairWavePrimitiveQuadratic` and
  `explicitPairWavePrimitiveLinearLinear` on diagonal 3P0 and
  off-diagonal 3P2-3F2 channels (9x9/3x3 grids, 10x20 sphere
  quadrature). Both kernels match to 1e-14/1e-13; no production code
  changes.
- Docs/open-items updated; O42 now leaves only the total-J/component-
  aware P-wave LO L=1 H0 design.
- Gates: default CTest 34/34 (132.7 s), heavy 4/4 (125.6 s), legacy
  23/23 (39.0 s), `check_examples.py` OK (63.8 s), GCC 15.2.0 OpenMP-off
  build and TestExplicitMomentum pass, clang-format dry-run and
  `git diff --check` clean; no note/label changes.

# 2026-12-20: R68 O42 L=1 separable/many-body and SVM nnTable cache

- `ExplicitSpin.cpp`: extended `SeparableSetup`, `separablePairSpatial`
  and `separableSubsetSpatial` to `orbitalL=1` (linear shape
  normalization, direction rotation/projection and the linear Wick
  element). `explicitSectorSeparablePairMatrix` and
  `explicitSectorManyBodyMatrix` now work for L=1.
- `TestExplicitSector`: added L=1 spin-local many-body H0 check against
  an independent `Projector::directElement` linear reference, plus L=1
  separable H0 finite/state checks.
- `Svm.cpp`: cached disk-backed `force.nnTable` loads by path and file
  stamp/size, used by spatial assembly and checkpoint options hashing.
- Docs/open-items updated; O42 now leaves P-wave L=1 H0 total-J design
  and general pair-wave quadrature tests.
- Gates: default CTest 34/34 (125.3 s), heavy 4/4 (126.1 s), legacy
  23/23 (33.6 s), `check_examples.py` OK (61.1 s), GCC 15.2.0 OpenMP-off
  build and TestExplicitSector/TestSvm/TestCli pass, clang-format
  dry-run and `git diff --check` clean; no note/label changes.

# 2026-12-20: R67 Separate L=1 reference SVM and v6 basis consumption

- `Svm.h/.cpp`: added `SvmOptions::referenceOrbitalL` (0 scalar, 1 linear
  L=1 reference), `SvmResult::referenceOrbitalL`, L=1 checkpoint options
  hash; non-table and table-driven explicit reference SVM paths pass the
  orbital L into `explicitSectorStates` / `buildReferenceSpace`;
  width-only L=1 candidates receive deterministic nonzero fallback
  directions. Stage B rejects `referenceOrbitalL=1`.
- `PerturbativeSector`: `buildReferenceSpace(spec, orbitalL=0)` passes
  the orbital L to the reference table/separable/spin-local builders.
- `Gausscode.cpp`: `svm --l1-reference` requires a spin-local triton/
  alpha v6 fixture with `l1Basis`, uses it as the initial/candidate pool,
  preserves the input L0 basis and writes the final L1 basis under v6,
  and records `reference_orbital_l=1 l1_shapes=... l1_rank=...`.
  `solveExplicitSector` now allows L=1 spin-local sectors.
- Tests: `TestSvm` covers non-table and table-driven L=1 reference SVM,
  `buildReferenceSpace(...,1)` parity, invalid orbitalL rejection and
  `solveExplicitSector` L=1; `TestCli` covers v6 basis import,
  `svm --l1-reference`, v6 output hash and record fields.
- Docs: solver/README/testing/open-items updated; O42 narrowed to
  separable/many-body L=1, P-wave L=1 H0, general quadrature tests and
  nnTable caching.
- Gates: default CTest 34/34 (121.0 s), heavy 4/4 (157.8 s), legacy
  23/23 (35.9 s), `check_examples.py` OK (91.8 s), GCC 15.2.0 OpenMP-off
  build and TestSvm/TestCli/TestPerturbativeLevels/TestExplicitMomentum/
  TestBasisGen/TestSpinTensor pass, clang-format dry-run and
  `git diff --check` clean; no note/label changes.

# 2026-12-20: R66 Post-R65 audit fixes

- Audit fixes: Stage A LO and Stage B LO generic Stage C blocks (3P0,
  generic pw, scalar:<l>) are now appended through one shared
  `appendTableStageCGroups` helper; Stage B excludes named LO tensor
  blocks from W1 and keeps them in H0. Added `TestPerturbativeLevels` T6d
  checking nonzero LO generic sources in both Stage A and Stage B.
- `ExplicitTensor.cpp`: both general pair-wave kernels now reject
  spin-isospin spaces whose particle count or word count does not match
  the basis (`TestExplicitMomentum` mismatch rejections added).
  `TestSpinTensor` now checks the full off-diagonal transition sum
  equals pairProjector and a cross-space off-diagonal transition.
- R65 follow-ups: plain v6 SVM records report `l1_shapes`, Fixture stores
  its schema version and SVM output preserves v6 even without L=1 blocks;
  v6 docs note L=1 is storage/reporting only (O42 tracks response use).
- Docs/comments: corrected stale Stage B pair-wave text in solver.md,
  ExplicitSpin.h table-H0 comment, and documented that
  `w2DeferredTerms` counts expanded terms. O42 records remaining L=1
  response/quadrature/caching follow-ups.
- Gates: default CTest 34/34 (118.7 s), heavy 4/4 (159.8 s), legacy
  23/23 (35.6 s), `check_examples.py` OK (95.5 s), GCC 15.2.0
  OpenMP-off build and TestExplicitMomentum/TestSpinTensor/
  TestPerturbativeLevels/TestBasisGen/TestCli/TestSvm/
  TestOperatorInventory pass, clang-format dry-run and `git diff --check`
  clean; no note/label changes.

# 2026-12-20: R65 Fixture v6 L=1 basis

- `Fixture.h/.cpp`: schema v6 supports optional `l1_shapes`,
  `l1_widths` and `l1_directions` with the same finite/SPD width and
  nonzero-direction validation as the v5 L=2 block. Both L=2 and L=1
  blocks may coexist under v6. `fixtureBasisHash(basis, l2Basis,
  l1Basis)` appends the L=1 widths/directions last, preserving all
  earlier hashes when the new pointer is null.
- `Gausscode.cpp`: `basis import` accepts `--l1-widths/--l1-directions`
  (spin-local triton/alpha), writes v6 when an L=1 basis is present, and
  preserves an input v6 L=1 basis in SVM output fixtures and hash
  records; table-driven SVM/PT records report `l1_shapes`.
- Tests: `TestBasisGen` adds v6 L=1 import/read/hash, missing-direction
  and zero-direction rejection, v5 l1-key rejection, and combined
  L=2+L=1 hash checks.
- Docs: README/solver/testing/open-items updated; O40 marked done.
- Gates (R64f/R65): default CTest 34/34 (119.0 s), heavy 4/4
  (156.5 s), legacy 23/23 (36.2 s), `check_examples.py` OK (90.3 s),
  GCC 15.2.0 OpenMP-off build and TestBasisGen/TestCli/TestSvm/
  TestPerturbativeLevels/TestOperatorInventory pass, clang-format
  dry-run and `git diff --check` clean; no note/label changes.

# 2026-12-20: R64f Stage B pair-wave response

- `PerturbativeSector.cpp`: removed the Stage B pair-wave rejection and
  added `coupledPairWaveCrossRetained`, which contracts
  `explicitPairWavePrimitiveQuadratic` over the L=2 product channels with
  the J_ref coupled transform and stored component phase, then returns
  the retained L=0/L=2 cross matrix. `makeGroupDense` adds it as a
  symmetric cross block for W1/W2 pair-wave groups; `w2DeferredTerms`
  remains zero in Stage B.
- Tests: `TestPerturbativeLevels` T6c builds the Stage B coupled system
  with P/F/generic and scalar pair-wave W1 groups, checks source names,
  finite E2 and 5 triton reference blocks.
- Docs: solver.md/testing.md/open-items.md updated; O40 remains active
  for fixture v6/response SVM and note updates.
- Gates: focused TestPerturbativeLevels (including T6c) passes; full
  gates to follow with the R65 fixture/CLI changes.

# 2026-12-20: R64e Stage C remaining table-block consumption

- `TablePotential.h/.cpp`: coverage consumes 3P0, valid generic `pw:`
  blocks with orbital l <= 6 and `scalar:<l>` (l <= 6). The complete
  `ope_600_all` fixture now reports 18 consumed and 0 ignored blocks.
- `PerturbativeSector.cpp`: Stage A appends 3P0 and all generic `pw:`
  blocks (P/F/G diagonal and coupled channels) as general pair-wave
  sources through the existing scalar-to-quadratic kernel. Spin-independent
  `scalar:<l>` W1/W2 blocks decompose into the antisymmetry-allowed
  physical channels: s=0,j=l with the parity-allowed isospin plus the
  complete s=1,j=l-1,l,l+1 triplet sum.
- Tests: `TestOperatorInventory` coverage expectations updated;
  `TestPerturbativeLevels` T6b adds nonzero 3P0, `pw:1,1,0,1,0`,
  `pw:2,4,1,3,0` and `scalar:0` sources and checks consumed names, source
  names and an E2 shift; `TestCli` coverage check now expects 3P0 and
  scalar:0 consumed and strict coverage success.
- Docs: solver.md/README/testing.md/open-items.md updated; O40 remains
  active for Stage B response, fixture v6/response SVM and note updates.
- Gates: default CTest 34/34 (106.0 s), heavy 4/4 (136.3 s), GCC 15.2.0
  OpenMP-off build and TestOperatorInventory/TestPerturbativeLevels/
  TestCli pass, clang-format dry-run and `git diff --check` clean; no
  note/label changes.

# 2026-12-20: R64d Stage C L=1 kernels and table H0

- `ExplicitTensor.h/.cpp`: added `explicitPairWavePrimitiveLinearLinear`
  for general pair partial-wave blocks between two L=1 linear
  global-vector bases, using the pair-frame linear source polynomial
  (own/other/mixed/spectator-contraction coefficients), the existing
  Gaunt/modified-Bessel cache and the general spin-isospin transition
  blocks. Calibrated A=2 3P0 against `pairOrbitalOperators` (1/6 radial
  angular factor from the Cartesian component and CG coupling; component
  x/y equal, z zero).
- `ExplicitMomentum.h/.cpp`: added `momentumExplicitLinearPairOperator`
  for LO S-wave (l=0) table blocks on L=1 primitives, reusing the
  linear-linear kernel with the l=0 spin projectors and symmetrizing;
  wired `explicitSectorStates(..., orbitalL=1)` to consume the LO table
  H0 instead of rejecting it.
- Tests: `TestExplicitMomentum` adds the L=1 3P0 calibration and A=2
  S-wave zero check, A=3 symmetry/component/direction/additivity checks,
  and an independent direct double-sphere quadrature check of the A=3
  S-wave pair operator with anisotropic widths (rel 9.4e-15);
  `TestPerturbativeLevels` T2b checks L=1 table-H0 retained parity.
- Docs: solver.md/testing.md/open-items.md updated; O40 remains active
  for P-wave Stage A wiring, F/G/scalar/generic blocks, Stage B, fixture
  v6/response SVM and note requirements.
- Gates: default CTest 34/34 (123.1 s), heavy 4/4 (153.4 s), legacy
  23/23 (37.1 s), `check_examples.py` OK (87.9 s), GCC 15.2.0
  OpenMP-off build and TestOrbital/TestExplicitSector/TestSpinTensor/
  TestExplicitMomentum/TestPerturbativeLevels pass, clang-format dry-run
  and `git diff --check` clean; no note/label changes.

# 2026-12-19: R64c Stage C L=1 linear primitive foundation

- `Orbital.h/.cpp`: added `linearOverlap`, `linearKinetic`, `linearRho`
  and `linearLineRho` for the L=1 linear global-vector primitive
  P_a(X) = sqrt(3/(4 pi)) (u^T X)_a G_B(X), using the existing Wick
  polynomial helpers and the generic zero-form constant term.
- `ExplicitSpin.cpp/.h`: added `l1ShapeNormalization`
  (sqrt(4 pi/3)/sqrt(q)) and orbitalL=1 handling in
  `buildExplicitSectorMatrices` (linear primitive shapeScale, overlap,
  kinetic, rho, pair-local shift and proton insertion). The table H0
  branch in `explicitSectorStates` rejects orbitalL=1 with an explicit
  "kernel not implemented" error rather than falling through to the
  quadratic operator.
- Tests: `TestOrbital` adds isotropic L=1 moment identities
  (<P^2> = 3q/(4 pi), T/K ratio, rho^2 ratio, line-rho row sum) and an
  anisotropic overlap check; `TestExplicitSector` checks L=1 matrix
  symmetry and direction-scaling invariance.
- Follow-up: `momentumExplicitLinearPairOperator` + scalar-L0-to-linear-L1
  transition kernel, Stage A L=1 response channels, and fixture v6/R65
  remain. README untouched for this slice; docs/solver/testing/open-items
  and worklog updated.
- Gates: default CTest 34/34 (119.8 s), heavy 4/4 (163.4 s), legacy
  23/23 (43.2 s), `check_examples.py` OK (84.3 s), GCC 15.2.0 OpenMP-off
  build and TestOrbital/TestExplicitSector/TestSpinTensor pass,
  clang-format dry-run and `git diff --check` clean; no note/label changes.

# 2026-12-19: R64b Line-count script for production/test/script code

- Added `scripts/count_lines.py`, adapted from fdv2's `script/count_lines.py`
  line counter: counts C++/Python/Shell source files with the editor line
  convention (final unterminated line counts), prunes build/virtualenv and
  cache directories, and classifies files into production (`cpp/inc`,
  `cpp/src`, `cpp/app`, `cpp/tools`, `legacy/fewbody_cg`), test
  (`cpp/tests`, `legacy/tests`), script (`scripts`, `legacy/scripts`,
  shell scripts such as `docs/build_note.sh`) and `other`.
- Default summary reports files/lines by category and language plus grand
  totals; `--by-dir` adds a breakdown by classification directory
  (`cpp/src`, `cpp/tests`, `legacy/fewbody_cg`, ...). Default run over the
  repository reports 132 files / 50,785 lines (production C++ 79/26,915,
  production Python 13/1,758, test C++ 34/20,695, test Python 2/489,
  script Python 3/852, script Shell 1/76).
- README layout updated to list `scripts/`.

# 2026-12-19: R64a Stage C partial — general pair-wave transitions and D-wave consumption

- `Sector.h/.cpp`: added `pairSpinTransition` and
  `spinIsospinPairSpinTransition` for |s ms'><s ms| P^t_{ij} (s=0/1,
  t=0/1, same- and cross-space); `TestSpinTensor` verifies the summed
  diagonal transitions equal `pairProjector` (max diff 4.4e-16).
- `ExplicitTensor.h/.cpp`: added
  `explicitPairWavePrimitiveQuadratic`, a general scalar-L=0 ->
  quadratic-L=2 pair partial-wave transition for arbitrary (lp,l,s,j,t)
  using the pair-frame quadratic source, general spin transitions and
  the existing Gaunt/modified-Bessel cache. A=2 SD calibration matches
  `pairOrbitalOperators` to 1e-11 (`TestExplicitMomentum`).
- `TablePotential`/`PerturbativeSector`: diagonal D-wave `pw:2,2,...`
  blocks (1D2, 3D2, 3D3) are consumed in table coverage and appended as
  Stage A W2/W1 response sources (W2 deferred by rank selection);
  `TestPerturbativeLevels` T6 checks 3D2 source naming and a nonzero E2
  shift. Stage B rejects pair-wave terms explicitly for now.
- `TestOperatorInventory` coverage updated (`ope_600_all`: 8 consumed,
  10 ignored). Docs/README/open-items/worklog updated; O40 remains
  active for P-wave L=1, F/G l=3/4, scalar:<l>, generic pw, Stage B,
  fixture v6/response SVM and note equations.
- Gates: default CTest 34/34 (115.7 s), heavy 4/4 (158.7 s), legacy
  23/23 (43.6 s), `check_examples.py` OK (85.3 s), GCC 15.2.0
  OpenMP-off build and affected tests
  TestExplicitMomentum/TestOperatorInventory/TestPerturbativeLevels/
  TestSpinTensor pass, clang-format dry-run and `git diff --check`
  clean; no note/label changes.
- Next: finish O40 P-wave/F/G/generic Stage C and R65 fixture v6/SVM.

# 2026-12-19: R63 SU(4) spatial SVM with an NN table

- `Svm.cpp`: `assembleSpatialPrimitive` adds the optional
  `force.nn`/`force.nnTable` contribution through
  `momentumPairOperator(..., S3S1)` (the SU(4) L=0 3S1 S-S block, matching
  `Solver.cpp buildProblem`); the P-wave channel rejects a table.
  `svmOptionsHash` includes the NN table content digest so a table change
  invalidates checkpoints. `spatialCandidateRows` and `referenceSvm` see
  the table through the shared assembler.
- CLI `svm <system> --basis FILE --nn-table FILE --out FILE`: accepts an
  SU(4) separable/local fixture, rejects `--inventory`, `--iterate-tensor`,
  spin-local fixtures and `--channel P`, loads the table into `force.nn`,
  and records `h0=nn_table nn_table_sha256=... nn_preset=... nn_order=...
  nn_parameters=... nn_consumed_blocks=3S1 nn_ignored_blocks=...` with a
  warning on nonzero ignored blocks. The output fixture cannot embed the
  table (re-pass `--nn-table` to solve it).
- Tests: `TestSvm` spatial NN SVM matches the plain separable SVM energy
  (E 0.012225 -> -0.280368 MeV), monotone acceptance, direct parity and
  table-change checkpoint rejection; `TestCli` checks the CLI record,
  output fixture, `basis_hash` provenance and `--inventory` rejection;
  `TestExplicitMomentum` checks the new `twoMJ` parity rejection.
- Docs: README SVM paragraph, `docs/solver.md` R63 section,
  `docs/testing.md` rows, `docs/open-items.md` resolved row R63.

# 2026-12-19: R62b O41 post-R62 audit low fixes

- Stage B shape budget: `SvmOptions.maxShapes` now caps both the L=0 and
  L=2 bases (initial L=2 above the cap throws; loop/checkpoint status
  stop at either cap); CLI default `--shapes` includes the initial L=2
  count and validates that the cap covers both bases.
- v5 candidates: added 5-argument `explicitReferenceSvm(spec, initial,
  generator, options, l2Generator)`; Stage B consumes paired L=2 candidate
  batches (widths + directions), validates shape-count/shape layout and
  falls back when empty. CLI `svm --candidates` on a v5 fixture uses
  `cf.basis` for L=0 and `cf.l2Basis` for L=2 and records
  `candidate_l2_pool`.
- Stage B metadata: `l2CoupledTransforms` throws on `twoMJ`/`twoSp` parity
  mismatch (`TestExplicitMomentum`); `PerturbativeSystem::referenceBlock`
  is `-1` for the coupled Stage B reference and `0` for Stage A
  (`TestPerturbativeLevels`); zero-tensor Stage B checks the L=0-lowest
  assumption (`dWaveProbability > 1e-10` throws).
- Fixtures/records: `readFixture` validates a present `basis_hash`
  (`TestBasisGen` tamper rejection); SVM records report output fixture
  `basis_hash` plus `input_basis_hash`; non-perturbative
  `--iterate-tensor` is rejected (CLI test).
- Tests/docs: TestSvm (both-basis budget, separate L=2 generator, output
  hash record), TestCli (v5 candidates, R62b/R63 CLI rows), TestBasisGen,
  TestPerturbativeLevels, TestExplicitMomentum; O41 marked done and
  R62b/R63 resolved rows added.
- Gates (combined R62b/R63): default CTest 34/34 (113.3 s), heavy 4/4
  (160.1 s), legacy 23/23 (43.3 s), `check_examples.py` OK (91.4 s),
  GCC 15.2.0 OpenMP-off build of `gausscode`/`ExportNN` and affected
  tests TestSvm/TestCli/TestPerturbativeLevels/TestExplicitMomentum/
  TestBasisGen/TestOperatorInventory pass, clang-format dry-run on
  changed C++ and `git diff --check` clean; note/label index unchanged
  (no `docs/build_note.sh` rebuild needed).
- Next: O40 Stage C P-wave/uncoupled-D primitives.

# 2026-12-19: R62a Post-R62 audit fixes (medium findings) and O41

- M1 (SVM options on spec paths): `Svm::explicitReferenceSvm(spec, ...)`
  and `runStageBReferenceSvm` now copy `options.trapMev`,
  `options.overlapTolerance` (reference and perturbative options) and
  `options.physConst` into the trial spec before building the H0/reference
  group. `Svm.h` documents that the options control run settings on the
  table Stage A and Stage B spec overloads. `TestSvm` checks a nonzero
  trap against explicit/buildReferenceGroup parity and rejects bad overlap
  tolerance and physconst through the option path on both table Stage A
  and Stage B.
- M2 (public table-set validation): `TablePotential.h/.cpp` exports
  `validateTablePotentialSet(const TablePotentialSet&)` and routes
  `makeTablePotentialSet` through it. It validates LO presence/order,
  NLO/N2LO order headers, grid/channels/preset/regulator/gaussian_power/
  nz/lambda_reg/physconst across the designated tables, LO S-wave content,
  named/scalar/pw block sizes, higher-order block presence at every lower
  present order, the cumulative NLO requirement, and `w1`/`w2` presence,
  order header, grid, channels, metadata and content (alias or difference
  digest). `validateTableH0` calls it, so direct specs reaching
  `buildReferenceSpace`/`buildPerturbativeSystem`/`buildReferenceGroup`
  are validated. The T3/T5 manufactured separable LO tables now carry
  zero-filled 3P0/SD/DS/D3D1 blocks so the block-presence rule sees the
  same schema at LO as at NLO/N2LO. `TestOperatorInventory` checks direct
  malformed sets (missing lower-order block, missing/mismatched W1,
  wrong W1 order/regulator, grid mismatch, cumulative piece content);
  `TestPerturbativeLevels` checks a direct malformed table set at the
  driver.
- M3 (explicit Stage B selection): CLI `svm` and perturbative runs now
  enter Stage B only with `--iterate-tensor` (no v5 auto-switch). A v5
  fixture supplies the L=2 basis for Stage A response channels and the
  Stage A SVM output fixture preserves it; perturbative records report
  `l2_shapes`/`l2_reference_blocks=0` for v5 Stage A fixtures. Updated
  CLI error wording, README/solver/testing docs and added `TestCli` rows
  for v5 Stage A perturbative and SVM runs without `--iterate-tensor`.
- M4 (Stage B fallback directions): candidate fallback directions are
  offset by candidate index within a batch (and current L=2 shape count),
  so zero-direction generator batches no longer collapse all candidates
  to the same L=2 direction; `Svm.h` docs describe the deterministic
  nonzero fallback.
- M5 (degenerate trial handling): Stage B SVM candidate evaluation catches
  `std::runtime_error` from the uncertifiable/degenerate coupled reference
  build and rejects that candidate instead of aborting the run; invalid
  arguments still propagate.
- Low findings L6-L13 recorded as O41 in `docs/open-items.md` (maxShapes/
  L2 basis & record provenance, v5 candidate l2Basis ignored by
  `--candidates`, `l2CoupledTransforms` parity mismatch, docs nits,
  `referenceBlock`, zero-tensor block-order assumption, `basis_hash`
  validation/meaning, ignored `--iterate-tensor` on non-perturbative
  commands, heavy alpha production cost). Fixed the two docs nits while
  editing: README "damped" typo and `solver.md` stale R60/R61 Stage B
  attribution.
- Gates: default CTest 34/34 (113.9 s), heavy 4/4 (132.6 s), legacy
  23/23 (31.2 s), `check_examples.py` OK (54.2 s), GCC 15.2.0
  OpenMP-off build of `gausscode`/`ExportNN` and affected tests
  TestSvm/TestPerturbativeLevels/TestOperatorInventory/TestCli pass,
  clang-format dry-run on changed C++ and `git diff --check` clean; note
  and label index unchanged (no `docs/build_note.sh` rebuild needed).
- Next: O41 lows and optional R63/P9 follow-ups.

# 2026-12-19: R62 Stage B L=2 reference SVM, fixture v5 and production CLI

- `Fixture.h/.cpp`: schema v5 accepts optional `l2_shapes`, `l2_widths` and
  `l2_directions` (nonzero global vectors, finite symmetric positive-definite
  L=2 widths; v5 l2 keys required); absent blocks keep the legacy
  `basis2 = widths + directions` convention. `fixtureBasisHash(basis, l2)`
  appends the L=2 widths then directions when present (v3/v4 hash unchanged).
  `Fixture::hasL2Basis`/`l2Basis` expose the parsed basis; invalid v4 l2
  keys, missing L=2 directions and zero/non-SPD L=2 widths are rejected.
- `Gausscode.cpp`: `basis import --l2-widths FILE --l2-directions FILE`
  writes a v5 fixture (spin-local triton/alpha only; both flags required),
  `writeFixtureFile` emits v5 with the combined `basis_hash` when an L=2
  basis is present, and existing generated/imported fixtures stay v4.
- `Svm.cpp`: `explicitReferenceSvm(spec, initial, generator, options)` with
  `spec.iterateTensor` runs the Stage B coupled reference SVM. Candidate
  shapes are appended to both the L=0 and L=2 bases (candidate directions
  used when nonzero, otherwise deterministic geometry pair/Jacobi fallback
  directions); each trial is evaluated with `buildReferenceGroup` and the
  coupled ground-state / targetLevel objective. `SvmResult` adds
  `l2Basis`, `l2Rank`, initial/final `dWaveProbability` and
  `referenceBlocks`; `ReferenceGroup` adds the full eigenvalue spectrum
  and matter radius. Checkpoints store optional v2 L=2 blocks and include
  the Stage B flag in the options hash; Stage B resume restores both bases
  and validates table changes.
- CLI: `--iterate-tensor` (aliases `--iterate_tensor`, `--stage-b`; job keys
  `iterate_tensor`/`stage_b`) or a v5 fixture with L=2 blocks selects
  Stage B for table-driven `triton`/`alpha` solves and `svm --inventory`
  (non-table-driven Stage B and `svm` Stage B without inventory rejected).
  SVM records add `l2_shapes`, `l2_rank`, `tensor_mode=iterated`,
  `d_wave_probability`, `reference_blocks` and write v5 output fixtures;
  perturbative record/report add `l2_shapes`, `l2_reference_blocks` and
  carry existing CSV fields (`tensor_mode=iterated`, `d_wave_probability`,
  `reference_blocks`, `w2_deferred_terms=0`). `estimatePerturbativeMemory`
  gains an `iterateTensor` option covering the coupled reference group's
  dense operators/J' blocks and the CLI passes it.
- Tests: `TestBasisGen` v5 import/hash/SPD/direction/schema rejections;
  `TestSvm` R62 Stage B coupled SVM (fallback directions, monotone coupled
  energy, fixed-basis `buildReferenceGroup` parity, checkpoint L=2 restore
  and table-change rejection); `TestCli` R62 production workflow rows:
  triton mmwly_600 v5 import -> Stage B reference SVM (E 6.583062 ->
  2.495234 MeV) -> PT with response SVM (E0 2.495234, dw 0.014851,
  5 blocks, `w2_deferred_terms=0`), pionlessG_600 triton/alpha
  zero-tensor reduction rows (dw 0, 5/6 blocks), pionlessG_600 24/48-node
  grid sensitivity (E0 diff 1.9e-6 MeV), and alpha mmwly_600 D3D1 row
  under the heavy label; `TestPerturbativeLevels` T5 updated for the
  enlarged memory estimate.
- Docs/note: README Stage B recipe and fixture v5 notes; solver.md R62
  section; testing.md R62 rows/timings; open-items.md O38 done, R62
  resolved row, O40 Stage C follow-up registered; theory note equation
  `eq:coupled-reference-h0`, appendix row, PDF rebuilt (26 pages).
- Gates: default CTest 34/34 (111.2 s), heavy 4/4 (177.9 s), legacy
  23/23 (51.4 s), check_examples OK (101.8 s), GCC/OpenMP-off affected
  tests TestBasisGen, TestSvm, TestPerturbativeLevels, TestResponseSvm,
  TestProductionBasis and TestCli pass, clang-format dry-run and
  git diff --check clean, docs/build_note.sh label check OK.
- Next: O40 Stage C P-wave/uncoupled-D primitives; optional R63 SU(4)
  spatial SVM with a table.

# 2026-12-19: R61b Stage B coupled reference driver

- `PerturbativeSector.h/.cpp`: added `PerturbativeSectorSpec::iterateTensor`
  (default false; requires `tables`, non-table-driven Stage B rejected),
  `ReferenceGroup` / `buildReferenceGroup`, and the Stage B builder shared
  with `buildPerturbativeSystem`. The coupled reference group is the L=0
  block plus the maximal-spin (`S'=A/2`) J-coupled L=2 blocks at fixed
  `M_J=M_S` (4 triton, 5 alpha): L2 H0 is `T + V_S^(L2) + D3D1(LO)` using
  the R61a coupled D3D1 primitive; `W_T(LO SD/DS)` couples L=0 to the
  `J'=J_ref` block through the stored phased `ExplicitTensor` kernel and
  `conj(l2ComponentPhase)`. The dense `space.h0` is diagonalized once;
  reference is the lowest nondegenerate eigenvector, response the remaining
  eigenvectors, `dWaveProbability` the L2 weight, `referenceBlocks=1+n_J`.
- `ExplicitMomentum.h/.cpp`: `momentumExplicitQuadraticD3D1WeightedPrimitive`
  accepts arbitrary complex symmetric 3x3 quadratic weights. The bilinear
  Wick polynomial is pre-contracted into 14 fixed structure polynomials
  against the universal monomial cache (replacing the per-grid-point
  `fillCrossD3D1Poly` loop; old component API is a wrapper and R60/R61a
  tests remain at machine precision). Stage B uses complex spherical
  weights `sum_c R(c,m) w_c` / `sum_c conj(R(c,m)) w_c` per spin magnetic
  pair and CG factors per J' transform, equivalent to the direct
  product-channel `U^dagger O U` contraction.
- W1/W2 Stage B dense sources: added `DenseSourceTerm` and
  `buildSources(space, state, denseTerms)` in `Perturbation.h/.cpp`. Stage B
  groups are built as dense retained operators: l=0 pair terms on the L=0
  and every L2 coupled block via `momentumExplicitQuadraticPairOperator`;
  SD/DS cross L0<->L2 via `ExplicitTensor`; D3D1 coupled L2 diagonal via
  the R61a/R61b kernel for W1/W2 table groups. `w2DeferredTerms=0`; W2
  direct includes D-wave admixture and SD/DS cross terms; source names and
  W2 direct splits follow Stage A. LO table tensor blocks live in H0 and
  are not W1 sources.
- Radii: `rhoBlocks`/`protonBlocks` store block-local insertion matrices on
  every reference block (L0 plus L2 sector `rho`/`proton` canonicalized with
  the L2 map); `solvePerturbativeSystemWithResponse` sums block
  contributions of the full reference and `psi1`, with T=0 alpha
  point-proton radius equal to matter radius. Legacy Stage A fields stay
  block 0.
- Certification/SVM: added `certifyDenseGroundState` (stationarity,
  lowest, nondegenerate, gap `values[1]-values[0]`);
  `certifyGroundState` delegates to it when `space.h0` has off-block
  entries, and Stage B dense solves report it as `certifiedGap`.
  `responseCandidatesFromBlocks` now orthogonalizes every block's
  candidates against the reference and accepted candidates (Stage A
  disjoint blocks unchanged), so `selectResponseSvm` and
  `selectResponseShapes` work on Stage B.
- Tests: `TestExplicitMomentum` 10e weighted bilinearity (rel 1.2e-16) and
  factorized A=2 J=1 contraction vs direct product-channel sum (3.6e-16);
  `TestPerturbativeLevels` T5 zero-tensor reduction triton/alpha
  (E0 diff 5.3e-15/4.6e-14, E1/E2 < 3e-16, radii parity, D-wave 0,
  blocks 5/6, non-table-driven rejection); triton tensor coupled reference
  (E0 10.905444467, E1 -0.065881439, E2 -0.023046496, direct -0.022754485,
  iter -0.000292012, `dWaveProbability` 2.961e-4, certified gap 9.171174
  MeV = dense second-eigenvalue gap, W1/W2 D3D1 groups, source reciprocity,
  `rhoBlocks` radius check, lambda FD 9.9e-11/2.4e-10, Taylor scan,
  response SVM 9/23 kets = full E2Iter, response-shape SVM base
  -0.000292012 -> -0.000461700); alpha tensor coupled reference (E0
  15.365579671, E1 -0.077413145, E2 -0.029735932, D-wave 3.784e-4, gap
  10.057181 MeV, 6 blocks, `r_pp = r_m`, W2 tensor included). Legacy
  SU(4)/PPI/R58/R59 rows unchanged.
- Docs: solver.md Stage B R61b subsection and R61a/R60 cross references,
  testing.md R61b rows and updated CTest timing, open-items.md O38/R61b
  rows, worklog.
- Gates: default CTest 34/34 (94.0 s), heavy 4/4 (151.6 s), legacy 23/23
  (45.3 s), check_examples OK (85.7 s), GCC/OpenMP-off affected tests
  TestExplicitMomentum, TestPerturbation, TestPerturbativeLevels,
  TestResponseSvm and TestProductionBasis (after building the gausscode
  CLI target) pass, clang-format dry-run and git diff --check clean,
  docs/build_note.sh label check OK (no note equation changes in R61b;
  PDF 26 pages unchanged).
- Next: R62 Stage B L=2 reference/response SVM, fixture schema v5, CLI
  production rows (mmwly_600 and pionlessG_600), grid-sensitivity row and
  final docs/note.

# 2026-12-19: R61a Stage B math prerequisite: cross-channel D3D1 and J-coupled L=2

- `ExplicitMomentum.h/.cpp`: `momentumExplicitQuadraticD3D1Primitive`
  returns a rectangular complex primitive matrix between arbitrary bra/ket
  solid-harmonic components and cross spin-isospin spaces for l=2 D3D1
  terms. The cross-weight quadratic Wick polynomial uses independent
  `w_bra`/`w_ket` and the bilinear cross term
  `-4 cov V_i^T w_bra w_ket V_j + 2 cov^2 tr(w_bra w_ket)`; a universal
  35-monomial (degree <= 4) single-sphere Gaunt cache is weight
  independent; cross-space pair spin transition blocks and signed
  ket-permutation products are assembled directly on word bases.
  The existing R60 same-component/same-space kernel is unchanged.
- `L2Coupled.h/.cpp`: complex solid-harmonic overlaps `R(c,m)=<Y_2m|Z_c>`,
  stored-basis phase `l2ComponentPhase` (`i` for c=2,4), maximal-spin
  product channels `(M',c)` and total-J-coupled transforms
  `l2CoupledTransforms` (note label `eq:l2-coupled-transform`, appendix
  row, PDF rebuilt 26 pages). Non-maximal S' is rejected.
- `TestExplicitMomentum` R61a rows: same-component/space parity with R60;
  A=2 15-channel complex product matrix equals the CG/solid-harmonic
  factor times the radial DWave block (1.8e-16), Hermiticity and direct
  double-sphere angular quadrature (1.1e-16); J-coupled transform
  unitarity/selection (J=1 factor 1, other J'/off-diagonal < 2e-16);
  triton/alpha transform multiplicities and non-maximal rejection.
- `TestPerturbation` R61a A=2 test-only coupled reference group in the
  radial state basis (scalar s3s1, complex D3D1 through the J transform,
  phased SD/DS explicit-tensor transitions) agrees with direct
  `pairOrbitalOperators` 3S1-3D1 for H0 and a W1 tensor piece: potential
  rel 9.2e-16, W1 7.3e-17, eigen 5.7e-14, PT 3.4e-18. The cross block has
  the expected -1 sign of the quadratic primitive relative to the radial
  L=2 state (`S H S`).
- Docs: solver.md Stage B R61a subsection, testing.md, open-items.md
  O38/R61a rows, worklog.
- Gates: default CTest 34/34 (116.4 s), heavy 4/4 (137.3 s), legacy
  23/23 (41.4 s), check_examples OK (76.9 s), GCC 15 / OpenMP-off
  TestExplicitMomentum and TestPerturbation pass, clang-format dry-run and
  git diff --check clean, docs/build_note.sh label check OK.
- Next: R61b Stage B coupled reference driver (J-coupled L=2 reference
  group, W1/W2 on all reference-block pairs, radii, dense certification,
  response SVM); R62 SVM/CLI and production rows.

# 2026-12-19: R60 Stage B math: L=2 diagonal D3D1 kernel

- `ExplicitMomentum.cpp`: `momentumExplicitQuadraticPairOperator` accepts
  l = 2 D3D1 terms (`s=1,j=1,t=0`) in addition to the l = 0 S-wave blocks
  (other l = 2 quantum numbers and l other than 0/2 rejected); optional
  solid-harmonic component argument `component = 0..4` for the quadratic
  weight. Added the 18-monomial single-sphere Gaunt projection cache and
  the quadratic Wick polynomial in the monomial basis
  `(1,n_a,n_an_b,z,zn_a,z^2)`; the double angular average uses the
  modified-spherical-Bessel expansion `L<=6` and the full pair spin-angular
  kernel (nine spin transitions; component 0 axisymmetric so only diagonal
  `m_s` transitions survive). Added pair spin-transition blocks times the
  t=0 isospin projector and signed permutation action; l=2 terms combine
  linearly with l=0 terms without the scalar `(2l+1)` factor.
- Fixed the negative-m phase in the l>2 spherical-harmonic helper of
  `ExplicitTensor.cpp` (and its independent test copy) used by the new
  D3D1 cache; the generic P/F/G angular reference improves to 1.9e-15.
- Note: new labels `eq:quadratic-d3d1-spin`, `eq:quadratic-d3d1-kernel`
  and `eq:quadratic-d3d1-bessel`, appendix label-index row, PDF rebuilt
  (26 pages, label check OK).
- `TestExplicitMomentum` R60 rows: validation/rejections; A=2 reduction
  to `pairOrbitalOperators` l=2 with exact factors 1/10 (`M_S=+-1`) and
  4/10 (`M_S=0`), positive/negative direction scales; spin trace 3/5 of the
  radial block for components 0..4 and component-trace independence 6.9e-15;
  A=3/A=4 Hermiticity, direction scaling, M_T independence and l=0+l=2
  additivity; independent 8x16 double-sphere quadrature on a one-shape A=3
  fully spin-polarized basis matches to 1.2e-14.
- Docs: solver.md, testing.md, open-items.md (O38 R60 done; R60 resolved
  row), worklog.
- Gates: default CTest 34/34 (115.5 s), heavy 4/4 (118.5 s), legacy 23/23
  (41.1 s), check_examples OK (76.1 s, reference data within acceptance),
  GCC 15 OpenMP-off build + TestExplicitMomentum/TestExplicitTensor/
  TestPpiH0 pass, clang-format dry-run and git diff --check clean.

# 2026-12-19: R59 Stage A table-H0 reference SVM

- `TablePotential.h/.cpp`: `tableContentDigest` (content-only SHA-256 of
  grid and blocks; `OperatorInventory` manifest fallback reuses it);
  `PerturbativeSector.h/.cpp`: `buildReferenceSpace(spec)` shared retained
  L=0 reference builder (force/separable/table H0, table validation moved
  into `validateTableH0`, used by `buildPerturbativeSystem`);
  `Svm.h/.cpp`: `explicitReferenceSvm(spec, initial, generator, options)`
  overload sharing `runExplicitReferenceSvm` with the explicit path, and
  the checkpoint options hash appending the table set content key
  (labels, `pieces`, per-table `tableContentDigest`).
- CLI `gausscode svm triton|alpha --basis FILE --inventory FILE --out
  FILE`: table-driven LO table H0, zero-strength spin-local basis force
  (fixture Gaussian strength ignored), zero-strength fixture output,
  LO coverage warning and record fields `h0=table lo_table_sha256=`,
  `nn_parameters_lo=`, `pieces=`, `consumed_blocks=`, `ignored_blocks=`,
  `l2_shapes=0`; `--nn-table` and non-table-driven inventories rejected.
- Tests: `TestSvm` R59 in-process (monotone table-H0 SVM, fixed
  `explicitSectorStates` and PT driver E0 parity, checkpoint restore
  parity, table-change options mismatch) and CLI `--inventory` run
  (record, zero kernel force, determinism, rejections); docs/register.
- Gates: default CTest 34/34 (93.9 s), heavy 4/4 (117.6 s), legacy 23/23,
  check_examples OK, clang-format dry-run and git diff --check clean.

# 2026-12-19: R58a refresh the pionlessG_600 fixtures from the clean R58 tree

- Regenerated the four committed pionlessG_600 fixtures (24-node lo/nlo/
  n2lo, 48-node lo48) with ExportNN built at clean gausscode 9abc3b52 and
  fdv2 771bc1d5. Only the code_commit and manifest_sha256 header lines
  changed; every block body is byte-identical (ExportNN source is
  unchanged since 8cbf5625).
- Gates: default CTest 34/34, affected TestPerturbativeLevels/TestCli/
  TestOperatorInventory/TestNNProducer pass, clang-format and
  git diff --check clean.

# 2026-12-19: P6d-2 table-driven H0 and W1/W2 in the explicit-sector driver (R58)

- `PerturbativeSector.h/.cpp`: `PerturbativeSectorSpec::tables`
  (zero-strength spin-local basis force, exclusive with separableH0,
  table-vs-run hbarC/massN check); table H0 through the new
  `explicitSectorStates(..., TablePotentialSet&, ...)` overload (L=0
  `momentumExplicitPairOperator` 1S0/3S1; L=2
  `momentumExplicitQuadraticPairOperator` l=0); per-block table groups
  `<label>:1S0/:3S1/:SD/:DS/:D3D1` appended from `tables->w1/w2` with the
  LO tensor blocks in W1 (Stage A `tensorMode=perturbative`,
  `dWaveProbability=0`, `referenceBlocks=1`); per-source W2 direct split
  (`w2SourceNames`/`w2DirectSplit`).
- `OperatorInventory.cpp`: `sectorSpecFromInventory` table-driven branch
  (LO table + optional Scalar3NF H0, coexisting OPE/contact terms,
  separability/zero-force rejections); `ExplicitSpin` table-H0 overload.
- CLI/CSV: 41 columns (27 + e_lo/e_nlo/e_n2lo, deltas,
  d_wave_probability, tensor_mode, pieces, three table sha256s,
  consumed_blocks, ignored_blocks, reference_blocks), quoted CSV fields
  for block lists; `--pt-report PATH`/`pt_report` plain-text report;
  coverage warning and `--nn-require-coverage`/`nn_require_coverage`;
  table-driven runs replace the fixture Gaussian force by the
  zero-strength basis force (as PPI); record adds `pieces`, `tensor_mode`,
  `d_wave_probability`, `nn_tables`, `nn_parameters`, `consumed_blocks`,
  `ignored_blocks`, `reference_blocks`.
- Fixtures: `pionlessG_600_{lo,nlo,n2lo}.txt` (24 nodes) and
  `pionlessG_600_lo48.txt` (48 nodes, exported from clean gausscode
  8cbf5625 / fdv2 771bc1d5; R58a refreshes the code_commit stamps).
- Tests: `TestPerturbativeLevels` T1-T4 (table H0 parity with
  spin-local/SU(4); L=2 diagonal parity; manual-group parity; fdv2 anchor:
  explicit -28.533746 vs spin-local -28.533764 vs fdv2 -28.585001 MeV on
  the 169-shape systematic basis with the 48-node LO table, 51 keV within
  the 0.1 MeV gate); `TestCli` table-driven CLI run (columns, record,
  report, ignored fixture force, constants mismatch, coverage
  warning/strict); `TestOperatorInventory` scalar/pw differences,
  scalar-block coverage, incremental N2LO without NLO, non-table-driven
  rejection.
- Gates: default CTest 34/34 (93.6 s), heavy 4/4 (116.6 s), legacy 23/23,
  check_examples OK, clang-format dry-run and git diff --check clean.

# 2026-12-19: R56–R57 audit low findings (R57b)

- Filed the remaining low findings from the R56 and R57 audit in O39.
  Fixed before the R57/R57a commits: TestNNProducer version check
  (codeVersion()), duplicated TablePotential include/declaration,
  over-long solver.md prose, local path in O38, fdv2 dirty flag ignoring
  untracked files, clean-tree fixture refresh.
- Open/deferred in O39: R56 reader/writer parser leniency and token
  validation, R56 reader-rejection test gaps, provenance tooling
  staleness (configure-time NN2B_COMMIT, glob without
  CONFIGURE_DEPENDS, ExportNN missing generated-header dependency, job
  quoting), regulator/cutoff policy for non-fdv2 tables, R57
  README/alias/difference-table/comment nits, R57 test gaps
  (Scalar3NF/OPE coexistence, scalar:/pw: differences, coverage with
  scalar blocks, incremental N2LO without NLO, temp-dir cleanup,
  finite-block check).
- Gates: docs-only change; no code touched.

# 2026-12-19: R57a refresh committed NN tables from clean trees

- Regenerated the five committed NN tables (mmwly_600 lo/nlo/n2lo,
  mmwly_600_ope_lo, ope_600_all) with ExportNN built at clean gausscode
  8cbf5625 and fdv2 771bc1d5 (the fdv2 dirty check now ignores untracked
  files; previously untracked LaTeX intermediates forced "+dirty"). Only
  the code_commit, producer and manifest_sha256 header lines changed; all
  block bodies are byte-identical.
- Resolves the R57 default-CTest TestNNProducer producer-stamp mismatch
  (fdv2 HEAD moved 43505aa6 -> 771bc1d5 after the R56 regeneration).
- Gates: default CTest 34/34 (73.2 s, TestNNProducer passes), heavy 4/4
  (110.6 s), legacy 23/23, check_examples OK, clang-format dry-run and
  git diff --check clean.

# 2026-12-19: P6d-1 table-driven potential sets (R57)

- `TablePotential.h/.cpp`: `TablePieces {Incremental, Cumulative}`,
  `TablePotentialSet` (designated LO/NLO/N2LO tables, labels, incremental
  `w1`/`w2` pieces), `makeTablePotentialSet` (order headers 0/1/2, shared
  grid/channels/preset/regulator/gaussian_power/nz/lambda_reg/physconst,
  LO S-wave content, cumulative difference compatibility and NLO
  requirement), `tableDifference` (a - b per block, producer marked as a
  difference, text hashes cleared), `tableCoverage` (consumed
  1S0/3S1/SD/DS/D3D1; ignored 3P0/scalar:<l>/pw: with max |entry|).
- `OperatorInventory.h/.cpp`: `OrderingPrescription::TableDriven`
  (`table-driven`, alias `nn-table`), `InventoryKind::NNTablePotential`
  (aliases `nn-table-potential`, `nn-table`), `OperatorInventory.pieces`,
  `readOperatorInventory` `pieces = incremental|cumulative` line,
  `tablePotentialSetFromInventory`, set validation on read,
  `sectorSpecFromInventory` rejects table-driven inventories until the
  driver wiring (R58); validation rules for the new prescription.
- `TestOperatorInventory` R57 rows: ordering record, incremental aliasing
  vs cumulative differences, on-disk partial-sum round trip to mmwly
  incremental tables, coverage of mmwly_600_lo and ope_600_all, and
  validation/reader rejections.
- Gates: default CTest 33/34 - TestNNProducer fails only on
  `fresh.producer == committed.producer` because fdv2 HEAD moved
  43505aa6 -> 771bc1d5 after the committed tables were regenerated
  (blocks identical, nn2b header hash identical; resolved in R57a by
  regenerating the tables from clean trees); heavy 4/4, legacy 23/23,
  check_examples OK; TestOperatorInventory/TestCli/TestPpiH0/
  TestPerturbativeLevels/TestPerturbation/TestResponseSvm pass;
  clang-format dry-run and git diff --check clean.

# 2026-12-19: NN table provenance hardening (R56)

- `Momentum.h/.cpp`: `NNTable` gains `codeVersion`, `codeCommit`, `job`,
  `parametersSha256`, `manifestSha256`, `gaussianPower` and `nz`;
  `writeNNTable` writes the full resolved header (with neutral defaults for
  manufactured/analytic tables) and `readNNTable` validates
  `manifest_sha256` (header excluding hash lines), required provenance
  fields, and for `fdv2@` producers positive `lambda_reg`,
  `gaussian_power>=1`, `nz>=1`, non-empty `job`/`channels` and a 64-hex
  `parameters_sha256`; always writes a `channels` line (`-` when none).
- `ExportNN`: records resolved `regulator`, `gaussian_power`, `nz`,
  `lambda_reg` (from the resolved PotPreset, not job defaults), always
  writes `channels`, `job <preset> [overrides]` (quoted tokens),
  `parameters_sha256` (deterministic digest of all resolved LEC maps and
  regulator fields), `code_version`/`code_commit`, and `manifest_sha256`;
  builds with `Version.cpp` and the generated version header.
- Regenerated the five committed SN tables (mmwly lo/nlo/n2lo, ope_lo,
  ope_600_all) with the new header; TestNNProducer checks provenance,
  pionlessG_600 (power 2, lambda 600, digest), header tamper and missing
  field rejections; TestMomentum checks writer defaults/manifest.
- Gates: TestNNProducer/TestMomentum/TestCli/TestExplicitMomentum/
  TestExplicitTensor pass; full gates: default CTest 34/34 (76.1 s),
  heavy 4/4 (120.8 s), legacy 23/23 (26.6 s), check_examples OK,
  clang-format dry-run and git diff --check clean.

# 2026-12-19: O24 R55 new response candidates with source assembly

- ResponseSvm.h/.cpp: `ResponseShapeSvmOptions` (maxShapes, gainTolerance,
  compareWithFull, ketOptions), `ResponseShapeSvmResult` (status, selected,
  basis2, rebuilt system, ketSelection, level, initial/final/full E2Iter,
  selectedGains) and `selectResponseShapes(baseSpec, candidates)`: each
  candidate L=2 shape (widths + directions) is appended to basis2 and the
  trial system rebuilt through buildPerturbativeSystem (L=2 channel blocks
  and all W1 pair/tensor source assembly); greedy gain is the drop of the
  rebuilt full retained-space E2Iter; accepted system cached; final system
  goes through the retained-ket response SVM and is solved with
  solvePerturbativeSystemWithResponse.
- CLI perturbative path: `--response-candidates FILE` (job key
  `response_candidates`, implies `response_svm`; fixture basis supplies
  candidate shapes); memory preflight uses base.basis + candidates as
  basis2; record adds per-trap `response_shapes_status/selected/candidates`.
- Tests: TestResponseSvm R55 rows (base -1.132973563, 1 shape -1.919543942,
  all 2 shapes -2.381080288 = full base+candidates); TestCli SU4
  --response-candidates run E2Iter -1.999998 MeV (base pin -0.970023) and
  record fields.
- Register: O24 closed (all plan-sec.-10 gates complete); O37 holds lows.
- Gates on final tree: default CTest 34/34 (82.23 s beside the GCC build),
  heavy 4/4 (115.83 s), check_examples pass, legacy suite OK (23.28 s),
  GCC/OpenMP-off build clean (only ignored omp-pragma warnings) +
  TestBasisGen/TestSvm/TestResponseSvm/TestProductionBasis/TestCli/
  TestPpiH0 pass, clang-format dry-run and git diff --check clean.

# 2026-12-19: O24 R54 excited-state subspace objective

- Svm.h/.cpp: `SvmOptions.targetLevel` (0 = ground); `subspaceObjective`
  (sum of lowest targetLevel+1 retained eigenvalues) used by the extended
  generalized-eigenproblem candidate scoring and the full-space acceptance
  in referenceSvm and explicitReferenceSvm; `SvmResult` initial/final/
  accepted objective and targetLevel; target-level energy reported in
  initialEnergy/finalEnergy; matter radius at target level; checkpoint
  stores objective/objectives (validated on resume, parity checked);
  options hash includes targetLevel.
- CLI `svm`: `--level K`, record `target_level`, `subspace_energy`.
- Tests (TestSvm): spatial A=3 E1 13.651686 -> 3.336984 MeV (objective
  5.734172 -> -4.815363, monotone over 3 accepts, matches solveNucleus
  levels 0+1); explicit spin-local triton E1 1.233612 -> 1.071233 MeV
  (objective -6.893991 -> -7.443326, matches explicitSectorStates);
  checkpoint objective parity; CLI `--level 1` record fields.
- Gates: build + TestSvm/TestProductionBasis/TestBasisGen/TestCli pass,
  clang-format clean.

# 2026-12-19: O24 R53 seed repeats and observable tolerances

- Svm.h/.cpp: `observableTolerance` (absolute fm matter-radius check on the
  spatial path; explicit spin-local rejects it), `SvmResult` initial/final
  matter radius, acceptedRadii and observableConverged; evaluateSpatial also
  canonicalizes rho and computes sqrt(<z|rho^2|z>/A) for the retained ground
  state (matches solveNucleus); checkpoint v2 gains optional `radii` block
  (write/read/restore, parity check); options hash includes
  observableTolerance.
- CLI `svm`: `--observable-tolerance T`, `--seeds S1,S2,...` (runs each
  seed, writes the lowest-energy output fixture, record `seed_repeats`,
  `seed_spread`, `observable_tolerance`, `observable_converged`,
  `matter_radius_fm`; checkpoint/resume rejected with multiple seeds).
- TestSvm: radius vs solveNucleus parity 1e-8 rel, loose/tight tolerance,
  explicit-path rejection, 3-seed deterministic repeats at a 3-ket budget
  (E -8.168265..-8.057631 MeV, spread 0.1106), checkpoint radii parity,
  CLI record fields.
- Gates: build + TestSvm/TestProductionBasis/TestBasisGen/TestCli pass,
  clang-format clean.

# 2026-12-19: O24 R52 trapped-channel reference SVM

- Solver.h/.cpp: exposed `primitiveNormalization` (det(2B)^(3/4)) for the
  A=6 SVM path.
- Svm.h/.cpp: `SvmOptions.ell` (A=5 S/P); generalized `evaluateSpatial` /
  `spatialCandidateRows` to A=2..6 with ell-dependent operator slots,
  trap-dependent retained Hamiltonian, many-body terms slot, A=6 primitive
  scaling and fixed 1e-8 floor (matches solveNalpha/solveA6); validation of
  ell/trap; options hash includes ell.
- CLI `svm`: accepts n-alpha/a6 fixtures, `--channel S|P` for n-alpha,
  requires positive trap and alpha block for trapped systems, output keeps
  the alpha block/channel, record `svm_channel`.
- TestProductionBasis: trapped fixed/fixed@SVM/SVM rows (n-alpha S fixed
  36/17 -25.850709, fixed@SVM 15/9 -25.720557, SVM 15/14 -25.851635; P
  36/21 -27.409696, 23/15 -27.070967, 23/18 -27.409004; a6 18/18
  -28.209400, 14/14 -20.860148, 14/14 -27.351975 with a 4-shape budget and
  single-batch pool) plus CLI smoke for generated fixtures.
- Gates: build + ctest (TestBasisGen/TestSvm/TestResponseSvm/
  TestProductionBasis/TestCli) pass, clang-format clean.

# 2026-12-19: Audit R44-R50 fixes, R51c docs, register and note

- solver.md: R51 summary, P8c remaining plan gates, P8b-2 per-trap record
  fields, P8b-1 status/incremental Cholesky/per-source criterion/
  compareWithFull/minPivot, P8a-3 clusterPairSources fix and full n-alpha
  construction, P8a-2 checkpoint v2/candidates/fidelity, P8a-1 legacy
  pins/documentary deviations/import/provenance; 25-column -> 27-column
  mentions; decisions 19e; module/where rows.
- testing.md: TestBasisGen/TestSvm/TestResponseSvm/TestProductionBasis
  coverage updated (two-source sourceSplit 1.4e-16, checkpoint parity,
  designed pools, import/sector/seed/version, n-alpha/a6 solves).
- README: 27-column CSV, run-record code fields, R51 history, shape recipe
  (R51a-2).
- Note: SVM subsection (eq:svm-candidate, eq:svm-response-gain), eq
  citations in BasisGen/Svm/ResponseSvm, appendix index updated;
  docs/build_note.sh pass (25 pages).
- Register: O24 active with remaining plan-sec.-10 gates; new O37 for audit
  lows/scaling; O35 pruning note; R51a-1/a-2/b/c rows.
- Gates on final tree: default CTest 34/34 (79.96 s, run beside the GCC
  build), heavy 4/4 (133.43 s), check_examples pass, legacy suite OK
  (23.29 s), GCC/OpenMP-off build (only expected ignored omp-pragma
  warnings) + TestBasisGen/TestSvm/TestResponseSvm/TestProductionBasis/
  TestCli/TestPpiH0 pass, clang-format dry-run and git diff --check clean,
  docs/build_note.sh pass (label check OK, 25 pages).

# 2026-12-19: Audit R44-R50 fixes, R51b SVM and response-SVM semantics

- Response SVM: status Converged when the finite pool is exhausted to
  within gainTolerance, Stagnated only when nothing is selected;
  rejected = distinct unselected candidates; incremental Cholesky factor
  reuse (O(M k^2) per sweep); opt-in compareWithFull (default off, CLI no
  longer pays a hidden full solve); per-source gain criterion (sum of
  per-source gains; combined-source functional checked) so each component
  converges; minPivot diagnostic; candidate unit/orthogonality validation;
  block-0 candidates use overlapTolerance with two reorthogonalization
  passes; CLI rejects zero-ket selection with a nonzero source; per-trap
  response_svm_status/kets/candidates record lists.
- Reference SVM: checkpoint v2 stores options hash (particles, force,
  seed, trap, tolerances, constants, sector), code commit, counters,
  span changes, labels and energies; resume validates options/energy,
  restores counters and history, honours already-complete budgets, warns
  on commit drift; rejected counts distinct candidates; retainedSpanContained
  uses matrix products O(n^2 r); explicit SVM reuses the winning trial
  evaluation instead of re-evaluating.
- Tests: TestSvm checkpoint field parity + mismatch rejection; TestResponseSvm
  status/minPivot/all-pairs orthonormality/non-orthogonal rejection/two-source
  sourceSplit parity (max rel 1.4e-16); TestProductionBasis converged status.
- Gates: build + TestSvm/TestResponseSvm/TestProductionBasis/TestCli pass,
  clang-format/diff.

# 2026-12-19: Audit R44-R50 fixes, R51a-2 shape interface and code provenance

- Shape-input interface: `gausscode basis import <system> --out FILE
  --widths FILE [--directions FILE] [--alpha-widths FILE] [--kind ...]
  [--sector ...]` reads plain numeric SPD width files (finite/symmetric/SPD
  validation naming the shape), writes a fresh `basis_hash` (legacy LE-f8
  convention) and `generator=native-import-v1`; `--add-shapes/--add-directions`
  append designed widths to a generated family; `svm --candidates FILE
  [--native-stream]` screens a designed pool (widths file or fixture) in
  `--batch` batches, stopping after the pool by default; record fields
  `candidate_pool`, `native_stream`, `generator_family=import`.
- Shared FixtureSpec writer now emits version/commit comment and basis_hash.
- Code-version provenance: `cmake/Version.cmake` build-time stamp (version,
  8-hex commit, `-dirty` when tracked files/index differ, `unknown` without
  git), `Version.h/.cpp` accessors, `gausscode --version`, record fields
  `code_version`/`code_commit` in run and svm records, fixture comment line,
  checkpoint `code_commit` line.
- README: CLI paragraph updated, "Designing your own shapes" recipe.
- Tests: TestBasisGen import round trip/hash/indefinite rejection/add-shapes/
  spin-local sectors/alpha widths/--version; TestSvm designed candidates,
  duplicate rejection, `--native-stream` continuation, checkpoint commit.
- Gates: build + TestBasisGen/TestSvm/TestCli pass, clang-format/diff.

# 2026-12-19: Audit R44-R50 fixes, R51a-1 fixture fidelity and BasisGen parity

- Native n-alpha CLI: legacy construction (clusterCore -> clusterBasis over
  the relative width grid -> clusterPairSources over the pair-deformed grid
  -> compactBasis(5)); n-alpha defaults (alpha 16, core 6, relative 8) and
  --shapes = compact count; fixture channel `both`, a6 channel `0+ [42]`;
  generated n-alpha/a6 fixtures now solve through the CLI (TestBasisGen).
- clusterPairSources separable branch corrected to the legacy/derivation
  form: mixed = S B n in the rank-one subtraction and S d - q (d.n) mixed
  for the direction; legacy-pinned values for cluster products, both pair
  source branches and the a6 deterministic shapes in TestBasisGen.
- Shared FixtureSpec writer: the svm output keeps the input's force,
  kernel_force, channel, term lines, diagonal_floor and perm_weights; the
  input metadata (channel/force/terms) round-trips and the output solves
  to the recorded final energy (TestSvm).
- Fixture generator_seed is 64-bit with a presence flag (seed 0 honoured;
  seeds >= 2^31 round-trip); svm continues seed 0 instead of defaulting.
- --response-svm is rejected outside perturbative runs; basis --help lists
  --alpha-shapes/--core-shapes/--relative-widths.
- Tests: TestBasisGen (pinned legacy values, solved generated n-alpha/a6
  fixtures, 64-bit/zero seeds), TestSvm (term/channel/force round trip,
  seed-0 continuation).
- Gates: build + TestBasisGen/TestSvm/TestCli pass, clang-format/diff.

# 2026-12-19: P8c production-basis hand-off (R50)

- New `cpp/tests/TestProductionBasis.cpp` (34th default test, ~0.4 s):
  small native production-style reference bases (A=2/3/4 SU4 and
  spin-local explicit A=3) comparing fixed full solves, equal-dimension
  fixed truncations (`fixed@SVM`) and SVM-selected bases, plus
  response-SVM budget table (5/10/20/unlimited kets vs full P6 E2Iter)
  on the triton tensor benchmark. Checks selected energies match direct
  solves on the selected bases, SVM matches/beats the equal-dimension
  fixed control, and budgeted E2 errors are monotone decreasing; full
  selection matches the driver.
- Numbers: reference A=2 fixed 15/10 -0.575866664, fixed@SVM 12/9
  -0.575056675, SVM 12/10 -0.576119260; A=3 fixed 21/15 -8.173627091,
  fixed@SVM 20/14 -8.173552834, SVM 20/15 -8.173627316; A=4 fixed
  11/7 -28.715418391 vs fixed@SVM/SVM 11/7 -28.715418391; spin-local
  triton fixed 15/18 -8.831189637, fixed@SVM 13/16 -8.617888704, SVM
  13/16 -8.838596134 MeV;
  response budgets 5/10/20/unlimited -> 5/10/20/28 kets E2
  -0.461647408/-0.747795424/-1.025656899/-1.132973563 MeV (full
  -1.132973563; errors 6.71e-1/3.85e-1/1.07e-1/2.22e-16).
- Docs: README, solver.md (P8c section/module/where/decision, stale
  P8 deferral notes removed), testing.md (TestProductionBasis, P8
  convergence table, 34 tests/timing), open-items (O24 done, R50),
  worklog, plan. Stale CLI error text about P8 deferral updated.
  Committed legacy `examples/*.csv` remain fixture-replay control.
- Gates on final tree: default CTest 34/34 (60.13 s; TestProductionBasis
  ~0.4 s), heavy 4/4 (116.37 s), legacy suite OK (23.17 s), check_examples
  pass (52.48 s), GCC/OpenMP-off build + TestProductionBasis/TestBasisGen/
  TestSvm/TestResponseSvm/TestCli/TestPpiH0 pass, clang-format and git
  diff --check clean. Committed on request after the split.

# 2026-12-19: P8b-2 response SVM driver/CLI/CSV/record integration (R49)

- `PerturbativeSector`: added `solvePerturbativeSystemWithResponse(system,
  response, responseKets)` and made `solvePerturbativeSystem` its full-
  response wrapper; response size validation and shared radii/charge
  pipeline.
- CLI perturbative path: `--response-svm` / job key `response_svm` calls
  `selectResponseSvm` per trap and solves via the selected response;
  perturbative CSV now 27 columns with `response_svm` status and
  `response_svm_kets`; record adds `response_svm=on|off` plus
  `response_svm_status`, `response_svm_kets`, `response_svm_candidates`
  for selected runs.
- Tests: TestCli adds a `--response-svm` SU4 perturbative run (E2
  -0.970023 MeV, status/kets columns and record fields) and updates all
  P6c-3 CSV size/header checks to 27 columns; TestResponseSvm checks
  `solvePerturbativeSystemWithResponse` selected E2/radii equal the full
  driver.
- Docs: README, solver.md (P8b-2 section/module/where/decision),
  testing.md, open-items (O24, R49), worklog, plan.
- Gates on final tree: default CTest 33/33 (75.95 s), GCC/OpenMP-off
  build + TestResponseSvm/TestCli/TestPpiH0 pass, clang-format and
  git diff --check clean. Committed on request after the split.

# 2026-12-19: P8b-1 response-state SVM offline (R48)

- New `cpp/inc/gausscode/ResponseSvm.h`, `cpp/src/ResponseSvm.cpp`:
  `responseCandidatesFromBlocks` (orthonormal candidates from block-0
  reference complement and L=2 retained blocks, optional reference-sector
  exclusion) and `selectResponseSvm` (Hylleraas functional F=-s^T A^{-1}s,
  dynamic Cholesky solve, exact rank-one gain formula checked against
  direct minimization at each accept, deterministic greedy nested
  selection, zero-gain/pivot/status handling, full responder comparison).
- `TestResponseSvm` (33rd default test, ~0.9 s): triton spin-local P6
  tensor benchmark, 87 candidates; 5-ket selection E2 -0.461647408 equals
  direct `perturbSecondOrder` and sums to -E2; unbudgeted 28-ket selection
  reproduces full driver E2Iter -1.132973563; block-0 exclusion check.
- Docs: README, solver.md (P8b-1 section/module/where/decision),
  testing.md (TestResponseSvm, 33 tests/timing), open-items (O24, R48),
  worklog, plan.
- Gates on final tree: default CTest 33/33 (76.55 s; TestResponseSvm
  ~0.9 s pass), GCC/OpenMP-off build + TestResponseSvm/TestSvm/TestCli
  pass, clang-format and git diff --check clean. Committed on request
  after the split.

# 2026-12-19: P8a-3 spin-local/explicit SVM and trapped native families (R47)

- `Svm::explicitReferenceSvm` for A=3,4 spin-local X/R reference sectors:
  full accepted-basis block evaluation via `explicitSectorStates`, greedy
  strictly-lowering acceptance, status/checkpoint/restart; CLI `svm`
  supports spin-local fixtures via `trialShapes` candidate batches and
  writes the v4 sector line plus `generator_family=trial`/`sector=` record.
- `BasisGen` additions: `clusterBasis` (A=5 diag(B_alpha,h/K) with x4
  directions), `clusterPairSources` (local shift / separable spectator
  Schur), `alphaSubset` (greedy variational alpha selection over h
  samples), `clusterCore` (compact alpha pool + trap widths + selection),
  `a6Basis` (A=6 [42] trap seeds, alpha-core/relative-width cluster
  products, four compact correlated families), all SPD-checked.
- CLI `basis` supports n-alpha/a6 with `--alpha-shapes`, `--core-shapes`,
  `--relative-widths`, positive `--traps`, writing `alpha_shapes`/
  `alpha_widths`/`alpha_directions`; A=5 uses compact A=5, A=6 uses
  `clusterCore` + `a6Basis`.
- Tests: TestBasisGen cluster/pair-source/alphaSubset/clusterCore/a6
  counts/SPD + n-alpha/a6 fixture checks (~0.8 s); TestSvm explicit
  spin-local SVM matches `explicitSectorStates` and spin-local CLI `svm`
  lowers energy with sector/generator record (~0.8 s).
- Docs: README, solver.md (P8a-3 section/module/where rows/decision),
  testing.md, open-items (O24 active, R47), worklog, plan.
- Gates on final tree: default CTest 32/32 (75.18 s; TestBasisGen
  ~0.8 s, TestSvm ~0.8 s pass), GCC/OpenMP-off build +
  TestBasisGen/TestSvm/TestCli pass, clang-format and git diff --check
  clean. Committed on request after the split.

# 2026-12-19: P8a-2 reference-state SVM and candidate rows (R46)

- New `cpp/inc/gausscode/Svm.h`, `cpp/src/Svm.cpp`:
  - `spatialCandidateRows`/`concatBasis`: extract overlap/Hamiltonian/self
    rows of candidate shapes against accepted shapes from the spatial union
    kernel (optional SU(4) force.terms via `multiForceMatrices`; NN tables
    rejected until a later split); tested equal to full
    `spatialMatrices`/`spatialOperators` to 0.0.
  - `referenceSvm`: exact extended generalized-eigenvalue scoring against
    the retained orthonormal map, residual/dependency rejection, greedy
    batch acceptance with full-space energy recheck, `spanChanges`
    diagnostic when the relative overlap cutoff rotates an earlier retained
    subspace, rejected-candidate rescoring, stagnation/budget/converged
    statuses, and deterministic checkpoint/restart (widths, directions,
    seed, batch count, energy, counts).
- CLI `gausscode svm <deuteron|triton|alpha> --basis FILE --out FILE
  [--shapes N] [--batch B] [--seed N] [--tolerance T] [--max-batches N]
  [--checkpoint PATH] [--resume] [--record PATH]`: native compact candidate
  batches beyond the initial fixture, accepted schema-v4 fixture with
  `generator=native-svm-v1`, optional SVM run record. Spin-local/explicit
  and cluster remain P8a-3.
- `TestSvm` (32nd default test, ~1.3 s): candidate rows vs full union;
  A=3 (9+3) SVM equals full direct solve -8.152347 MeV/rank 8; A=4
  cutoff-changing shape 12 triggers full-energy rejection (2 accepted,
  Converged, own-basis match); partial budget/dependency/stagnation;
  checkpoint/restart parity and deterministic repeat; SU(4) 3NF term SVM
  matches direct -8.671565 MeV; CLI basis->svm fixture/record/checkpoint.
- Docs: README, solver.md (P8a-2 section, module/where rows, decision),
  testing.md (TestSvm, 32 tests/timing), open-items (O24 active, R46),
  worklog, plan.
- Gates on final tree: default CTest 32/32 (76.82 s; TestSvm 1.26 s,
  TestBasisGen 0.14 s, TestCli pass), GCC/OpenMP-off build +
  TestSvm/TestBasisGen/TestCli pass, clang-format and git diff --check
  clean. Committed on request after the split.

# 2026-12-19: P8a-1 native basis generation (R45)

- New `cpp/inc/gausscode/BasisGen.h`, `cpp/src/BasisGen.cpp`:
  deterministic native generator with splitmix64/Halton streams (documented
  as reproducible native, not NumPy/SciPy bit copies).
  - `seedFrequency(A, ell, force, pc)`: bounded golden-section minima on the
    legacy log grid, exact A=2-4 / documented A=5 estimates; 12 legacy
    reference values match to worst relative 2.37e-7.
  - `compactBasis(A, count, seed, force, pc)`: prescribed reference/
    isotropic and eight pair-deformation seeds plus pair-weight/compact
    families (A=2..6); returns actual emitted length (prescribed seeds always
    emitted even for smaller requests) and nested extension; SPD-checked.
  - `trialShapes(A, force, count, seed, pc)`: spin-local A=3,4 X/R
    reference/isotropic/pair-deformed/Halton families, exact count, SPD.
- `Fixture` v4 optional `generator`, `generator_family`, `generator_seed`,
  `generator_requested`; `Gausscode.cpp` `basis` subcommand writes fixture
  v4 files with those fields and normal solve records copy generator
  provenance. Usage updated; A=5,6 cluster generation deferred to P8a-3.
- `TestBasisGen` (31st default test, ~0.14 s): reference values, SPD/
  determinism/nested extension, CLI fixture write/read + solve parity +
  record provenance, invalid option exits; CMake registration.
- Docs: README, solver.md (P8a-1 section, module/pipeline/where rows),
  testing.md (TestBasisGen, 31 tests/timing), open-items (O24 active, R45),
  worklog, plan.
- Gates on final tree: default CTest 31/31 (76.24 s), TestBasisGen
  0.14 s, TestCli/TestJobFile/TestEftOperators/TestPpiH0 pass,
  GCC/OpenMP-off build + TestBasisGen/TestCli pass, clang-format and
  git diff --check clean. Committed on request after the split.

# 2026-12-19: Audit R41-R43 fixes (R44)

- Audit of cf2654f..556749d (R41 P6c-2a, R42 P6c-2b, R43 P6c-3): no high
  findings. Fixed medium findings:
  - Documentation drift: solver.md P6c-2a section/validation bullet,
    testing.md TestOperatorInventory bullet and decision 16 now describe
    the R42 PPI-inspired driver path; decision 15 now reports the R42
    weak-perturbativity numbers (|E2| ~ 0.2|E0|, radius ~0.8); missing
    decision 17 (P6c-2b) restored; docs housekeeping (Next: P8, dates).
  - Run-record provenance: `OperatorInventory::inventoryTableManifest`
    (sorted `label:sha256` entries, deterministic content fallback) and
    `inventoryTableHash`; perturbative records now include
    `inventory_tables=...` and `inventory_tables_sha256=...`, so table
    content changes alter the record.
  - SourceTerm basis hashes: `PerturbativeSector` now computes
    `basisFingerprint` on the physical B/R^2 bases, tags the retained maps
    (`referenceStates.map`, L=2 maps) with those hashes, and uses them for
    pair/tensor SourceTerms; TestPerturbation/TestTaylor updated the same
    way and TestPerturbativeLevels uses the map hash for the insertion
    term. Contract now matches the operators actually built.
  - OPE Central table: `eftOpeChannelBlocks` skips analytically zero
    off-diagonal l channels for `Central` (no quadrature noise in SD/DS);
    `TestEftOperators` writes and reads a Central table and checks the
    nonzero D3D1 block; TestCli central table workaround remains valid.
  - P6c-2b L=2 validation: TestPpiH0 now checks an independent
    `Projector::directElement` reference for the A=4 3NF L=2 matrix
    (rel 3.3e-16), pins max|M| 3.35e-2 and generalized eigenvalue
    -0.7995796, and checks A=4 4NF L=2 zero (s=0) vs nonzero L=0.
  - Perturbative memory preflight: new `estimatePerturbativeMemory`
    covers the L=0 explicit matrices, all allowed rank-2 L=2 channel
    blocks and many-body term blocks; the CLI uses it for perturbative
    runs; TestPerturbativeLevels checks it exceeds the basis baseline and
    grows with terms.
- Low cleanups: valid L=2 sector and source-relative `--nn-table` path in
  TestCli error checks; inventory labels restricted against whitespace /
  separators; unused variable removed.
- Docs: solver.md, testing.md, README, open-items (R44), worklog.
- Gates on final tree: default CTest 30/30 (87.19 s
  concurrent with GCC build; TestCli/TestEftOperators/TestPerturbation/
  TestTaylor/TestPerturbativeLevels/TestOperatorInventory/TestPpiH0
  pass), heavy 141.63 s, legacy 23/23 (42.39 s), check_examples OK
  (53.18 s), GCC/OpenMP-off build + those 7 tests pass, clang-format
  and git diff --check clean. Committed on request.

# 2026-12-19: P6c-3 perturbative CLI, inventory file, CSV and run record (R43)

- `OperatorInventory.h/.cpp`: added `OrderingSummary`/`orderingSummary`
  (prescription, iterated, w1, w2, fourNf, iteration; `str()` is the
  canonical semicolon record, `compact()` the no-space token-safe form
  for the run record) and `readOperatorInventory(path)` for
  `gausscode operator inventory v1` text files (header, one
  `prescription = su4-study|ppi-inspired` line, `term` key=value lines
  with label/kind/channel/order/placement/fitted/strength/range_fm/
  kappa_fm2/regulator/source/shifts/table; table paths resolve relative
  to the inventory directory and load through `readNNTable`; duplicate
  fields, unknown keys and malformed values throw; ordering defaults and
  validation run on read).
- `Csv.h/.cpp`: `PerturbativeRow`, `perturbativeCsvHeader()` and
  `writePerturbativeLevels()` (25 CRLF columns: system, channel, h0_mev,
  index, shapes, reference_rank, total_rank, response_dimension, e0_mev,
  e1_mev, e2_direct_mev, e2_iter_mev, e2_mev, cumulative_mev,
  matter_radius_fm, delta_matter_radius_fm, point_proton_radius_fm,
  delta_point_proton_radius_fm, charge_radius_fm,
  delta_charge_radius_fm, has_w2, w2_deferred_terms, prescription,
  four_nf, iteration; optional proton/charge fields empty when unset).
- CLI `app/Gausscode.cpp`: `--inventory FILE` and job key `inventory`
  select the explicit-sector perturbation driver for triton/alpha
  (requires an L=0 sector from `--sector` or fixture, levels=1,
  spin-local fixture; rejects `--nn-table` and Lanczos; SU4 fixture force
  must match the inventory; PPI uses the fixture range plus its terms in
  a zero-strength spin-local basis force and takes the NN H0 from the
  separable inventory). Each trap builds and solves
  `buildPerturbativeSystem`/`solvePerturbativeSystem`. Added
  `--pt-solver dense|cg`, `--pt-cg-tol`, `--pt-cg-max-iterations` and
  job keys `pt_solver`, `pt_cg_tol`, `pt_cg_max_iterations`; the driver
  overlap tolerance feeds `ptOptions.overlapTolerance`. The record adds
  `mode=perturbative`, `inventory_sha256`, `prescription`, `iterated`,
  `w1`, `w2`, `4nf`, `iteration`, `ordering=<compact canonical record>`,
  `pt_solver`, `pt_cg_tol`, `pt_cg_max_iterations`; normal runs keep
  their record format and the 16-column CSV.
- Tests: `TestCli` P6c-3 block (temporary explicit fixtures, analytic
  unit NN tables and inventory files in a PID-suffixed temp directory
  removed afterwards): SU4-study inventory through a job file
  (`pt_solver=cg`, `pt_cg_tol=1e-11`, `pt_cg_max_iterations=200`)
  reproduces triton (-5.137711/3.577105/-0.970023 MeV and radii) and
  alpha (-16.611703/7.177907/-2.150025 MeV and radii) pins with all 25
  columns and ordering record fields (including `ordering=`); explicit
  W2 placement of `c2s` gives `W1+W2`, `has_w2=true`,
  `e2=e2_direct+e2_iter`, `w2=c2s(NLO)`; PPI-inspired inventory
  (separable H0 -17/-9 MeV, 3NF -5 MeV, iterated 4NF, W1 OPE + contacts
  + singlet shift; fixture spin-local strength ignored) reproduces the
  R42 triton pins (-1.498567/5.599964/-1.606509 MeV, r_m 1.86052
  +0.019945, r_pp 1.93765 +0.025285, r_ch 2.06483 +0.023727 fm) and
  record (`iterated=3nf(LO),4nf(NLO),nn-lo-singlet(LO),
  nn-lo-triplet(LO)`, `4nf=H0`, six W1 terms); error exits cover
  non-L=0/missing sectors, wrong system, levels > 1, `--nn-table` with
  `--inventory`, malformed inventory text and duplicate term fields.
  `TestOperatorInventory` checks `orderingSummary` fields and
  `compact()`. TestCli ~9.5 s in default CTest (P6c-3 cases ~2 s).
- Docs: README (P6c-3 perturbative runs, inventory format, CSV/record,
  job keys, timings ~60 s), solver.md (P6c-3 section, validation bullet,
  module/pipeline/where rows, decision 18), testing.md (TestCli P6c-3
  coverage, timings), open-items (O22 done, O33/O36 updates, R43),
  worklog, plan. Theory note unchanged (label check OK).
- Gates on final tree: default CTest 30/30 (57.54 s; TestCli 9.48 s,
  TestPerturbativeLevels 4.38 s, TestOperatorInventory 0.98 s, TestPpiH0
  1.89 s), heavy 103.35 s, legacy 23/23 (34.65 s), check_examples OK
  (42.67 s), GCC/OpenMP-off build + TestCli/TestOperatorInventory/
  TestPpiH0/TestPerturbativeLevels/TestTaylor pass, clang-format clean,
  git diff --check clean, label check OK. Committed on request.

# 2026-12-19: P6c-2b PPI-inspired H0 and tensor width fix (R42)

- New `ExplicitMomentum::momentumExplicitQuadraticPairOperator`: L=2
  diagonal explicit-sector matrix elements of l=0 (S-wave) momentum-table
  blocks. The quadratic partial-Fourier pair kernel is averaged over the
  two momentum directions analytically: quadratic-in-w averages in terms
  of scaled i_0, i_0', i_0'' and the w^2 Wick cross term
  -4 Cov (u_i^T w^2 u_j) (tr(w^2)/3 times i_0 and i_0'); A=2 L=2 vanishes;
  l>0 rejected.
- New `ExplicitSpin`: `SeparablePairForce {singletMev, singletRangeFm,
  tripletMev, tripletRangeFm}`, `explicitSectorHamiltonian` and an
  `explicitSectorStates` overload: analytic separable singlet (P^01) and
  triplet (P^10) Gaussian pair projectors (kappa = 4 (R/R_sep)^2) for
  L=0 and L=2, plus scalar separable 2..4-body projectors from
  `force.terms` (L=0 via Projector.h reducedElement, L=2 via the subset
  formula [eq:quadratic-pair-element]; zero for body rank = A with
  traceless w). `explicitSectorStates` now includes force.terms.
- `PerturbativeSector`: `PerturbativeSectorSpec::separableH0` optional;
  reference and L=2 channel H0 built with the separable force and
  force.terms. `TestPpiH0` (30th default test, 1.58 s): momentum-table
  L=0/L=2 kernels match analytic separable matrices for independent
  singlet/triplet strengths and ranges (L0 8e-16, L2 7e-10 on
  glTailGrid(64,32,8); A=4 L2 2e-10; A=2 zero; l>0 rejected); equal
  singlet/triplet (SU(4)) limits vs solveNucleus: triton -6.654347842
  (+3NF -7.130167537), alpha -21.848213356 (+3NF -23.793359005); 3NF L2
  zero for A=3 and generalized eigenvalues [-0.80, 0] for A=4.
- `OperatorInventory::sectorSpecFromInventory`: PPI-inspired accepted
  (zero-strength spin-local basis-scale force required; NNSinglet/NNTriplet
  strengths/ranges -> separableH0; Scalar3NF/Model4NF H0 entries matched
  against spec.force.terms by body rank 3/4, kappa, strength, order+1;
  FittedShift of NNSinglet/NNTriplet -> W1/W2 pair group on the shift's
  unit separable table; perturbative model 4NF, many-body shifts and 3P0
  still rejected). PPI driver rows: triton E0 -1.498567, E1 5.599964, E2
  -1.606509 MeV, r_m 1.86052 (+0.019945), r_pp 1.93765 (+0.025285), r_ch
  2.06483 (+0.023727) fm; alpha E0 -12.178106, E1 10.873217, E2 -3.353718
  MeV, r_m 1.96591 (+0.027699), r_ch 2.11881 (+0.025701) fm.
- Tensor width-convention fix (found while validating the L=2 kernels):
  `PerturbativeSector`, `TestTaylor` and `TestPerturbation` (E1 path and
  4-shape test) built the tensor transition kernels with the
  dimensionless X/R bases instead of physical B/R^2, giving wrong tensor
  E2 (E1 and radii unchanged). Corrected numbers: R39/R40 table E2 triton
  SU4 -54.735776 -> -0.970023, spin-local -1.196266, alpha SU4 -2.150025,
  spin-local -2.726461; TestPerturbation E1 path E2 -18.069435 ->
  -0.321656 (split central -0.012454, OPE tensor -0.320989, SD -0.000112,
  cross 0.011900), width discriminator -18.498880 vs -0.321656; 4-shape
  alpha E2 -0.840815; TestTaylor E2 -0.321656, radius 0.5 M 16 error
  7.0e-10, psi1 diff 6.1e-16; weak rows E(1) vs E0+E1+E2 0.12-0.60 keV;
  E(x) series settles out to radius 0.8. Note label
  [eq:quadratic-pair-element] + paragraph (25 pages).
- Docs: solver.md (P6c-2b section, validation bullet, where row, decision
  17, tensor fix numbers/timings 30 tests ~65 s), testing.md, README,
  open-items (O22, O33, R42), worklog, plan.
- Gates: default CTest 30/30 (60.8 s, TestPpiH0 1.58 s,
  TestPerturbativeLevels 4.29 s), heavy 119.2 s, legacy 23/23 (35.3 s),
  check_examples OK (42.8 s), GCC/OpenMP-off build + TestPpiH0/TestTaylor/
  TestPerturbation/TestPerturbativeLevels/TestOperatorInventory pass,
  clang-format clean, git diff --check clean. Committed on request.

# 2026-12-19: P6c-2a operator inventory and ordering prescription (R41)

- New `OperatorInventory.h/.cpp` (O33 data model, plan sec. 7):
  - `OrderingPrescription {SU4Study, PPIInspired}`, `InventoryPlacement
    {H0, W1, W2}`, `InventoryKind {NNCommon, NNSinglet, NNTriplet,
    Scalar3NF, Model4NF, OPE, DerivativeContact, FittedShift}` and
    `InventoryTerm {label, kind, channel, order (0=LO, 1=NLO, 2=N2LO),
    placement (optional until ordered), fitted, strength, rangeFm,
    kappaFm2, regulator, source, shifts, table}`; the inventory is
    configured independently of the prescription.
  - `applyOrdering` fills unset placements with the plan defaults (SU4
    study: NNCommon/Scalar3NF/Model4NF -> H0, OPE/contacts/shifts -> W1
    for order <= 1 and W2 for order 2; PPI-inspired: NNSinglet/NNTriplet/
    Scalar3NF -> H0, Model4NF -> W1, OPE/contacts/shifts by order).
    `setFourBodyPlacement` moves the single model 4NF (H0 iterated,
    W1/W2 perturbative).
  - `validateInventory`: unique labels, order 0..2, placement set, finite
    strengths/range/kappa, provenance strings, kind/channel/order/
    placement rules, prescription term sets (SU4: one NNCommon, no
    singlet/triplet; PPI: one NNSinglet, one NNTriplet, one Scalar3NF, no
    NNCommon), unique (kind, channel, order) keys (double counting
    throws), at most one Scalar3NF and one Model4NF, FittedShift rules
    (existing lower-order fitted non-shift base, same channel, order >= 1,
    W1/W2, unique per (shifts, channel, order, placement)).
  - `orderingRecord`: canonical record with labels sorted per placement,
    `prescription=su4-study; iterated=nn-common(LO);
    w1=c2s(NLO),c2sd(NLO),c2t(NLO),ope-central(LO),ope-tensor(LO);
    w2=none; 4nf=none; iteration=W1-only`; `iteration=W1+W2` when W2 is
    non-empty; PPI example in solver.md.
  - C0/projector helpers: `singletTripletFromSpin`/`spinFromSingletTriplet`
    (C_0^s = C_s - 3 C_t, C_0^t = C_s + C_t; equal-strength limit = SU(4)
    common strength), `contactFromProjector`/`projectorFromContact`
    (C_0 = 4 pi (2/(pi Lambda^2))^{3/2} g = sqrt(2/pi) R^3 g, Lambda = 2/R;
    anchored to `separableTable` vs the power-2 Gaussian leg regulator to
    2.0e-16); note label `eq:projector-contact` + paragraph.
  - `sectorSpecFromInventory(inventory, spec)`: checks the SU(4)-study H0
    against `spec.force` (strength/range, spinMev = 0, no force.terms) and
    builds W1/W2 groups (one per OPE/contact/FittedShift term on its unit
    table scaled by strength); rejects PPI-inspired, separable NN kinds,
    many-body H0/4NF, 3P0 (L=1) and table-less terms with
    std::invalid_argument.
- New `TestOperatorInventory` (29th default test, ~1.5 s): conversions and
  separable-table anchor; SU(4) inventory reproduces the R39/R40 triton
  and alpha SU(4) regression rows through the driver (5 groups; equal to
  the direct two-group spec to 1e-8; pins -5.137711/3.577105/-54.735776
  and -16.611703/7.177907/-94.336840 MeV, radii); validation rejections;
  3NF/4NF H0 record + driver rejection, 4NF placement H0/W1/W2;
  FittedShift rules and W2 shift mapping; 3P0/missing-table rejections;
  explicit W2 placement (e2Direct = term E1, e2Iter loses its
  quadratic-form share); PPI ordering/record (equal singlet/triplet
  valid) and driver rejection.
- Docs: solver.md (P6c-2a section, validation bullet, module/where rows,
  decision 16, timings 29 tests ~70 s), testing.md, README, open-items
  (O22, O33, R41), worklog; note `eq:projector-contact` paragraph +
  appendix row, rebuilt (25 pages).
- Gates: default CTest 29/29 (70.7 s, TestOperatorInventory 1.05 s),
  heavy passed (122.1 s), legacy 23/23 (39.7 s), check_examples OK
  (45.3 s), GCC/OpenMP-off build + TestOperatorInventory/
  TestPerturbativeLevels/TestTaylor/TestPerturbation pass, clang-format
  clean, git diff --check clean. Changes left unstaged on HEAD cf2654f.

# 2026-12-19: Audit R38-R39 fixes (R40)

- `PerturbativeSector`: one shared set of rank-2 L=2 channel blocks for
  every W1 tensor group (previously each tensor group pushed its own 20
  blocks, so two half-strength tensor groups gave E2 -27.398680 instead
  of -54.735776 and a W2 tensor group doubled the space to 41 blocks/168
  dim). W2 tensor terms are validated and counted in the new
  `w2DeferredTerms` (system and level) without adding blocks or sources
  (no second-order direct piece; entering at third order); a pair-less W2
  still sets `hasW2` with `w2Direct = 0`. W2 pair terms unchanged.
- `Taylor`: per-coefficient settling rule `|c(M) - c(M/2)| <= max(
  tolerance * max|c|, floor)` with the floor made realistic:
  `(sqrt(M) + k + 1) eps max|f| / r^k` (GCC settled exp order 4 at
  r = 0.01 one rung earlier than clang and exposed the old plain floor
  under-covering the DFT roundoff by ~15%). `Taylor.h` guarantee corrected
  to necessary-not-sufficient with the `1 + 2z/(1 - z^2)` pole
  counterexample recorded.
- `TestTaylor`: roundoff-floor case (exp order 4, r = 0.01: settled, bars
  cover, max error 2.0e-7).
- `TestPerturbativeLevels`:
  - split tensor groups: two half-strength groups reproduce E2
    -54.735776 at 21 blocks/dim 88, cross source-split entries -13.668548
    each; W2 tensor group: w2DeferredTerms 3, blocks/dim/response
    unchanged, e2Direct 0; W2 central: e2Direct = E1 3.577105.
  - weak-W1 rows (all strengths x0.1): E1 x0.1, E2 x0.01, delta r x0.1;
    model E(1) vs E0+E1+E2: triton SU4 -5.327358 vs -5.323263 (4.1 keV),
    spin-local -5.858249 vs -5.849757 (8.5), alpha SU4 -16.837281 vs
    -16.831385 (5.9), spin-local -17.645361 vs -17.625105 (20.3 keV);
    weak Taylor scans accept radius 1.5 (M 64, errors 4.0e-13/1.8e-11).
  - trap-0 rows relabelled regression pins in docs; nested shape trend
    2..5 shapes: E0 -5.137711/-5.408707/-6.490312/-6.492309, E1
    3.577105/4.434513/5.488797/5.478279, E2 -54.735776/-57.789678/
    -52.452130/-65.251781 MeV, delta r_m 0.013336/0.203121/0.280627/
    0.284474 fm; strong Taylor max error 1.0e-12/3.6e-12.
- Docs: solver.md (P6c-1 section labels/rows/weak rows/trend/shared
  blocks/W2 deferral, decisions 14-15, timings ~63 s), testing.md,
  README, open-items (O22, O34, O36 new, R40), worklog; note
  `eq:taylor-projection` paragraph (roundoff floor, guard wording,
  reference-column model with H(x) and O(x^2) precision) rebuilt
  (24 pages).
- Gates: default CTest 28/28 (62.9 s, TestPerturbativeLevels 7.75 s,
  TestTaylor 1.07 s), heavy passed (112.2 s), legacy 23/23 (45.7 s),
  check_examples OK (50.1 s), GCC/OpenMP-off build + TestTaylor/
  TestPerturbativeLevels/TestPerturbation pass, clang-format clean,
  git diff --check clean. Changes left unstaged on HEAD 6a138ff.

# 2026-12-19: P6c-1 perturbation driver and first-order observables (R39)

- `Perturbation`: `radiusCorrection(r2, delta r2)` (= sqrt and delta r =
  delta r2/(2 r), positive mean-square radii only) and
  `firstOrderObservable(space, reference, psi1, o0Sources, o1Expectation)`
  (= <0|O1|0> + 2 Re <0|O0|psi1> with `O0|0>` built through the source
  builder; arbitrary insertions on any block).
- New `PerturbativeSector.h/.cpp`:
  - `SectorOperatorGroup {name, operatorId, pairTerms, tensorTerms}`:
    pair terms are L=0 diagonal kernels evaluated with ExplicitMomentum on
    the physical widths B/R^2 derived from the sector basis; tensor terms
    are `ExplicitTensorTerm` transitions; all terms of a group sum into
    one source name, tables are validated to share one grid.
  - `buildPerturbativeSystem(spec)`: retained space of the L=0 reference
    block plus every allowed rank-2 L=2 channel (`|2S-4| <= 2S' <= 2S+4`
    over M', c), embedded reference, full response complement, W1 sources,
    W2 direct expectation, retained rho and proton insertion matrices
    (X/R units); requires the spin-local convention force and the
    reference to be the lowest retained state.
  - `solvePerturbativeSystem`: certified `RetainedSpace` overload solve,
    `r_m = sqrt(<rho^2>/A)`, `r_pp` only for A=3 T=1/2 (and `r_pp = r_m`
    for A=4 T=0), charge radius via `oneBodyChargeRadius` with linearized
    `delta r_ch = (r_pp/r_ch) delta r_pp`; `perturbSector` = build+solve.
- New `TestPerturbativeLevels` (28th default test, 2.96 s):
  - SU4 symmetry: triton [21] degeneracy (3/2,1/2)/(1/2,3/2)
    10.353009628 MeV also in the (1/2,1/2) spectrum; alpha (2,0)/(0,2)
    spectra equal to 2.8e-9; triton -5.137711208 MeV equals the native
    SU(4) path on the physical basis.
  - Illustrative table (unfitted couplings, W1 = OPE Lambda 600 power 2 +
    contacts C2s = C2t = -0.5, C2SD = +0.3 MeV fm^5, no W2, trap 0):
    triton SU4 -5.137711/3.577105/-54.735776 MeV, r_m = r_pp 2.14446
    (+0.013336), r_ch 2.26003 (+0.012654) fm; triton spin-local
    -5.557705/3.594767/-66.002121, r_m 2.16265 (+0.011188), r_pp 2.01965
    (+0.012110), r_ch 2.14196 (+0.011418); alpha SU4
    -16.611703/7.177907/-94.336840, r_m = r_pp 2.26656 (+0.013855), r_ch
    2.40038 (+0.013083); alpha spin-local -17.138828/7.182577/-122.478984,
    r_m = r_pp 2.27867 (+0.012288), r_ch 2.41182 (+0.011609); central-
    tensor cross terms zero, split sums to E2.
  - Taylor gates on triton and alpha SU4 rows (radius 0.125, M 64, max
    error 3.7e-13/3.6e-12): E0/E1/E2, psi1 and rho/proton coefficients
    match the first-order radii; +-lambda h = 0.01 rho derivative 0.040005
    vs direct 0.040252 and proton 0.013335 vs 0.013417; pair-density
    insertion through the general path (delta O -0.008149) and O1 shift;
    basis variation 2 -> 3 shapes (E0 -5.137711 -> -6.152070, E2
    -54.735776 -> -64.166737, delta r_m 0.013336 -> 0.082558), tolerance
    1e-10 identical, response keep 21/43/87 E2
    -15.399884/-24.152010/-54.735776 MeV.
- `taylorScan` now tries radii largest-first lazily and returns at the
  first agreeing adjacent pair (same policy, fewer sample sets).
- Docs: solver.md P6c-1 section/module/whence/validation/decision 15,
  testing.md `TestPerturbativeLevels` + CTest row 28 tests (~65 s),
  README, open-items (O22, O34, R39), worklog, plan. No note change.
- Gates: default CTest 28/28 (65.0 s, TestPerturbativeLevels 2.96 s),
  heavy passed (124.9 s), legacy 23/23 (42.2 s), check_examples OK
  (46.7 s), GCC/OpenMP-off build + TestPerturbativeLevels/TestTaylor/
  TestPerturbation pass, clang-format clean, git diff --check clean.
  Changes left unstaged on HEAD cc560a5.

# 2026-12-19: Numerical Taylor expansion engine and gates (R38)

- Added `Taylor.h/.cpp`, a native port of fdv2's NTE sampling engine
  (`script/nte/samples.py`): Cauchy-circle samples `x_j = r exp(2 pi i
  j/M)`, DFT projection `c_k = (1/M) sum_j f(x_j)/x_j^k`, M ladder
  (8/16/32/64) stopping when successive rungs agree, per-coefficient error
  bars (last rung difference or eps max|f|/r^k), and `taylorScan`: at
  least two radii required; settled circles must reproduce f(0) as c_0
  (rejects circles enclosing poles that return Laurent coefficients); the
  largest radius agreeing with the next smaller one is accepted with
  cross-radius error bars; no agreeing pair throws.
- Added `Perturbation::retainedModelSample(h0, dim, reference, sources,
  directW2, complex x)`: builds the complex symmetric model H(x) of
  `lowestPerturbedEnergy`, solves with `LAPACKE_zgeev`, selects the branch
  with the largest |<0|psi>| (analytic continuation from x = 0) and
  normalizes `<0|psi(x)> = 1`; returns the energy and intermediate-
  normalized eigenvector.
- Note: paragraph `` `eq:taylor-projection` `` in "Basis and perturbation
  theory" (complex-coupling samples, spectral accuracy, radius scan,
  c_1/c_2 of E(x), first coefficient of psi(x) = psi1, bilinear observable
  form without conjugation); label index; PDF rebuilt (24 pages).
- New `TestTaylor` (27th default test, 1.18 s):
  - engine: exp(a x) and 1/(1 - x/2) coefficients to 1e-10 with rung
    error bars; pole 1/(1 - x) scan skips r = 1.5 and picks r = 0.4;
    single-rung projection unsettled; ladder/radii validation and
    no-settled-pair throw;
  - toy model: E2 -1.25, psi1 difference 2.7e-16, observable
    delta O = 2<0|O|psi1> = -1;
  - triton E1-path space (spin-local H0 + central OPE + tensor OPE + S-D
    contact): radius 0.5, M = 64, max error 7.3e-11; E0/E1/E2 =
    60.677795/3.900978/-18.069435 MeV; psi1 max difference 1.1e-15;
    rho and proton insertion coefficients match 2<0|O|psi1> (delta rho
    0.001782, delta proton 0.000552) and give first-order radii
    r_m 2.133783 -> +0.000593 fm, r_pp 2.094839 -> +0.000562 fm.
- Docs: solver.md R38 section/module/whence/validation/decision 14,
  testing.md `TestTaylor` + CTest row 27 tests (~61 s), README, open-items
  (O22, R38), worklog, plan. R37 committed first as 77e0919.
- Gates: default CTest 27/27 (61.5 s, TestTaylor 1.18 s), heavy passed
  (121.6 s), legacy 23/23 (39.5 s), check_examples OK (47.0 s),
  GCC/OpenMP-off build + TestTaylor/TestPerturbation pass, clang-format
  clean, docs/build_note.sh clean build/label check OK, git diff --check
  clean. Changes left unstaged on HEAD 77e0919.

# 2026-12-19: Audit R35–R36 follow-up (R37)

- Audit R35–R36 (commits 9108654, 69af387, read-only, probes in the
  approved temp dir removed): R35 fixes correct; R36 provider equals the
  blockMatrix construction on all nonzero channels (5.7e-14) and direct
  canonicalization (1.2e-14); no high findings; four medium: solver-
  dependent positivity check (CG accepted an excited reference with E2
  -0.5 that dense rejected), cache key ignored operator identity
  (strength 1 vs 2 same key both returned E1 36.762628), no map-operator
  basis check in the provider (basis A operator in a basis B space
  accepted, |source|^2 230.4), orientation test used a zero-coupling
  channel (M'=-3/2, c=0; 13 of 20 channels vanish); cheaper lows listed
  in O35.
- Fixed:
  - `MetricMap::basisHash` + `basisFingerprint(const Basis&)` (FNV-1a
    over particles/dim/shapes/widths/directions); set by
    `explicitSectorMap` and `explicitSectorStates`; `SourceTerm` gains
    `operatorId`, `braBasisHash`, `ketBasisHash`; `buildSources` validates
    term hashes against block maps (registered blocks require matching
    hashes; zero blocks unchecked; zeros on registered blocks rejected)
    and includes the per-term `(operatorId, braBlock, ketBlock)`
    signature in the cache key; cache requires a non-empty `operatorId`;
    changed operator gets a new entry; unbounded/single-threaded note.
  - `certifyGroundState(space, reference)`: block-wise certificate
    (reference lowest nondegenerate eigenstate of its single supporting
    block; every distinct response block's lowest eigenvalue above E0;
    O(sum rank^3) per distinct block). `perturbSecondOrder(space, ...)`
    overload runs it for CG, reports `certifiedGap`, and
    `solutionErrorBound = eta / gap` uses the certified lower bound when
    present; raw-core CG limitation documented.
  - Tests (`TestPerturbation`): orientation check on nonzero channel
    M'=-1/2, c=1 (block 7; max source 11.3 > 1e-6, provider vs
    blockMatrix diff < 1e-12); changed-operator cache miss (1 evaluation,
    2 hits, E1 doubles), empty operatorId with cache and basis-hash
    mismatch/zero hash rejected; certificate tests (gap 2 on
    diag(0,2,4), two-block gaps 1 and rejection below E0, certified
    CG/dense agreement and excited-reference rejection for both solvers);
    E1-path numbers pinned (E0 60.677795, E1 3.900978, E2 -18.069435,
    split -0.012454/-20.203287/-0.062042/2.208349, W2 1.950489, A=4
    4-shape -38.760622); width-convention discriminator (X/R widths give
    E1 39.73 vs 3.90 MeV); benchmarks use the certified overload
    (certified gap equals the dense gap for complete responses; eta bound
    with certified gap).
  - Fixed the stray "OpenMP/" token in the R36 register row; remaining
    lows filed as O35.
- Docs: solver.md P6b section (SourceTerm fields/cache key, certificate,
  certifiedGap, tests), testing.md TestPerturbation, open-items (O22,
  O35 new, R37); worklog; plan. README unchanged; no note change.
- Gates: default CTest 26/26 (57.1 s, TestPerturbation 1.88 s), heavy
  passed (127.9 s), legacy 23/23 (37.8 s), check_examples OK (46.9 s),
  GCC/OpenMP-off build + TestPerturbation/TestExplicitSector/TestBlocks
  pass, clang-format clean, git diff --check clean. Changes left
  unstaged on HEAD 69af387.

# 2026-12-19: P6b sources and conjugate-gradient solver (R36)

- `Blocks`: `transposedPrimitiveApply(op, rows, cols)` builds the reverse
  primitive action from cols unit-vector applications (used to feed a
  transition stored as L=0<-L=2 into the source builder's ket->bra
  convention).
- `Perturbation`:
  - `SourceTerm {name, braBlock, ketBlock, op}` and
    `buildSources(space, state, terms, cacheKey, cache)`: slices `state`
    (reference or psi1) per ket block, applies the Blocks-convention op
    through the metric maps (`C_bra^T op(C_ket z_ket)`), aggregates terms
    with the same name, skips vanishing ket slices, embeds into the
    enlarged space, counts provider evaluations and cache hits.
  - `SourceCache`: entries keyed by caller registry string (basis,
    state, regulator, quadrature IDs) + name, validated by an FNV-1a
    fingerprint of the state vector and space layout; mismatched key
    reuse throws.
  - `PerturbationOptions.solver {Dense, ConjugateGradient}` (cgTolerance
    1e-12, cgMaxIterations 0 = 4 mr + 32). CG applies the whitened
    operator C_Q^T A_Q C_Q through R, H0 and C_Q via an on-the-fly
    `applyAq` (dense path refactored onto the same helper, results
    unchanged), rejects p^T A' p <= 0, and reports iterations, the true
    whitened residual, `minGap` (smallest Ritz value of the final Krylov
    tridiagonal, an upper estimate of the true gap) and
    `solutionErrorBound = eta / minGap`.
  - `aggregateSourceSplit(result, groups)` group-level T_ab sums and
    `trackedBlock(space, state, blockWeight)`.
- Conventions: explicit-sector matrices use X/R widths B; momentum-space
  pair operators take physical widths B/R^2; checked that the
  normalized-primitive overlap matrices agree to <1e-12.
- `TestPerturbation` extensions (~1.9 s):
  - CG on toys (2 iterations, Ritz gap 2, iteration-cap and negative
    curvature rejection, symmetry-zero zero iterations) and on the A=3,4
    benchmarks (4 iterations, E2 matches dense, loose tolerance obeys
    the eta/gap bound, Ritz gap >= dense gap); E1 path CG 11 iterations
    (8 loose), |dE2| 5.6e-12 <= bound 1.2e-5.
  - Provider/cache: 41 evaluations (1 central + 2 x 20 tensor channels),
    3 cache hits (0 evaluations), miss on a different registry key,
    refusal of a key/state mismatch; transposed tensor provider equals
    the P6a blockMatrix transpose source (<1e-12).
  - E1 path on the triton (spin-local H0 + central OPE via
    ExplicitMomentum + tensor OPE + S-D contact): E0 60.677795, E1
    3.900978, E2 -18.069435 MeV; split central -0.012454, tensor_ope
    -20.203287, tensor_sd -0.062042, 2 x cross 2.208349 MeV;
    central-tensor cross terms zero by L selection; spectral sum =
    projected solve = separate tensor-only and combined solves; direct
    W2 expectation 1.950489 MeV (= 0.5 E1); W1 on psi1 (41 provider
    calls, central slice equals applyBlock); tracked +/-lambda state
    stays in block 0 (weight > 0.99).
  - A=4 4-shape response (dim 216, response 215): dense ~44 ms vs CG
    ~13 ms (8 iterations), E2 -38.760622 MeV.
- Docs: solver.md P6b subsection/module/whence rows/validation/decision
  13/timing; testing.md TestPerturbation + timing row (26 tests, ~57 s);
  README; open-items (O22 P6b done, O34 note, R36); worklog; plan. No
  note change (no PDF rebuild).
- Gates: default CTest 26/26 (57.0 s, TestPerturbation 1.88 s), heavy
  passed (124.2 s), legacy 23/23 (39.7 s), check_examples OK (47.9 s),
  GCC/OpenMP-off build + TestPerturbation/TestBlocks pass, clang-format
  clean, git diff --check clean. Changes left unstaged on HEAD 9108654.

# 2026-12-19: Audit R34 follow-up and perturbation theory in the note (R35)

- Audit R34 (commit de1267a, read-only): no high-severity defects; two
  medium findings fixed here:
  - Response-direction detection depended on ket normalization
    (`haveDirections` threshold vs R^T R diagonal and `canonicalize`'s
    diagonal floor): [e0, 1e-4 e1] returned 0 with `insufficientBasis`,
    and [e1, 1e-9 e2] lost the e2 direction. `perturbSecondOrder` now
    normalizes every response column to unit norm before the reduction
    and rescales x back into the input columns (E2 invariant to ket
    scaling); tests add [e0, 1e-4 e1] -> -0.5, [e1, 1e-9 e2] -> -1.5
    (coefficients -0.5/1e-9) and [1e-9 e1, 1e-9 e2] -> -1.5.
  - Hidden-transpose literals in `TestPerturbation`: the nested-spaces
    test used columns {0, e0, e1+e2} (0, 0, -1.5; the last equal to the
    full value only because v_i ~ E_i) and the near-zero-curvature test
    used {0, e0+e2}. Now nested R_k = {e1..ek} on diag(0, 2, 4, 6) with
    exact partial sums -0.5, -1.5, -5/3, and the curvature literal is
    {e1, e2}.
- Cheap lows: tautological captured/missed asserts replaced by
  captured <= source and captured-weight monotonicity over the keep
  sweep; the actual forbidden S'=1/2 source is fed to the engine in a
  two-block space (symmetry zero); the generalized entry validates
  response kets inside the retained overlap range;
  `PerturbationSource` field renamed `values`; neutral explicit-sector
  error messages; +/-lambda model wording (every W1 element not coupling
  the reference enters only at O(lambda^3) or higher); structural E1=0
  comment.
- Remaining audit lows filed as O34 (degenerate-reference treatment and
  detection, reference-basis/cutoff variation, congruence coverage,
  tracked quantum numbers, E1 != 0/W2 many-body path for P6b, h-sweep
  reporting, per-block metric map copies, dense N_Q canonicalization,
  duplicated eigen/helper code, memo length).
- Perturbation theory in the note (CG_FewBody.tex "Basis and
  perturbation theory"): expansion in lambda with intermediate
  normalization and the order recursion through k <= 2 (eq:pt-expansion,
  psi2/E3 not formed, first-order observable correction delta O),
  inhomogeneous reduced-resolvent/spectral form and signs
  (eq:pt-spectral), Galerkin/Hylleraas minimum and truncated-response
  statement (eq:pt-hylleraas), the general operator-inventory/
  order-counting rule (iterating a first-order perturbation twice gives
  only part of the second order), reference-residual wording; labels
  cited from Perturbation.h/.cpp, label index; PDF rebuilt (24 pages).
- Docs: solver.md P6a section (labels, scaling invariance, order limit,
  degeneracy assumption, precise +/-lambda wording, test bullets, R35
  validation bullet); testing.md TestPerturbation; open-items (O22, O34,
  R35); worklog; plan.
- Gates: default CTest 26/26 (56.5 s, TestPerturbation 1.04 s), heavy
  passed (117.0 s), legacy 23/23 (36.9 s), check_examples OK (46.7 s),
  GCC/OpenMP-off build + TestPerturbation/TestExplicitSector pass,
  clang-format clean, docs/build_note.sh clean build/label check OK,
  git diff --check clean. Changes left unstaged on HEAD de1267a.

# 2026-12-18: P6a perturbation-theory core (R34)

- Added `Perturbation.h/.cpp` (P6a, plan sec. 8, audit finding 5):
  - `RetainedBlock`/`RetainedSpace`/`directSumRetained`,
    `retainedEigenSystem`, `generalizedLowestEigenvalue` and the
    orthonormal core `perturbSecondOrder(h0, dim, reference, sources,
    response, responseKets, directW2, options)`.
  - Finite problem H0 + lambda W1 + lambda^2 W2 with E0 = <0|H0|0>,
    E1 = sum_k <0|W_k|0>, direct W2 term and iterated term reported
    separately (hasW2 false = iteration of W1), cumulative energies,
    psi1 = Q R x and reference subtraction d^T x.
  - Response reduction of plan sec. 8 P6a (d, w_k, r, N_Q, s_k, A_Q);
    dependent N_Q directions dropped via `canonicalize`; dense
    eigen-solve of C_Q^T A_Q C_Q with negative and near-zero curvature
    rejected; diagnostics: reference residual/stationarity, whitened
    solve residual, min gap, sourceNorm2, capturedNorm2 = ||C_Q^T s||^2,
    missedNorm2, symmetryZero vs insufficientBasis, source split
    T_ab = s_a^T x_b with reciprocity.
  - `perturbSecondOrderGeneralized` congruence entry (overlap + primitive
    operators/reference/response, retained-metric normalization check);
    `lowestPerturbedEnergy` same-space model H(lambda) with reference
    couplings at +/-lambda (response-response blocks enter at
    O(lambda^3)) and optional tracked eigenvector.
  - `ExplicitSpin::explicitSectorStates` plus shared primitive H0 builder
    `buildExplicitSpinPrimitive` with `solveExplicitSpinSector` (solver
    numbers unchanged): retained map, H0 and eigenpairs for explicit
    L=0/L=2 sectors; zero-strength range-1 force gives trapped kinetic
    H0, the spin-local force gives the interacting H0 in all sectors.
- New `TestPerturbation` (26th default CTest, 1.21 s):
  - four plan vectors in orthonormal coordinates: E2 -1.25 (iterated
    -1.5, W2 0.25), missing excitation -0.25, signed interference
    -0.125/-1.125 with symmetric source-split cross terms, plus
    congruence-transformed versions (3x3 for vector 1, 2x2 for vector 4);
  - nonstationary reference: residual 0.2 flagged (default throws),
    re-solved union space gives E1 -0.196116, E2 -0.471433 MeV;
  - finite-difference sweep of the full toy H0 + h W1 + h^2 W2
    (best |E2 err| 6.3e-11); response edge cases (ground state in R,
    dependent/unnormalized kets, reference subtraction, empty response
    symmetry zero vs insufficient basis, nested-space monotonicity);
    curvature and input rejection;
  - analytic A=2 3S1-3D1 DWave two-state problem: gap 108.440600 MeV,
    E2 -15.460626 MeV (closed form -w^2/gap, FD -15.460406);
  - A=3,4 explicit-sector benchmark with the analytic P5 tensor
    (reference L=0 sector + allowed L=2 channels, S'=3/2 triton and
    S'=2 alpha; dim 88/108): trap-only H0 reproduces triton E0 72.888030
    MeV/E2 -17.611780 MeV and alpha 106.196515/-31.907528 MeV with
    spectral sum = projected solve and +/-lambda model errors
    1.8e-3/4.6e-4 (triton) and 5.0e-3/1.2e-3 (alpha), 4x scaling,
    tracked overlap > 0.9998; truncated responses monotone with missed
    source weight; forbidden S'=1/2,0 sources <1e-12; spin-local H0 gives
    triton 60.677795/-18.056981 MeV and alpha 81.975689/-42.352588 MeV.
- `explicitTensorApply` ket-size error message now includes got/expected
  sizes.
- Docs: note labels `eq:response-reduction`, `eq:response-solve`,
  `eq:pt-finite-difference` (and `eq:cg-perturbation` now code-cited,
  removed from the `build_note.sh` note-only allowlist and codestyle
  list), label index; solver.md P6a subsection/module rows/whence row/
  validation/decision 12/CTest count and time; testing.md
  `TestPerturbation` + CTest row 26 tests; README; open-items (O22
  active with P6a, O33 filed as the P6c operator-inventory/ordering
  gate, R34); PDF rebuilt (23 pages). Decisions: P6 split into P6a
  (this core, done), P6b (source providers/CG/caching/instrumentation)
  and P6c (physics exit/observables/CLI, O33 gate); O21 left as is.
- Gates: default CTest 26/26 (59.2 s, TestPerturbation 1.21 s), heavy
  passed (110.5 s), legacy 23/23 (32.0 s), check_examples OK (44.0 s),
  GCC/OpenMP-off build + TestPerturbation/TestExplicitSector/
  TestExplicitTensor pass, clang-format clean, docs/build_note.sh clean
  build/label check OK, git diff --check clean. Changes left unstaged.

# 2026-12-18: Audit R28–R32 high/medium fixes (R33)

- High findings:
  - `EftContactCoefficients::cp0MevFm4` renamed `cp0MevFm5` with the
    two-momentum-power unit comment (MeV fm^5; table block MeV fm^3);
    references in `EftOperators.cpp`/`TestEftOperators` updated.
  - `NNTable` schema: writer and reader now validate pair antisymmetry
    parity for generic blocks, adjoint Hermiticity (`SD`/`DS` and generic
    `pw` partners), symmetric diagonal and scalar blocks, duplicates and
    negative l. `TestMomentum` adds writer/reader rejections for parity
    violations, non-symmetric/non-Hermitian blocks, negative l and
    duplicate blocks (reader duplicate via a rehashed duplicated body).
- Medium findings:
  - `ExplicitPairTerm` and `ExplicitTensorTerm` gain a trailing
    `const NNTable *table` grid source; `momentumExplicitPairOperator`
    and `buildExplicitTensorKernel` validate it against the passed table
    grid. `ExplicitTensorKernel` stores basis widths/ket directions and
    `explicitTensorPrimitive` validates basis data and orbital-array size
    (tests for null/mismatched grid, changed same-shape widths/directions
    and truncated orbital arrays).
  - Direct-diagonalization check and docs now state explicitly that
    `directLowest` diagonalizes only the coupled L=0/L=2 off-diagonal
    block; the L=2 diagonal block of W_T is not built and first enters at
    O(lambda^3). The lambda^2 scaling check is therefore of the
    second-order off-diagonal coupling, not full H0+lambda W_T.
  - Reference coverage: `TestExplicitTensor` adds an independent
    single-sphere angular coefficient reference for P/F/G channels with
    t=1 and c=0..4 (3P0, 3P2-3F2, 3D3-3G3, 3F2; worst 1.5e-15) and an A=4
    position-space separable reference on selected q/k (1.6e-11).
    `TestSpinTensor` adds S^2/T^2 diagonal and S_z/T_z checks on all-M
    bases and alpha pair-summed singlet annihilation.
- Low findings filed as O32 in `docs/open-items.md`.
- Gates: default CTest 25/25 (56.3 s), heavy passed (118.3 s), legacy
  23/23 (22.5 s), check_examples OK (42.8 s), GCC/OpenMP-off build +
  TestExplicitTensor/TestSpinTensor/TestMomentum/TestNNProducer/
  TestEftOperators pass, clang-format clean, docs/build_note.sh clean
  build/label check OK (note source unchanged), git diff --check clean.
  Changes left unstaged.

# 2026-12-18: P5-3b spin rank-2 / S-D L=0<->L=2 transitions (R32)

- New `ExplicitTensor.h/.cpp` (`ExplicitTensorTerm {block, lp, l, s, j, t,
  strength}`, `ExplicitTensorKernel`, `buildExplicitTensorKernel`,
  `explicitTensorPrimitive`, `explicitTensorApply`,
  `explicitTensorTransition`). Arbitrary s=1 pair channels with the
  triangle/parity rules (3S1-3D1, P waves, 3D2/3D3/3G3, t=0/1);
  s=0 and scalar l=lp=0 terms vanish.
- Derivation: quadratic ket source `Q_{u,w}` Fourier transform is
  `-w : (B^{-1}u . K)^2 G~_B`; spectator elimination gives the density
  `-2 w^c : (alpha_b p' + alpha_k p)^2` times the scalar spectral
  Gaussian, with `w = B^{-1}u = (w_s, w_0)`, `N = C' + C`,
  `alpha_b = -w_s^T N^{-1} b'`, `alpha_k = w_0 - w_s^T N^{-1} b`.
  Tracing the Y-coupled spin-angular kernel against `S_c` (spin norm
  `Tr S_c^2 = 15/(32 pi)`) and expanding the Gaussian factor reduces the
  pair-angle integrals to single-sphere Gaunt projections and scalar
  spectral angular factors `4 pi i_L(c p'p)` (L <= max(lp,l)+2). All
  orbital factors are independent of total S, M_S, M_T and of the real
  solid-harmonic component; `T_{cc'}` is diagonal (`5.98e-17` off-diagonal
  in the A=3 diagnostic). The five real components give equal orbital
  kernels; real primitive blocks phase the c=2,4 (yz,xy) components by i
  so every transition matrix is real, with unchanged L=2 overlap/H0 maps.
- Tests: new `TestExplicitTensor` (25th default CTest, ~1.7 s):
  - validation, zero kernels, empty terms;
  - A=2 reduction to `pairOrbitalOperators` for the SD block: rel
    9.96e-16 with exact factor `-CG(2 0 1 1|1 1) = -1/sqrt(10)` for the
    product M_S=1 state with the m_l=0 ket component (primitive l=2
    Fourier phase -1); other harmonics and DS alone vanish; component
    diagnostic off-diagonal 3.5e-16;
  - A=3 all-M invariants: all five component norms equal/nonzero,
    summed strength independent of M_S and M_T (1e-15/2e-15);
  - independent position-space separable 3S1-3D1 reference (equal
    Gaussian widths, SD+DS, explicit spin-angular norm) evaluated by
    product Gauss-Hermite quadrature in the pair/spectator role
    covariance: A=2 worst 5.5e-14, A=3 worst 1.97e-11 over all 6x3
    permutation/pair combinations;
  - explicit (A!)^2 two-sided permutation sum for A=3 equals the
    one-sided pair-summed primitive (rel 0.0 against the coordinate
    reference, production vs coordinate 2e-11);
  - Blocks adapter: `C^T M C` rel 4.5e-13, reverse adjoint via
    `transposeBlock` agrees for components 0 and 2;
  - selection rules: 1S0 s=0 and 3S1 scalar l=l'=0 kernels zero
    (<=3e-31), 3P0/3P1/3D3-3G3 nonzero;
  - physics exit (analytic power-2 Lambda=600 MeV OPE tensor + S-D
    contact, trapped kinetic H0 with trap 20 MeV): triton E0 72.888030
    MeV, E2 -17.611780 MeV; alpha E0 106.196515 MeV, E2 -31.907528 MeV;
    forbidden triton S'=1/2 and alpha S'=0 E2 contributions ~1e-35/1e-33;
    direct diagonalization of the coupled L=0/L=2 matrix at lambda
    0.02/0.01 gives E2 errors 1.35e-3/3.38e-4 (triton) and
    3.52e-3/8.81e-4 (alpha), 4x reduction with lambda (lambda^2
    scaling); MMWLY N2LO producer smoke E2 -0.688318 MeV (triton) and
    -1.510190 MeV (alpha).
- Docs: note labels `eq:tensor-transition`, `eq:tensor-source` in
  `sec:ope-contacts`, label index; solver.md (P5-3b subsection, module
  row, validation bullets, CTest 25/25), testing.md (`TestExplicitTensor`,
  CTest row 25 tests), README (P5-3b paragraph), open-items (O21, O31
  closed, R32), worklog; PDF rebuilt (23 pages).
- Gates: default CTest 25/25 (55.6 s), heavy passed (117.8 s), legacy
  23/23 (25.2 s), check_examples OK (49.5 s), GCC/OpenMP-off build +
  TestExplicitTensor/TestSpinTensor/TestEftOperators pass, clang-format
  clean, docs/build_note.sh label check OK, git diff --check clean.
  R31 committed as 83191cb; R32 changes left unstaged.

# 2026-12-18: P5-3a spin rank-2 pair tensors and all-M spin-isospin spaces (R31)

- Spin-isospin spaces at arbitrary magnetic labels: `spinIsospinSpace(A,
  twoS, twoT, twoMS, twoMT)` overload (default highest weight kept;
  `twoMS`/`twoMT` fields; invalid M rejected).
- Pair spin rank-2 tensor ([eq:pair-tensor]): `SpinIsospinSpace::
  pairSpinTensor(pair, a, b)` = (s_i^a s_j^b + s_i^b s_j^a)/2,
  `pairTensor(pair, c)` = sum_ab w^c_ab T^{ab} with the solid-harmonic
  weights (five real components), `pairScalar(pair)` = s_i.s_j =
  sum_a T^{aa}; `applyPairTensor`/`applyPairSpinTensor`/`applyPairScalar`
  actions on word vectors; cross-sector `spinIsospinPairTensor(bra, ket,
  pair, c)`; Hermitian complex matrices in the real product basis.
  `buildExplicitSectorMatrices` gains a (particles, basis, twoS, twoT,
  orbitalL, twoMS, twoMT) overload.
- Exact identities derived with MMA (fixed isospin-exchange bug in the
  script; exact A=3) and cross-checked in numpy: sum_c S_c^2 =
  (25/(32 pi)) P^{s=1}_{pair}, s_i.s_j = P^{s=1} - 3/4, S_c annihilates
  the pair singlet; sum_c Z_c(n) S_c = (5/(8 pi))(3 s_i.n s_j.n - s_i.s_j);
  per-pair strength sum_{c,M'_S} ||...||^2 = 25/(64 pi) for triton
  S'=3/2 and alpha S'=2, zero in the other channels (rank-2 spin tensor,
  triangle rule: triton S'=1/2 forbidden, alpha S'=0,1 forbidden), M_S-
  and M_T-independent, equal for all pairs; the pair-summed internal
  tensor sum_k S_c^{kj} P^{t=0}_{kj} annihilates the SU(4)-singlet
  ground state.
- Tests: `TestSpinTensor` (new, ~0.7 s; 24th default test): all-M
  spaces (dims, orthonormal bases, invalid M); pair tensor identities
  (Hermiticity/symmetry/scalar/singlet 1e-16, all-M sum rule 1e-16);
  cross-sector Hermiticity and same-space consistency; exact pair
  strengths; all-M L=0/L=2 sector matrices equal the highest-weight ones
  to 3e-15.
- Docs: note `eq:pair-tensor` (in `sec:ope-contacts`), label index;
  solver.md (P5-3a bullets, test 24/24, validation bullet, module-test
  row), testing.md (`TestSpinTensor`, CTest row 24 tests), open-items
  (O21, O31, R31), worklog; PDF rebuilt.
- Validation: default CTest 24/24, heavy, legacy 23/23, check_examples,
  clang-format, GCC/OpenMP-off build + TestSpinTensor, docs/build_note.sh,
  git diff --check. Changes left unstaged.

# 2026-12-18: P4a-4 channel-complete NN tables (R30)

- NNTable schema (backward compatible): generic partial-wave blocks
  `pw:<lp>,<l>,<s>,<j>,<t>` in `NNTable::pw` (`PWBlock {lp,l,s,j,t,
  values}`), optional `channels` manifest line, `NNTable::findBlock`
  (named members first, nullptr when absent); reader validates the
  generic quantum numbers, triangle rules and duplicates; writer
  validates ranges.
- ExportNN: job key `channels=` (wave labels or `@gen(jmax,lmax)`),
  default {1S0, 3S1-3D1} byte-identical to the committed tables; coupled
  channels write four component blocks, generic tokens `pw:...`; the
  manifest gains a `channels` line for non-default sets; `--eval` prints
  token/value lines for all blocks.
- EftOperators: `eftOpeChannelBlocks` general static-OPE projection
  (coupled spin-angular harmonics to l=8 via an associated Legendre
  recurrence for l>=3, tensor partner l+-2 attached automatically, 2x2
  blocks with smaller l first, one shared quadrature pass over all
  blocks, OpenMP grid loop). Found and fixed a P5-1 part-split bug:
  `Central` had d3d1 = 0 (the l=2 central diagonal is nonzero, the c_2
  projection) and `Tensor` subtracted the l=0 singlet from the D3D1
  block instead of the central D3D1 part (so Both != Central + Tensor).
  Now Central is the full (q^2/3) sigma.sigma part (closed form for l=0
  diagonals) and Tensor = Both - Central block by block; `eftOpeTable`
  is a wrapper over the general function for the standard channels. The
  corrected tensor D3D1 block shifts the A=2 deuteron mixing-angle
  printout (1.088 -> 1.232 rad).
- Fixture: committed `cpp/tests/fixtures/nn/ope_600_all.txt` (fdv2 ppi
  family order 1 with all contacts zeroed via `*_paras=0`, gaussian4,
  Lambda 600 MeV, 9 channels: 1S0, 3S1-3D1, 1P1, 3P0, 3P1, 3P2-3F2, 1D2,
  3D2, 3D3-3G3; 18 blocks; 190 KB). The MMWLY/PPI families only carry
  OPE at LO in 1S0/3S1-3D1/3P0, so the OPE-only all-channel producer
  reference uses the `ppi` family skeleton at order 1.
- Tests: `TestEftOperators` (part split 7e-15; central D3D1/singlet vs
  independent 1D quadrature 7e-12; extra channels 13 blocks: Hermiticity
  1e-14, symmetry 6e-15, split 2e-14, j-independent central diagonals
  2e-14, 1P1 central ratio 8e-13, s=0 tensor exactly zero, nonzero
  tensor diagonals 3D2/3D3/3P1/3P0 and coupled blocks 3P2-3F2/3D3-3G3,
  angular convergence 1.1e-5 / 2.0e-8; committed 18-block comparison
  worst 2.3e-7, set by the producer projection); `TestNNProducer`
  (committed all-channel Hermiticity 0, regeneration difference 0,
  fresh power-2 9-channel OPE vs analytic worst 1.4e-8, withheld 3D2
  point 2.0e-3); `TestMomentum` (generic block round trip, findBlock,
  malformed/duplicate rejections). Note: the 3P0 OPE tensor diagonal is
  nonzero ({1 1 0; 1 1 2} 6j = 1/3), so it is checked as nonzero.
- Docs: note label `eq:ope-partial-waves` in `sec:ope-contacts`, generic
  blocks/channels sentence in `sec:momentum-pair`, label index; solver.md,
  testing.md, README, open-items (O21, O31, R30), worklog; PDF rebuilt.
- Validation: default CTest 23/23, heavy, legacy 23/23, check_examples,
  clang-format, GCC/OpenMP-off build + tests, docs/build_note.sh, git
  diff --check. Changes left unstaged.

# 2026-12-18: P5-2 explicit-sector L=0 momentum pair operators (R29)

- Added `ExplicitMomentum.h/.cpp` (P5-2) for the many-body L=0 matrix
  elements of momentum-space pair operators in the explicit A=2..4 (S,T)
  sectors:
  - `ExplicitPairTerm {block, l, s, t, strength}`: pair-summed term
    `(2l+1) K^{(l)} V_block P^s_k P^t_k`; l=0 for the S-wave blocks
    (1S0 with (0,1), 3S1 with (1,0)); l>0 only for spin-independent
    central blocks (the local-Gaussian l-sum reference).
  - `momentumExplicitPairOperator`: `(dim*shapes)^2` primitive matrix in
    the `ExplicitSectorMatrices` layout, normalized-primitive convention,
    `(1/A!) sum_q sum_k K^{(0)} (B_i, O_q B_j O_q^T; k) *
    (P^s_k sgn(q) U_q)`, symmetric output; `explicitPairApply` provides
    the plan sec. 2 `PrimitiveApply` adapter for the Blocks API.
  - Note labels `eq:sector-momentum` (one-sided permutation sum and the
    l-th spectral kernel) and `eq:singlet-pair-weights` (SU(4)-singlet
    pair weights and rank selection rules).
- Exact identities derived with MMA (exact rational arithmetic, script
  `p52_identities.wls` kept in the approved temp dir, not in the repo;
  cross-checked in numpy): on the SU(4)-singlet internal state every
  pair has `<P01> = <P10> = 1/2`, `<P00> = <P11> = 0`,
  `<sigma.sigma> = <tau.tau> = -1`, and per permutation
  `sgn(q) <v|U_q P^st_k|v> = 1/2` for (s,t) = (0,1),(1,0). Hence the
  S-wave operator on the singlet is `1/2 C[1S0] + 1/2 C[3S1]` (C = the
  SU(4) l=0 contraction); equal blocks recover the SU(4) result (the
  SU(4) path keeps the 3S1 block as the common-strength representative,
  now documented in the note and solver.md; no CLI change).
  Selection rules in total L=0: 3P0 (rank 1x1) and the tensor/S-D
  blocks (rank 2x2) have zero diagonal; a naive l=2 contraction of D3D1
  is nonzero and wrong (the 3D1 projector's orbital-scalar piece cancels
  against the 3D2/3D3 blocks of the complete tensor) -> P5-3 heads-up
  recorded as O31.
- A=2 normalization: 4 pi norm(B',B) = N_B' N_B exactly (normalized
  primitive amplitude F_B/u_{B,0} = (pi/2)^{1/4}), so the explicit A=2
  operator equals `pairOrbitalOperators().potential` for l=0 states
  (ratio 1).
- Tests: `TestExplicitMomentum` (new, ~2 s): validation; A=2 reduction
  1.5e-15/1.2e-15; singlet projection 5e-15..2e-14 with nonzero
  singlet-partner weights 0.10 (triton) / 0.056 (alpha); equal-strength
  SU(4) reduction 1e-14; local-Gaussian position-space reference
  (lmax=8) identity 1.1e-15 and sigma.sigma 2.0e-15; one-sided vs
  explicit (A!)^2 two-sided sum 1.4e-15/1.3e-14; Blocks adapter C^T M C
  2.6e-10 (scale 6); SU(4)-path singlet-band energies identical to 1e-9
  and spin-local momentum-path energies identical to 1e-8 (A=3,4;
  h0=0,5; rank 8/8); smoke: `mmwly_600_lo` S-wave-only deuteron
  1S0 +0.1246 / 3S1 +0.2101 MeV (unbound without the 3S1-3D1 tensor),
  triton +0.8617, alpha +1.2270 MeV; analytic power-2 OPE triton
  +0.9866, alpha +1.4888 MeV (repulsive).
- Docs: note new subsection `sec:sector-momentum` (Eqs.
  `eq:sector-momentum`, `eq:singlet-pair-weights`), SU(4)-adapter
  convention sentence in `sec:momentum-pair`, `sec:ope-contacts` intro,
  `Basis and perturbation theory` sentence, label index; solver.md
  (P5-2 section, module row, test 23/23, validation bullet), testing.md
  (`TestExplicitMomentum`, CTest row 23 tests), README NN paragraph,
  open-items (O21, O31, R29), worklog; PDF rebuilt.
- Producer provenance refresh: fdv2 advanced during the session
  (fdv2@43505aa6+dirty, headers=836ff520...), so `TestNNProducer`'s
  provenance equality failed while all blocks still matched. The four
  committed `mmwly_600` tables were regenerated with `ExportNN`; only the
  `producer` manifest line changed (bodies byte-identical).
- Validation: default CTest 23/23, heavy, legacy 23/23, check_examples,
  clang-format, GCC/OpenMP-off build + TestExplicitMomentum, docs
  label check, git diff --check. Changes left unstaged.

# 2026-12-18: P5-1 pair-level EFT operators and producer conversion fix (R28)

- Added `EftOperators.h/.cpp` (P5-1) in the NNTable Y-projected
  convention:
  - `EftRegulator {lambdaMev, power=2, hbarC}`: separable leg regulator
    `f(p) = exp(-(p/Lambda)^power)`, power 2 (standard Gaussian) default,
    power 4 matches fdv2 gaussian4; `eftRegulatorFactor`.
  - `eftContactTable`: 1S0 `C2s(p'^2+p^2)`, 3S1 `C2t(p'^2+p^2)`, 3P0
    `CP0 p'p`, SD `-C2SD p^2`, DS `-C2SD p'^2` (Lyu signs; note identity
    `C_SD^note = -C2SD` documented beside `[eq:derivative-contacts]` and
    `[eq:sd-separable]`), times `f(p')f(p)`; blocks 1S0, 3S1, 3P0, SD,
    DS, zero D3D1.
  - `eftOpeTable`: static OPE (`[eq:ope-momentum]`) Y-projected to
    1S0, 3S1, SD, DS, D3D1 (`EftOpePart` Both/Central/Tensor) by direct
    angular quadrature (GL in cos(theta) and relative angle, trapezoid in
    the relative azimuth); the singlet/central block is the closed form
    `+|pref| 2 pi f f [2 - mu^2/(2p'p) ln(...)]`.
  - `NNTable` manifest gains optional `lambda_reg` (MeV, backward
    compatible I/O).
- Producer conversion bug found and fixed: comparing the analytic OPE
  with the committed fdv2 OPE-only table showed the producer tables were
  small by `(2 pi)^3/(hbar c)^3 = 30975.6056`. Derivation: fdv2's
  partial-wave kernels carry the LS-convention factor `m_N/(2 pi)^3`
  relative to the `<r|p>=e^{i p r}` plane-wave kernel; the gausscode
  table uses `<r|p>=(2 pi)^{-3/2} e^{i p r}` and MeV fm^3, so
  `V_Y = (hbar c)^3/m_N V_nn2b` (was `(2 pi)^3/m_N` in
  `[eq:nn2b-adapter]`/`ExportNN`). Verified physically: the committed
  `mmwly_600_lo` table only binds the deuteron after the rescaling
  (-2.2325 MeV in a Gaussian 3S1-3D1 basis; raw gives no bound state).
  `ExportNN` conv updated; the four committed `mmwly_600` tables
  regenerated (all blocks scaled by 30975.6056 to 3.5e-16 relative; p/w
  and regulator unchanged); signed SD reference now -6.91155215
  (transposed -4.32683399, DS adjoint identical) at p'=1.948,
  p=2.669 fm^-1; note, solver/testing docs and the pionlessQ conversion
  check (`conv = (hbar c)^3/m_N`, LO 1S0 57278.5, 3S1 90009.1) updated.
- Tests: `TestEftOperators` (new, ~6 s): regulator factor, exact contact
  blocks, closed-form 1S0 OPE exact and central/tensor split (tensor
  1S0 and 3S1-3S1 diagonal zero, SD/D3D1 nonzero), Hermiticity,
  angular convergence (order 8 vs 16 1.8e-6, 16 vs 20 3.5e-9), committed
  OPE-only power-4 table (rel 5e-9..3e-8), MMWLY LO deuteron binding
  -2.2325 MeV, A=2 1S0/3P0 contact levels, 3S1-3D1 mixing angle
  `tan(theta)=c_D/c_S` with derivative slope check, signed two-state
  PT2 interference (audit finding 1: -1.125/-0.125 MeV), table round
  trip with 3P0 and lambda_reg. `TestNNProducer` adds the P5-1
  power-2 OPE comparison against a fresh `gaussian_power=2` OPE-only
  producer table (rel 4e-12..2e-9) and the corrected conversion.
- Docs: note `sec:ope-contacts` intro (pair-level kernels implemented),
  identity beside `[eq:derivative-contacts]`/`[eq:sd-separable]`, label
  index rows, `[eq:nn2b-adapter]` corrected; build_note allowlist now
  four note-only labels; solver/testing/README/codestyle/open-items
  updated; PDF rebuilt (21 pages).
- Validation: default CTest 22/22, heavy, legacy 23/23, check_examples
  OK, GCC/OpenMP-off build + new tests, clang-format, docs/build_note.sh
  label check, git diff --check. Changes left unstaged.

# 2026-12-18: Audit R20–R25 follow-up — low findings (R27)

- Test coverage: `TestOrbital` Gauss-Hermite quadrature check now also
  covers `quadraticLineRho`; `TestExplicitSector` adds the kappa > 0
  pair-local transition against the explicit 6x6 double sum (1.1e-15)
  and rejects zero `pairDirection`; `TestCluster` checks `ketEntryCount`
  for tau-invariant and non-invariant overrides.
- Validation: `explicitOrbitalTransition` requires a finite nonzero
  `pairDirection` when kappa > 0; `solveExplicitSpinSector` rejects
  non-finite strength/spin/range; L=2 widths are checked symmetric
  positive definite (finite entries, symmetry, leading principal
  minors).
- Fixture schema: `sector` line now requires the v4 header (v3 rejects
  it) and duplicate `sector` lines are rejected.
- Provenance: run record gains `sector=L,twoS,twoJ,twoT,parity` when a
  sector is selected; `ketEntryCount` and `estimateMemory` accept the
  ket weight override (A=6 non-tau-invariant override keeps all A!
  permutations).
- Docs: `docs/solver.md` test count corrected to 21/21; `testing.md`
  updated for the new checks.
- Validation: default CTest, heavy, legacy suite, check_examples, GCC/
  OpenMP-off build, clang-format, docs/build_note.sh and git diff --check.

# 2026-12-18: Audit R20–R25 follow-up — medium finding (R26)

- Corrected the `ExplicitSpin` point-proton insertion: the product basis
  of `Sector.h` has bit 0 = +1/2 = proton and bit 1 = neutron, so the
  old comment ("isospin bit 1 is proton") was wrong. The T=1/2 sector is
  fixed at the highest weight M_T = +1/2 (two protons, one neutron); its
  bit-1 (neutron) projector equals the physical-triton (M_T = -1/2,
  Z = 1) proton projector by charge symmetry. The insertion is now built
  only for A=3, T=1/2 (`twoT == 1`).
- `ExplicitLevel::pointProtonRadiusFm` is now optional and set only for
  physical isospin content: triton T=1/2 from the explicit insertion and
  alpha T=0 from the matter radius (r_pp = r_m by isospin symmetry).
  Other test sectors (triton T=3/2, alpha T=2) no longer report a
  spurious zero proton radius or a meaningless charge radius; their CSV
  proton/charge columns stay empty.
- `TestExplicitSector` now asserts L=2 radii (triton T=1/2 proton/charge
  radii present, finite, and different from r_m; alpha T=0 r_pp = r_m;
  T=3/2 and T=2 sectors have no proton/charge radius).
- Validation: targeted CTests TestExplicitSector/TestCluster/TestCli/
  TestJobFile pass; clang-format clean; git diff --check clean.
- Low audit findings (test gaps, stale doc count, fixture schema, record
  provenance, input validation) follow in the next commit (R27).

# 2026-12-18: P4b-4 A=5,6 cluster sector resolution and explicit weights (R25)

- Added `Cluster.h/.cpp`: explicit cluster spin-isospin states of the
  alpha-core sectors — SU(4)-singlet core on particles 0..3 times a
  valence nucleon (A=5, internal [2111] = SU(4) 4, (S,T)=(1/2,1/2), 4
  components) or an antisymmetric valence pair (A=6, internal [2211] =
  SU(4) 6-plet, (S,T)=(1,0),(0,1), 6 components), bit-word amplitudes
  as in SpinIsospinSpace; `clusterPermutationOverlap`;
  `explicitClusterWeights` (w_p = sgn(p) <chi|U_p|chi>/A!);
  `clusterSectorPartners` / `isClusterSector`.
- Verified identities: explicit weights equal the [41] weights divided
  by 4 (A=5) and the [42] pair-incidence weights divided by 9 (A=6);
  sgn(p)<chi|U_p|chi> class values 1 / -1/4 (A=5) and 1 / -1/4 / +1/6
  by valence-pair overlap (A=6); sum of weights 0 (fully symmetric
  Gaussian Pauli-null); cross-component overlaps vanish; all SU(4)
  components give identical weights; valence-exchange weights invariant
  (A=6 ket reduction stays valid; non-invariant override falls back to
  full lists).
- Plumbing: optional weight override in `ketLists`/`ketBuffers`/
  `spatialMatrices` and `solveNalpha`/`solveA6` (plain SU(4) pair forces
  only); kernel slots with explicit weights equal the SU(4) slots /
  (4 or 9) for separable and local forces (A=5 L=0/L=1, A=6 L=0);
  `solveNalpha` S/P and `solveA6` spectra with explicit weights match the
  defaults on truncated generated fixtures (`nalpha_reduced`,
  `a6_free`).
- CLI/fixture: `--sector` and v4 `sector` lines for n-alpha and a6
  validate the cluster partners, select S/P by L, reject invalid
  partners and `--channel` conflicts, and label rows with sectorLabel;
  default outputs are unchanged.
- Parked in open items: O30 A=5,6 generic/SU(4)-breaking forces (LO
  spin-local sigma.sigma, L.S/tensor, partial-wave NN2b) for n-alpha and
  A=6; dropped from P4b-4 scope by the user.
- Docs: note paragraph with `eq:cluster-internal`, `eq:cluster-weights`
  and label-index rows; solver.md, testing.md, README, open-items
  (O20 done, O30 open, R25), worklog; PDF rebuilt.
- Tests: `TestCluster` (~1.2 s) covers states, weights, partners,
  kernel proportionality, spectrum parity and CLI labels. Validation:
  default CTest 21/21 (47.6 s), heavy 4/4 (146 s), legacy 23/23 (28.4 s),
  check_examples OK (79 s), clang-format clean, GCC/OpenMP-off build and
  TestCluster pass, docs/build_note.sh OK (21 pages), git diff --check
  clean. Committed as R25.

# 2026-12-18: P4b-3 L=2 orbital sectors and rectangular transitions (R24)

- Added `Orbital.h/.cpp`: Gaussian Wick moments of quadratic global-vector
  primitives `g_{B,u,w} = Q_{u,w} G_B` with the five real orthonormal L=2
  harmonics and the identity weight, quadratic overlap/kinetic (integration
  by parts)/rho/one-body insertion factors, scalar-quadratic transition
  kernel, pair-local shifted inverse (`kappa = 4` in X/R units) and unit
  normalization `<Y_20^2> = 15 q^2/(4 pi)`.
- Extended `ExplicitSpin`: `buildExplicitSectorMatrices(..., orbitalL)`
  with L=0 scalar and L=2 quadratic sectors (rotated global vectors
  `u -> O u` under the signed permutation sum, per-shape unit norm),
  `explicitSectorMap`, and `explicitOrbitalTransition` for the rectangular
  L=0 <-> L=2 block (`L1 L2 exp(-kappa (n^T X)^2/2)` insertion) consumed
  through `Blocks`; L=2 sector matrices are exactly J-independent because
  the spin-local LO force is a product of orbital and spin scalars.
- Fixture v4: L=2 sector uses `directions` as global vectors and rejects
  zero rows; CLI `--sector 2,3,1,1,1` works for the triton (A=3) and alpha.
- Tests: `TestOrbital` (isotropic HO identities, five-component rotational
  covariance, w=I reduction 9ab+6c^2, independent Gauss-Hermite quadrature,
  transition tracelessness/factorization, shifted inverse); extended
  `TestExplicitSector` (triton L=2 S=3/2 T=1/2 spin-local 8.822148251 MeV,
  alpha L=2 S=2 T=0 1.069620723 MeV, J-independence, SU(4) degeneracy,
  S=3/2 central reduction, antisymmetrized ranks: triton 2/1/1/0, alpha
  (0,0)=2 (2,0)=1 (0,2)=1 (1,0)=1 (0,1)=1 (1,1)=2 and 0 for [211]-only
  sectors, symmetric combination null, one-sided vs explicit 6x6 double
  sum 8.3e-16, Blocks reverse adjoint, L=2 fixture/CLI).
- Note: new subsection "Quadratic global-vector primitives (L=2)"
  (`eq:quadratic-primitive`, `eq:wick-moment`, `eq:quadratic-ops`,
  `eq:quadratic-cross`), label index and implementation paragraphs;
  solver/testing/README/open-items (R24, O20 progress) updated; PDF
  rebuilt (20 pages). Remaining P4b: P4b-4 A=5,6 sector resolution.
- Validation: default CTest 20/20 passed (48.9 s), heavy label 4/4
  passed (133.7 s), legacy suite 23/23 passed (42.4 s),
  check_examples.py OK (reference rows unchanged), GCC/OpenMP-off build
  and TestOrbital/TestExplicitSector pass, clang-format dry-run clean,
  `docs/build_note.sh` label check OK (PDF 20 pages), `git diff --check`
  clean. Changes left unstaged.

# 2026-12-18: P4b-3 fixture/CLI explicit L=0 sector support (R23)

- Extended `ExplicitSpin` with the triton proton insertion and point-proton
  radius, and added `solveExplicitSector` returning `LevelRow`s (matter,
  point-proton and charge radii) for A=3,4 L=0 spin-local sectors.
  Triton/alpha energies and point-proton radii match the legacy
  spin-local solver (triton -6.147937769 MeV, ppr 1.787929692 fm; alpha
  -18.991055161 MeV, ppr 2.012839331 fm).
- Added optional fixture schema v4 `sector L twoS twoJ twoT parity` line
  (v3 remains accepted) and native CLI `--sector` / job key `sector`
  dispatch; explicit sector mode requires spin-local Gaussian force, dense
  solver, and currently rejects L=2 with a clear message.
- `TestExplicitSector` now also tests v4 fixture parsing and CLI dispatch;
  docs/solver.md, testing.md, README and open-items R23 updated.
- Validation: default CTest 19/19 passed (44.2 s), clang-format clean,
  `git diff --check` clean; remaining P4b-3: explicit L=2 orbital sectors
  and cross-basis orbital transitions; then P4b-4 A=5,6. Changes left
  unstaged.

# 2026-12-18: P4b-3 partial explicit A=3,4 L=0 sectors and cross blocks (R22)

- Added `ExplicitSpin.h/.cpp`: explicit A=3,4 L=0 spin-isospin sector
  matrices in arbitrary total S,T bases using `SpinIsospinSpace`
  permutation matrices and pair projectors. The spatial Gaussian factors
  are the legacy pair/spin-local kernels; `solveExplicitSpinSector`
  canonicalizes and solves with spin-local interactions. Energies match
  the legacy spin-local solver exactly for the triton S=1/2,T=1/2
  (-6.147937769 MeV) and alpha S=0,T=0 (-18.991055161 MeV) test bases;
  S=3/2,T=1/2 and S=2,T=0 matrices are finite and symmetric.
- Added cross-sector spin-isospin blocks (`spinIsospinOverlap`,
  `spinIsospinPairProjector`, `spinIsospinPermutation`): same-space
  blocks match stored projectors/permutations and different total-S
  spaces are orthogonal.
- `TestExplicitSector` registered; default CTest 19/19 passed (41.1 s);
  clang-format clean; GCC/OpenMP-off build clean and GCC TestExplicitSector
  passes. Remaining P4b-3 work: explicit L=2 orbital sectors for
  triton/alpha, cross-basis orbital transitions, fixture/CLI v4; then
  P4b-4 A=5,6. Changes left unstaged.

# 2026-12-18: P4b-2 A=2 radial orbital Gaussians and D/P-wave blocks (R21)

- Added `DWave.h/.cpp`: A=2 radial momentum-space orbital Gaussians
  \(u_{B,l}(p)=N_{B,l}p^l e^{-p^2/B}\) for l=0,1,2, with analytic
  overlap/kinetic/trap Gaussian moments (`radialOverlap`,
  `radialKinetic`, `radialTrap`) and NN contractions on the table grid
  (`pairOrbitalOperators`, `solvePairOrbital`). Channels: 1S0 (s1s0),
  3S1-3D1 (s3s1/sd/ds/d3d1) and 3P0 control (p30).
- Added optional `3P0` block to `NNTable` text I/O (`writeNNTable`/
  `readNNTable`); existing table bodies remain unchanged when absent.
- Tests: `TestDWave` verifies radial integrals against quadrature,
  S-wave Energies match the P4a deuteron solver (7.724701470 MeV), the
  manufactured and committed `mmwly_600` N2LO 3S1-3D1 matrices are
  symmetric with finite mixed solves, and the 3P0 control changes the
  l=1 energy with a p30 round trip. `TestSector` adds the fully
  antisymmetric A=3,4 pair-weight check showing the 3P0 (s=1,t=1)
  weight vanishes for a symmetric spatial L=0 state.
- Docs/note: new `sec:radial-orbital` equations
  [eq:radial-orbital], [eq:radial-block], label index entries,
  `solver.md`/`testing.md` updates (18 default CTest tests), open-items
  R20/R21 and O20 progress, PDF rebuilt (19 pages).
- Validation: default CTest 18/18 passed (47.5 s), clang-format dry-run
  clean, GCC/OpenMP-off build clean and GCC-built TestDWave/TestSector
  pass, `docs/build_note.sh` label check OK, `git diff --check` clean.
  Remaining P4b work: P4b-3 A=3,4 explicit sectors and fixture/CLI,
  P4b-4 A=5,6 resolution/SU(4) preservation. Changes left unstaged.

# 2026-12-18: P4b-1 angular, sector and rectangular-block primitives (R20)

- Added `Angular.h/.cpp`: `PairChannel {l,s,j,t}` validation and
  spectroscopic labels (`1S0`, `3S1`, `3D1`, `3P0`), orbital parity,
  Clebsch-Gordan coefficients with doubled angular momenta, and a direct
  CG-sum recoupling coefficient with explicit Condon-Shortley phases.
- Added `Sector.h/.cpp`: `Sector {A,L,twoS,twoJ,twoT,parity}` validation
  and labels; `SpinIsospinSpace` explicit highest-weight product bases
  for A=2..4 (A=2 S=1/T=0 dim 1; A=3 S=1/2,T=1/2 dim 4; A=4 S=0,T=0 dim
  4; A=4 S=2,T=0 dim 2), orthonormal product states, pair projectors from
  pair exchange and signed permutation matrices.
- Added `Blocks.h/.cpp`: rectangular `BlockMatrix`,
  `blockMatrix(B,K,O) = C_B^T M C_K`, `applyBlock`, `applyBlockMatrix`,
  and `transposeBlock` for reverse adjoint; no square primitive
  allocation and explicit size validation.
- Tests/CMake: `TestAngular`, `TestSector`, `TestBlocks` registered with
  the default CTest set. Validation: default CTest 17/17 passed (42.7 s),
  clang-format dry-run clean, GCC/OpenMP-off build clean and GCC-built
  TestAngular/TestSector/TestBlocks pass; no existing replay/reference
  behavior changed. Remaining P4b work:
  P4b-2 D-wave orbital factors and A=2 deuteron, P4b-3 A=3,4 explicit
  sectors/cross-basis transitions and fixture/CLI support, P4b-4 A=5,6
  sector resolution/SU(4) preservation.

# 2026-12-18: Audit follow-up on R16–R18 (R19)

- P4a normalization: added an independent analytic conversion check in
  `TestNNProducer` using fdv2's `pionlessQ` family with
  `regulator=none` (exact LO constants and NLO c + d(p'^2+p^2) with
  momenta in MeV). `ExportNN` must satisfy
  `V_Y = (2 pi)^3/m_N V_nn2b`; both LO and NLO checks pass at relative
  error 0 (LO 1S0 1.84914962, 3S1 2.90580655; NLO relative errors
  0.00e+00 / 0.00e+00).
- NN table robustness: `parseTableNumber` rejects non-finite numbers;
  `readNNTable`/`writeNNTable`/`interpolateTable` reject non-finite grid,
  block and query values; `contractPairTerms` now keeps nonzero-weight
  terms aligned with `weighted` (fixes latent zero-weight indexing bug);
  removed unused `dets` computation in `momentumSpinLocalPotential`.
- Build/test gates: CMake custom commands for `TestPhysConstFdv2` and
  `ExportNN` now depend on the public headers (and fdv2 headers for
  `ExportNN`); `TestNNProducer` fails on producer provenance mismatch
  instead of printing a note, uses PID-unique temp files, and tracks
  parsed values; `TestMomentum` adds A=4–6 separable pair contractions,
  A=4 spin-local vs SU(4) equal/split checks (energies 5.763421426 and
  12.730436611 MeV match exactly), non-finite table rejection
  and interpolation checks.
- Cleanup: removed the trailing space in the `regulator` table header and
  regenerated the four committed NN tables (body blocks/hashes unchanged);
  fixed comment details (`J^T J = I_d`, absent-block wording, jobSource
  wording, leg-factor ownership); updated `docs/codestyle.md` label-check
  snippet and note-only allowlist handling in `docs/build_note.sh`, memo
  policy exemption for legacy docs, `legacy/README.md` in-tree install
  note and explicit missing-kernel error, and restored chronological
  R16/R17/R18 register order.
- Validation: default CTest 14/14 (45.2 s), heavy label 4/4 (121.8 s),
  TestMomentum (4.7 s) and TestNNProducer pass; legacy Python suite
  23/23 (34.1 s); GCC/OpenMP-off build clean and GCC-built TestMomentum /
  TestNNProducer pass; clang-format dry-run clean; `docs/build_note.sh`
  label check OK (PDF restored unchanged); `git diff --check` clean on
  changed files. Changes left unstaged.

# 2026-12-18: Inline-comment pass on native C++ sources

- Added algorithm-level inline comments across the production C++ sources
  (`cpp/src/*.cpp`, `cpp/inc/gausscode/*.h`, `cpp/app/Gausscode.cpp`,
  `cpp/tools/ExportNN.cpp`): file purposes/callers, formulas with
  `CG_FewBody [eq:...]` labels, loop/storage/index invariants, units, error
  paths, OpenMP sharing, LAPACK/LDL^T fast paths, many-body subset algebra
  and P4a spectral/table conventions. Sparse files filled first (Csv,
  Hash, Interaction, PhysConst, Geometry, Internal, Kernel, MetricMap,
  Fixture, JobFile, Gausscode, ExportNN); Solver, SpinLocal, Projector,
  MultiForce, Memory, Symmetry and Momentum received per-function and
  per-block comments. Tests are unchanged for now (production-only scope).
- Added an “Inline comments (C++)” expectation to `docs/codestyle.md` so
  new production code keeps the standard.
- Comment-only diff verified (no code-token changes; one existing comment
  gained “(c = C z)”), clang-format dry-run clean on all `cpp/` files,
  native build clean, default CTest 14/14 passed (41 s), and
  `docs/build_note.sh` label check OK. Changes left unstaged.

# 2026-12-18: Repository split and C++-first docs (R18)

- Split the frozen Python reference from the new C++ dev tree: moved
  `fewbody_cg/`, `tests/`, `scripts/`, `pyproject.toml` under `legacy/`
  (`legacy/fewbody_cg`, `legacy/tests`, `legacy/scripts`,
  `legacy/pyproject.toml`) and the old Python solver memo to
  `legacy/docs/solver.md`; added `legacy/README.md` and
  `legacy/docs/testing.md`. `examples/` stays at the repository root as
  shared reference data (produced by the legacy CLI, checked by both
  suites).
- Headers renamed `cpp/include/` -> `cpp/inc/` with the fdv2 `inc/`
  convention (`cpp/inc/gausscode/` keeps the include prefix and avoids
  collisions with fdv2's `JobFile.h`/`PhysConst.h` in `ExportNN` and
  `TestPhysConstFdv2`); CMake/test/tool include paths and comments
  updated.
- Shared Gaussian kernel moved to `cpp/src/GaussianKernel.cpp`;
  `legacy/fewbody_cg/backend.py` resolves it in-tree from
  `../../cpp/src/GaussianKernel.cpp` (legacy is in-tree reference only;
  `pyproject.toml` no longer lists `kernels.cpp` package data). The new
  core build no longer references any file inside `legacy/fewbody_cg/`.
- Legacy fixture bridge kept explicit: CMake `ExportFixtures` /
  `ExportHeavyFixtures` invoke `legacy/scripts/export_basis.py`
  (optional Python3/NumPy/SciPy/threadpoolctl check; native build/tests
  without generated fixtures still work). `check_examples.py` now reads
  root `examples/` (`ROOT.parent / "examples"`); CLI/Fixture comments and
  `TestCli`/replay test comments point to `legacy/scripts` and
  `legacy/tests`. `AGENTS.md` and `examples/README.md` updated for the
  new layout and frozen-legacy rule.
- Documentation rewritten C++-first: new root `README.md` (build/options,
  CLI, fixtures, job files/constants, NN tables, legacy pointer, layout,
  docs index); `docs/README.md` index; new native `docs/solver.md`
  (module map incl. `cpp/inc/gausscode/`, pipeline, data formats,
  validation, performance, change map, decisions); `docs/testing.md`
  native CTest inventory + reference/legacy sections; `docs/kernels.md`
  paths and both callers; `docs/codestyle.md` paths, label-scan dirs and
  gates; theory-note appendix path/label index updated and rebuilt
  (19 pages). Added `docs/build_note.sh`: label cross-check over `cpp`,
  `legacy/fewbody_cg`, `legacy/tests` (fails on dangling `[eq:...]`,
  reports 8 note-only future-phase labels), compiles the note twice in a
  temporary directory, rejects undefined refs/LaTeX errors, updates
  `docs/CG_FewBody.pdf`; no LaTeX intermediates in the tree.
- New docs cross-check: local Markdown links all resolve. Path sweep:
  no stale `cpp/include`, `fewbody_cg/kernels.cpp`, root `scripts/`/
  `tests/` references in current code/docs outside historical archive/
  worklog/R-entries/BAK file.
- Validation: native default CTest 14/14 passed (62.8 s, second run
  while legacy checks ran concurrently), heavy label 4/4 passed
  (158.1 s), rebuilt `TestCli` 18.1 s; legacy Python suite 23/23 passed
  from `legacy/` (29.3 s alone; 48.8 s alongside CTest);
  `legacy/scripts/check_examples.py` OK with max |dE| 0.00e+00,
  max |dr| 0.00e+00 (77.8–95.1 s under concurrent load); GCC/OpenMP-off
  build (`g++-mp-15`, fdv2 dir set) compiled `gausscode`/`ExportNN`/tests
  clean (only ignored `#pragma omp` warnings), GCC `TestMomentum` and
  `TestNNProducer` pass; clang-format dry-run clean on all `cpp/`
  sources after reformatting the lengthened CLI usage string;
  `docs/build_note.sh` label check OK and PDF 19 pages. Changes left
  unstaged; commit boundaries if requested: (1) repository separation,
  (2) documentation rewrite.

# 2026-12-18: P4a generic NN partial-wave adapter and fdv2/nn2b producer (O19 resolved, R17)

- P4a-1 `Momentum.h/.cpp`: `RadialGrid`/`glTailGrid(n, nTail,
  lambda)` (Gauss-Legendre on [0, lambda] plus tangent tail),
  `modifiedSphericalBessel`/`scaledModifiedSphericalBessel` (series for
  x < 1 or x <= l+3 with exp(-|x|) scaling, closed forms + recurrence
  above; parity and zero limits), `angularFactor` (Y-projected
  4 pi i_l(c p' p)), `pairSpectralKernel` in normalized (spin-local)
  and unnormalized (SU(4)) conventions from the pair-frame blocks of
  Q B^-1 Q^T (`N = C' + C`, `a = a' - b'^T N^-1 b'`, `b = a - b^T N^-1
  b`, `c = 2 b'^T N^-1 b`), `spectralKernelValue` (overflow-safe scaled
  form), `NNTable`, `separableTable`, `localGaussianTable` (all l blocks),
  `writeNNTable`/`readNNTable` (schema `gausscode-nn-table v1`, header
  manifest, body SHA-256; `strtod` parsing so subnormal tails load),
  `interpolateTable` (bilinear, range-checked), `momentumPairOperator`
  (SU(4) L=0 S-S blocks only; D-wave throws until P4b),
  `momentumScalarOperator` (sums (2l+1) over scalar l blocks).
- Solver wiring: `Interaction.nn`/`nnTable`, `ketBuffers()` factored
  from `spatialMatrices`, `buildProblem` adds `momentumPairOperator`
  (3S1 S-S) for the SU(4) L=0 path, `spinProblem` uses
  `momentumSpinLocalPotential` (`SpinLocal.cpp`: rotated physical ket
  widths B/R^2, pair spin-isospin projectors P1S0/P3S1 via sigma
  pairs and internal block, 1/A! sum over stored ket permutations and
  pairs, normalized spectral kernel). A sign/mismatch in the initial
  spin-local vs SU(4) triton check was traced to the ket width missing
  the 1/R^2 scaling; fixed, then both agree exactly.
- CLI: `--nn-table PATH` / job key `nn_table`; CSV force label gains
  `+nn`; run record adds `nn_table_sha256=`, `nn_preset=`, `nn_order=`.
  Deuteron smoke with the separable fixture and `mmwly_600` LO table:
  E = -0.1112712206 MeV, label `separable+nn`, record carries
  `nn_preset=mmwly_600 nn_order=0`.
- P4a-2 producer: standalone `cpp/tools/ExportNN.cpp` built by CMake
  with the fdv2 compiler (`GAUSSCODE_FDV2_CXX`, MacPorts g++ for
  libstdc++ ABI) against `libnn2b.a`; `ExportNN <preset> <order>
  <Lambda_mesh_MeV> <n> <nTail> <out> [key=value ...]` and `--eval`
  at single momenta. Conversion at the boundary: `p_fm = p_MeV/hbarC`,
  `w_fm = w_MeV/hbarC`, `V_Y = (2 pi)^3/m_N V_nn2b`; raw unweighted
  blocks, regulator included per leg by the producer, no 2^(3/4) leg
  factor in the table. Manifest `producer fdv2@<commit>[+dirty];
  headers=<sha256 of sorted nn2b/inc/*.h>`.
- Committed reference tables `cpp/tests/fixtures/nn/`:
  `mmwly_600_{lo,nlo,n2lo}.txt` and `mmwly_600_ope_lo.txt` (contacts
  zeroed via `1s0_paras`/`3s1_paras`), 24 nodes (n = 16, nTail = 8,
  Lambda_mesh = 600 MeV); regenerated blocks match via `ExportNN` to
  < 1e-12. Hermiticity `V_DS(p',p) = V_SD(p,p')` and symmetric diagonal
  blocks hold to roundoff. Signed S-D reference (mmwly_600 N2LO,
  p' = 1.948, p = 2.669 fm^-1): `SD = -2.23128879e-4`, transposed
  `SD = -1.39685211e-4`, `DS` adjoint identical, max |SD - SD^T| =
  1.78e-4 (preserved for P5/audit finding 1). Withheld point
  (p' = 137.5, p = 249.7 MeV) vs bilinear interpolation: relative
  errors 3.31e-3 (1S0), 5.54e-3 (3S1), 5.78e-3 (SD). Truncated table
  rejected by the hash check.
- Tests: `TestMomentum` (grid, Bessel closed forms/parity/limits,
  angular quadrature, Parseval d = 1..3 with 2^(3/4) leg factor, free
  kinetic energy, separable A=2 2.3e-15 / A=3 2.8e-16, local Gaussian
  A=2 1.3e-15 / A=3 1.2e-15 with anisotropic spectators, scalar
  l-cutoff lmax 0..12: 4.6e-4, 4.6e-4, 9.2e-7, 2.1e-9, 1.2e-14, 2.2e-16,
  mesh n = 16/24/32/48: 1.3e-4, 1.7e-6, 3.9e-10, 1.8e-15, table I/O
  round trip + tamper, deuteron SU(4) separable NN equals plain solve
  at -0.039735626, triton spin-local vs SU(4) both 6.164619345 for
  split (1,1) and 9.648126938 for split (1,0)); `TestNNProducer`
  (opt-in with `-DGAUSSCODE_NN2B_DIR`: manifest/Hermiticity, signed
  S-D + adjoint, regeneration, withheld interpolation, truncated-table
  rejection); `TestCli` NN smoke.
- Docs: README NN tables/ExportNN; testing.md P4a section, test
  entries, counts/timings; solver.md momentum-space section;
  CG_FewBody.tex new subsection `sec:momentum-pair` (contraction,
  spectral kernel, leg factor, angular factor, manufactured tables,
  fdv2 adapter) and label-index rows; label cross-check clean; PDF
  recompiled (18 pages, no warnings). Plan file updated.
- Validation: Python 23/23 (24.7 s), default CTest 14/14 (44 s incl.
  TestMomentum + TestNNProducer), heavy (147 s, 0 failures),
  check_examples OK (48 s, max |dE| 0), clang-format dry-run clean on
  all changed/new C++ files (Apple 21), GCC build
  (`/opt/local/bin/g++-mp-15`, OpenMP OFF, fdv2 dir set) compiled
  `gausscode`/`ExportNN`/tests and ran both P4a tests to 0 failures
  (only the expected ignored-`#pragma omp` warnings). Commits not made
  (user manages); P4a-1 and P4a-2 are separable commit boundaries.

# 2026-12-18: Overlap tolerance, fdv2 constants and job files (R16; P4a prerequisites)

- Renamed the linear-dependence threshold `cutoff` -> `overlap_tolerance`
  everywhere (Python, C++, CLI `--overlap-tolerance`, fixture v3 key,
  record field; `cutoff` is reserved for physics cutoffs), default 1e-8.
- Diagnosis: the old 1e-11 threshold sat inside the noise band of the
  spin-local assembly. A uniform rescaling of every trial width (a physical
  no-op, e.g. the 8.7e-5 width change from the new mN) moves eigenvalues
  below ~3e-11 s_max by up to 15 % (median 2-3 %); the smallest retained
  eigenvalue is reproducible to 3.1e-10 at 1e-8 (3.9e-6 at 1e-9, 1.1e-5 at
  1e-10). At 1e-11 the triton spin-local rank fluctuated between 368 and
  370, and the fdv2-scaled basis produced a spurious ground state
  -13.349505 MeV in 6 of 7 runs (the 7th kept another noisy direction:
  extra level at -2.2987 MeV). SU(4)/a6 paths are stable at all tolerances.
  At 1e-8 ranks match exactly, so the 10%-of-tolerance rank-neighbourhood
  acceptance rule and the 368/370 exception were removed (TestReplayParity,
  TestCli, check_examples.py). New Python test
  `test_overlap_tolerance_above_noise_floor` (no-op width rescaling: same
  rank, smallest kept eigenvalue within 1 %, |dE| < 1e-9).
- Higher tolerances (measured, a6 h0=2): 1e-7 costs 1.7-2.2e-3 MeV and
  1e-6 5-7.6e-3 MeV at fixed shapes; +5 compact shapes at 1e-7 recover the
  default 1e-8 energy (equal-accuracy crossing ~202 shapes; 400 @ 1e-7 is
  49e-3 MeV below 200 @ 1e-8). Default stays 1e-8.
- PhysConst (Python `physconst.py`, C++ `PhysConst.h/.cpp`): fdv2 baseline
  hbarC 197.3269804, mN 939.0, mpi 138.03, gA 1.29, fpi 92.4; gausscode-only
  massP 938.27208943, r_proton 0.84075, r2_neutron -0.1155. K = hbarC^2/mN =
  41.4674518 derived, passed explicitly to solvers and basis builders (no
  module-level K); one_body_charge_radius and trap_function take it.
- JobFile (Python `jobfile.py`, C++ `JobFile.h/.cpp`) with fdv2 semantics
  (`key = value`, `#` comments, `&` continuation, last wins, unknown keys
  preserved with warnings, CLI key=value overrides, stdin) and `job FILE`
  subcommands (`python -m fewbody_cg job ...`, `gausscode job ...`). Shared
  key set with front-end warnings; constant keys hbarC, mN (alias massN),
  mpi (alias massPi), gA, fpi, massP, r_proton, r2_neutron (conflict is an
  error). Record line gains `physconst=` and `job=`; fixtures v3 gain a
  required `physconst` line checked against the native defaults.
- Tests: TestJobFile (registered with the fixture properties),
  TestPhysConstFdv2 (opt-in `-DGAUSSCODE_NN2B_DIR`, standalone compiled
  with MacPorts g++ because fdv2's libnn2b.a uses libstdc++; checks
  baselines, constants block, fdv2's nnphase_physconst.job), and
  tests/test_jobfile.py (7 tests incl. byte-identical job/flag runs for
  deuteron, triton, n-alpha, a6).
- Re-baselines: A (1e-11 -> 1e-8): deuteron rank 18 -> 14, triton 92 -> 52,
  alpha 262 -> 123, a6 default 412 -> 412 (heavy 902 -> 850, 1102 -> 991),
  a6 shift 0 at 1e-8 (1e-7 would be 1.85e-3 MeV), n-alpha reduced S/P
  +2.7e-5/+2.8e-4 MeV, deuteron radius -8.5e-4 fm, 1S0 pseudostate radius
  14.89 -> 13.05 fm. B (legacy K -> fdv2 mN): deuteron -3.6e-4 MeV, triton
  -1.9e-3, alpha -4.0e-3, triton spin-local -2.1e-3 (rank 208), alpha
  spin-local -4.7e-3 (rank 638), a6 h0=2 -6.0e-3; widths scale by 8.7e-5.
  Reference rows and fixtures regenerated twice; check_examples reproduces
  byte-identically (42 s).
- Docs: README job section and constants; testing.md job/PhysConst section,
  record format, fixture manifest v3, acceptance and measured tables;
  solver.md PhysConst; note tables/constants + PDF; open items R16, O27-O29
  (tolerance-stability check, spin-local assembly noise floor, spin-local
  excited states); version 0.4.0.
- Validation: Python 23/23 (~30 s), default CTest 12/12 (40 s incl.
  TestJobFile + TestPhysConstFdv2), heavy 4/4 (116 s), check_examples OK,
  clang-format clean (Apple clang-format 21), PDF recompiled. Commits not
  made (user manages).

# 2026-12-18: Audit P0–P3 follow-up (findings 1–5)

- Finding 1 (P0.3): fixture schema v2 adds `basis_hash` (sha256 over the
  little-endian widths and directions, checked in TestReplayParity),
  fixed raw kernel-slot samples (`checks`, slots 0..3 at fixed pairs,
  recomputed by the replay test) for the deuteron and nucleus fixtures,
  and `# core_indices ...` metadata comments for n-alpha/a6; committed
  small fixtures regenerated. Null states and the reduced/full A=6 pair
  stay as synthetic unit tests, now stated in testing.md.
- Finding 2 (register): O03 marked done (native spin-local assembly);
  O02 extended with primitive-space streamed products, ket tiles/cached
  bras, spectator tiling and multi-force tuning; O20 notes the deferred
  rectangular blocks; O24 notes the deferred native basis generation
  (compact_basis, alpha_subset, a6_basis, Sobol trial shapes).
- Finding 3 (Lanczos): automatic restart dimension 4n+48 with keep 3/4
  (a6 default 782→726 products, 43→27 restarts, 222 ms; a6 1102 1076→1020
  products, 64→48 restarts, 1871 ms vs dense 466 ms; n-alpha default
  1568→1412 products, 104→76 restarts, 3001 ms vs dense 703 ms; energies
  agree to 2.7e-13 MeV); dense remains faster at every tested rank and
  docs now say so; tuning tracked under O02.
- Finding 4 (P3 kernel): MultiForce tiles ket entries, runs OpenMP over
  bra rows, uses closed-form determinants/solves for s<=3 and sqrt forms;
  a b=3 term on the a6 default basis drops 50 s → ~8 s (b=4 33 s → ~6 s;
  reduced n-alpha 50 s → 3.5 s; pair kernel 1.9 s); memory estimate adds
  the rotated-ket temporaries.
- Finding 5 (run record): `Hash.h/.cpp` (SHA-256, test vectors in
  TestIterative); `--record PATH` writes and `--profile` prints `record:
  basis_sha256=... basis_hash=... force_sha256=... force=... traps=...
  levels=... cutoff=... diagonal_floor=... solver=... lanczos_...=...
  memory_limit_mb=... status=ok` (status=error on failure).
- Also: CSV force-rank label lists only active ranks (b <= A).
- Validation: default CTest 10/10 (~33 s), Python suite 15/15,
  clang-format clean, labels resolve, heavy replay/CLI pass.

# 2026-12-18: P3 Gaussian 2NF/3NF/4NF separable projectors (O18 resolved)

- `Projector.h/.cpp`: subset frames for b = 2..4 (C(A,b) subsets, internal
  Jacobi frame U and spectator frame L), one-primitive projection of
  [eq:multi-project] (D, M_B, W_B, B', v', A_B), reduced overlap elements
  of [eq:multi-element] (S = L^T B' L, f = A/(2 kappa)^(3r/4), linear
  contraction at s > 0), and the independent J_* block-integration form
  for the tests.
- `MultiForce.h/.cpp`: n x n V/g matrices for each term and L block (L=0
  and the A=5 L=1 block), summed over the stored ket permutations like the
  pair kernel; b > A contributes zero.
- Configuration: `ForceTerm { bodyRank, kappa, strengthMev, order }` on
  `Interaction` (validated; SU(4) only); repeatable CLI
  `--term b,kappa,g[,order]` and fixture `term` lines; CSV `force` column
  records active body ranks (e.g. `separable+3b`); terms flow into the
  alpha reference solve and the memory estimate.
- Tests: new `TestProjector` (frames; b=A limits; reduced vs J_* scalar
  and linear at 1e-11 over A=3..6 b=2..4 with mixed blocks; b=2 equal to
  the legacy pair kernel for A=2..6 including the A=5 L=1 linear slot;
  PSD for [A]/[41]/[42] weights; one-sided vs explicit two-sided
  permutation sums at A=3,5,6; b=A one-shape analytic shift E(g) = E(0)+g
  free and trapped, b>A zero, g=0 limit, spin-local rejection); TestCli
  covers `--term` label/energy, malformed terms and spin-local rejection.
- Results: all TestProjector checks pass (0 failures); default CTest
  10/10; Python suite 15/15 (no kernels.cpp or Python changes, so no
  reference-data rerun needed).
- Docs: README `--term`, testing.md P3 paragraph, solver.md, open-items
  (R14, O18 resolved; P4a next), note appendix native sites (PDF
  recompiled).

# 2026-12-18: P2 iterative solves and memory (O17 resolved)

- kernels.cpp: size_t output index (removes the 32-bit overflow at
  n >= 16385; reference rows bitwise identical). `runKernel` checks
  buffer sizes against offsets (checked overflows).
- `Memory.h/.cpp`: peak-memory estimate (basis buffers, kernel projected
  spectators via ketEntryCount, slot buffers, operators, dsyevd workspace
  queried through the Fortran `dsyevd_`), default cap 75% of physical RAM,
  refusal with breakdown, estimate printed with `--profile`; CLI flag
  `--max-memory-gb`.
- Solver: streamed `applyRetained(z) = T z + V z + c rho z`;
  `RetainedState` splits the residual into retained C^T(Hc - E N c) and
  discarded-space parts; dense retained solver uses `LAPACKE_dsyevr`
  range 'I' (a6 default Ritz 2.20 s -> 64 ms; alpha grounds lowest only);
  thick-restart Lanczos with double Gram-Schmidt reorthogonalization on
  the streamed product, options `--eigen dense|lanczos`, `--lanczos-tol`,
  `--lanczos-restarts`, diagnostics (products, restarts, ms/product,
  worst residual, dense fallback).
- Tests: new `TestIterative` (overflow/size boundary at n = 16385/20000
  without large allocation; memory estimate for a synthetic 20,000-shape
  a6 basis > 100 GB and budget refusal; streamed vs assembled product and
  adjoint identity at 1e-10; Lanczos vs dense on small/triton/alpha/a6
  default within 1e-8, residuals <= 2e-10, orthogonality, deliberate
  nonconvergence fallback); TestReplayParity checks the retained/discarded
  residual split (triton spin-local: retained 5.5e-11, discarded 6.5e-11).
- Results: a6 default Lanczos 782 products, 43 restarts, 0.28 ms/product,
  max residual 3.7e-11; memory estimate 690.5 MB vs 791 MB peak RSS.
- Validation: default CTest 9/9 (37.5 s), heavy replay/CLI pass, Python
  suite 15/15, reference-data check OK (deuteron byte-identical; 51.5 s).
- Docs: README flags, testing.md P2 paragraph/run times, solver.md,
  open-items (R13, O17 resolved; P3 next).

# 2026-12-18: P1c spin-local A=3,4 (P1 complete)

- `Internal.h/.cpp`: coupled spin/isospin basis of [eq:internal-basis],
  permutation actions U_p, sigma_i.sigma_j = 2P_ij - I, signed 4x4 actions
  sgn(p) kron(U_p,U_p) and the INTERNAL change of basis.
- `SpinLocal.h/.cpp`: `buildSpinMatrices(A, basis)` port of
  `spin_local.build_matrices` (X/R widths, 4n x 4n overlap, kinetic, rho,
  central, spin and the triton proton insertion) and the closed-form
  2x2/3x3 `inverseDeterminant`.
- `Solver.cpp`: `solveNucleus` dispatches on `force.kind == "spin-local"`
  for A=3,4 (K/R^2, R^2 units, floor from the fixture); the proton
  insertion is the fourth canonical operand and supplies the triton
  point-proton radius.
- Fixtures (schema v2): `widths` hold the X/R trial shapes of
  `trial_shapes` (Sobol stays Python, replay decision); new default
  fixtures `triton_spin_local` (320), `alpha_spin_local` (420),
  `triton_spin_free`/`alpha_spin_free` (100, zero force).
- Tests: new `TestSpinLocal` (INTERNAL orthogonal, sum sigma_p = -3/-6,
  orthogonal permutation actions, inverse/determinant vs Cholesky,
  single-shape free trap rank 1 with E = 1.5(A-1)h0 exactly, A=2
  spin-local rejected); `TestReplayParity` adds the spin fixtures with
  the cutoff-neighbourhood rank rule (10% of cutoff), benchmarks
  (-8.92153 / -31.41982 MeV; triton r_pp 1.66827026, r_ch 1.81443065) and
  the free-trap levels; `TestCli` compares all six charge_radii.csv rows
  (rank crossing allowed on the triton spin-local row only).
- Results: spin-local parity <= 4.7e-13 MeV/fm (triton E -8.9215347755,
  rank 368 here vs 370 committed; alpha E -31.4198183037, rank 985);
  cutoff neighborhood 0.953/0.964/1.063 x cutoff, matching audit.md.
- Docs: README "Native build (P1)", testing.md native acceptance/tables,
  solver.md, open-items (O16 resolved as R12; P2 next), note appendix
  native sites (PDF recompiled).

# 2026-12-18: P1b A=3–6 SU(4) replay

- Symmetry: `spatialWeights` for [41] (A=5) and [42] (A=6) with the
  shared `permutationTransforms`; `ketLists` with the A=6 valence-exchange
  reduction (transversal over preimages of 4 and 5; invariant shapes keep
  360 entries with summed weights); `spatialMatrices(..., reducePermutations)`
  unreduced path.
- Solver: `solveNucleus` for A=2..4; `spatialOperators(..., ell)` for the
  L=1 (P) slots; `solveNalpha` (S/P/both, positive traps, rows sorted by
  trap then S before P) and `solveA6` (F = det(2B)^(3/4) via Cholesky,
  1e-8 floor) with alpha ground energies from the stored alpha basis
  (trap-matched h0/K I widths appended for a6); `RetainedState` output
  (map, z, c = C z, relative generalized residual).
- Fixture schema v2: header check, `system`, 10-field expected rows (nan
  optionals) plus the row channel, optional alpha reference basis; the
  two committed small fixtures regenerated. Exporter sets: default
  (deuteron, triton/alpha SU(4) defaults, free trapped triton/alpha,
  reduced n-alpha, a6 default and free) and `--heavy` (a6 902/1102 scans,
  default n-alpha).
- CLI: deuteron, triton, alpha, n-alpha (`--channel S|P|both`), a6;
  profile reports the alpha reference phase.
- Tests: `TestKernel` adds the A=5 Pauli-null projection and A=6 pair
  kernels; new `TestSymmetry` ([42] pair projector, weights, reduced vs
  full ket lists); `TestDeuteronParity` renamed `TestReplayParity` (all
  five systems, multiplet sums, row channels, validation errors, states);
  `TestCli` covers the SU(4) rows of charge_radii.csv, a6_convergence
  rows 1–12 and (heavy) 13–36, n-alpha channels and error exits; heavy
  label `ExportHeavyFixtures`/`TestReplayHeavy`/`TestCliHeavy`.
- Results (default 48 rows): all within the testing.md rule; triton
  2.8e-13 MeV, alpha 1.2e-11, n-alpha reduced 6.0e-11, a6 default
  3.5e-9 MeV / 5.4e-10 fm; free traps 36/54 MeV and A=6 19/9/10 MeV;
  reduced n-alpha relative 0.43284/0.49792/0.91593/0.70989 (Python
  benchmark within 0.007).
- Docs: README native section, testing.md native section and run times,
  solver.md module map and performance, open-items R11/O16, note
  appendix native sites (PDF recompiled).
- Validation: default CTest set 7/7 (~30 s) and heavy label 4/4 (a6
  902/1102 rows 13–36 against a6_convergence.csv within the rule); Python
  suite 15/15; clang-format clean; all cited labels resolve.

# 2026-12-18: P1a audit follow-up

Audit of the unstaged P1a tree (read-only; port algebra verified, 14
random replay cases and d=2..5 pair frames with A=3,4 vacuum ratios
checked in a scratch program). No numerical defect; findings and fixes:

- Parity gate: `TestDeuteronParity` and `TestCli` now use the
  testing.md rule (bound levels 1e-6 MeV/fm; positive-energy
  pseudostates 1e-5 MeV and 1e-6 max(1, r)) keyed on the expected
  energy. Measured 25 rows: 21 strict (max 9.3e-9 MeV / 2.2e-7 fm);
  4 ill-conditioned positive levels up to 2.1e-6 MeV / 3.2e-6 fm.
  Cause verified by noise analysis: retained overlap directions at
  2e-11..4e-11 of the largest; the 1S0 radius moves 14.89 -> 13.05 fm
  as the cutoff goes 1e-11 -> 1e-8.
- `TestRadialReference` compares the native solver with the radial
  equation (local and 3S1) and the resolvent root (separable) on the
  generated fixtures. `TestDeuteronParity` checks the primitive-space
  round trip c = C z (c^T N c = 1, generalized residual <= 1e-10) and
  the fixture permutation weights against `spatialWeights`.
- `MetricMap` reports the full normalized-overlap spectrum and the
  cutoff/floor used; `TestMetricMap` covers scaling F with a deleted
  middle row (the A=6 path) and nonzero operators under the floor.
- Fixtures: `ExportFixtures` adds the two calibrated local forces of
  `examples/deuteron.csv` and five seeded edge cases (rank-deficient
  40-width basis with rank 17, duplicate widths, single shape, free
  trap, near-dependent widths); `TestCli` compares all six committed
  deuteron rows and the error exits (`--levels 99`, `--levels 3x`,
  `--help`). `TestKernel` ports the A=3,4 vacuum ratios and checks the
  Geometry pair frames.
- Hygiene: CMake uses the MacPorts `cblas.h` (was the Xcode SDK header
  with the deprecation warning suppressed) and drops unused
  definitions; fixture forces go through `makeInteraction` validation;
  the CLI rejects partial numeric tokens; dead branches removed.
- Docs: testing.md native acceptance and per-row table, Python phase
  baseline next to the native profile in `solver.md` sec. 8, codestyle
  scope/naming and label check include `cpp/`, docs index, note appendix
  native sites (PDF recompiled), register R10/O16 updated.

Validation: CTest 6/6 (2-5 s), Python suite 15/15, clang-format clean,
label cross-check clean (`fewbody_cg tests cpp`), reference-data check
OK (deuteron byte-identical).

# 2026-12-17: P1a native dense A=2

Branch `dev` (created 2026-12-17; `main` = `af06212`, `dev` commits
`b46cd29`, later work below unstaged on `dev`).

- Plan P1a implemented: top-level `CMakeLists.txt` (C++17, LAPACKE/CBLAS
  from MacPorts `/opt/local/lib/lapack` on macOS or find_package on
  Linux, optional OpenMP via libomp, `GAUSSCODE_NATIVE` opt-in),
  `cpp/include/gausscode/` + `cpp/src/` (Interaction, Geometry,
  Symmetry, Kernel typed view over `fewbody_cg/kernels.cpp`, MetricMap
  with C = F S D U diag(s^-1/2) via LAPACKE_dsyevd + cblas_dgemm,
  Solver with timing, Observables, Fixture, Csv), `cpp/app/Gausscode.cpp`
  (`gausscode deuteron --basis FILE [--omega0 ...] [--levels N]
  [--cutoff C] [--csv PATH] [--profile]`), `cpp/tests/Test*.cpp` (6
  CTest targets).
- Fixtures (P0 replay mode): `scripts/export_basis.py` writes schema v1
  text fixtures; small hand-checkable cases in `cpp/tests/fixtures/`,
  default 160-shape deuteron cases generated by CTest `ExportFixtures`
  into `build/fixtures` (deuteron separable/local, local trap scan,
  spin-local 3S1 and 1S0 central combinations).
- Parity on the initial seven fixtures: the separable row matched
  Python to 4e-14 MeV / 3e-11 fm; two diffuse pseudostates (r_m 14.9
  and 19.5 fm) exceeded 1e-6 fm and passed only through a
  magnitude-scaled radius tolerance, corrected by the 2026-12-18 audit
  follow-up above. Native solve ~10 ms (assembly 3.5 ms, metric map
  6 ms).
- README "Native build (P1a)" and `docs/testing.md` updated; register
  O15 closed (R10), O16 active with P1b/P1c next.

# 2026-12-17: Documentation restructure and style adoption

Recorded by the AI assistant working with the maintainer in this
session (plan discussion followed by implementation).

State snapshot: 2026-12-17. Repository `/Users/bingwei/research/gausscode`
(renamed from `gaussian`; the GitHub remote stays
`https://github.com/longbingwei/gaussian.git`). Changes are left in
the local working tree, unstaged.

## Read first in a new window

1. Root `AGENTS.md`: current collaboration rules.
2. `docs/README.md`: documentation index and conventions.
3. `docs/codestyle.md`: project conventions and applicable checks.
4. `docs/open-items.md`: the current register, which this log does not
   replace.

## Session history

- 2026-12-14: initial import `b54596e` (README, package, kernel,
  tests, theory note, reference rows); deuteron (A=2) solver and
  `examples/deuteron.csv` in `a95cefa` (pushed by the maintainer).
- 2026-12-15: macOS OpenMP default in `backend.py` and closed-form
  2×2/3×3 inverse in `spin_local.py`, `58e16f4` (pushed).
- 2026-12-17: folder renamed `gaussian` -> `gausscode`; documentation
  restructure and style adoption (this entry).

## What changed on 2026-12-17

- Adopted the faddeev/fdv2 documentation system: `docs/README.md`
  (index, reading order, conventions), `docs/solver.md` (design memo
  moved out of the root README), `docs/codestyle.md` (distilled style
  guide, equation references, memo policy, commit gates),
  `docs/testing.md`, `docs/open-items.md`, `docs/worklog.md`,
  `examples/README.md`, root `AGENTS.md`, `.clang-format`.
- Root `README.md` trimmed to install/run/usage/layout/documentation;
  design and validation narrative moved to `docs/solver.md`.
- `fewbody_cg/kernels.cpp` restyled with the fdv2 `.clang-format`
  (2-space indent, 80 columns), helpers renamed to lowerCamelCase
  (`projectPair`, `addPair`, `positiveDeterminant`, `formWidth`,
  `ketIndex`, `pairFrames`), and `CG_FewBody [eq:...]` citations added.
  `extern "C" make_matrices` kept (Python-facing symbol).
- Python docstring one-line `CG_FewBody [eq:...]` citations added in
  `solver.py`, `observables.py`, `spin_local.py`, `basis.py`,
  `symmetry.py`.
- `docs/CG_FewBody.tex`: appendix paragraphs on equation labels and
  docs pointers; PDF recompiled (9 pages, no warnings).

## Validation (2026-12-17, macOS i9-9980HK, venv with threadpoolctl)

- `xcrun clang-format --dry-run -Werror fewbody_cg/kernels.cpp`: clean.
- `python -m unittest discover -s tests`: 14 tests OK.
- Reference data regenerated with the `examples/README.md` commands
  and compared with the committed `examples/*.csv`: `deuteron.csv`
  byte-identical; `charge_radii.csv` and `a6_convergence.csv` agree
  to ≤ 2e-9 MeV and ≤ 2.3e-10 fm (triton spin-local rank 368 vs 370
  at the 1e-11 cutoff). Details and acceptance bounds in
  `docs/testing.md`.

## In-line comment pass (2026-12-17, later in the day)

- `docs/CG_FewBody.tex`: 19 labels added to prose-only or unlabeled
  formulas (`eq:local-force`, `eq:separable-force`, `eq:pair-direction`,
  `eq:primitive`, `eq:primitive-norm`, `eq:local-pair`,
  `eq:spherical-energy`, `eq:permutation-action`, `eq:projector-41`,
  `eq:projector-42`, `eq:internal-basis`, `eq:antisymmetrizer`,
  `eq:spin-units`, `eq:canonical-transform`, `eq:cluster-primitive`,
  `eq:relative-level`, `eq:trap-function`, `eq:two-body-radial`,
  `eq:separable-resolvent`); existing labels untouched; appendix gains
  a label -> code index; PDF recompiled (11 pages, no warnings). The
  A=5 seed factors are documented as estimates (O09).
- `kernels.cpp`: header documents the input buffer shapes, the
  bra/ket permutation convention and the eight-slot output map; each
  function cites its labels; clang-format clean.
- Python: docstrings document storage (`(n, n)` SU(4) slots, `(4n, 4n)`
  spin-local index 4*width + component, `(widths, directions)` basis,
  pair-frame layout) and cite the note labels; `tests/test_solver.py`
  cites the reference equations. Cross-check: all 34 `eq:` labels
  exist and every one is cited.

## Housekeeping, producer note and P0 baseline (2026-12-17, later)

- Filed the C++/EFT plan and audit: `docs/archive/CG_CPP_Plan.md`
  (P0–P10 plan; header filing note; new Sec. 13 "Producer note:
  fdv2/nn2b" recording the nn2b interface, presets, conventions
  bridge, table manifest, S–D sign reference and first P4a/P5 checks)
  and `docs/archive/audit.md` (converted from the RTF `audit.md` to
  Markdown with its links and tables; the old RTF file removed);
  `docs/archive/README.md` index; `docs/README.md` updated; O08
  resolved (R08).
- `docs/open-items.md`: plan phases registered as O15–O26 (P0 active,
  P7/P9 parked), planned order refreshed.
- Audit finding 3 wording fixed in `kernels.cpp` comments and
  `docs/kernels.md` (per-side factor A_B/(2 kappa)^(3/4), not the
  square root of the amplitude; arithmetic unchanged).
- `examples/README.md`: all three recipes rewritten to write separate
  run files and concatenate under the first header (the deuteron recipe
  no longer reads and appends to the same file); `scripts/check_examples.py`
  added (O01 closed, R09): 14 CLI runs in a temp dir, schema and
  acceptance checks (1e-6 MeV/fm; rank crossing only for the
  documented triton spin-local row), `--update` re-baseline mode.
- P0 baseline on this Mac: `check_examples.py` passes in 44 s
  (deuteron identical, charge radii 7.1e-14 MeV, a6 1.0e-8 MeV, rank
  crossing noted); environment recorded in `testing.md`. Remaining P0
  work under O15: frozen basis-input fixtures for the parity tests.

## Correlated-Gaussian introduction in the note (2026-12-17)

- `CG_FewBody.tex`: the Terminology table replaced by Sec. "Correlated
  Gaussians: an introduction" (labels `sec:cg` + alias
  `sec:terminology`): trial state, width matrix with
  `eq:primitive` and pair/Jastrow form `eq:alpha-pair-product` moved
  here, primitive/shape/projected basis function, permutation
  projection and Pauli forbidden, nonorthogonal basis and shape choice,
  symbol/notation table. New references Suzuki-Varga book and Hiyama
  et al.; appendix gains an "Implementation terms" paragraph
  (compact/cluster/pair-deformed shapes, kernel slots, pseudostate),
  `sec:matrix` and `sec:nalpha` labels added; abstract sentence.
  PDF recompiled (13 pages, no warnings), all labels unique/resolving.
  L, M and pi defined at their first use (Sec. 2.1: total orbital
  angular momentum of the intrinsic motion, its z projection, parity)
  and added to the notation table. Notation pass: particles i, j;
  primitives (shapes) k, l in Secs. 3-4 and the valence-exchange
  equation; projected basis functions m, n; shape count n_sh; index
  row in the notation table; appendix maps the note letters to the
  kernel letters (i bra shape, j ket shape, p entry, k pair).
  Index-convention comments added in the kernels.cpp header and the
  solver/spin_local/basis docstrings; `codestyle.md` gains the
  note-vs-code index table; `kernels.md` notes the mapping. The L=1
  shorthand g_k = g_{B_k,v_k} is now defined at first use and
  N_{L=1} = <g_k|g_l> in Eq. (12).
- `solver.md` pointer and `docs/README.md` index wording updated.

## Kernel optimization pass (2026-12-17)

- `kernels.cpp`: blocked ket-row sweeps (target ~15 MB spectators, same
  per-pair arithmetic; measured 2.3× separable A=6, 1.5× A=5 in the
  scratch build); per-shape ket permutation lists via `offsets[n+1]`
  and entry weights; `make_matrices` signature takes `offsets`
  (int32) instead of `nperm`.
- `solver.py`: `permutation_lists` detects A=6 shapes invariant under
  the valence exchange tau=(5 6) (O_tau^T B O_tau = B; 208 of 408
  default shapes) and keeps one representative per pair with summed
  weight; transversal uses inverse-permutation order (preimages of 4
  and 5 — the naive pi(4)<pi(5) criterion collided, fixed). New
  `reduce_permutations` keyword; `test_six_body_valence_exchange`
  (reduced vs full <= 4e-11 relative).
- `backend.py`: `FEWBODY_CG_FLAGS`, `FEWBODY_CG_NATIVE=1` (adds
  `-march=native`), both in the cache key; ctypes argtypes updated.
- Note: `eq:valence-exchange` paragraph in sec. a6 + label index row;
  PDF recompiled (13 pages, no warnings).
- Docs: README install flags, solver.md sec. 8/9, testing.md run times
  and reproduction note (a6 spread now 1.0e-8 MeV), register R06,
  O02 rewritten to remaining ideas.
- Validation: 15 tests OK (6–8 s OpenMP, 14–15 s serial); clang-format
  clean; reference CSVs: deuteron byte-identical, charge radii same as
  before, a6 max |ΔE| 1.0e-8 MeV (ranks identical); regen 55 s.

## Terminology pass on the note (2026-12-17)

- `CG_FewBody.tex`: new Sec. Terminology (glossary table: Jacobi
  coordinates, hyperradius, width, direction, primitive, shape,
  projected basis function, spatial projector/Pauli forbidden, pair
  coordinate/spectators, form factor/pair-projected primitive, core
  shape/cluster product, relative width, pair-deformed/compact shape,
  trap/retained trap, Ritz level/pseudostate, retained overlap rank,
  kernel slots); SU(4)/Young-diagram primer paragraph with Wigner
  citation; first-use fixes (primitive, spectator, hyperradius,
  determinant lemma, pseudostate, canonical-orthogonalization \ref,
  basis-family definitions); `sec:ritz` label; PDF recompiled (13
  pages, no warnings).

## kernels.cpp walkthrough (O10–O14, closed)

Framework outline given in session; then the full walkthrough written
as `docs/kernels.md` (233 lines): framework with the eight-slot table
and layer skeleton, scalar block (`invert<d>`, N/t/s), separable
branch (`projectPair`, `addPair`, spectator determinant cases), local
rank-one branch, L=1 block at d=4, OpenMP layout and memory after R06
(blocked sweeps, offset lists, spectator sizes, measured numbers).
The loop structure described is the post-R06 code. O10–O14 resolved as
R07; `docs/README.md` index and reading order updated.

## Handoff notes

- The folder rename affects local paths only; the remote is unchanged.
- `docs/archive/` does not exist yet; create it with the first
  historical record.
- Open work is tracked in `docs/open-items.md`.
