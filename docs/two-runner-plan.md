# Plan: two-runner structure and thin B-lite first slice

Status: accepted for implementation, 2026-12-26. Supersedes
`archive/cgv1-app-split-plan.md` for the next restructuring phase; that
document remains the R226-R233 record.

Current status (2026-12-31): phases 0–4 are implemented at the revised
scope (R250–R264; radii remain deferred under O64). Phase 5 stage 1 landed
in R292, and R306 retired the extended backend and legacy C++ surface into
`legacy/` (O66/O71 closed). Phase 6 incremental kernels remain deferred
(O63 partial; O65 parked). See `docs/worklog.md`.

## 1. Decisions locked

1. **Two runners, one implementation**
   - `gausscode` — high-level runner for predefined force sets.
   - `gausscode-expert` — low-level runner for explicit force terms and
     direct control.
   - Both are thin command profiles over one shared runner framework.
     No duplicated parser, orchestration, SVM, basis, output or record
     logic.

2. **No standalone service CLIs**
   - SVM, basis generation, output/report, state export and preflight are
     services/options behind runners.
   - No `gausscode-svm` service app in the target structure. Existing
     binaries (`gausscode-cgv2`, `gausscode-direct`, `gausscode-legacy`,
     `gausscode-svm`, `gausscode-basis`) become dispatch-only aliases
     during migration.

3. **B-lite is the public model**
   - `OperatorTerm` / `OperatorSet` is the single kernel-independent
     input IR.
   - `RunRequest` / `RunResult` are the run envelope and result.
   - `PerturbativeSectorSpec` and `Interaction` remain execution
     contracts inside engine adapters, never in runner/service APIs.
   - No new `HamiltonianSpec`. Do not keep a parallel `OperatorSpec`
     beside `ForceSetMaterialization`; evolve or replace that seam.
   - Scheme A is only the current legacy engine adapter, not the public
     model.

4. **Kernel backend is replaceable**
   - `gausscode_engine_api` defines ports, capabilities and a kernel
     registry/factory.
   - The initial analytic engine lives in `gausscode_engine_analytic`
     and uses analytic core primitives directly; it is not a wrapper
     around `PerturbativeSector`.
   - Current momentum/table/EFT kernels move to `gausscode_engine_legacy`
     as an optional adapter. For the first slice the boundary is
     API/runtime clean: old kernels may remain compiled in
     `gausscode_core` for legacy binaries, but the new engine does not
     call them.
   - Rebuilt kernels go into `gausscode_engine_next` behind the same
     ports.
   - Runners and services never see `NNTable`, `TablePotentialSet`,
     `ExplicitPairTerm`, `PerturbativeSectorSpec` or `Interaction`
     directly.

5. **Metadata drives the CLI surface**
   - Extend the existing `gausscode_cli` job-key metadata/policy idea to
     command and option metadata.
   - One parser, help/usage generator, `--check`/`--explain` path,
     conflict-rule engine and alias table.
   - Metadata describes commands/options/policies only. Typed kernel
     capabilities decide operator support.

6. **Thin B-lite first**
   - The first implementation slice is thin in operator/kernel scope,
     not in the end-to-end path.
   - Initial operators: `PairSeparable` and `ManyBodyScalar` 3NF/4NF.
   - Initial high-level scope: Set-0 core without W1 derivative contacts.
   - Initial engine is energy-only; radii/proton/charge-radius are
     deferred (O64), with explicit `n/a` output and
     `radii=not-computed` records.
   - No momentum/table/EFT kernels used by the initial engine path; old
     kernels may remain compiled in core for legacy binaries.

## 2. Goals and non-goals

### Goals

- Two usable runners with one shared implementation.
- Set-0 core high-level runs without W1 derivative contacts.
- Low-level explicit analytic term runs.
- 3NF/4NF first-class from day one.
- SVM available as runner options, not a separate service CLI.
- Kernel-independent service/runner boundary ready for the rebuild.
- Metadata-driven command/option/policy surface with no duplicated
  parser/help/record code.
- Clear compatibility path for existing binaries, scripts, examples and
  tests.

### Non-goals for the initial slice

- Derivative contacts in Set-0 W1.
- Momentum/table/EFT kernels, OPE, tensor/pair-wave, Set-1 W1 table.
- Set-1/Set-2 support.
- Legacy table-driven/PPI/W2 paths.
- Full cgv2 command surface and every output/report feature.
- A generic plugin framework before a second kernel backend exists.
- Retiring the compatibility facade before caller parity is proven.

## 3. Architecture

```text
gausscode_core
  numerical/operator/solver algorithms

gausscode_cli
  command/option/job-key metadata, parsers, help, fixture I/O

gausscode_model
  OperatorTerm, OperatorSet, RunRequest, RunResult, result rows

gausscode_engine_api
  engine ports, KernelCapabilities, KernelRegistry/factory
  (TableProvider reserved for later table kernels)

gausscode_engine_analytic
  initial analytic engine: PairSeparable + ManyBodyScalar 3NF/4NF

gausscode_engine_legacy
  optional adapter over current momentum/table/EFT kernels (not initial)

gausscode_engine_next
  rebuilt momentum/table/EFT kernels behind the same ports

gausscode_services
  input adapters, basis, selection, prepare/execute

gausscode_output
  RunResult renderers: CSV/table/record/report/state export

gausscode_runner
  high-level/expert command profiles, registry, dispatch

gausscode / gausscode-expert
  thin entrypoints

compatibility aliases
  dispatch-only wrappers
```

Dependency direction:

```text
core <- model <- engine_api <- services <- runner <- frontends
```

No service or runner depends on a frontend or on legacy kernel headers.
No numerical core depends on CLI, fixture/job parsing, force-set schema or
output formatting.

### Current implemented layer/source map (R266; R292 default CLI; R297/R297a extended isolation)

The R253–R266 implementation splits the plan modules into concrete CMake
targets and source files. The high-level runner (R292 name `gausscode`,
source `cpp/app/Gausscode.cpp`) links only the gausscode libraries below.
R292 compiles the legacy driver/table/inventory/force-set/PPI/SVM-spec
sources into `gausscode_legacy_core` only with
`-DGAUSSCODE_BUILD_LEGACY_CLI=ON` (default OFF). R294/R297/R297a move the
SVM, momentum/table/EFT kernels and their headers into the opt-in
`gausscode_extended` target and `cpp/inc-extended` include root; legacy-only
headers live under `legacy/cpp/inc` with a legacy-only include root. The
default core, engines, services, runner and binaries carry no SVM/table/EFT
or legacy headers or symbols (`TestDefaultIsolation`). See
`extended-api.md` for the include-root and API contract.

```text
L0  Apps / entry points
    cpp/app/Gausscode.cpp (default high-level), cpp/app/GausscodeExpert.cpp
    legacy/cpp/app/GausscodeCgv1.cpp and other legacy apps (opt-in via gausscode_apps)
        |
        v
L1  Runner command / metadata layer
    cpp/src/RunnerCommands.cpp       command dispatch
    cpp/src/RunnerEasy.cpp           easy job/run/capabilities
    cpp/src/RunnerExpert.cpp         expert solve/perturb/basis
    cpp/src/RunnerMetadata.cpp/.h    option/job-key metadata, parsing,
                                     usage, aliases (gausscode_cli)
        |
        v
L2  Runner services / input adapters
    cpp/src/RunnerServices.cpp       loadCoreInputs, prepareCoreRun,
                                     operatorSetFromForceSet, records,
                                     capabilities, shared profile checks
    cpp/src/CoreForceSet.cpp/.h      profile=core inventory reader and
                                     term-level parsing
    cpp/src/BasisService.cpp         typed basis generation/import
    cpp/src/BasisCli.cpp             metadata -> BasisRequest
        |
        v
L3  Engine API / operator model (header-only)
    cpp/inc/gausscode/OperatorModel.h  OperatorSet, RunRequest, RunResult
    cpp/inc/gausscode/Engine.h         Engine port, EngineCapabilities
        |
        v
L4  Engine implementations
    cpp/src/EngineSupport.cpp/.h     shared validation, congruence, rows
    cpp/src/EngineAnalytic.cpp       A=2..4 analytic engine
    cpp/src/EngineCluster.cpp        A=5/6 cluster engine
    cpp/src/Set0CoreEngine.cpp       A=2..6 dispatcher
        |
        v
L5  Numerical / operator core (default: analytic Set-0 primitives only)
    cpp/src/ExplicitSpin.cpp, ClusterSpin.cpp, Solver.cpp,
    Perturbation.cpp, Projector.cpp, GaussianKernel.cpp, ...
    (extended: gausscode_extended -- SVM, Momentum/TablePotential/EFT and
     TableForce/TableSolver/TableKernels; archived in
     legacy/cpp/extended/README.md)
```

| Layer | CMake target(s) | Owns | Must not own |
|---|---|---|---|
| L0 | `gausscode`, `gausscode-expert`; opt-in legacy app targets | entry point, program name, exit code | physics, parsing, validation |
| L1 | `gausscode_runner`; `RunnerMetadata.cpp` in `gausscode_cli` | command dispatch, CLI/job-key metadata, profile orchestration | numerical kernels, force-set schema |
| L2 | `gausscode_services`, `gausscode_basis_service` | input adapters, profile-level validation, `OperatorSet` construction, records/output | solving, matrix elements |
| L3 | `gausscode_model`, `gausscode_engine_api` (INTERFACE) | data contracts and engine port | implementation |
| L4 | `gausscode_engine_support`, `gausscode_engine_analytic`, `gausscode_engine_cluster`, `gausscode_engine_set0` | engine semantics, source assembly, `RunResult` | CLI/inventory parsing, profile policy |
| L5 | `gausscode_core` (default); `gausscode_extended` (opt-in leaf) | analytic Set-0 matrix elements, solvers and kernels in core; SVM, momentum/table/EFT kernels and table-force adapters in extended | CLI, runner, profile rules; core must not own SVM/table/EFT |

Default-core allowlist:

| Area | Stays default (`gausscode_core` and default stack) | Moves to extended (`gausscode_extended`, `cpp/inc-extended`) | Stays legacy-only (`gausscode_legacy_core`/cgv2, legacy option) |
|---|---|---|---|
| Analytic physics | Set-0 analytic primitives, solvers, `DerivativePair`, `ExplicitSpin`/`ClusterSpin`/`SpinLocal` analytic kernels, `Perturbation`, `Taylor`, `Orbital` | none | none |
| Tables/EFT/SVM | none | `Momentum`, `TablePotential`, `EftOperators`, `ExplicitMomentum`, `ExplicitTensor`, `DWave`, `TableForce`/`TableSolver`/`TableKernels`, `ExplicitSpinTable`, SVM headers/sources | none |
| Drivers/apps | `gausscode`, `gausscode-expert`, Set-0 runner/services/engines | extended API/tests (`TestExtendedBackend`, table/EFT tests); stable extended headers under `cpp/inc-extended` | `gausscode_legacy_core` (`OperatorInventory`, `ForceSetMaterialize`, `PerturbativeSector`, `PpiProduction`, `ResponseShapeSvm`, `SvmSpec`), legacy-only headers under `legacy/cpp/inc`, `gausscode_apps`, `legacy/cpp/cgv2/`, old CLIs |
| Tests | analytic/default contract tests (`TestKernel`, ..., `TestPerturbation`/`TestTaylor` analytic cases, `TestTwoRunner*`, `TestDefaultIsolation`) | extended table/EFT/SVM tests (`TestDWave`, `TestEftOperators`, `TestMomentum`, `TestExplicitMomentum`, `TestExplicitTensor`, `TestExtendedBackend`, extended cases of `TestPerturbation`/`TestTaylor`, gated `TestNNProducer`) | legacy tests and section-filtered suites |

`OperatorInventory.cpp`, `ForceSetMaterialize.cpp`,
`PerturbativeSector.cpp`, `PpiProduction.cpp`, `ResponseShapeSvm.cpp`,
`SvmSpec.cpp`, `legacy/cpp/cgv2/` and the old apps remain legacy-only
(`gausscode_legacy_core`, opt-in). Table/EFT kernels and `TablePotential.cpp`
live in `gausscode_extended`, not core or legacy core. All legacy sources
are reached only by the opt-in legacy force-set/CLI paths.

Range consistency is a profile rule, not a force-term rule:

1. `CoreForceSet.cpp` parses and validates each term independently
   (finite strengths, positive `range_fm`, required fields, provenance).
2. `RunnerServices.cpp` enforces cross-term constraints after the whole
   profile is known, for example `R_contact = R_W1` when a derivative
   contact and W1 `SeparablePair` are both present, and optionally
   `R_W1 = R_H0` in strict-correction mode. The expert path must call the
   same validator after building its `OperatorSet`.
3. `EngineSupport.cpp` performs only structural/term-level validation:
   placement, channel, finite parameters, positive range, required pair
   structure and no duplicate contact terms.
4. `ExplicitSpin.cpp` / `ClusterSpin.cpp` evaluate any valid `R > 0`;
   they do not encode profile range policy.

## 4. Representation budget

```text
ForceSet / legacy inventory / fixture+CLI
        | thin input adapters
        v
OperatorSet  (single canonical input IR)
        | compiler / engine adapter
        v
PerturbativeSectorSpec | Interaction/direct request
        | engine ports
        v
legacy kernels | rebuilt kernels
        |
        v
RunResult
        | renderers
        v
CSV / table / record / report / state
```

Allowed representations:

1. external input formats: `ForceSet`, `OperatorInventory`, fixture/CLI;
2. one canonical input IR: `OperatorSet`;
3. one execution contract per engine: `PerturbativeSectorSpec`, direct
   `Interaction`/request;
4. one run envelope/result: `RunRequest`, `RunResult`;
5. one kernel boundary: engine ports/contributions.

Anything else is merged or deleted. In particular:

- no `HamiltonianSpec`;
- no parallel `OperatorSpec` beside `ForceSetMaterialization`;
- no app-local `Options` or record builders;
- no kernel types in service/runner headers.

## 5. Initial operator scope

### High-level `gausscode`

Set-0 core only:

| Operator | Placement | Notes |
|---|---|---|
| `PairSeparable` | H0 (`NNCommon`), W1 (`SeparablePair`) | analytic separable pair |
| `ManyBodyScalar` body rank 3 (`3NF`) | H0 and W1 | `kappa` + `strength` |
| `ManyBodyScalar` body rank 4 (`4NF`) | H0 and W1 | A=3 zero/absent, A=4 active |
| derivative contacts | legacy table path disabled in core; R269 analytic `DerivativePair` landed for Set-0 core W1 S^(2) (A=2 L=0, A=3/4 explicit L=0/1/2, A=5 S/P, A=6 L=0) | O63 partial |
| tables/OPE/tensor/momentum | not initial | add later behind engine port |

Set-0 core W1 therefore contains the separable pair plus 3NF/4NF; it is
not empty after disabling contacts. For A=3/4 explicit `L>0` primitives,
`ManyBodyScalar` terms with `b=A` have an empty spectator space and
vanish (A=3 3NF and A=4 4NF); A=4 3NF remains nonzero. This projector
convention is preserved and tested at L=1/2.

### Low-level `gausscode-expert`

- Explicit analytic terms first:
  - separable/local/spin-local pair terms;
  - scalar many-body 3NF/4NF;
  - direct and perturbative runs where supported.
- SVM exposed as options in the legacy/extended backend only since R294:
  - `--reference-svm` / `reference_svm`;
  - `--response-svm` / `response_svm`;
  - candidate, checkpoint and seed options.
- Basis generation/import is a `basis` command or option backed by
  `BasisService`, not a separate service binary.
- Table/EFT/tensor/legacy kernels are added later behind the registry.

### Per-A capability

- A=2: no many-body terms.
- A=3: 3NF active; 4NF zero/absent behavior preserved.
- A=4: both 3NF and 4NF active.

## 6. Derivative contacts decision

**Decision:** disable the W1 derivative-contact terms in the new Set-0
high-level profile.

Consequences:

- A new `set0-core` inventory/profile omits `c1s0-w1` / `c3s1-w1`;
  the existing full Set-0 inventory remains available as a
  legacy/reference profile and is not re-baselined silently.
- Set-1/Set-2 and their contacts remain outside the initial scope and
  inherit the later contact redesign.
- The shared cgv2 force-set schema gains an explicit `profile = core`
  profile (Set-0 only) that accepts the derivative-free `set0-core`
  inventory and rejects contact/table terms; default Set 0/1/2
  validation stays strict.

### Set-0 core golden rows

Numeric golden rows for Set-0 core are generated with a temporary copy
of the default Set-0 inventory in which the W1 derivative-contact
strengths are set to `0.0`. The current solver accepts finite zero
strengths, and the contact operator path skips zero-strength terms, so
this gives a derivative-free numerical baseline without weakening schema
validation or adding a test-only solver harness.

The target `set0-core` inventory still omits the contact terms. Because
zero-strength contacts remain in source metadata, labels and table
provenance, golden-row comparison should distinguish:

- numeric fields (E0/E1/E2/ranks/response/source splits), which should
  match the derivative-free computation; radii are ignored because the
  initial engine defers them (O64);
- metadata/record fields, which may still show the temporary contact
  terms and must be defined separately for the `set0-core` profile.

**Open item to file once the two-runner structure is in place:**
Proposed **O63 (high priority)** — redesign the derivative-contact
potential with a better analytic implementation; the current
momentum-table/EFT contact implementation is rejected for the new
structure; restore 1S0/3S1 contacts to Set-0 W1 only after the new design
and validation.

**R269 status:** the analytic core operator `DerivativePair` now lands
for W1 in the two-runner `profile=core` schema (fields
`derivative_singlet_strength`/`derivative_triplet_strength` in
MeV fm^2, common `range_fm`, `regulator`, `source`) with the shared
parser/runner/engine plumbing, A=2 L=0 and A=3/4 explicit L=0/1/2
(R280/R281), A=5 S/A=6 L=0 cluster and A=5 P linear S^(2) kernels,
expert single-use `--derivative-pair
C2S,C2T,R`, capability flag/source token `pair.derivative` and warn-only
`range_warnings=derivative_w1,w1_h0`. Dedicated
`set0/*-core-c2.inv` and `core-c2-golden.txt` leave `set0-core.inv` and
`core-golden.txt` unchanged. The legacy table `DerivativeContact`,
Set-1/Set-2 contacts and broader P-wave/SD/generic analytic partial
waves remain outside this slice; the A=5 P cluster linear table oracle
also needed the Gaussian-moment mean-product factor 2 fixed for parity,
and R270 extends that correction to the explicit A=3/4 L=1 table kernel
together with its `3/(4 pi)` normalized-linear harmonic factor.

## 7. Naming scheme

| Surface | Convention |
|---|---|
| Binaries | `gausscode`, `gausscode-expert` |
| High-level commands | `job`, `run`, `capabilities`, `template`, `defaults`, `manybody` |
| Low-level commands | `solve`, `perturb`, `basis` |
| CLI options | kebab-case: `--pair-h0`, `--derivative-pair`, `--stop-at`; legacy/extended: `--reference-svm`, `--response-svm` |
| Job keys | snake_case: `pair_h0`, `stop_at`; legacy/extended: `reference_svm`, `response_svm` |
| Operator families | C++ CamelCase; stable dot IDs in records |
| Channels | existing tokens: `1S0`, `3S1`, `3P0`, `SD`, `DS`, `D3D1` |
| Placement | `H0`, `W1`, `W2` |
| Legacy labels | preserve as aliases: `c1s0-w1`, `c3s1-w1`, `nn-h0`, `pair-w1` |
| Modules | `gausscode_*` names as above |

Operator family IDs: `PairSeparable`, `DerivativePair`, `ManyBodyScalar`
(legacy table `DerivativeContact` outside the core model); record/source
IDs `pair.separable`, `pair.derivative`, `manybody.scalar`; the legacy
table contact keeps `contact.derivative`. `--response-candidates` /
`response_candidates` follow the same kebab/snake convention.

Canonical model naming:

```text
OperatorTerm   one operator entry
OperatorSet    terms + table references + provenance
RunRequest     system/basis/sector + OperatorSet + selection/run options
RunResult      rows/observables/diagnostics/provenance
```

## 8. Initial implementation phases

### Phase 0 — Architecture record and scope freeze

- Ensure `docs/two-runner-plan.md` is indexed from `docs/README.md`;
  mark `docs/archive/cgv1-app-split-plan.md` as superseded for the next
  phase while preserving its R226-R233 history.
- Record the two-runner/B-lite decision, representation budget, naming
  scheme and Set-0 core scope in `docs/worklog.md`.
- Prepare O63 wording for the derivative-contact redesign; file it high
  priority once the runner structure exists.
- Adopt the new `set0-core` inventory profile and define the
  derivative-free validation mechanism before changing examples/tests.
- Define the temporary zero-strength-contact inventory procedure for
  Set-0 core numeric golden rows (see section 6).
- No numerical behavior change.

### Phase 1 — Metadata runner framework

- Extend `gausscode_cli` metadata from job keys to command/option specs:
  names, aliases, types, defaults, allowed values, profiles, conflicts,
  requirements, deprecation/alias mappings.
- Add `gausscode_runner` library:
  - `CommandRegistry`;
  - `CommandContext`;
  - shared `prepare`/`execute`/`render` dispatch;
  - profile selection (`high-level`, `expert`).
- Keep the existing `gausscode` facade binary behavior unchanged during
  the initial phases. Add:
  - `gausscode-expert` (expert profile);
  - a temporary high-level entrypoint `gausscode-easy` until Phase 5
    promotes the high-level profile to the `gausscode` name; keep
    `gausscode-cgv2` behavior unchanged until migration.
- Old binaries keep their current behavior initially and become
  dispatch-only aliases only in Phase 5; no behavior change in Phase 1.
- Tests:
  - metadata completeness (every option has parser/handler/help);
  - profile command sets;
  - help/usage generation;
  - no duplicate parser/record builder;
  - alias dispatch smoke.

### Phase 2 — Model, engine API and analytic backend

- Add `gausscode_model`:
  - `OperatorTerm`, `OperatorSet`;
  - `RunRequest`, `RunResult`;
  - shared result rows.
- Add `gausscode_engine_api`:
  - minimal engine port (`capabilities`, reference/perturbative solve);
  - `KernelCapabilities`;
  - simple factory/registry (one implementation; expand later).
- Add `gausscode_engine_analytic`:
  - `PairSeparable`;
  - `ManyBodyScalar` 3NF/4NF;
  - H0/W1 placement;
  - direct and perturbative paths needed by the thin slice.
- Tests:
  - operator assembly;
  - 3NF/4NF H0 and W1;
  - A=3 4NF zero/absent;
  - A=4 4NF active;
  - capability rejection for contacts/tables/EFT;
  - engine conformance/golden matrices.

### Phase 3 — Set-0 core high-level vertical slice

- Add Set-0 core profile/inventory without W1 derivative contacts; keep
  the existing full Set-0 inventory as reference.
- Initial engine/output is energy-only: matter/proton/charge radii are
  not computed; output prints explicit `n/a` and the record carries
  `radii=not-computed`; radius-dependent options/observable tolerance are
  rejected. File O64 for the deferred radius work.
- Generate Set-0 core numeric golden rows from a temporary copy of the
  Set-0 inventory with W1 derivative-contact strengths set to `0.0`;
  store them as a new fixture with provenance, leaving full Set-0 rows
  untouched. Compare only energies/ranks/response/source splits first
  and ignore radius fields; define derivative-free metadata expectations
  separately.
- Implement high-level commands:
  - `job`;
  - `run`;
  - `capabilities`;
  - optionally `template`/`defaults`/`manybody` if metadata makes them
    cheap.
- Shared output via `gausscode_output`:
  - CSV;
  - table;
  - record;
  - preflight `--check`/`--explain`.
- File O63 high priority once the runner structure is in place.
- Tests:
  - Set-0 core golden rows;
  - capability rejection for disabled contacts/tables/EFT;
  - high-level command metadata/alias tests;
  - `check-all` gate.

### Phase 4 — Low-level expert and SVM options

- Implement `gausscode-expert`:
  - `solve` for explicit analytic terms;
  - `perturb` for explicit analytic H0/W1;
  - `basis` command/option backed by `BasisService` (can follow if the
    first slice is too large).
- Add SVM as runner options:
  - reference SVM end-to-end for the analytic engine (initial scope);
  - fixed-basis solves are primary for A<=6; existing A=3/4 L=0
    reference SVM is unchanged, L=1 reuses `referenceOrbitalL=1`, L=2
    reference SVM is rejected explicitly, and response SVM remains
    force-agnostic/unextended; SVM scaling/checkpoint expansion is
    deferred (O68);
  - response-SVM option/service boundary now; full response selection
    is the next sub-slice, not a separate CLI.
- Tests:
  - high-level Set-0 core vs equivalent low-level explicit terms parity;
  - reference SVM option/record/checkpoint smoke;
  - response-SVM option metadata/capability tests;
  - metadata profile tests.
- R294 amendment (landed): SVM is removed from the default two-runner
  surface and moved behind `GAUSSCODE_BUILD_EXTENDED_PHYSICS` (implied by
  `GAUSSCODE_BUILD_LEGACY_CLI=ON`; `gausscode_extended` is a leaf
  library the default stack must not depend on). The SVM option/record/
  checkpoint bullets in this phase now describe the legacy/extended
  backend only; the default runner rejects those flags and job keys.
  Legacy `gausscode-svm`, cgv1/cgv2 and `TestSvm`/`TestResponseSvm`
  retain the coverage.

### Phase 5 — Migration and compatibility

- R292 Stage 1 (landed): promoted the high-level profile to the default
  `gausscode` name, retired the temporary `gausscode-easy` target, and
  moved the old facade (`build/legacy/gausscode`, target `gausscode-cgv1`),
  `gausscode-cgv2`, `legacy/cpp/cgv2/`, the old helper apps, `gausscode_legacy_core`,
  legacy tests and Python UI/runner/fit tests behind
  `-DGAUSSCODE_BUILD_LEGACY_CLI=ON` (default OFF). The default test
  surface is the two-runner tests plus retained core physics tests.
  Dispatch aliases, caller migration and eventual deletion remain below
  and in O59/O66.
- Add dispatch-only aliases:
  - `gausscode-cgv2` -> `gausscode`;
  - `gausscode-direct`/`gausscode-legacy`/`gausscode-svm`/`gausscode-basis`
    -> `gausscode-expert` commands/options.
- Migrate callers:
  - `scripts/gausscode_run.py`;
  - `scripts/gausscode_ui` (frozen/deprecated; migrate or retire);
  - examples and docs commands;
  - tests using `GAUSSCODE_BINARY` where appropriate.
- Complete O59 caller inventory and parity evaluation.
- Add state export/`--pt-report`/extra output formats only as needed for
  parity; keep them shared services, not app-local logic.

### Phase 6 — Incremental kernels (after initial structure)

R263/R264 insert the derivative-free A=5/6 Set-0 cluster engine ahead of
the advanced W1 kernels: canonical system name `a5` (legacy `n-alpha`
fixture system lines map to `a5`; user system keys use `a5`), **A=5 S/P
with P the default** (Pauli blocking), and **A=6 L=0**; R264 lands the
selected-component cluster engine (energy-only) and shared capability
block. A=5/A=6 SD channels are deferred; advanced W1 tensor/OPE/p-wave
sources and SD channels, together with the dependent L=2 candidate-shape
response SVM (`--response-candidates`), remain tracked as high-priority
O65.

- Add kernels behind the engine port/registry (`gausscode_engine_next`):
  - derivative contacts after O63 redesign;
  - tables/Set-1 W1 table;
  - OPE;
  - tensor/pair-wave;
  - Set-1/Set-2.
- Keep the legacy A adapter optional; do not make new services depend on
  it.
- Contract tests: legacy-vs-next parity on common cases.

### Phase 7 — Cleanup

- Remove old service CLIs/aliases and the compatibility facade after
  parity. R265 already decoupled the two-runner services from
  `cgv2_force_sets` via the gausscode-owned `CoreForceSet` reader; R292
  gated the old facade/cgv2/legacy core/CLIs and legacy tests behind
  `GAUSSCODE_BUILD_LEGACY_CLI=ON` so the default build is clean. Deleting
  the opt-in legacy layer, its tests/docs and remaining callers is still
  tracked as O66.
- Close O59/O60/O61/O66 as appropriate.
- Update docs/open-items/worklog.

## 9. Tests and gates

- Contract tests at every boundary:
  - input adapter -> `OperatorSet`;
  - `OperatorSet` -> execution spec/engine;
  - engine -> `RunResult`;
  - `RunResult` -> CSV/table/record.
- High-level vs low-level parity for equivalent inputs.
- Metadata completeness and profile command tests.
- Capability rejection for unsupported contacts/tables/EFT.
- 3NF/4NF tests:
  - A=3 4NF zero/absent;
  - A=4 4NF active;
  - H0/W1 placement;
  - kappa/strength scaling.
- Set-0 core numeric golden rows from the temporary zero-strength
  contact inventory; compare energies/ranks/response/source splits only,
  ignore radius fields; no re-baseline of full Set-0 rows.
- Explicit `n/a` radius rendering and rejection of radius-dependent
  options in the initial engine.
- Reference SVM end-to-end; response-SVM option/metadata tests.
- SVM option/record/checkpoint tests.
- `clang-format`, `git diff --check`, Markdown link check, full
  `check-all` before each landed split.

## 10. Open decisions for implementation

- Exact `OperatorSet` field set and whether `ForceSetMaterialization` is
  evolved or replaced.
- Engine-port granularity: one facade vs separate direct/perturbative/
  selection ports.
- Response-SVM implementation split after the initial option/service
  boundary.
- Final option names/aliases (`--reference-svm` vs `--svm-reference`).
- Whether the legacy A adapter is linked initially or kept optional.
- State export/`--pt-report` timing.
- Set-1/Set-2 contact policy after O63.
- Which old binaries remain reference-only vs aliases.
- Exact output schema for explicit `n/a` radii and reduced initial
  columns.
- O64 radius/proton/charge-radius implementation timing after the Set-0
  core vertical slice.

## 11. Acceptance criteria

- Two runners share one runner framework; no duplicated parser/output/
  orchestration.
- High-level Set-0 core runs without W1 derivative contacts or
  table/EFT kernels used in its runtime path.
- Low-level default runner supports explicit analytic operators; SVM
  options are legacy/extended-only since R294 (no default stack
  dependency on `gausscode_extended`).
- 3NF and 4NF work in H0 and W1 from the start, with A=3 4NF zero/absent
  behavior preserved.
- Initial engine is energy-only; radii output is explicit `n/a`,
  record `radii=not-computed`, and radius-dependent options are rejected
  (O64).
- Services/runners depend only on `OperatorSet`, `RunRequest`/
  `RunResult` and engine ports.
- Unsupported contacts/tables/EFT terms produce clear capability errors.
- Contract tests cover input adapters, engine boundaries, metadata
  completeness and legacy/new backend parity.
- O63 is filed high priority (derivative-contact redesign); O64 is filed
  for deferred radii.
- Existing full Set-0 behavior remains available as a reference until
  deliberately re-baselined.

## 12. Documentation and open-items updates

- Add `docs/two-runner-plan.md`; index it in `docs/README.md`.
- Mark `docs/archive/cgv1-app-split-plan.md` as superseded for the next
  phase.
- Update `docs/open-items.md`:
  - O59 evaluation scope includes the two-runner caller inventory;
  - O60 residuals remain;
  - O61 Set-1 policy remains parked;
  - O63 derivative-contact analytic redesign (high priority);
  - O64 deferred radii/proton/charge-radius for the new analytic engine.
- Update `docs/worklog.md` with the architecture decision and phase
  records.
