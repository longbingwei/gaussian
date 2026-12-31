# Plan: cgv2-first CLI migration and cgv1 app split

Status: implemented on branch `migrat`, 2026-12-25 (O58 done,
R226-R233). R232 audit follow-up completed the handler-level split into
`GausscodeDirectHandler.cpp`/`GausscodeLegacyHandler.cpp`, the
`gausscode_apps` library boundary, metadata-authoritative cgv2 keys,
content-based legacy routing and doc/help cleanup. R233 moved the cgv2 CLI source into `cpp/app` while preserving the
`build/cgv2/gausscode-cgv2` path; O59 remains open for the later
evaluation of retiring the compatibility facade. Superseded for the next
restructuring phase by `docs/two-runner-plan.md` (R250).

## Decisions

- **O58 is the umbrella**: cgv2-first CLI migration and cgv1 app split.
  **R226 is phase 0**: cgv2 job-file ergonomics (`template`,
  `job --explain`, diagnostics). R226 is not an app split.
- **cgv2 is the primary user-facing CLI for Set 0/1/2 force-set jobs** and
  stays force-set-only.
- **The cgv1 app is feature-frozen and behavior-frozen**, but it is
  deliberately decomposed in place. No new user-facing modes are added to
  it.
- **The `gausscode` binary remains a permanent thin in-process
  compatibility facade** after migration. O59 evaluates whether it can be
  retired later.
- **`gausscode_core` is numerically/operator unchanged.** Shared CLI/job
  and fixture/basis helpers go into a new `gausscode_cli` library that
  depends on core.
- **Full split over time**: `gausscode-cgv2`, `gausscode-basis`,
  `gausscode-svm`, `gausscode-direct` are user-facing/reference apps;
  `gausscode-legacy` is test/reference-only; `gausscode` remains the
  compatibility facade.
- **The Python UI is frozen and deprecated.** No new systems (including
  A=4) are added; it remains tested and documented until native
  replacements make retirement reasonable.

## W2 clarification

In the perturbation expansion

    H(lambda) = H0 + lambda W1 + lambda^2 W2

the second-order energy is

    E2 = <0|W2|0> + <0|W1|psi1>.

The direct W2 term is simply first-order perturbation theory with W2; the
iterated W1 term is already computed by cgv2's `--stop-at W2`. cgv2
currently has no explicit W2 placement, only H0 and W1. If explicit W2 is
ever needed in cgv2, inserting it as a direct expectation is straightforward
and does not justify a user-facing legacy app. Legacy W2/N2LO/PPI/
table-driven paths (full contact kernels, W2 4NF, FittedShift, W2 table/
tensor pieces) stay in the test/reference layer.

## Goals

1. Make cgv2 the clear front end for force-set jobs, with self-documenting
   job files (`template`, `--explain`, better diagnostics).
2. Stop growing the cgv1 app and decompose it into focused apps without
   changing numerical results or breaking scripts/examples/tests.
3. Share CLI/job metadata and fixture/basis I/O through `gausscode_cli`,
   with per-front-end key policies, so apps do not duplicate key lists.
4. Preserve a permanent compatibility path through `gausscode` while making
   the split apps independently usable.

## Non-goals

- No rewrite of the numerical core.
- No new Python UI systems.
- No immediate removal of the `gausscode` binary.
- No change to committed examples or reference rows except under an
  explicitly validated migration.
- No user-facing legacy CLI for explicit W2/N2LO/PPI/table-driven paths.

## Current structure

`cpp/app/Gausscode.cpp` is about 3.1k lines and owns six responsibilities:

| Lines | Responsibility |
|---:|---|
| 42-100 | hand-written `usage` |
| 102-285 | parsing helpers |
| 286-406 | `parseFlags` for every system/mode |
| 407-612 | `parseJob` and hand-maintained key lists |
| 742-1283 | basis generation/import (`runBasisCommand`, `writeFixtureFile`) |
| 1283-1959 | SVM driver (`runSvmCommand`) |
| 1974-2107 | perturbative report |
| 2108-3128 | `main`: direct solves, perturbation, cluster, output, dispatch |

Both basis and SVM also use app-local fixture-writing helpers
(`FixtureSpec`, `writeFixtureFile`, width/direction readers and seed
parsing); those helpers must move into the shared library before either
app is extracted.

`legacy/cpp/app/GausscodeCgv2.cpp` (moved from `cgv2/app/` in R233 and to `legacy/cpp/app/` in R298a) is about 984 lines and owns the force-set
front end: capabilities, run, job, defaults, manybody, state export and
`job --check`.

## Target architecture

```
gausscode_core        numerical/operator backend (unchanged)
gausscode_cli         shared job metadata/parsers, front-end policies,
                      fixture/basis I/O, template/explain helpers
gausscode-cgv2        primary force-set CLI (Set 0/1/2, force-set-only)
gausscode-basis       basis generation/import
gausscode-svm         SVM driver
gausscode-direct      direct-Hamiltonian solves
gausscode-legacy      legacy W2/N2LO/PPI/table-driven test/reference tool
gausscode             permanent thin compatibility facade
```

### Shared schema definition

"Shared schema" means shared **key metadata and scalar parsers** plus
**per-front-end allowed-key sets and strict/warn policies**. It does not
mean one unified `Options` type or identical accepted keys:

- cgv2 stays strict and force-set-only;
- cgv1/cgv2 legacy behavior preserves warning/provenance semantics;
- template/explain use the same metadata with front-end-specific policies.

## Phased roadmap

### R226 - cgv2 job-file ergonomics (phase 0, not an app split)

Scope:

- `gausscode-cgv2 template SYSTEM [--force-set N] [--sector ...] [--out FILE]`
  writes a commented force-set job template with defaults, allowed values
  and a sector example. `--force-set` defaults to 0. Dense/legacy
  templates are rejected with a pointer to the reference apps. No physics
  defaults are invented.
- `gausscode-cgv2 job FILE --explain` prints resolved values, defaults for
  omitted keys, sector/`two_mt` derivation, dependency paths, output keys
  and provenance without solving.
- Better diagnostics: unknown-key suggestions (`trap` -> `omega0`,
  `stop` -> `stop_at`, `protons` -> `two_mt`) and allowed-value lists for
  `system`, `force_set`, `stop_at`, `format`, `eigensolver`, `channel`,
  `sector`.
- Optional `gausscode-cgv2 job --keys [SYSTEM]` help listing.
- Include a minimal key-metadata seed explicitly marked as the R227 input.
- Freeze/deprecate the Python UI in docs; no new cgv1 modes.
- File/refresh O58 (umbrella) and O59 (facade retirement evaluation).

Tests/docs:

- `TestCgv2Cli`: template parses and passes `job --check`; `--explain`
  output; suggestions/allowed-value errors; existing job tests unchanged.
- Update `docs/manual.md`, `docs/forces.md`, `docs/cgv2.md`, `docs/ui.md`,
  `docs/testing.md`, `docs/worklog.md`, `docs/open-items.md`.
- Full `check-all` because CLI output changes; clang-format; docs link
  check; `git diff --check`.

### R227 - shared `gausscode_cli` library and front-end policies

Scope:

- Promote the R226 metadata seed into `gausscode_cli`.
- Move shared scalar parsers and fixture/basis I/O out of the cgv1 app:
  `FixtureSpec`, `writeFixtureFile`, width/direction readers, seed parsing,
  shared basis helpers.
- Define per-front-end allowed-key sets and strict/warn policies; keep
  cgv1 `Options` split by domain internally and keep cgv2's own resolved
  force-set options separate.
- Generate usage/help for the new apps from metadata; keep behavior parity.

Tests/docs:

- `TestJobFile`/`TestCgv2Cli` parity; warnings/exit/text unchanged where
  promised.
- `TestJobSchema` for metadata, defaults, allowed values and per-front-end
  policies.
- Full gates.

### R228 - `gausscode-basis`

Scope:

- Move `runBasisCommand`, basis import and fixture writing out of
  `Gausscode.cpp` into a thin `gausscode-basis` app over `BasisGen`,
  `Fixture` and `gausscode_cli` fixture I/O.
- Keep `gausscode basis` as a compatibility alias/facade.
- Until this phase, `gausscode basis` is the documented temporary
  basis-generation path; "cgv2 primary" applies to force-set runs, not
  basis generation.

Tests/docs:

- `TestBasisGen`/CLI parity against the old `gausscode basis` output.
- Update manual/forces/testing/examples and CMake targets.
- Full gates.

### R229 - `gausscode-svm`

Scope:

- Move `runSvmCommand` into a thin `gausscode-svm` app over the SVM
  library and shared fixture I/O.
- Keep `gausscode svm` as a compatibility alias/facade.

Tests/docs:

- `TestSvm`/CLI parity against the old `gausscode svm` output.
- Update docs/CMake.
- Full gates.

### R230 - `gausscode-direct`

Scope:

- Before extraction, carve `main` into explicit handlers (direct,
  perturbative/legacy, basis, SVM) and a shared run-config/validation
  pipeline; direct and perturbative branches are interleaved today.
- Extract direct-Hamiltonian solve orchestration from `main`,
  `parseFlags` and `parseJob` into `gausscode-direct`; split by
  system/mode (SU(4), spin-local explicit, cluster, direct separable pair)
  rather than one giant dispatcher.
- Define facade routing:
  - no `inventory` -> direct;
  - `inventory` with legacy `prescription` -> legacy reference tool;
  - `inventory` with `force_set`/Set 0/1/2 -> cgv2/policy-defined path.
- Keep `gausscode <system>` and `gausscode job` as compatibility facades.

Tests/docs:

- `TestCli`/reference-data parity; direct-solve golden rows unchanged.
- Update docs/CMake/scripts.
- Full gates.

### R231 - `gausscode-legacy`, facade simplification and O59

Scope:

- Extract legacy prescriptions/table-driven/PPI/W2 paths into a
  `gausscode-legacy` test/reference tool (not a user-facing app).
- Simplify the permanent `gausscode` facade to dispatch to shared
  entry points; keep it in-process and behavior-compatible.
- Migrate scripts/examples/tests only where needed; reference data stays
  validated.
- O59 evaluates retirement of the facade after migration, including
  remaining callers (`scripts/gausscode_run.py`, examples, tests,
  reference-data generation) and whether new apps/cgv2 cover the user
  workflows.

Tests/docs:

- Migration parity for every caller; reference-data check.
- Update README/manual/forces/testing/cgv2/ui docs.
- Full gates.

## Compatibility rules

- `gausscode` uses in-process shared entry points (not exec) and preserves
  exact stdout/stderr/exit behavior.
- Each extraction is a vertical slice with behavior parity and its own
  tests/docs.
- cgv2 stays force-set-only; basis/SVM/direct/legacy stay in their apps.
- `gausscode basis` remains the temporary basis path until R228.
- Full gates for each app addition; update capability maps and manuals in
  the same split.
- Do not rewrite committed examples/reference rows unless a migration is
  explicitly validated.

## Risks

- **Duplication:** without `gausscode_cli` as the single metadata/parser/
  fixture-I/O home, each app recreates the cgv1 maintenance problem.
- **Schema policy drift:** shared metadata must not erase cgv2 strictness
  or cgv1 warning/provenance behavior.
- **Direct-solve extraction:** the ~1,000-line `main` is the riskiest part;
  split handlers first, then extract.
- **Routing ambiguity:** dense, force-set, and legacy-prescription jobs
  must have explicit owners before facade simplification.
- **Reference-data churn:** preserve `gausscode` behavior until O59.

## Residual non-blocking risks (R232 audit; O60)

- **Mode-specific help:** `gausscode-direct` and `gausscode-legacy` reuse
  the shared cgv1 usage text with only the program name substituted; the
  help still lists `basis`/`svm` subcommands that those apps reject.
- **Legacy report header:** `gausscode-legacy --pt-report` still writes
  the generic `gausscode perturbative report` header.
- **Partial source decomposition:** direct and legacy handlers are separate
  source files, but `GausscodeMain.cpp` still owns shared parsing, routing,
  output and record construction; further extraction of the record/output
  layer is possible.
- **Structural metadata coverage:** the cgv2 metadata parser-coverage test
  checks that every metadata key has a parser branch, not the semantic
  correctness of each parser (covered by existing tests).
- **Text-sniff routing:** legacy routing detects `force_set =` vs
  `prescription =` at the inventory text level; the full inventory parser
  still validates later.
- **Legacy binary visibility:** `gausscode-legacy` is still built as a
  user-facing binary despite being documented as test/reference-only.
- **Future nn2b-table compatibility (O61):** Set-1 W1 table / nn2b table
  compatibility is deferred; no behavior change has been made.

## Open-items pointers

- **O58** (done): umbrella "cgv2-first CLI migration and cgv1 app split";
  R226-R232 implemented and gated.
- **O59** (open): evaluate retirement of the permanent `gausscode`
  compatibility facade after the O58/R231 migration.
- **O60** (open): residual non-blocking R232 migration risks listed above.
- **O61** (parked): deferred nn2b-table compatibility / Set-1 W1 table
  policy decision.
