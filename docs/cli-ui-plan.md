# CLI output and job-runner design plan

Status: agreed design plan (O47, 2026-12-22); implemented: native table
output R170, Python report R171, Python job runner R173 (audit fixes
R176: job-mode `--format`, compare sorting and filtered plotting), and the
deuteron-first Python UI layer R191 (O55). This plan covers human-readable
CLI output, Python report tooling, job-runner conventions and the UI
layer. It does not change the physics contract, solver drivers or
canonical CSV/record formats.

## Goals and non-goals

Goals:

- make interactive results readable without parsing 16- or 47-column
  CSV rows by eye;
- keep the existing CSV and run-record formats stable for golden rows,
  scripts and provenance;
- keep the C++ CLI as the single source of truth for physics, job
  parsing, canonical output and record writing;
- add Python only for analysis, multi-run reporting, dependency
  display/preflight and orchestration.

Non-goals:

- no Python reimplementation of the solve path or replacement of
  `gausscode job`/`gausscode-cgv2 job`; Python invokes the native job
  commands instead of translating keys into flags;
- no import of the frozen `legacy/fewbody_cg` package in new tooling;
- no duplicate physics defaults or fixture/inventory schema parsing in
  Python (dependency discovery is lexical only);
- no JSON format until a concrete consumer needs structured metadata
  beyond CSV.

## Layer split

```text
C++ gausscode CLI
  |- canonical physics run and job-file parsing
  |- machine output: CSV, run record, --pt-report
  `- explicit human output: --format table
Python analysis tooling
  |- scripts/gausscode_report.py: inspect/filter/compare CSV outputs
  |- scripts/gausscode_run.py: presets, invocation, logs, batch summary
  `- scripts/gausscode_ui.py: deuteron dependency manifest,
     `job --check` preflight, run directory and interactive form
```

The existing cgv1 CSV is a machine format and remains the
compatibility/oracle format. It should not be replaced by a Python
front end.

## Native human-readable output

Add explicit format selection to the solve and `job` CLI:

```text
gausscode ... --format csv     # existing default, unchanged
gausscode ... --format table   # compact human output
```

- Job key `format = csv | table` mirrors the flag.
- The default remains `csv`, preserving existing scripts and reference
  tests.
- `--csv PATH` continues to write CSV as before. `--format table`
  writes to stdout initially; a generic `--output PATH` is deferred.
- A separate C++ renderer (for example `Report`/`TableOutput`) consumes
  `LevelRow` and `PerturbativeRow` directly. It must not parse CSV or
  recompute physics.
- Dense-solve tables show used columns: system, channel, `h0_mev`,
  index, shapes, rank, energy, matter radius and any present optional
  alpha/relative energy or proton/charge radii.
- Perturbative tables show the compact energy/radius breakdown
  (`E0`, `E1`, `E2` direct/iterated/total, cumulative, radii and deltas),
  with force-set/table provenance summarized in a short header or footer
  instead of repeating all 47 CSV columns per row.
- Full provenance stays in `--record` and `--pt-report`; CSV column
  order, values, CRLF endings and record fields remain byte-for-byte
  unchanged.
- Formatting is deterministic: aligned columns, units in headers, stable
  precision and pinned tests. Exact column widths and header/footer
  wording are implementation choices pinned by those tests.
- This first pass covers solve and `job` output; human output for `svm`,
  `basis` and `ExportNN` is out of scope unless added as a later item.

## Python analysis report

Add `scripts/gausscode_report.py` as a standalone post-processing tool:

- read existing CSV by header name, supporting both 16-column solve
  rows and 47-column perturbative rows;
- select or reorder columns, filter by system/channel/trap, sort and
  render aligned text/Markdown tables;
- compare multiple CSV files and summarize deltas or convergence scans;
- optional plotting when NumPy/matplotlib are available;
- standard-library core, no `legacy/fewbody_cg` imports, no solver
  invocation.

This follows the role of `../faddeev/fdv2/nn2b/script/phase.py`: a
companion reader/presenter for saved output, not a CLI wrapper.

## Python job runner

Add one thin runner, `scripts/gausscode_run.py`, rather than separate
shell scripts such as `a3.sh` or `a4.sh`. Python gives cross-platform
subprocess/path handling, dry-run, batch summaries and shared CSV
handling; shell remains appropriate only for repository-local pinned
example generation.

Presets map system aliases to committed example jobs:

| preset | job |
|---|---|
| `a2`, `deuteron` | `examples/jobs/deuteron.job` |
| `a3`, `triton` | `examples/jobs/triton.job` |
| `a4`, `alpha` | `examples/jobs/alpha.job` |
| `a5`, `nalpha` | `examples/jobs/nalpha.job` |
| `a6` | `examples/jobs/a6.job` |

Rules:

- Job files remain the source of truth; the preset table stores only
  aliases/job paths to the smoke jobs in `examples/jobs`, never physics
  defaults. Force-set and other jobs are selected with `--job FILE`.
- `--job FILE` overrides the preset. Trailing `key=value` arguments are
  forwarded unchanged to `gausscode job`.
- Preflight checks the binary and basis fixture. Missing generated
  fixtures print the exact setup command instead of silently generating
  data; a later `--prepare` option may run fixture generation explicitly.
- Each run uses an explicit output directory and writes the canonical
  CSV, optional record, resolved job/command snapshot, log and optional
  batch `summary.json`. Console output uses native `format=table` once
  available.
- `--threads N` sets `OMP_NUM_THREADS`; `OPENBLAS_NUM_THREADS=1` is the
  default for stable runs. Multiple targets run sequentially by default;
  optional `--workers N` runs independent jobs in parallel without
  oversubscribing OpenMP.
- Support `--dry-run`, batch status summary and nonzero exit if any job
  fails; continuing after failure is the default, with an optional
  fail-fast mode.
- The runner stays thin: no physics parameter parsing, no CSV schema
  logic, no frozen-Python/legacy imports and no replacement of
  `gausscode job`.

## Python UI layer (deuteron first, R191)

`scripts/gausscode_ui.py` (executable launcher, standard library only) and
`scripts/gausscode_ui/` are the user-facing deuteron UI. The layer is
deliberately narrow for the first trial:

- **Delegation rules:** the UI never reimplements physics or translates
  job keys into flags; `gausscode-cgv2 job` (force-set jobs, key
  `inventory` present) and `gausscode job` (dense jobs) are the only
  execution paths. Gaussian basis generation is delegated to the native
  `gausscode basis`/`basis import` commands; the UI starts jobs from the
  committed `examples/force-sets/setN/deuteron.job` templates so no A=2
  schema rules or physics defaults live in Python.
- **Discovery only:** Python reads the job file with `JobFile`
  conventions (`#` comments, `&` continuation, last key wins), collects
  `basis`, `inventory`, optional `nn_table_w1`/`nn_table`, and `table=`
  tokens on inventory lines resolved relative to the inventory directory,
  checks existence and computes SHA-256. No fixture/inventory schema is
  parsed; semantic validation is delegated to
  `gausscode-cgv2 job FILE --check` (capability plus adapter/materialization
  checks, no solve, no writes; output identical to `capabilities` on
  success).
- **Paths and conventions:** job paths are tried against the caller's cwd
  and then the repository root; job-relative paths resolve against the
  repository root and the native child runs with the repository root as
  cwd (same rule as `gausscode_run.py`). Supported systems are
  `deuteron` (A=2) and `triton` (A=3); other systems and the `state`
  job key are rejected with "not supported by the UI yet". Exit codes
  are 0 (ok) and 2 (usage, dependency, preflight or run problem).
- **Probe guard (R192):** a probe that exits 0 without printing a
  capabilities block (first line `force_set:`, last `capability:`) is
  rejected as an unsupported binary (for example cgv1 passed via
  `--binary`), never reported as ok; native `--check` failures keep their
  message.
- **Commands:** `describe JOB [--no-probe] [--binary PATH]` (dependency
  manifest, run command, probe output; screen output uses repo-relative
  paths everywhere - manifest, one `  key = value` option per line under
  an `options:` heading, probe command, problems - and a 12-character
  SHA-256 prefix, saved manifests keep absolute paths and full hashes,
  the native `job=` record stays absolute), `run JOB [--out DIR] [--force] [--binary PATH]`
  (manifest and `job.txt` snapshot before the run, appended
  `run: exit N`/`result: ok|failed`/`csv: written|missing`, `out.csv`/
  `out.rec`/`run.log`, per-line physics-symbol `label: value` summary
  copied verbatim from the CSV with one block per channel, `stop level:`
  header, and display-formatted pair records `g_s`/`g_t`/`R` with
  MeV/fm units; CSV headers keep machine names), `deuteron new --set 0|1|2
  [--trap] [--stop-at] [--overlap-tolerance] [--inventory] [--basis]
  [--no-default-targets] [--binary PATH] [--out JOB]` (template + native
  default H0 pair targets + dependency comment header; explicit target
  flags skip the defaults query) and
  `interactive [--job BASE]` (first prompts `system [deuteron]` with
  `deuteron` default and `a3`/`triton` option; the change menu also
  switches system; the explicit `a3 interactive` shortcut skips the
  prompt; form fields `force set`, `inventory`,
  `basis`, `trap (ħω0, MeV)`, `stop level` (default `H0`; H0 hides the
  W1 3NF/4NF prompts and omits state-derived W1 keys), `overlap tolerance`
  (displays the fixture's value, e.g. `[1e-8]`; UI default bases live in
  `examples/force-sets/bases/`), H0 pair
  targets prefilled from native defaults unless the base job has explicit
  targets, fixed-range `R` prompted only when exactly one of `a`/`r_e`
  is set (or `R` is already set), `run directory`; defaults shown,
  Enter keeps, `?` help, `q`
  quit, probe review, change-field menu, run/again loop (choosing again
  refreshes the run dir to a new timestamped default with a collision
  suffix); generated job written to `<run dir>/job.txt`; `--job` edits force-set deuteron jobs
  only, preserves non-form keys and drops `csv`/`record`; dense or
  `state` base jobs are rejected; changing `set` resets the base to the
  new template, dropping base-only keys; keeping the set preserves them;
  the run dir is stored absolute but displayed relative); `a3 new` and
  `a3 interactive` cover A=3 (3n/3H/3He/3p) over `setN/triton.job` with
  `Z` (`two_mt=2Z-3`, Z=0..3), `L=0..2`, `S=1/2|3/2`, `J=1/2..7/2`
  (stretched default `J=L+S`), `T=1/2|3/2` (Z=0/3 require T=3/2),
  numeric `H0/W1 3NF/4NF (kappa,strength)` prompts (defaults from native
  `manybody`, `no` disables, `a3 new --h0-3nf/...` overrides) and the
  same H0 target/default logic (`describe`/`run` accept
  `system=triton`); `basis
  list|check|create|refresh` discovers committed example fixtures and
  native bases (`build/basis`; legacy `build/fixtures` with `--all`,
  `--no-hash` to skip hashing), checks hashes/binary/committed examples,
  and runs native `gausscode basis SYSTEM --out FILE` with pass-through
  native options (create refuses existing, refresh overwrites and reports
  the old hash; `--out`/`--dir` and `SYSTEM`+`--out` ambiguities are
  rejected).
- **Run directory:** defaults to `runs/<parent>-<stem>-<timestamp>/`
  (git-ignored) or an exact `--out DIR` resolved against the caller's
  cwd; an existing directory is refused unless `--force`. `csv`/`record`
  job keys are redirected into the run directory.
- **Later phases:** U2 fixture library and `list` (reverse dependents,
  recipes using the native basis generators); U3 expansion to other
  systems and `state` output. `gausscode_run.py` is superseded pending
  the deuteron trial and is removed (script, test, CMake entry, docs)
  once the UI covers the need; the job-reader duplication is accepted
  until then.

## fdv2 and legacy lessons

Borrow from fdv2:

- separation of drivers from rendering (`OutputSink`, `NdOutput`,
  `PhaseTable`);
- explicit format/verbose/output controls with text/JSON parity tests;
- Python companion scripts for human tables, comparisons and plots;
- job-file-centric configuration and reproducible environment pinning
  (`gen_examples.sh`), plus Python subprocess/batch orchestration
  (`benchmark_n2lo.py`).

Do not copy:

- fdv2's legacy verbose report layout or multi-executable organization;
- the shell example generator as a general user job runner;
- the frozen Python `legacy/fewbody_cg/cli.py` as a UI foundation.

Use the existing cgv1 CSV only as the compatibility schema/oracle.

## Staged implementation

1. **Native table output (C++):** done in R170 (`TableOutput.h/.cpp`,
   `--format csv|table`, job key `format`, `TestReport`, docs); default
   CSV and `--csv PATH` remain unchanged.
2. **Python analysis report:** done in R171: `scripts/gausscode_report.py`
   (header-name 16/47-column reader, select/filter/sort, text/Markdown
   tables, two-file `--compare` deltas, multi-file stacking, optional
   matplotlib plot) with `TestGausscodeReport` tests using committed
   examples; see `manual.md` "Python report (O47)".
3. **Python job runner:** done in R173: `scripts/gausscode_run.py` with
   presets, `--job` override, `key=value` passthrough, binary/basis
   preflight with the exact fixture setup command, per-run output
   directory (`output.csv`, optional `record.txt`, `job.txt`,
   `command.txt`, `run.log`), `summary.json`, `--dry-run`, `--threads`/
   `--workers`, `--fail-fast` and `TestGausscodeRun` tests; see
   `manual.md` "Python job runner (O47)".
4. **Python UI layer (deuteron first):** done in R191:
   `scripts/gausscode_ui/` and `scripts/gausscode_ui.py` (`describe`,
   `run`, `deuteron new`, `interactive`) over `gausscode-cgv2 job` and
   `gausscode job` with dependency manifest, `--check` probe, run
   directory, selected summary and `TestGausscodeUi`; see
   [`ui.md`](ui.md) for the dedicated Python UI manual. Fixture
   library/`list`, other systems and retiring `gausscode_run.py` are
   follow-ups.
5. **Deferred:** `--format json` and generic `--output PATH` only when a
   concrete consumer or workflow requires them.

Acceptance checks for the implemented tooling:

- table output values match the corresponding CSV rows and keep all
  provenance in record/report outputs;
- existing golden rows and record/CSV tests are unchanged;
- Python scripts handle both dense and perturbative CSV headers without
  importing frozen-Python code;
- runner commands can be printed with `--dry-run`, reproduce the exact
  job invocation and leave committed examples untouched.
