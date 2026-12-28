# Python UI manual (`gausscode_ui`)

Status (2026-12-25, R292 legacy opt-in): the Python UI is frozen and
deprecated; no new systems (including A=4) are being added. Since R292
it and its native cgv1/cgv2 backends are built/tested only with
`-DGAUSSCODE_BUILD_LEGACY_CLI=ON`; the default CLI is the Set-0
two-runner (`gausscode`, `gausscode-expert`). It remains documented as
legacy until native replacements make retirement reasonable (O58/O59/O66).

`scripts/gausscode_ui.py` is the standard-library-only Python UI over the
native `gausscode-cgv2 job` and `gausscode job` commands. It supports
deuteron (A=2) and A=3 (3n/3H/3He/3p) force-set jobs, and dense cgv1
jobs for `describe`/`run`. The native binaries own all physics, job parsing,
validation, and canonical CSV/record output; the UI discovers
dependencies, checks paths and hashes, delegates semantic preflight to
`job --check`, runs jobs into a run directory, and renders a selected
summary.

## Requirements and scope

- Python 3 standard library only (no NumPy/SciPy or legacy imports).
- Build the native binaries needed by the job:

  ```bash
  cmake -S . -B build -DGAUSSCODE_BUILD_LEGACY_CLI=ON
  cmake --build build --target gausscode-cgv1 gausscode-cgv2
  ```

  The default legacy cgv2 binary is `build/cgv2/gausscode-cgv2`; the
  legacy cgv1 helper binary (used by `basis check/create/refresh` and
  dense jobs) is `build/legacy/gausscode` (target `gausscode-cgv1`).
  Use `--binary PATH` to override.
- Supported job systems are `deuteron` (A=2) and `triton` (A=3); other
  systems and the `state` job key are rejected with `not supported by
  the UI yet`. Dense jobs (no `inventory` key) use the cgv1 backend and
  are `describe`/`run` only; force-set jobs (an `inventory` key) use
  cgv2.
- Job paths are tried against the caller's current directory and then
  the repository root. Job-internal paths (basis, inventory, inventory
  `table=` files, `nn_table` / `nn_table_w1`) resolve against the
  repository root, and the native child runs from the repository root.
  Screen output uses repository-relative paths when inside the repository
  and absolute paths outside; saved manifests keep absolute paths and
  full hashes, and the native `job=` record keeps the path passed to it.
- Exit codes are `0` (success) and `2` (usage, dependency, preflight or
  run problem). Every command accepts `--help`.
- The UI does not currently expose SVM; choose the reference basis
  through `--basis` or the interactive `basis` field (see Basis
  management below).

## Quick start

```bash
# Inspect a committed force-set job and its native preflight
./scripts/gausscode_ui.py describe examples/force-sets/set0/deuteron.job

# Run it into runs/set0-deuteron-<timestamp>/
./scripts/gausscode_ui.py run examples/force-sets/set0/deuteron.job

# Guided form (first prompt selects system; Enter keeps deuteron)
./scripts/gausscode_ui.py interactive

# Generate a new A=3 force-set job from a template
./scripts/gausscode_ui.py a3 new --set 0 --stop-at H0 --out build/a3.job

# List and check basis fixtures
./scripts/gausscode_ui.py basis list
./scripts/gausscode_ui.py basis check triton
```

## Commands

### `describe JOB [--no-probe] [--binary PATH]`

Prints the compact dependency manifest and, for cgv2 jobs, the verbatim
output of `gausscode-cgv2 job JOB --check`. Writes nothing.

The manifest shows the job path, system, backend and binary; each
dependency role with path, existence and a 12-character SHA-256 prefix
on screen; the job options (one
`  key = value` line per option under `options:`); any `csv`/`record`/
`state` output keys redirected into the run directory; the exact run
command; and the probe result or skip reason. Dependencies are:

- the `basis` fixture;
- for cgv2 jobs, the `inventory`, any `table=` paths on inventory lines
  resolved relative to the inventory directory, and an optional
  `nn_table_w1` override;
- for dense cgv1 jobs, an optional `nn_table`.

For cgv2 jobs the probe runs `gausscode-cgv2 job JOB --check` from the
repository root. A probe that exits 0 without printing a capabilities
block (first line `force_set:`, last line `capability:`) is reported as
an unsupported binary, not success; a nonzero exit is reported as a
preflight failure. Missing inputs or a missing binary skip the probe and
show actionable hints (`ctest --test-dir build -R ExportFixtures` for
generated fixtures; `cmake --build build --target gausscode-cgv2` or
`... --target gausscode-cgv1` for legacy binaries). `--no-probe` skips the native
probe; dense cgv1 jobs have file checks only.

### `run JOB [--out DIR] [--force] [--binary PATH]`

Runs one job into a run directory. Unlike `describe` and `interactive`,
`run` does not run the `job --check` probe first: it checks dependency
and binary existence only, then the native `job` command performs
semantic validation. It writes:

- `job.txt` — snapshot of the input job;
- `manifest.txt` — absolute input paths, full hashes, command, and
  `preflight: ok`, with `run: exit N`, `result: ok|failed` and `csv:
  written|missing` appended after the run;
- `run.log` — combined stdout/stderr;
- `out.csv` and `out.rec` — native outputs redirected with absolute paths
  (`csv=...`, `record=...`, `format=table` is passed to the child).

The native command is run from the repository root with
`OPENBLAS_NUM_THREADS=1` set unless already provided. The default run
directory is `runs/<parent>-<stem>-<YYYYMMDD-HHMMSS>/` (git-ignored).
`--out DIR` resolves against the caller's cwd and refuses an existing
directory unless `--force` is given; `csv`/`record` job keys are
redirected into the run directory. On failure the log tail is printed
and the exit code is 2.

The console summary copies selected CSV values verbatim (no rounding),
one physics `label: value` line per quantity, one block per channel
separated by a blank line. Force-set summaries are preceded by
`stop level: <level>` (falling back to `W2` for raw jobs without
`stop_at`). Labels:

| CSV column | display label |
|---|---|
| `channel` | `channel` |
| `e0_mev`, `e1_mev`, `e2_mev` | `E0_MeV`, `E1_MeV`, `E2_MeV` |
| `cumulative_mev` | `E_cumulative_MeV` |
| `matter_radius_fm` | `r_m_fm` |
| `delta_matter_radius_fm` | `Δr_m_fm` |
| `point_proton_radius_fm` | `r_p_fm` |
| `charge_radius_fm` | `r_ch_fm` |
| `delta_charge_radius_fm` | `Δr_ch_fm` |
| `pair_h0`, `pair_w1` | `pair_H0`, `pair_W1` |
| dense `h0_mev`, `energy_mev`, `range_fm`, `strength_mev` | `h0_MeV`, `E_MeV`, `R_fm`, `g_MeV` |

The CSV is read by header through `scripts/gausscode_report.read_csv`;
CSV headers, record tokens and job keys keep the lowercase machine
names. Pair values are formatted for display only:

- `common:g,range:R` → `g_s = g_t = g MeV, R = R fm`;
- `singlet:gs,triplet:gt,range:R` →
  `g_s = gs MeV, g_t = gt MeV, R = R fm`;
- `singlet:gs,triplet:gt,range_s:Rs,range_t:Rt` →
  `g_s = gs MeV, R_s = Rs fm; g_t = gt MeV, R_t = Rt fm`.

When `out.rec` carries `pair_observables=...` (every cgv2 run), each
channel block ends with
`H0 a/r_e: a = <a> fm, r_e = <re> fm` (or `1S0 a = ...; 3S1 a = ...`
for Set 2), derived from the record rather than the CSV.

### `deuteron new` (A=2 job scaffolding)

```bash
./scripts/gausscode_ui.py deuteron new --set 0|1|2 [options] [--out JOB] [--force]
```

Starts from `examples/force-sets/setN/deuteron.job` (the A=2
`no_w1_3nf`/`no_w1_4nf` keys come from the template), applies overrides,
and prepends the commented dependency header. It does not run the job.

- Default basis: committed realistic
  `examples/force-sets/bases/deuteron.txt` (160 shapes); the template's
  tiny toy basis is not used unless `--basis` points to it.
- Default stop level: `H0` when `--stop-at` is omitted and the template
  has no `stop_at` (an explicit template value is preserved).
- Options: `--set`, `--inventory`, `--basis`, `--trap` (job key
  `omega0`), `--stop-at H0|W1|W2`, `--overlap-tolerance`, H0 pair target
  flags `--a`/`--re`/`--R` (Sets 0/1) and
  `--singlet-a`/`--singlet-re`/`--singlet-R` plus
  `--triplet-a`/`--triplet-re`/`--triplet-R` (Set 2). Explicit
  overrides are applied when given; unspecified keys follow the
  template.
- With no target flags, queries `gausscode-cgv2 defaults --force-set N`
  and writes the default H0 target keys (Nijmegen PWA SU(4) average for
  Sets 0/1; per-channel values for Set 2). Explicit target flags skip
  the query; `--no-default-targets` keeps the template/inventory pair
  without needing a binary. `--binary PATH` overrides the binary used
  for the defaults query.
- The dependency header comments the template, binary, dependencies with
  full SHA-256 hashes, and the output-redirection note.
- `--out JOB` writes a file (refusing overwrite without `--force`,
  reporting write errors as exit 2), otherwise the text goes to stdout.
  The `next:` hint prints `./scripts/gausscode_ui.py describe <job>` from
  the repository root (an absolute launcher path from another cwd) with
  the job path relative when it is inside the repository.

### `a3 new` (A=3 3n/3H/3He/3p job scaffolding)

```bash
./scripts/gausscode_ui.py a3 new --set 0|1|2 [options] [--out JOB] [--force]
```

Starts from `examples/force-sets/setN/triton.job` and
`examples/force-sets/setN/setN.inv`. Default basis: committed realistic
`examples/force-sets/bases/triton.txt` (320 native trial shapes); for
`L>0` pass an L>0 basis with nonzero directions (see the basis
tutorial below).

Defaults are `Z=1` (3H), `L=0`, `S=1/2`, `J=1/2` (`J=L+S`), `T=1/2`;
parity is `(-1)^L`. A=3-specific options:

- `--z 0|1|2|3` — protons `0` (3n), `1` (3H), `2` (3He) or `3` (3p);
  writes `two_mt = 2*Z - 3` (`-3`, `-1`, `+1`, `+3`). `Z=0`/`3` require
  `T=3/2` (`--t` defaults to `3/2` for them when omitted; an explicit
  `T=1/2` is rejected).
- `--l 0|1|2` — integer orbital L; parity is `+` for `L=0,2` and `-`
  for `L=1`. `L>0` requires a basis fixture with nonzero directions,
  generated with `basis create triton --orbital-l 1|2`.
- `--s 1/2|3/2`, `--t 1/2|3/2`, `--j 1/2|3/2|5/2|7/2` — total spin,
  isospin and angular momentum of the explicit H0 reference sector;
  writes the named form `sector = L=0, S=1/2, J=1/2, T=1/2, parity=+`
  (for example `L=0, S=1/2, J=1/2, T=1/2, parity=+` for 3H,
  `L=1, S=1/2, J=3/2, T=3/2, parity=-` for 3n L=1 S=1/2 J=3/2, or
  `L=0, S=3/2, J=3/2, T=3/2, parity=+` for S=3/2). The legacy
  positional form `L,twoS,twoJ,twoT,parity` remains accepted. `--j`
  defaults to stretched `J=L+S`; an explicit `J` must satisfy the
  `L,S` triangle rule.
- `--h0-3nf`, `--h0-4nf`, `--w1-3nf`, `--w1-4nf` —
  `KAPPA,STRENGTH` (fm^-2, MeV) or `none` to disable. Numeric overrides
  query the inventory (`gausscode-cgv2 manybody`) to preserve unspecified
  terms in that placement, so the binary is required; `none`-only flags
  need no query. Numeric terms become `term`/`term_w1` lists
  (`b,kappa,g`), `none` writes `no_h0_*`/`no_w1_* = yes`. Explicit flags
  are applied as given.
- Default `stop_at = H0` when omitted and the template has no `stop_at`.
- Same H0 target flags/defaults as deuteron (`--a/--re/--R` or Set-2
  per-channel flags, `--no-default-targets`, `--binary`).

The generated job always writes `system = triton`, `sector`, and
`two_mt` explicitly, so it works with the committed A=3 base (which has
no fixture `sector` line). `--inventory` and `--basis` override the
template paths.

Native isospin convention (canonical comments in
`cpp/inc/gausscode/Sector.h` and `PerturbativeSector.h`): a single
nucleon has `M_T = +1/2` for a proton and `-1/2` for a neutron, so
`two_mt = 2*M_T = 2*Z - A` and `Z = (A + two_mt)/2`; for A=3,
`two_mt=-3` is 3n (`Z=0`), `two_mt=-1` is 3H (`Z=1`), `two_mt=+1` is
3He (`Z=2`) and `two_mt=+3` is 3p (`Z=3`). `T` selects total isospin,
not composition: `Z=1|2` allow both `T=1/2` and `T=3/2`, while `Z=0|3`
require `T=3/2`.

### `interactive [--job BASE] [--force] [--binary PATH]`

Runs the guided form over the committed templates. The first prompt is
`system [deuteron]:` (Enter keeps deuteron; `deuteron`/`a2`/`d` or
`a3`/`triton`/`3h`/`3he` select the form). With `--job BASE`, the
default system is inferred from the base job's `system` key. Each field
shows its default; Enter keeps it, `?` shows help, and `q` quits.

Common fields, in order:

1. `force set` (0|1|2; rewrites inventory to the set's default)
2. `inventory` (advanced override)
3. `basis` (default: committed realistic base)
4. `trap (ħω0, MeV)` (job key `omega0`)
5. `stop level` (default `H0`; choices `H0|W1|W2`)
6. `overlap tolerance` — empty uses the fixture's `overlap_tolerance`
   (displayed concretely, e.g. `[1e-08]`; missing/invalid falls back to
   native `1e-8`; editing `basis` refreshes it)
7. A=3 only: `Z (protons)` (0–3), `L (orbital)` (0–2),
   `S (total spin)`, `J (total angular momentum)` (1/2–7/2),
   `T (isospin)`; changing `Z` to 0/3 promotes `T` to 3/2, and
   changing `L`/`S` auto-adjusts `J` to stretched `J=L+S` when the
   current `J` is not allowed
8. A=3 only: many-body terms `H0 3NF`, `H0 4NF` and, unless stopped at
   `H0`, `W1 3NF`, `W1 4NF` — `kappa,strength` or `no`, defaulted from
   the inventory query and `--job` overrides
9. H0 pair targets (`H0 a/r_e (fm)` plus conditional `H0 R (fm)`;
   `H0 1S0 ...` / `H0 3S1 ...` fields for Set 2) prefilled from
   `gausscode-cgv2 defaults`; enter `none` to unset
10. `run directory`

The `overlap_tolerance` default is read from the fixture header for
display only; all fixture validation remains native.

H0 target rules:

- native validation requires exactly two of `{a, r_e, R}` per
  common/channel target;
- `R` is prompted only when exactly one of `a`/`r_e` is set (or `R` is
  already set from `--job BASE`); with both prefilled defaults `R` is
  not asked; clearing one makes `R` appear;
- setting `none` in all target fields falls back to the inventory H0
  pair strengths;
- explicit target keys from `--job BASE` are kept as given and are not
  mixed with default-filled companions; changing `set` clears the
  targets and prefills the new set's defaults.

When `stop level` is `H0`, W1 many-body prompts/fields are hidden from
the form, change-field menu and review, and state-derived W1 keys
(`term_w1`/`no_w1_*`) are omitted from the generated job; choosing
`W1`/`W2` reveals them again. H0 3NF/4NF prompts remain. A=3 many-body
defaults come from `gausscode-cgv2 manybody` for the selected inventory
and any `--job` `term`/`term_w1`/`no_*` overrides; the shared Set-0/1
A=3 inventories `setN/setN.inv` include a fitted H0 3NF (default
`1.0,12.1012896718457`), Set-2 A=3 has no H0 3NF (default `no`), and
all W1 terms default to `2.0,-4.0`/`1.2,1.5`. The committed A=2
templates carry `no_w1_3nf`/`no_w1_4nf` and use per-system
`deuteron.inv` inventories without many-body terms.

The review runs `gausscode-cgv2 job --check`; a failed preflight returns
to the change-field menu. `Run? [Y/n, c=change, q=quit]` runs or changes
one field (`?` re-prompts in place without re-running the probe). After a
successful summary, `Again with changed parameters? [y/N]` with `y`
refreshes the run directory to a new timestamped default
(`runs/setN-<system>-<timestamp>`, with `-2`, `-3`, ... if that path
already exists or equals the previous directory) and returns to the
change-field menu; `n` exits. The generated job is written to
`<run dir>/job.txt` with the dependency header and used as the input
job.

Interactive state rules:

- `--job BASE` must be a force-set deuteron or triton job (an
  `inventory` key); dense and `state` base jobs are rejected.
  `interactive` accepts the base job's `system`; `a3 interactive` is
  the explicit A=3 shortcut that skips the system prompt and accepts
  only `system = triton` jobs.
- `--job BASE` preserves keys outside the form fields (for example
  `nn_table_w1`) and preserves an explicit base-job `basis`; `csv`/
  `record` output keys are dropped (redirected into the run directory).
- Changing `set` rewrites `force_set` and the default inventory, resets
  the base to the new set template (dropping base-only keys such as
  `nn_table_w1`), and clears/refills the targets; other form fields are
  kept. Keeping the set unchanged preserves a custom inventory, extra
  keys and an explicit base basis. Editing `inventory` alone leaves
  `force_set` unchanged so the probe reports the mismatch.
- Changing `system` in the change menu resets the entire form to the new
  system's template/defaults, keeping only the current `force set`
  (inventory, basis, trap, stop level, overlap tolerance, many-body and
  target fields, base-only keys, and the run directory are reset).
- The run directory is stored as an absolute path but displayed relative
  when it is inside the repository. `EOF` exits cleanly; `readline` is
  enabled only on a terminal; Ctrl-C exits 2.

### `basis list|check|create|import|refresh`

The committed force-set toy bases under `examples/force-sets/toy-bases/`
are tiny smoke bases; the committed realistic bases live under
`examples/force-sets/bases/` (`deuteron.txt` 160 shapes, `triton.txt`
320 shapes, `triton_640.txt` 640 shapes, direction-bearing triton
L=1/L=2 320/640-shape bases, and alpha L=0/L=1/L=2 160/320/640-shape
bases; all zero-force spin-local with `traps 0.0`). Native generated
bases are managed under `build/basis/`
(git-ignored); legacy replay fixtures live
under `build/fixtures/` and `build/fixtures/heavy/`. The UI only
inspects paths, sizes and SHA-256 hashes; no fixture schema is parsed.

```bash
./scripts/gausscode_ui.py basis list [--dir DIR] [--all] [--full-hash] [--no-hash]
./scripts/gausscode_ui.py basis check [SYSTEM] [--out FILE] [--dir DIR] [--binary PATH]
./scripts/gausscode_ui.py basis create SYSTEM [--out FILE] [--dir DIR] [--binary PATH] [native options...]
./scripts/gausscode_ui.py basis refresh SYSTEM [--out FILE] [--dir DIR] [--binary PATH] [native options...]
./scripts/gausscode_ui.py basis import SYSTEM [--out FILE] [--dir DIR] [--binary PATH] [native import options...]
```

- `list` shows committed realistic bases under
  `examples/force-sets/bases/` (role `committed realistic`), committed
  toy bases under `examples/force-sets/toy-bases/`
  (role `committed toy basis`), native bases in `--dir` (default
  `build/basis`; any filename suffix), and with `--all` the read-only
  legacy fixtures under `build/fixtures` and `build/fixtures/heavy`
  (`*.txt`); roles, bytes, SHA-256 (12-character prefix by default;
  `--full-hash`, or `--no-hash` to skip hashing).
- `check` verifies the `build/legacy/gausscode` binary, the five committed
  toy bases (`deuteron`, `triton`, `alpha`, `n-alpha`, `a6`),
  the committed realistic `deuteron`/`triton` bases, and an optional
  `SYSTEM`/`--out` fixture (passing both is rejected). Missing required
  inputs exit 2 with a `basis create` hint; an empty native directory is
  informational. `--dir` selects the native directory (default
  `build/basis`).
- `create` runs native `gausscode basis SYSTEM --out FILE` from the
  repository root, defaulting to `build/basis/<system>.txt`
  (`n-alpha` → `nalpha.txt`), creating parent dirs, and refusing to
  overwrite. `refresh` overwrites and reports the previous and new
  hashes (refreshing a missing file reports `created`). `--out` and
  `--dir` cannot be combined. Native generation options such as
  `--kind`, `--family`, `--shapes`, `--seed`, `--traps`, `--orbital-l`
  and `--sector` are forwarded verbatim; L=1 or L=2 generation uses
  `--orbital-l 1|2` (and optionally `--sector`).
- `import` runs native `gausscode basis import SYSTEM --out FILE`
  (default `build/basis/<system>.txt`), creating parent dirs and
  refusing to overwrite. Required `--widths FILE` and optional
  `--directions`, `--sector`, `--l1-widths`/`--l1-directions`,
  `--l2-widths`/`--l2-directions`, `--kind` and other native import
  options are forwarded verbatim. `--out` and `--dir` cannot combine.
- `SYSTEM` is one of `deuteron`, `triton`, `alpha`, `n-alpha`, `a6`.
  Unknown native options after UI options are forwarded verbatim in
  order to `gausscode basis`/`basis import`; native validates them.
  Relative paths in forwarded native options resolve against the
  repository root; `--out`/`--dir` resolve against the caller's cwd.

#### Tutorial: realistic A=2/A=3 force-set bases

The force-set explicit-sector path requires a zero-strength spin-local
fixture (`force spin-local 2.0 0.0 0.0`); the inventory supplies the H0
pair force.

A=3 native trial base:

```bash
./scripts/gausscode_ui.py basis create triton \
    --out build/basis/triton.txt \
    --kind spin-local --family trial --shapes 320 --seed 513 \
    --range 2.0 --strength 0 --spin-strength 0 --traps 0
```

For an L>0 reference, generate deterministic nonzero directions and an
optional sector line. L=1 3n example:

```bash
./scripts/gausscode_ui.py basis create triton \
    --out build/basis/triton_l1.txt \
    --kind spin-local --family trial --shapes 320 --seed 513 \
    --range 2.0 --strength 0 --spin-strength 0 --traps 0 \
    --orbital-l 1 --sector "L=1, S=1/2, J=3/2, T=3/2, parity=-"
```

L=2 example:

```bash
./scripts/gausscode_ui.py basis create triton \
    --out build/basis/triton_l2.txt \
    --kind spin-local --family trial --shapes 320 --seed 513 \
    --range 2.0 --strength 0 --spin-strength 0 --traps 0 \
    --orbital-l 2 --sector "L=2, S=1/2, J=3/2, T=1/2, parity=+"
```

Committed versions are `examples/force-sets/bases/triton_l1_{320,640}.txt`
and `triton_l2_{320,640}.txt`; runnable realistic A=2/A=3 examples
(including L=0 and L=1/L=2) are in `examples/force-sets/realistic/`
(see `examples/force-sets/README.md`).

A=2 has no native spin-local generator; generate an isotropic X/R width
file and import it through the UI wrapper:

```bash
python3 - <<'PY' > /tmp/deuteron_widths.txt
n, lo, hi = 160, 0.05, 30.0
for i in range(n):
    print(repr(lo * (hi / lo) ** (i / (n - 1))))
PY
./scripts/gausscode_ui.py basis import deuteron \
    --out build/basis/deuteron.txt \
    --kind spin-local --range 2.0 --strength 0 --spin-strength 0 \
    --traps 0 --widths /tmp/deuteron_widths.txt
rm -f /tmp/deuteron_widths.txt
```

Check `basis check deuteron` / `basis check triton`, then use a base via
`a3 new --basis build/basis/triton.txt` or the interactive `basis`
field. For A=3, `a3 new`/`interactive` write the `sector` key, so a
generated fixture without a fixture `sector` line works; a raw job needs
`sector=...`. For L=1 or L=2, generate a basis with `--orbital-l`/
`--sector` and pass it with `--basis` (the UI supports L=0,1,2, Z=0..3
and writes the matching sector; direct native runs use `--sector`).
Increase `--shapes` (or widths count for A=2) and keep the seed fixed
to study convergence; use a new filename to compare and `basis refresh` to
overwrite intentionally. Legacy/dense replay fixtures
(`ctest --test-dir build -R ExportFixtures[Heavy]` or
`.venv/bin/python legacy/scripts/export_basis.py --large --out
build/fixtures`) are separate replay data and not a drop-in
zero-strength spin-local force-set basis.

#### Example: 3H in a trap at L=2

The native `gausscode-cgv2` CLI can run an L=2 3H reference in a trap.
Generate an L=2 basis with nonzero directions and the desired sector as
above, then run (the trap is `--trap H0` in MeV; `two-mt -1` selects
3H, `Z=1`):

```bash
./build/cgv2/gausscode-cgv2 run \
    --inventory examples/force-sets/set0/set0.inv \
    --basis build/basis/triton_l2.txt \
    --force-set 0 \
    --sector "L=2, S=1/2, J=3/2, T=1/2, parity=+" \
    --two-mt -1 \
    --trap 5.0 \
    --stop-at W2 \
    --format table
```

`L=2, S=1/2, J=3/2, T=1/2, parity=+` is the named sector form (the
legacy positional form is `2,1,3,1,1`); use `J=5/2` for `2,1,5,1,1`.
Save the equivalent job file as `build/3h_l2.job`:

```text
system = triton
basis = build/basis/triton_l2.txt
inventory = examples/force-sets/set0/set0.inv
force_set = 0
sector = L=2, S=1/2, J=3/2, T=1/2, parity=+
two_mt = -1
omega0 = 5.0
stop_at = W2
```

Then run:

```bash
./build/cgv2/gausscode-cgv2 job build/3h_l2.job --check
./build/cgv2/gausscode-cgv2 job build/3h_l2.job --format table
```

The shape count is read from the basis fixture; `--shapes 320` is only
a `basis create` generation option. The UI `a3 new`/`interactive` forms
also accept L=0–2 and Z=0–3 and emit the matching `sector`/`two_mt`
(for this L=2 3H example, `a3 new --set 0 --l 2 --s 1/2 --t 1/2
--basis build/basis/triton_l2.txt` defaults to stretched `J=5/2`;
add `--j 3/2` for `J=3/2`). L>0 currently supports central Set 0/1/2 W1
sources only (tensor/P-wave `L'≠L` response is parked in O57).

## Inputs, defaults, and job rules

- Committed templates: `examples/force-sets/setN/{deuteron,triton}.job`;
  inventories `setN/{deuteron.inv,setN.inv}`. The UI does not invent
  force parameters; template/inventory values are native-owned.
- Realistic committed bases: `examples/force-sets/bases/{deuteron,triton}.txt`
  are the UI defaults for `deuteron new`, `a3 new`, and interactive
  forms. `interactive --job BASE` preserves the base job's basis.
- Default stop level is `H0` for UI-generated jobs unless `--stop-at` or
  the template/base job specifies another level.
- H0 pair targets map `a/r_e/R` to native strengths/ranges through
  `SeparableScattering`; only the attractive branch is exposed; `a=0` is
  rejected as a free pair; `R` is conditional as described above.
- W1/H0 3NF/4NF numeric terms are written as `term`/`term_w1` lists and
  disables as `no_h0_*`/`no_w1_* = yes`; native `manybody` supplies
  inventory defaults.
- Native `job --check` is the semantic validator; the UI only reads the
  fixture `overlap_tolerance` line for display (fallback `1e-8`).
- Job keys not supported by the UI (`state`) and unsupported systems are
  rejected; dense jobs (no `inventory`) are `describe`/`run` only.

## Testing and development

`TestGausscodeUi` (`scripts/tests/test_gausscode_ui.py`) uses fake
binaries and temporary directories, with no `build/` dependency. It
covers dependency discovery, hashes, backend selection, probe/preflight,
run directories, summary formatting, generated jobs, interactive
sessions, basis management, A=3 fields (Z=0–3, L=0–2, J auto-adjust and
3n L=1 jobs), many-body prompts, and default bases. Run it standalone
with:

```bash
python3 scripts/tests/test_gausscode_ui.py
```

Native behavior is covered by `TestCgv2Cli`, `TestCgv2ForceSet`, and
other native tests; see [`testing.md`](testing.md).

Related design/reference documents: [`manual.md`](manual.md) (native
CLI/physics), [`cgv2.md`](cgv2.md) (force-set schema), and
[`archive/cli-ui-plan.md`](archive/cli-ui-plan.md) (historical CLI/UI design).
