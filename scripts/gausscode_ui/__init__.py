"""Deuteron-first Python UI for gausscode (R191, O55).

The UI is a thin, standard-library-only layer over the native CLIs for
deuteron (A=2) and A=3 (3n/3H/3He/3p) deuteron-first jobs.  It
never translates job keys into command-line flags: it discovers the files
a job depends on, displays them, asks `gausscode-cgv2 job FILE --check`
for semantic validation, runs the native `job` command into a run
directory and renders the selected result columns.

Modules
-------
job.py          gausscode::JobFile-compatible reader (discovery only)
deps.py         path discovery, SHA-256, backend rule, --check probe
render.py       manifest, dependency header and summary tables
run.py          thin run glue: run dir, snapshots, log, native job call
deuteron.py     deuteron templates and field validation (A=2)
a3.py           A=3 (3n/3H/3He/3p) templates, Z/two_mt and sector fields
manybody.py     shared H0/W1 3NF/4NF numeric fields + native query
interactive.py  shared guided form (system prompt default deuteron)
basis.py        native basis fixture discovery, check and generation
__main__.py     argparse CLI (`describe`, `run`, `deuteron new`,
                `interactive`, `a3 new|interactive`,
                `basis list|check|create|refresh`)

Deuteron job dependencies
-------------------------
Force-set path (job has an `inventory` key -> cgv2 backend):

  executable   build/cgv2/gausscode-cgv2
               (cmake --build build --target gausscode-cgv2)
  job file     `system = deuteron`
  basis        fixture file from the `basis` key (Gaussian basis, traps,
               physical constants, basis-scale kernel_force)
  inventory    force-set inventory from the `inventory` key (Set 0/1/2)
  tables       `table=` paths on inventory lines, resolved relative to the
               inventory directory (contact tables, Set-1 W1 table)
  optional     `nn_table_w1` job key (Set-1 W1 table override)
  outputs      `csv` and `record` job keys are ignored and redirected into
               the run directory (`output.csv`/`out.rec`); `state` is not
               supported by the UI yet
  validation   `gausscode-cgv2 job JOB --check` (semantic preflight)

Dense path (no `inventory` key -> cgv1 backend):

  executable   build/legacy/gausscode
               (cmake --build build --target gausscode-cgv1; legacy build)
  job file     `system = deuteron`
  basis        fixture file from the `basis` key (the committed force-set
               toy basis lives under examples/force-sets/toy-bases;
               dense smoke fixtures are generated: ctest --test-dir build
               -R ExportFixtures; native bases can be managed with
               `basis list|check|create|refresh` under build/basis)
  optional     `nn_table` job key
  validation   file checks only (no native preflight for dense jobs)

In both paths relative job paths resolve against the repository root and
the native child process runs with the repository root as its working
directory; the manifest prints absolute paths.
"""
