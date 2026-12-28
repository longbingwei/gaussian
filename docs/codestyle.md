# Coding style and commit gates

The rules below distil the faddeev/fdv2 style guide
(`../faddeev/fdv2/doc/cppstyle.md`) for this repository. They are
largely adopted from
https://rat.readthedocs.io/en/latest/programmer_style.html

## C++ (`cpp/`, including `cpp/src/GaussianKernel.cpp`)

- Indentation uses 2 spaces (no tabs). Braces attach; the column limit
  is 80. `../.clang-format` (the fdv2 configuration) is authoritative
  where this prose is silent. `#pragma omp` stays at column 0 (as in
  fdv2).
- Types and structs are UpperCamelCase (`SpectatorGaussian`, `Vector`,
  `Matrix`); functions are lowerCamelCase (`projectPair`, `addPair`,
  `positiveDeterminant`).
- Local variables are lowerCamelCase (`formWidth`, `ketIndex`,
  `pairFrames`); physics notation (`w`, `q`, `cov`, `det`, `overlap`)
  and counts (`d`, `npair`, `count`, `nperm`) stay as formulas need.
- Plain-data struct fields are lowerCamelCase (`width`, `direction`,
  `prefactor`); constants use a `k` prefix (`kK`, `kHbarC`) and class
  data members an `f` prefix (`fParticles`), as in fdv2.
- Avoid an unqualified `term` as an identifier or prose noun when the
  specific kind is known: name the object (`forceTerm`, `pairTerm`,
  `manyBodyTerm`, `contactTerm`, `tableTerm`, `tensorTerm`, ...). Do not
  use a bare `term` variable/parameter to stand for a particular operator
  family. Compound type names whose prefix supplies the kind
  (`InventoryTerm`, `ForceTerm`, `PairTerm`, `ManyBodyTerm`,
  `ContactTerm`, `TableTerm`) are fine, and use "operator contribution"
  for a placement-neutral solver-facing summand. Existing external
  CLI/inventory spellings (`--term`, `--term-w1`, `term_w1`, the
  inventory `term` line) remain fixed interface names.
- Public headers live under `cpp/inc/gausscode/` (following the fdv2
  `inc/` convention; the `gausscode/` subdirectory keeps header names
  distinct from fdv2's `JobFile.h`/`PhysConst.h` when both are included
  in `ExportNN`/`TestPhysConstFdv2`). Keep the `gausscode/` include
  spelling.
- Exemptions: the `extern "C"` entry point in
  `cpp/src/GaussianKernel.cpp` keeps its symbol name `make_matrices`
  (called by `gausscode::runKernel` and the legacy Python `ctypes`
  backend). The frozen legacy Python sources keep their existing layout
  and are not mechanically restyled (see the Python rules below).

## Inline comments (C++)

Production C++ sources (`cpp/src/`, `cpp/inc/gausscode/`, `cpp/app/`,
`cpp/tools/`) carry algorithm-level inline comments: file purpose and
callers at the top, then comments next to the blocks that explain **why**
and the non-obvious parts. Document formulas (with `[eq:...]` labels),
loop invariants, units, storage/index conventions, error paths, OpenMP
sharing and numerical thresholds/fallback; do not restate self-evident
statements. Comments are canonical for interfaces and conventions; a
memo or documentation page indexes them rather than duplicating them.

## Python (`legacy/fewbody_cg/*.py`, `legacy/tests/`)

The Python implementation is the frozen reference under `legacy/`; do
not add new features there unless needed for reference generation, and
do not mass-reformat it.

- Modules, functions and variables use snake_case (`canonical_matrices`,
  `spatial_permutations`, `inverse_determinant`); the `Level` and
  `Interaction` records are UpperCamelCase.
- 4-space indentation. The existing compact spacing inside expressions
  and around keyword arguments is kept; do not mass-reformat Python.
- Private helpers stay in their module unless a test imports them
  (for example `spin_local.inverse_determinant`).

## Equation references

Theory lives in two LaTeX notes: `docs/CG_FewBody.tex` (the CG basis,
matrix-element and implementation note) and `docs/physics.tex` (the
physics-only definitions and conventions note). Code comments cite their
LaTeX `\label`s rather than equation numbers or file/line references:

    // CG_FewBody [eq:scalar]: N, t = T/(K N) and s = rho^2/N.
    // Physics [eq:sep-pair-transform]: singlet/triplet linear transform.

Rules: one line; the exact label (or several, comma separated) in
square brackets; a colon and a short description; place it next to the
code that implements the equation. Labels are API: once cited from
code they must not be renamed.

Citations resolve to the notes. Every `[eq:...]` name must exist as a
`\label{eq:...}` in exactly one of the two notes; labels are unique
across the notes. A dangling citation is a defect — restore the lost
equation or align the name with an existing label, never invent a
duplicate definition. Formulas from an external reference are cited by
source and equation number.

The appendix of the CG note carries the label -> code index; every
`\label{eq:...}` in either note is cited at least once in `cpp/`,
`cgv2/`, `legacy/cpp/`, `legacy/fewbody_cg/` or `legacy/tests/`. Re-run the cross-check
from the repository root after editing either side:

    for l in $(grep -rhoE --include='*.cpp' --include='*.h' --include='*.py' \
      '\[eq:[A-Za-z0-9-]+\]' cpp cgv2 legacy/cpp legacy/fewbody_cg legacy/tests | sort -u | tr -d '[]'); do
      grep -q "\\\\label{$l}" docs/CG_FewBody.tex docs/physics.tex || echo "MISSING $l"; done
    for l in $(grep -hoE '\\label\{eq:[A-Za-z0-9-]+\}' docs/CG_FewBody.tex docs/physics.tex | sed 's/\\label{\(.*\)}/\1/' | sort -u); do
      grep -rq --include='*.cpp' --include='*.h' --include='*.py' "\[$l\]" \
        cpp cgv2 legacy/cpp legacy/fewbody_cg legacy/tests || echo "uncited: $l"; done

`docs/build_note.sh` runs this check together with the clean PDF builds
for both notes. The note-only labels (physics-only formulas and reserved
future EFT phases: `eq:sep-pair-a`, `eq:sep-pair-re`,
`eq:ope-global-vector`, `eq:ope-schwinger`, `eq:ope-source`) are listed
there; any other uncited label fails the check.

Buffers and matrix storage are documented next to the data layout they
describe: the `cpp/src/GaussianKernel.cpp` header (input buffers, eight
slots, bra/ket permutation convention, dropped prefactors),
`cpp/inc/gausscode/Fixture.h` (fixture schema v3),
`cpp/inc/gausscode/Momentum.h` (NN table format and conventions),
`legacy/fewbody_cg/solver.py` (`Level`, `spatial_matrices`,
`canonical_matrices`), `legacy/fewbody_cg/spin_local.py`
(`build_matrices`, 4n indexing) and `legacy/fewbody_cg/basis.py` (width
and direction shapes).

## Index conventions

The note and the code use different index letters; both state their
convention in place (the note's notation table and appendix, the
`GaussianKernel.cpp` header, the Python docstrings).

| concept | note | code |
|---|---|---|
| particles | `i, j` | `i, j` (`geometry`, `n_ij`, `labels[p, i]`) |
| primitives (shapes) | `k, l` | `i` bra shape, `j` ket shape in `GaussianKernel.cpp`; `i, j` in `spin_local`; first array axis |
| permutations | `\pi` | `p` (stored ket entry; label row `p` in `symmetry`) |
| pairs | `ij` (`i < j`) | `k` (`npair` loops and frames) |
| slots | — | `k` in `data[k, i, j]`, `sums[k]` |
| projected basis functions | `m, n` | retained-state index after `canonical_matrices`/`canonicalize` |

## Memos and documents

Living documents (`README.md`, `docs/forces.md`, `docs/manual.md`,
`docs/ui.md`, `docs/solver.md`, `docs/codestyle.md`, `docs/testing.md`,
`docs/kernels.md`) describe the new C++ code as it stands; the frozen
Python reference memos live in `legacy/docs/` and are snapshots exempt
from the length policy. Short memos/indexes (`docs/README.md`,
`docs/codestyle.md`, `docs/kernels.md`) stay <= ~300 lines; the large
reference manuals (`README.md`, `docs/forces.md`, `docs/manual.md`,
`docs/ui.md`, `docs/solver.md`, `docs/testing.md`) are maintained as reference
documents and may exceed that target while keeping scope notes, module
maps and pointers into the code and register. Rules:

- code comments are canonical for interfaces; a memo indexes them, it
  does not duplicate member-level detail;
- prose wraps at ~80 columns; ASCII diagrams and tables may extend to
  100 columns; register tables (`docs/open-items.md`) and dated worklog
  entries may exceed these limits;
- status lives in `docs/open-items.md` only; memos point at IDs. Plan
  and assessment documents may carry a short status line, but current
  work status remains in the register;
- `docs/worklog.md` is the current dated handoff and gate record
  (appended, preserving earlier entries); frozen historical snapshots
  (superseded plans, audits and reviews) go to `docs/archive/` and are
  not edited; the reference-data guide stays next to the data
  (`examples/README.md`);
- `docs/README.md` is the documentation index; `../README.md` covers the
  native build, CLI and layout; `legacy/README.md` covers the legacy
  Python reference;
- the theory note is built with `docs/build_note.sh`; LaTeX intermediates
  stay in a temporary directory and are never committed;
- CLI changes (new subcommand, option, job key, force kind, inventory
  term or solver mode) update `docs/forces.md` (capability map) and
  `docs/manual.md` (CLI parameters) in the same change.

## Commit gates by change type

Scope the checks to the affected code; reserve the full suite for changes
that can move shared numerical results or alter generated outputs.

- comment/doc-only changes need the native build
  (`cmake --build build --target gausscode`), and
  `docs/build_note.sh` if the note or label index changed; if comments in
  the shared kernel changed, also compile the legacy kernel
  (`cd legacy && python -c "from fewbody_cg.backend import load_kernel; load_kernel()"`);
  other documentation-only changes do not need legacy tests or the
  reference-data check;
- mechanical renames (symbols, files, formatting) need the build, the
  affected native tests, and the format checks; run affected legacy tests
  only when `legacy/` paths change;
- output-affecting changes (CSV columns, CLI text, record/report fields,
  `examples/*.csv`) need the affected native CLI/record/report tests (for
  example `TestCli` and the relevant `TestSet*Cli`); CLI changes also
  update `docs/forces.md` and `docs/manual.md`. Run the reference-data
  check (`python legacy/scripts/check_examples.py`) when committed
  reference rows or output formats are affected;
- changes touching shared numerical behavior (kernel, operators, solvers,
  perturbation engine, or shared reference conventions) or altering
  generated outputs require the full gates before landing: the full
  native CTest (`check-default` / `ctest -j$N -LE heavy`, with
  `GAUSSCODE_CTEST_JOBS` defaulting to 12 and native CTest entries
  pinned to `OMP_NUM_THREADS=1`, for the parallel default suite and
  `check-heavy` / `ctest -j$N -L heavy`; `check-all` chains the default
  suite, heavy suite, legacy suite and reference-data check in sequence
  as the one-command landing gate and should be built with
  `--parallel 12`; `check-full` is an alias for `check-default`; default
  routine validation to `check-default`, add targeted
  `check-extended`/`check-legacy` runs when those surfaces are touched,
  and reserve `check-all` for landing or when the combined
  reference/example gate is genuinely required; plain serial
  `ctest -LE heavy` remains available for debugging), the full
  legacy suite (`cd legacy && python -m unittest discover -s tests`),
  the reference-data check, clang-format dry-run on changed C++ files,
  the GCC/OpenMP-off portability build when touching C++ build paths,
  and
  `docs/build_note.sh` when the note or label index changed. Use the
  repository Python (`.venv/bin/python` when present) so legacy
  dependencies are available. The aggregate section oracles
  (`check-target-all`, `check-svm-all`, `check-cluster-all`) are manual
  cross-checks; the section-filtered CTest entries are the default
  gate.

For iteration, run a subset by name, e.g.
`ctest --test-dir build -R TestCli` or from `legacy/`
`python -m unittest discover -s tests -k deuteron`; scoped gates are
sufficient for ordinary changes, while shared numerical changes and
generated-output changes keep the full gates above.

## Commit messages

Keep the commit message short and human-readable; the detailed numbers,
file lists and gate results live in the dated worklog entry
(`docs/worklog.md`, keyed by the record ID such as `R52`):

- a one-line subject ending with the record ID, e.g.
  `Add trapped-channel reference SVM and fixed-vs-SVM rows (R52)`;
- a short paragraph in plain prose explaining what changed and why (not a
  file-by-file list or a test log);
- a pointer line: `Details and gate results: docs/worklog.md (R52).`

A documentation-only change is a batch with no code change. Do not commit
such a batch unless the user explicitly asks for a documentation commit.
Documentation edits accompanying a code/feature change are committed with
that split; documentation edits made in advance may stay uncommitted and
be included in the next code-related commit.

Code-related changes are committed automatically with their completed
code/feature split; do not wait for a separate commit request. Comment-only
edits in source/header files follow the documentation-only commit policy
(no commit unless the user asks) and still require the native build gate.
Completed splits are committed locally as they finish (see `AGENTS.md`);
do not push unless the user explicitly requests it. Do not rewrite pushed
commits; when a split is still local, fix its message before landing it.

## Enforcement

`../.clang-format` implements the C++ style and is authoritative where
this prose is silent. Format changed C++ files with

    xcrun clang-format -i cpp/src/GaussianKernel.cpp   # macOS/Xcode
    clang-format -i cpp/src/GaussianKernel.cpp         # Linux

and check them non-destructively with

    xcrun clang-format --dry-run -Werror cpp/src/GaussianKernel.cpp

The tree is normalized with Apple clang-format 21; a different version
may report wrapping-only differences.
