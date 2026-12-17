# Coding style and commit gates

The rules below distil the faddeev/fdv2 style guide
(`../faddeev/fdv2/doc/cppstyle.md`) for this repository. They are
largely adopted from
https://rat.readthedocs.io/en/latest/programmer_style.html

## C++ (`fewbody_cg/kernels.cpp`, `cpp/`)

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
- Exemptions: the `extern "C"` entry point keeps its symbol name
  `make_matrices` (read by `backend.py`), and the source keeps the
  lowercase name `kernels.cpp` because it is package data loaded by
  name (`backend.py`, `pyproject.toml`).

## Python (`fewbody_cg/*.py`, `tests/`)

- Modules, functions and variables use snake_case (`canonical_matrices`,
  `spatial_permutations`, `inverse_determinant`); the `Level` and
  `Interaction` records are UpperCamelCase.
- 4-space indentation. The existing compact spacing inside expressions
  and around keyword arguments is kept; do not mass-reformat Python.
- Private helpers stay in their module unless a test imports them
  (for example `spin_local.inverse_determinant`).

## Equation references

Theory lives in `docs/CG_FewBody.tex` (the note). Code comments cite
its LaTeX `\label`s rather than equation numbers or file/line
references:

    // CG_FewBody [eq:scalar]: N, t = T/(K N) and s = rho^2/N.

Rules: one line; the exact label (or several, comma separated) in
square brackets; a colon and a short description; place it next to the
code that implements the equation. Labels are API: once cited from
code they must not be renamed.

Citations resolve to the note. Every `[eq:...]` name must exist as a
`\label{eq:...}` in `CG_FewBody.tex`; a dangling citation is a defect —
restore the lost equation or align the name with an existing label,
never invent a duplicate definition. Formulas from an external
reference are cited by source and equation number.

The appendix of the note carries the label -> code index; every
`\label{eq:...}` is cited at least once in `fewbody_cg/`, `tests/` or
`cpp/`. Re-run the cross-check from the package root after editing
either side:

    for l in $(grep -rhoE '\[eq:[A-Za-z0-9-]+\]' fewbody_cg tests cpp | sort -u | tr -d '[]'); do
      grep -q "\\\\label{$l}" docs/CG_FewBody.tex || echo "MISSING $l"; done
    for l in $(grep -oE '\\label\{eq:[A-Za-z0-9-]+\}' docs/CG_FewBody.tex | sed 's/\\label{\(.*\)}/\1/' | sort -u); do
      grep -rq "\[$l\]" fewbody_cg tests cpp || echo "uncited: $l"; done

Buffers and matrix storage are documented next to the data layout they
describe: the `kernels.cpp` header (input buffers, eight slots,
bra/ket permutation convention, dropped prefactors), `solver.py`
(`Level`, `spatial_matrices`, `canonical_matrices`),
`spin_local.build_matrices` (4n indexing) and `basis.py` (width and
direction shapes).

## Index conventions

The note and the code use different index letters; both state their
convention in place (the note's notation table and appendix, the
`kernels.cpp` header, the Python docstrings).

| concept | note | code |
|---|---|---|
| particles | `i, j` | `i, j` (`geometry`, `n_ij`, `labels[p, i]`) |
| primitives (shapes) | `k, l` | `i` bra shape, `j` ket shape in `kernels.cpp`; `i, j` in `spin_local`; first array axis |
| permutations | `\pi` | `p` (stored ket entry; label row `p` in `symmetry`) |
| pairs | `ij` (`i < j`) | `k` (`npair` loops and frames) |
| slots | — | `k` in `data[k, i, j]`, `sums[k]` |
| projected basis functions | `m, n` | retained-state index after `canonical_matrices` |

## Memos and documents

Living documents (`README.md`, `solver.md`, `codestyle.md`,
`testing.md`) describe the code as it stands; memos stay <= ~300 lines:
architecture, conventions, indexes, with pointers into the code and
the register. Rules:

- code comments are canonical for interfaces; a memo indexes them, it
  does not duplicate member-level detail;
- prose wraps at ~80 columns; ASCII diagrams and tables may extend to
  100 columns;
- status lives in `open-items.md` only; memos point at IDs, not the
  other way round;
- history (session logs, implementation plans, validation narratives,
  commit lists, resolved records) goes to `docs/archive/` and is not
  edited; the reference-data guide stays next to the data
  (`examples/README.md`);
- `docs/README.md` is the documentation index; `../README.md` covers
  install, run and the Python interface.

## Commit gates by change type

Keep the heavier runs for the changes that can move numbers or output:

- comment/doc-only changes need only a kernel build
  (`python -c "from fewbody_cg.backend import load_kernel; load_kernel()"`);
- mechanical renames (symbols, files, formatting) need the build plus
  the tests that instantiate the renamed code, and the format check;
- changes that can alter program output (CSV columns, CLI text,
  `examples/*.csv`) add the reference-data check (`testing.md`);
- numerical or logic changes, and the final commit before landing or
  pushing, run the full `python -m unittest discover -s tests` plus the
  reference-data check.

For iteration, run a subset by name, e.g.
`python -m unittest discover -s tests -k deuteron` or the six-body
oscillator command in `testing.md`; it is a convenience only: the full
suite remains the gate for numeric/logic changes.

## Enforcement

`../.clang-format` implements the C++ style and is authoritative where
this prose is silent. Format the kernel with

    xcrun clang-format -i fewbody_cg/kernels.cpp   # macOS/Xcode
    clang-format -i fewbody_cg/kernels.cpp         # Linux

and check it non-destructively with

    xcrun clang-format --dry-run -Werror fewbody_cg/kernels.cpp

The tree is normalized with Apple clang-format 21; a different version
may report wrapping-only differences.
