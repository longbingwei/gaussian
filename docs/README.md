# gausscode documentation

Design, conventions and validation records for the native C++17
`gausscode` tree (`cpp/`). The code-side entry point is `../README.md`
(build, CLI, layout); the frozen Python reference implementation and its
memos live in `../legacy/` (`../legacy/README.md`,
`../legacy/docs/`). The reference-data guide is `../examples/README.md`.

## Index

| document | scope | status |
|---|---|---|
| `forces.md` | force and interaction capability map: models, retained HO trap, A=3,4,5,6 support, target force sets, pair-wave coverage; links to `manual.md` | current |
| `manual.md` | physics manual: CLI commands, options and parameters for each force model, trap, perturbation inventory, tables, basis and SVM | current |
| `solver.md` | native solver memo: ground rules, physics conventions, C++ module map, calculation pipeline, fixtures, validation, performance, change map, decisions index | current |
| `kernels.md` | `cpp/src/GaussianKernel.cpp` walkthrough in loop order: framework and the eight kernel slots, scalar block, separable and local pair branches, L=1 block, OpenMP layout and memory (O10–O14) | current |
| `CG_FewBody.tex` | theory note: correlated-Gaussian trial state, width matrix, shape/primitive/projected basis function, notation, Hamiltonian, Gaussian matrix elements, scalar alpha basis, permutation symmetry (SU(4) supermultiplets), Ritz problem, point-proton/charge radii, trapped n-alpha and A=6; code comments cite its `eq:` labels (build with `build_note.sh`) | current |
| `CG_FewBody.pdf` | compiled note, linked from `../README.md` | reference |
| `codestyle.md` | coding style: C++ naming/format (`cpp/` incl. `GaussianKernel.cpp`), legacy Python conventions (`legacy/`), equation references, memo policy, commit gates; enforcement via `../.clang-format` | current |
| `testing.md` | change gates, native CTest inventory, build/options, NN producer, reference-data protocol, legacy reference suite pointer, measured run times | current |
| `force-set-refactor-plan.md` | active force-set refactor plan (O44): Set 0/1/2 definitions, separable pair/many-body placement rules, parameter-file input, committed job examples and layered Set-0/1/2 test hierarchy; accepted amendment checklist | plan |
| `open-items.md` | living register of open work (O01.., O15–O29 for the C++/EFT plan) with pointers; resolved records are indexed | current |
| `worklog.md` | dated session handoff records | current |
| `archive/README.md` | archive index: `CG_CPP_Plan.md` (C++ migration and few-body EFT plan, P0–P10, with the fdv2/nn2b producer note) and `audit.md` (audit of that plan, 2026-12-17); historical records, not current documentation | archive |
| `../legacy/README.md` | frozen legacy Python reference: install/run/Python interface, legacy job files and tests | legacy |
| `../legacy/docs/solver.md`, `../legacy/docs/testing.md` | legacy Python solver memo and reference-suite notes | legacy |
| `../examples/deuteron.csv` | 2H rows: three default forces and two calibrated local Gaussians | reference |
| `../examples/charge_radii.csv` | free-space 3H and 4He rows for the three default forces | reference |
| `../examples/a6_convergence.csv` | trapped A=6 scan at 412, 902 and 1102 shapes | reference |

`current` = describes the new code as it stands; `plan` = active design
plan; `legacy` = frozen Python reference; `reference` = provenance of
committed reference data.

## Reading order

- Building and running the native solver: `../README.md` (build options,
  CLI, job files, NN tables, layout), `manual.md` (capability-by-capability
  CLI parameters) and `testing.md` (suites, commands), then `solver.md`
  sec. 1–4 (conventions, modules, pipeline).
- What interactions and particle numbers are supported: `forces.md`
  (capability table and per-system notes with links into `manual.md`).
- Extending the solvers: `solver.md` sec. 3 (module map), sec. 6 (where
  to make a change) and the formulas in `CG_FewBody.tex` through the
  `[eq:...]` labels cited in the code.
- Reading the Gaussian kernel: `kernels.md` together with the
  `GaussianKernel.cpp` header comments and the theory-note labels.
- Running and validating a change: `codestyle.md` (style and gates) and
  `testing.md` (native CTest, fixture bridge, reference-data protocol).
- Reference data and legacy comparison: `../examples/README.md`,
  `../legacy/docs/testing.md` and `../legacy/README.md`.
- Open work: `open-items.md`; active force-set plan:
  `force-set-refactor-plan.md`; session history: `worklog.md`.

## Conventions

- Paths here are relative to the repository root unless noted.
- Code comments are canonical for interfaces; a memo indexes them, it
  does not duplicate member-level detail.
- The theory note's `eq:` labels are API: comments cite them as
  `CG_FewBody [eq:label]: description` (see `codestyle.md`).
- Memo policy: living memos stay <= ~300 lines; status lives in
  `open-items.md` only; history goes to `docs/archive/` (see
  `archive/README.md`); reference data stay next to
  `examples/README.md`; legacy Python notes live under `legacy/docs/`.
- The note is built from `CG_FewBody.tex` with `build_note.sh`; LaTeX
  intermediates are created in a temporary directory and never kept in
  `docs/`.
