# fewbody-cg documentation

Design, conventions and validation records for the fewbody-cg package
(`fewbody_cg/`). The code-side entry point is `../README.md` (install,
run, Python interface); the reference-data guide is
`../examples/README.md`.

## Index

| document | scope | status |
|---|---|---|
| `solver.md` | solver memo: ground rules, physics conventions, module map, calculation pipeline, basis construction, validation status, performance, where to make a change, decisions index | current |
| `kernels.md` | `kernels.cpp` walkthrough in loop order: framework and the eight kernel slots, scalar block, separable and local pair branches, L=1 block, OpenMP layout and memory (O10–O14) | current |
| `CG_FewBody.tex` | theory note: introduction to correlated Gaussians (trial state, width matrix, shape/primitive/projected basis function, notation), Hamiltonian, Gaussian matrix elements, building the scalar alpha basis, permutation symmetry (SU(4) supermultiplets) and the Ritz problem, point-proton and charge radii, trapped n-alpha and A=6; code comments cite its `eq:` labels (compile with `pdflatex` twice) | current |
| `CG_FewBody.pdf` | compiled note, linked from `../README.md` | reference |
| `codestyle.md` | coding style: C++ naming/format (`fewbody_cg/kernels.cpp`, `cpp/`), Python conventions, equation references, memo policy, commit gates; enforcement via `../.clang-format` | current |
| `testing.md` | change gates, test-suite inventory, native build and CTest, reference-data protocol, measured run times | current |
| `open-items.md` | living register of open work (O01.., O15–O29 for the C++/EFT plan) with pointers; resolved records are indexed | current |
| `worklog.md` | dated session handoff records | current |
| `archive/README.md` | archive index: `CG_CPP_Plan.md` (C++ migration and few-body EFT plan, P0–P10, with the fdv2/nn2b producer note) and `audit.md` (audit of that plan, 2026-12-17); historical records, not current documentation | archive |
| `../examples/deuteron.csv` | 2H rows: three default forces and two calibrated local Gaussians | reference |
| `../examples/charge_radii.csv` | free-space 3H and 4He rows for the three default forces | reference |
| `../examples/a6_convergence.csv` | trapped A=6 scan at 412, 902 and 1102 shapes | reference |

`current` = describes the code as it stands; `reference` = provenance
of committed reference data.

## Reading order

- Extending the solvers: `solver.md` sec. 1–2 (ground rules,
  conventions), sec. 3 (module map), sec. 6 (where to make a change),
  then the formulas in `CG_FewBody.tex` through the `[eq:...]` labels
  cited in the code.
- Reading the kernel: `kernels.md` (walkthrough in loop order) together
  with the `kernels.cpp` header comments and the `[eq:...]` labels in
  `CG_FewBody.tex`.
- Changing a force, basis or observable: the memo's module map plus
  `testing.md` for the gate and reference-data check.
- Running and validating a change: `codestyle.md` (style and gates)
  and `testing.md` (suites, commands, run times).
- Native build and replay (P1a, `cpp/`): `../README.md` "Native build
  (P1a)" and `testing.md` "Native build and tests".
- Open work: `open-items.md`; session history: `worklog.md`.

## Conventions

- Paths here are relative to the repository root unless noted.
- Code comments are canonical for interfaces; the memo indexes them, it
  does not duplicate member-level detail.
- The theory note's `eq:` labels are API: comments cite them as
  `CG_FewBody [eq:label]: description` (see `codestyle.md`).
- Memo policy: living memos stay <= ~300 lines; status lives in
  `open-items.md` only; history goes to `docs/archive/` (see
  `archive/README.md`); reference data stay next to
  `examples/README.md`.
