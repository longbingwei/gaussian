# Retired legacy C++ surface

This directory holds the retired opt-in C++ stack retained as frozen
provenance. It is not built, tested or linked by the default project.

Contents:

- `app/` — old cgv1/cgv2/basis/SVM/direct/legacy entry points;
- `src/` — force-set materialization, operator inventory, perturbative
  driver, PPI production, response-SVM and SVM-spec sources;
- `inc/` — legacy-only headers;
- `tests/` — legacy-only C++ tests and helpers;
- `cgv2/` — the archived cgv2 force-set library and CLI subtree;
- `extended/` — the retired extended backend (SVM, table/EFT kernels,
  `TableForce`/`TableSolver`, tests and fixtures).

The frozen Python reference implementation remains active under
`legacy/fewbody_cg/`, `legacy/scripts/`, `legacy/tests/` and
`legacy/docs/`.
