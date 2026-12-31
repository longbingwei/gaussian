# Retired extended backend archive

This directory holds the retired `gausscode_extended` backend as frozen
provenance. It is not built, tested or linked by the default project.

- `inc/gausscode/` — former `cpp/inc-extended/gausscode` headers;
- `src/` — former extended sources (SVM, table/EFT kernels, table
  force/solver adapters);
- `tests/` — former extended test sources;
- `fixtures/` — former `cpp/tests/fixtures/{nn,ppi}` tables;
- `tools/ExportNN.cpp` — former NN table exporter;
- `CheckDefaultIsolation.cmake` — former default-surface isolation check.

Historical API notes follow below.

---

# Extended backend API contract (historical)

`gausscode_extended` was the opt-in backend for SVM, momentum-space tables
and EFT operators. It was a leaf library: it linked `gausscode_core`, while
default core, engines, services, runner and binaries did not link or
include it.

The contract below documents the retired layout; active path references
were removed in R306.
# Extended backend API contract

`gausscode_extended` is the opt-in backend for SVM, momentum-space tables and
EFT operators. It is a leaf library: it links `gausscode_core`, while default
core, engines, services, runner and binaries must not link or include it.

## Include root and gate

Stable extended headers live under `cpp/inc-extended/` (not on the default
`cpp/inc` include path):

- `gausscode/extended/` — extended-only seams:
  `TableForce.h`, `TableSolver.h`, `TableKernels.h`, `ExplicitSpinTable.h`;
- `gausscode/` — moved table/EFT/SVM headers: `Momentum.h`,
  `TablePotential.h`, `EftOperators.h`, `ExplicitMomentum.h`,
  `ExplicitTensor.h`, `DWave.h`, `Svm.h`, `ResponseSvm.h`.

Legacy-only headers live under `legacy/cpp/inc/gausscode/` and are visible
only to legacy targets through `gausscode_legacy_core`'s public include
root:

- SVM adapters requiring `gausscode_legacy_core`: `SvmSpec.h`,
  `ResponseSvmSpec.h` (implemented by `SvmSpec.cpp` /
  `ResponseShapeSvm.cpp`, depending on the legacy `PerturbativeSector.h`);
- legacy-driver headers: `GausscodeInternal.h`, `OperatorInventory.h`,
  `PerturbativeSector.h`, `ForceSetMaterialize.h`, `PpiProduction.h`,
  `SvmCli.h`, `GausscodeMain.h`.

`TestDefaultIsolation` (`cmake/CheckDefaultIsolation.cmake`) verifies that
default sources and public core headers never include the
moved/extended/legacy headers, that stable extended headers exist only
under `cpp/inc-extended`, that legacy headers exist only under
`legacy/cpp/inc`, and that the default core archive and default binaries
contain no forbidden table/EFT/SVM symbols.

## Build and test contract

- `GAUSSCODE_BUILD_EXTENDED_PHYSICS=ON` builds `gausscode_extended` and
  registers the extended test suite (`check-extended`).
- `GAUSSCODE_BUILD_LEGACY_CLI=ON` implies extended and additionally builds
  `gausscode_legacy_core`, legacy apps/cgv2 and legacy tests
  (`check-legacy`).
- Extended-only builds must build and run `TestExtendedBackend`, which is
  the non-legacy API contract consumer: it links only
  `gausscode_extended` and exercises the public extended headers, the
  `TableForce`/`TableSolver` seam, `SolveExtras`, and the SVM/table paths.
- `TestNNProducer` is registered only when extended is enabled; `TestDWave`,
  `TestEftOperators`, `TestMomentum`, `TestExplicitMomentum`,
  `TestExplicitTensor` live in the extended suite; `TestPerturbation` and
  `TestTaylor` keep their core analytic cases in the default target and
  compile their table/EFT cases in the extended build.

## Stability rule

The stable extended API is the non-legacy public surface: `Svm.h`,
`ResponseSvm.h`, the moved table/EFT headers, and the
`gausscode/extended/` seams. The SVM spec adapters (`SvmSpec.h`,
`ResponseSvmSpec.h`) and legacy-driver headers are legacy-only and are not
part of the extended-only contract. Changes to stable extended signatures
or the include root must update this document and keep
`TestExtendedBackend` passing in both extended-only and legacy builds.
