# Extended backend API contract

`gausscode_extended` is the opt-in backend for SVM, momentum-space tables and
EFT operators. It is a leaf library: it links `gausscode_core`, while default
core, engines, services, runner and binaries must not link or include it.

## Include root and gate

Extended headers live under `cpp/inc-extended/` (not on the default
`cpp/inc` include path):

- `gausscode/extended/` — extended-only seams:
  `TableForce.h`, `TableSolver.h`, `TableKernels.h`, `ExplicitSpinTable.h`;
- `gausscode/` — moved table/EFT/SVM headers: `Momentum.h`,
  `TablePotential.h`, `EftOperators.h`, `ExplicitMomentum.h`,
  `ExplicitTensor.h`, `DWave.h`, `Svm.h`, `ResponseSvm.h`;
- `gausscode/` — legacy-only SVM adapter headers that share the extended
  include root but require `gausscode_legacy_core`: `SvmSpec.h`,
  `ResponseSvmSpec.h` (implemented by `SvmSpec.cpp` /
  `ResponseShapeSvm.cpp`, depending on the legacy
  `PerturbativeSector.h`);
- `gausscode/` — legacy-driver headers that share the extended include
  root but are legacy-only consumers: `GausscodeInternal.h`,
  `OperatorInventory.h`, `PerturbativeSector.h`, `ForceSetMaterialize.h`,
  `PpiProduction.h`, `SvmCli.h`.

`TestDefaultIsolation` (`cmake/CheckDefaultIsolation.cmake`) verifies that
default sources and public core headers never include the moved/extended
headers, that moved headers exist only under `cpp/inc-extended`, and that
the default core archive and default binaries contain no forbidden
table/EFT/SVM symbols.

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
