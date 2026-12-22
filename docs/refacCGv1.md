# Refactoring cgv1 engines in fdv2 style

Status: discussion and assessment note (2026-12-22). This is not an
implementation commitment or an open item; it records the structure
discussion, the refactoring assessment and its audit. Line counts are
intentionally omitted because they change.

## Current structure

The three trees have distinct roles:

| tree | role | relation to cgv2 |
|---|---|---|
| `legacy/` | frozen Python reference implementation, fixture generator and reference-row checker | oracle/fixture source only; not linked into cgv2 |
| `cpp/` | **cgv1** native C++17 implementation: `gausscode_core` library and `gausscode` CLI | `gausscode_core` is the numerical/operator backend cgv2 links |
| `cgv2/` | clean declarative Set 0/1/2 force-set layer | owns schema/resolution/capability validation, not solver or basis generation |

`cgv2/CMakeLists.txt` links `cgv2_force_sets` publicly against
`gausscode_core`. The library consists of `cpp/inc/gausscode/` and
`cpp/src/`; the `cpp/app/` CLI, `cpp/tools/` exporter and `cpp/tests/`
suites are separate cgv1 front ends/tests and are not part of the cgv2
link dependency.

### cgv1 (`gausscode_core`) layers

- **Configuration and I/O:** `Basis`, `Fixture`, `JobFile`, `PhysConst`,
  `Hash`, `Csv`, `Version`, `Memory`.
- **Geometry and spatial structure:** `Geometry`, `Symmetry`,
  `MetricMap`, `Kernel` and the shared `GaussianKernel.cpp`.
- **Spin/isospin/orbital structure:** `Sector`, `Angular`, `Orbital`,
  `L2Coupled`, `Internal`, `SpinLocal`, `Cluster`, `ClusterSpin`,
  `ExplicitSpin`, `ExplicitMomentum`, `ExplicitTensor`, `DWave`.
- **Force/operator representations:** `Interaction`, `ForceTerm`,
  `SeparablePairForce`, `Momentum`/`NNTable`, `TablePotential`,
  `EftOperators`, `PpiProduction`, `Projector`, `MultiForce`,
  `OperatorInventory`.
- **Solver engines:** dense/Ritz solves in `Solver`; the perturbation
  engine in `Perturbation`, `PerturbativeSector`, `Taylor` and
  `ResponseSvm`; basis generation and reference selection in
  `BasisGen`, `Svm` and `ResponseSvm`.
- **Observables:** `Observables`, radii handling in `Solver` and
  `PerturbativeSector`, constants in `PhysConst`.

Typical cgv1 flow:

```text
fixture/job/CLI options
  -> Basis + Interaction + Sector/PhysConst
  -> dense / explicit / cluster / perturbation / SVM path
  -> primitive operator assembly
  -> overlap canonicalization and retained space
  -> solve
  -> energies, radii, CSV/record and optional RetainedState diagnostics
```

### cgv2 layers and current state

- **F1:** `ForceSet.h/.cpp` — force-set-only inventory reader,
  `ResolvedForceSet`, canonical pair/contact/many-body/table data,
  provenance and overrides. No `OperatorInventory` legacy prescriptions.
- **F2:** `Capabilities.h/.cpp` — `SystemContext` and per-system/mode
  capability validation, required `1S0`/`3S1` contacts, A=2 many-body
  rejection and Set-1 table block matrix.
- **F3:** planned adapter/parity (O48) mapping `ResolvedForceSet` and
  `QuantumContext` to `gausscode::PerturbativeSectorSpec` and the
  perturbation driver without using `OperatorInventory` internals.

Current F1/F2 code reuses only core utility types (`NNTable`,
`TablePotential`, `Csv`, `Hash`); it does not call the operator or
perturbation engine yet. The conservative F3 adapter exposes only what
`gausscode_core` can guarantee and rejects unsupported quantum/symmetry
contexts (O48/O50). Wavefunction output is O51.

The intended flow:

```text
cgv2 inventory
  -> ResolvedForceSet
  -> capability validation
  -> F3 adapter (planned)
  -> gausscode::PerturbativeSectorSpec
  -> gausscode perturbation / dense / SVM engine
  -> rows, records and diagnostics
```

## What fdv2 style means here

The detailed review is archived in
[`archive/cgv2-fdv2-review.md`](archive/cgv2-fdv2-review.md). Useful
patterns:

1. Rule-driven separation: profile/schema -> typed resolved model ->
   materialized operator contributions.
2. Explicit representation chain:
   `RawPrimitiveOperator -> BasisTransform/SymmetryAdapter ->
   SolverOperatorSpace/BlockOperator -> driver`.
3. Composable operator wrappers, with placement, scaling, regulation and
   projection order explicit.
4. Stateless applies with shared read-only context and runner-owned
   caches/results.
5. Pluggable numerical backend rather than solver-specific hard wiring.
6. Typed boundaries and provenance: strings only at schema/CLI edges.
7. Standalone invariant and oracle tests rather than only end-to-end
   golden rows.

Patterns not to inherit as the foundation: fixed A=2/A=3 partial-wave
layouts, momentum-space partial waves as the primitive abstraction,
EFT-order slots as force-set semantics, stringly channel dispatch and
fixed dense block layouts.

## Assessment

Refactoring cgv1 in fdv2 style is **feasible incrementally, but not as a
wholesale rewrite**. cgv1 already has useful boundaries: `MetricMap` is a
canonical basis transform; `Blocks`/`PrimitiveApply`/`SourceTerm`/
`RetainedSpace` separate apply from caching; `PerturbativeSectorSpec` and
`PerturbativeSystem` separate driver input from the materialized retained
system; `SectorOperatorGroup` groups operator contributions; the kernel
and operator modules are reasonably separated from the CLI.

The main frictions are:

- Dense/SVM and perturbation paths use separate orchestration and
  retained-space construction even where they share kernels.
- `PerturbativeSector.cpp`, `Solver.cpp` and `Gausscode.cpp` contain
  explicit A=5/A=6 and mode branches (42 explicit `particles == 5/6`
  lines across those three files; earlier larger counts included
  legitimate orbital/cluster fields).
- `PerturbativeSector.cpp` and `OperatorInventory.cpp` are large
  monoliths mixing schema/ordering/resolution/spec construction/driver
  assembly responsibilities.
- Fixed layout assumptions: L=0 reference plus L=2 channels, A=5/6
  cluster component slicing, selected-component paths, fixed dense
  block shapes and partial-wave conventions.
- Symmetry/conservation assumptions are still mostly implicit; the new
  `OperatorCharacter`/`QuantumContext`/`BackendCapabilities` contract is
  planned but not implemented.
- `Gausscode.cpp` still has direct system/mode dispatch and legacy
  inventory handling.
- Performance-sensitive kernels, dense assembly, canonicalization and
  CG perturbation paths are tuned; a naive virtual/registry layer could
  cost time, but this is an unmeasured risk, not a demonstrated one.

### Risk by slice

| slice | corrected risk assessment |
|---|---|
| F3 basic Set 0/1/2 adapter parity | **Moderate** — mapping and provenance are the hard parts |
| F3 symmetry/M_T/observable extension | **High** — partly blocked by missing cgv1 backend support |
| Extract neutral materialization seam from `sectorSpecFromInventory` | **Moderate**, high leverage |
| Typed system/capability descriptors | **Moderate**, after the materialization seam exists |
| Dense/SVM/PT assembly unification | **High** — separate retained-space and SVM conventions |
| Generic `PrimitiveSpace`/`SymmetryAdapter`/`OperatorTensorSpec` | **Spike/research**, tied to O25 and a second backend |

### Recommended staged path

1. Keep cgv1 as the numerical oracle and build F3 first.
2. Extract a neutral cgv1 materialization seam from
   `sectorSpecFromInventory`/`PerturbativeSectorSpec` so cgv1 and the
   cgv2 F3 adapter share one mapping instead of duplicating it.
3. Add characterization tests for golden rows, force-set records,
   ordering strings, table hashes, basis fingerprints, CSV columns
   (fixed 16/47), SVM checkpoint/options hashes, memory preflight and
   error behavior before moving code.
4. Spike one slice end-to-end: A=2 Set 0/1/2 perturbation first, then
   A=3/4 explicit, then A=5/6 cluster/SD. Acceptance needs golden rows,
   provenance, memory/performance and SVM compatibility, not only
   energies.
5. Extract typed descriptors only where they remove real branches;
   preserve `ResolvedForceSet` separate from run configuration and use
   the capability boundary.
6. Defer generic registries, `PrimitiveSpace`, `SymmetryAdapter` and
   Wigner-Eckart machinery until a second backend or the O25 spike
   demonstrates the seam.

## Audit corrections to the initial assessment

- The earlier “over a hundred A=5/6 conditional references” was
  overstated: the explicit count is 42 across the three files; the larger
  number included orbital/cluster/channel field mentions.
- cgv2 currently has only the F1/F2 slice of an fdv2-style front end, not
  a complete resolved model or materialized operator list.
- F3 risk is moderate for existing Set 0/1/2 parity and high for the
  symmetry/M_T extension, not uniformly low-to-moderate.
- Dense/SVM and perturbation paths share kernels but not all assembly;
  the refactor is primarily orchestration/assembly, not a kernel rewrite.
- “Do not rewrite kernels” is a goal, not an invariant; fixed layout
  changes may reach kernel interfaces.
- Performance risk lacks measured evidence; any spike needs a
  performance/memory gate.
- Golden-row tests are extensive but do not by themselves protect
  records/CSV, SVM checkpoints, memory preflight, error semantics or
  legacy paths.
- Run-configuration ownership, the materialization seam, SVM/ResponseSVM
  coupling, ABI (`make_matrices`), OpenMP safety, O45 selected-component
  boundaries and separation of cgv1 legacy paths must be explicit in any
  refactor plan.

## Conclusion

Pursue a **thin, spike-driven adapter/materialization refactor around the
existing numerical core** only if cgv2 is promoted or new systems/force
families need it. Avoid a full replacement of cgv1, avoid parallel
driver stacks, and keep generic fdv2-style machinery candidate until a
concrete second backend or symmetry/A=7/8 spike requires it.

## Full refactoring assessment

### Short assessment

Refactoring cgv1 engines in the fdv2 style is **technically feasible, but
only sensible as an incremental, spike-driven effort — not a wholesale
rewrite**. The highest value is in clean boundaries around the existing
kernels, solvers and perturbation driver. The highest risk is trying to
replace the fixed A-dependent and channel-dependent layouts, or
duplicating the old and new stacks for too long.

In other words: cgv2 already implements the fdv2 “declarative front end”;
the remaining opportunity is to make the cgv1 backend expose fdv2-style
adapters and capability descriptors without changing the numerical
kernels.

### What “fdv2 style” means here

From the architecture review in `docs/archive/cgv2-fdv2-review.md`, the
useful patterns are:

1. **Rule-driven resolution**: profile/schema → typed resolved model →
   materialized operator contributions.
2. **Explicit representation adapter chain**: `RawPrimitiveOperator →
   BasisTransform/SymmetryAdapter → SolverOperatorSpace/BlockOperator →
   driver`.
3. **Composable operator wrappers**: placement, scaling, regulation,
   projection and composition order explicit rather than buried in
   conditionals.
4. **Stateless applies and read-only context**: operator application does
   not own solver state; runners/caches own setup and results.
5. **Pluggable numerical backend**: dense/iterative/streaming solve behind
   a boundary, not hardwired into the driver.
6. **Typed boundaries and provenance**: string labels only at the
   inventory/CLI edge; typed quantum/channel/capability objects internally.
7. **Standalone invariant and oracle tests**, not only end-to-end golden
   rows.

The parts *not* to copy are fixed A=2/A=3 partial-wave layouts,
momentum-space partial-wave ambiguity, EFT-order slots as force-set
semantics, stringly channel dispatch and fixed dense block layouts.

### What cgv1 already has going for it

A surprising amount of the boundary discipline already exists in pieces:

- `gausscode_core` is a separate library with clear-ish module groups:
  geometry/symmetry/kernel, basis/metric, spin/orbital/cluster operator
  kernels, forces/tables, solvers, perturbation engine, SVM/basis
  generation, observables.
- `MetricMap` is already a canonical basis transform with retained-space
  map/rank/basis hash.
- `Blocks` / `PrimitiveApply` / `SourceTerm` / `RetainedSpace` are already
  explicit apply/caching abstractions.
- `PerturbativeSectorSpec` + `PerturbativeSystem` separate the driver input
  from the materialized retained system reasonably well.
- `SectorOperatorGroup` groups pair, tensor, pair-wave, many-body and
  separable-pair contributions in the perturbation driver.
- `TablePotential`, `Momentum::NNTable`, `Interaction` and `Basis` already
  separate physical inputs from kernels.
- cgv1 is backed by extensive oracle/reference tests, which is exactly
  what makes refactoring plausible at all.

### Where cgv1 diverges from fdv2 style

The main friction points are:

- **Two parallel assembly worlds.** Dense/SVM paths use
  `Interaction`/`Basis`/`Solver` and direct matrix assembly, while
  perturbation paths use `PerturbativeSectorSpec`/`PerturbativeSystem`/
  `SectorOperatorGroup`. Many kernels are shared, but the operator/space
  composition is duplicated.
- **System-specific branching.** `PerturbativeSector.cpp`, `Solver.cpp`
  and `Gausscode.cpp` contain many explicit `particles == 5`,
  `particles == 6`, orbital/cluster/channel branches. There are over a
  hundred such conditional references across those three files. That is
  the opposite of capability/system descriptors.
- **Large monoliths.** `PerturbativeSector.cpp` and `OperatorInventory.cpp`
  each mix schema/ordering/resolution/spec construction/driver assembly
  responsibilities. `OperatorInventory` is deliberately legacy, but its
  `sectorSpecFromInventory` path is still the current bridge.
- **Fixed layout assumptions.** L=0 reference + five L=2 channels, A=5/A=6
  cluster component slicing, selected-component paths, fixed dense block
  shapes and 2×2-style partial-wave assumptions are baked into drivers and
  kernels.
- **Implicit symmetry assumptions.** The symmetry/conservation contract we
  just documented is still prospective; today solvers assume the force
  contribution is diagonal in the selected sector/component rather than
  querying declared operator character.
- **CLI coupling.** `Gausscode.cpp` still has direct system/mode dispatch
  and legacy inventory handling; a clean F3/F4 layer would move this into
  typed capability validation.
- **Performance sensitivity.** The Gaussian kernel, dense assembly, metric
  canonicalization and CG perturbation engine are tuned and benchmarked.
  A naive virtual/registry layer could add overhead, so the adapter should
  stay value-oriented/zero-cost where possible.

### Refactoring prospect by slice

| slice | prospect | main risk |
|---|---|---|
| F3 adapter: `ResolvedForceSet` + `QuantumContext` → `PerturbativeSectorSpec` | **High value, low-to-moderate risk** | keeping cgv1 oracle parity without importing `OperatorInventory` internals |
| Extract system/capability descriptors from `SystemContext`/`CapabilityValidation` | **Good next step** | removing ad hoc `particles == 5/6` branches without changing behavior |
| Wrap current kernels/operator assembly behind `RawKernelEvaluator`/`BlockOperator` | **Feasible, incremental** | preserving matrix layout, basis hashes, source caching and OpenMP behavior |
| Unify dense/SVM and perturbation operator assembly | **Moderate-to-high effort** | two different retained-space conventions, radii, tensor channels, SVM objective paths |
| Replace fixed A-dependent cluster/tensor layouts with generic blocks | **High effort/risk** | A=5/6 selected component, L=0↔L=2 coupling, dense/perturbative parity and exact numeric rows |
| Full `PrimitiveSpace` / `SymmetryAdapter` / O(d)/O(3d) / `OperatorTensorSpec` | **Research/spike territory** | only justified by A=7/8 or symmetry-adapted production needs; belongs to O25 |

### Recommended staged path

If this is pursued later, I would do it in this order:

1. **Keep cgv1 as oracle; build F3 first.** The clean `ResolvedForceSet` +
   capability contract is the front end. The adapter maps to the existing
   `PerturbativeSectorSpec` and compares against cgv1.
2. **Introduce typed descriptors at the boundary**, not inside kernels:
   `SystemSpec`, `OperatorContribution`, `OperatorCharacter`,
   `QuantumContext`, `BackendCapabilities`. Remove ad hoc system/mode
   branches from CLI and driver dispatch gradually.
3. **Add explicit adapters around existing kernels** using the existing
   `Blocks`/`PrimitiveApply`/`SourceTerm`/`MetricMap` conventions. Do not
   rewrite `GaussianKernel.cpp` or the operator formulas.
4. **Spike one slice end-to-end** — for example the Set 0/1/2 perturbation
   path on A=2 or A=3/4 — verify golden-row parity, basis hashes, radii and
   performance. Only then extend to A=5/6 cluster/SD.
5. **Defer generic backend registries and Wigner–Eckart machinery** until
   a second backend or a concrete symmetry/A=7/8 spike justifies them.

### Verdict

- **Worth doing incrementally?** Yes, especially if cgv2 is going to be
  promoted beyond F3 or if new systems/force families are planned. The F3
  adapter/capability boundary is already the right first seam.
- **Worth doing as a big-bang fdv2-style rewrite?** No. The fixed-layout
  numerical core and the extensive oracle rows make that a high-risk
  redesign with limited near-term payoff.
- **What to avoid:** rebuilding kernels behind generic abstractions before
  a concrete need; maintaining two complete driver stacks indefinitely;
  introducing a registry/virtual layer that degrades the tuned dense/CG
  paths; and reorganizing everything at once without a spike charter and
  oracle parity gates.

So the prospect is **moderate and positive for a thin, layered refactor
around the existing numerical core; poor for a full replacement of the
cgv1 engine architecture**.

## Full audit report

### Audit of the fdv2-style refactoring assessment

The overall verdict — incremental refactor good, wholesale rewrite bad —
stands. But several claims were too strong or under-specified.

### Claims that need correction

| claim in the assessment | verdict | correction |
|---|---|---|
| “Over a hundred explicit `particles == 5/6` conditional references” | **Overstated** | The actual count of explicit `particles == 5/6` lines in `PerturbativeSector.cpp`, `Solver.cpp`, and `Gausscode.cpp` is **42**, not >100. The earlier count included `orbitalL`, `clusterChannel`, and `clusterComponent` mentions, which are often legitimate data fields, not branches. Still nontrivial, but not as dramatic. |
| “cgv2 already implements the fdv2 declarative front end” | **Overstated** | cgv2 has F1 schema/resolution and F2 capability validation only. It does **not** yet have a materialized `OperatorContribution` list, a resolved model, or the F3 adapter. Better wording: it has the **first slice** of that front end. |
| “F3 adapter is low-to-moderate risk” | **Too optimistic** | Basic F3 parity for existing Set 0/1/2 paths is **moderate** risk; the symmetry/M_T/observable extension is **high** risk and partly blocked by the cgv1 backend. The mapping is not trivial: `ResolvedForceSet` excludes run configuration, while `PerturbativeSectorSpec` mixes bases, trap, tolerance, `twoS/twoT`, orbital/component/channel, force, tables, operator groups and solver options. |
| “Two parallel assembly worlds” | **Broadly right, but imprecise** | Dense/SVM and perturbation paths have separate orchestration/spec/retained-space construction, but they share several kernels and modules (`ExplicitSpin`, `ExplicitMomentum`, `ExplicitTensor`, `ClusterSpin`, `MetricMap`, `Perturbation`). The refactor is about assembly/orchestration, not rewriting the operator formulas. |
| “Kernel/operator formulas need not be rewritten” | **Mostly right, not guaranteed** | The first phases should not touch the kernels. But some fixed layouts (cluster component-major blocks, L=0/L=2 block conventions) live partly in assembly/driver code; if those layouts change, kernel interfaces may also need adjustment. Treat “no kernel rewrite” as a goal, not a proven invariant. |
| “Performance risk from virtual/registry layers” | **Unverified hypothesis** | There is no benchmark evidence in the assessment. It is a plausible risk, not a measured one. Any spike needs a performance/memory gate against the current tuned dense/CG/OpenMP paths. |
| “Extensive oracle/reference tests make refactoring plausible” | **Partly right** | The test suite is extensive numerically, but it is mostly golden-row/oracle coverage. It does not automatically protect architecture, record/CSV provenance, SVM checkpoint hashes, memory preflight, error semantics, or legacy inventory paths. Characterization tests must be added before moving code. |

### Important omissions

1. **Run-configuration ownership was glossed over.**  
   cgv2’s binding invariant is that `ResolvedForceSet` does not own system,
   basis, trap or solver configuration. F3 therefore needs an explicit
   input combining `ResolvedForceSet` + `QuantumContext` + basis/trap/run
   options. The assessment treated the adapter as a simple field mapping.

2. **The clean mapping does not exist yet.**  
   `sectorSpecFromInventory` is the current oracle bridge, but it lives in
   cgv1 `OperatorInventory` and carries legacy prescription logic. F3
   either duplicates that mapping (risk of divergence) or cgv1 must expose
   a neutral materialization seam. The better plan is to extract such a
   seam first, then let both cgv1 legacy and cgv2 adapter use it.

3. **Provenance/output compatibility was underweighted.**  
   Any refactor must preserve or explicitly version force-set records,
   ordering strings, table hashes, basis fingerprints, CSV columns (fixed
   16/47), SVM checkpoint/options hashes and record fields. Golden
   energies alone are insufficient.

4. **SVM/ResponseSVM coupling was not called out.**  
   `Svm`, `ResponseSvm` and `buildReferenceSpace` all depend on
   `PerturbativeSectorSpec`. Changing the driver/spec shape affects
   reference SVM, response SVM, checkpoint restore and basis-hash
   validation. They belong in the parity matrix.

5. **Memory and ABI constraints were missing.**  
   `Memory.cpp` encodes current assembly/layout assumptions;
   `GaussianKernel.cpp` has a legacy-facing `make_matrices` ABI; OpenMP
   sharing and buffer layouts matter. A fdv2-style wrapper layer must not
   invalidate memory preflight or the kernel ABI.

6. **Error semantics need a contract.**  
   cgv1 throws legacy exceptions; cgv2 requires structured capability
   errors distinct from schema errors. The adapter must translate and
   preserve backend failures without masking them.

7. **A=5/6 model boundaries need protection.**  
   The selected-component path is current production; all-component A=6
   is O45. A refactor must not accidentally assume O45 is done or break
   the selected-component slice. Cluster/SD is the highest-risk numerical
   area.

8. **Legacy paths should stay separate.**  
   cgv1 legacy prescriptions (`su4-study`, `ppi-inspired`, `table-driven`)
   remain oracle/reference paths. Do not force them into the clean cgv2
   schema merely to make the refactor look uniform.

### Corrected risk picture

| slice | corrected risk |
|---|---|
| F3 basic Set 0/1/2 adapter parity | **Moderate** — mapping and provenance are the hard parts |
| F3 symmetry/M_T/observable extension | **High** — partly blocked by missing cgv1 backend support |
| Extract neutral materialization seam from `sectorSpecFromInventory` | **Moderate**, but high leverage |
| Typed system/capability descriptors | **Moderate**, after the materialization seam exists |
| Dense/SVM/PT assembly unification | **High** — separate retained-space and SVM conventions |
| Generic `PrimitiveSpace`/`SymmetryAdapter`/`OperatorTensorSpec` | **Spike/research**, tied to O25 and a second backend |

### Revised recommendation

The assessment’s conclusion is right, but the first step should be sharper:

1. **Do not start with generic descriptors.** Start by extracting a neutral
   cgv1 materialization seam from `sectorSpecFromInventory`/
   `PerturbativeSectorSpec`, with characterization tests for existing
   Set 0/1/2 rows, records, table hashes and basis fingerprints.
2. **Build F3 on that seam**, not by duplicating mapping logic in cgv2.
3. **Add a spike charter** for one slice: A=2 Set 0/1/2 perturbation first;
   A=3/4 explicit next; A=5/6 cluster/SD last. Acceptance must include
   golden rows, records/provenance, memory preflight, error behavior,
   SVM/checkpoint compatibility and performance.
4. **Only then** introduce typed `SystemSpec`/`OperatorContribution`/
   capability descriptors, and only where they remove real branches.
5. **Keep generic fdv2-style registries, `PrimitiveSpace`,
   `SymmetryAdapter` and Wigner–Eckart machinery as candidates** until a
   second backend or the O25 spike demonstrates the seam.

So: the prospect remains positive for a **thin adapter/materialization
refactor**, but the earlier assessment understated the F3 mapping/
provenance risk and overstated both the existing cgv2 completeness and the
branch-count evidence.
