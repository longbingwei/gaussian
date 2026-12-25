# A=6 all-component perturbation design note (O45)

Status: design note for review (R169); implementation not started.
Register item: O45. Related: `archive/force-set-refactor-plan.md` sec. G
(component policy) and O44.

## Purpose

Extend the A=5,6 cluster perturbation driver from one selected internal
component to all components of `clusterInternalStates(6)` (six
components; A=5 has four) while retaining the selected-component path,
and expose the result through the CLI, run record and CSV. The dense
cluster H0 solves already use all components; the perturbative driver
currently supports one component per run and rejects cross-component
W1 sources.

## Current driver audit

- `PerturbativeSectorSpec::clusterComponent` (0..3 for A=5, 0..5 for
  A=6) selects one internal component for the A=5,6 cluster perturbative
  path. The CLI hardcodes `spec.clusterComponent = 0` in the
  perturbative branch (`cpp/app/Gausscode.cpp`); there is no cgv1
  `--cluster-component` option or job key (cgv2 has `clusterComponent`
  in `QuantumContext`, R157).
- `buildPerturbativeSystem` builds full `Nfull x Nfull` primitive
  matrices with `Nfull = nint * n` (`nint = clusterInternalStates(A)`
  size): `buildClusterSpinMatrices`, trap/kinetic/central/spin terms,
  `buildClusterManyBodyPotential`, `buildClusterSeparablePairPotential`
  and `buildClusterPairWavePotential`. `sliceComponent` rejects any
  off-diagonal internal-component block above `1e-9 * max(1, scale)`
  and extracts the `n x n` block for `clusterComponent`; the selected
  reference states are labeled `A=<A> cluster L=<L> c=<comp>`.
- W1 sources are component-aware in the same way:
  `clusterSeparablePairComponentMatrix` validates and extracts the
  diagonal component block (explicit "mixes internal cluster
  components" error); table, contact, many-body and separable-pair
  groups go through per-component slicing.
- `buildClusterStageBSystem` (coupled L=0/L=2 Stage B) uses
  `clusterComponent` for the L=0 reference block and the component W1
  source blocks; the retained quadratic L=2 response block is shared
  and not component-selected.
- `TestCluster` sections run component 0 (`pt`, `pt_stageb6`, ...);
  `TestSet0/1/2A5A6` additionally exercise individual non-zero
  components (for example components 3 and 5, per-component loops and
  out-of-range rejection), so selected-component correctness for single
  components is already covered separately from the full-H0 cross-check.
- The dense H0 path (`clusterSpinProblem` via `solveNalpha`/`solveA6`)
  assembles the full `nint * n` cluster space and diagonalizes it, so
  all components are already included there.
- `PerturbativeRow::channel` for cluster runs is `A=6 cluster L=0` or
  `A=6 cluster SD` (no component identity); `row.index` is 0 for all
  perturbative rows; the run record has no cluster-component field.
- `TestCluster` section `pt` already compares the selected-component
  E0 with the lowest eigenvalue of the full `nint * n` H0 (2-shape
  anisotropic A=5/A=6 basis); `pt_stageb6` covers Stage B component 0.

## Components and degeneracy

`clusterInternalStates(6)` returns six orthonormal components built
from `valencePairs()`:

| components | (S,T) | magnetic labels |
|---|---|---|
| 0,1,2 | (1,0) | M_S = +1,0,-1 (M_T = 0) |
| 3,4,5 | (0,1) | M_T = +1,0,-1 (M_S = 0) |

`clusterInternalStates(5)` returns four components, all (S,T) =
(1/2,1/2) with the four (M_S,M_T) signs.

All operators accepted by the component-diagonal path (kinetic,
central, spin-spin, scalar many-body, trap rho, 1S0/3S1 separable and
pair-wave tables) are spin-isospin scalars and therefore block diagonal
in the internal components; `Cluster.h` notes that all components of an
SU(4) irrep give the same permutation overlap, so within a (S,T)
multiplet the spatial matrices are identical:

- SU(4)-symmetric H0 (Set 0 separable or spin-independent central): one
  six-fold degenerate H0 multiplet (four-fold at A=5).
- spin-spin H0 (Set 2 or spin-local `spinMev != 0`) and/or 1S0/3S1
  table H0: two three-fold multiplets at A=6, one four-fold multiplet
  at A=5.
- Within-multiplet splitting of H0 or W1 must stay at numerical-noise
  level (a symmetry check, not a silent assumption); between-multiplet
  splitting is physical.

## Design options

### Option A (recommended): component loop over shared full matrices

Add an all-component entry point in `PerturbativeSector` (for example
`std::vector<ComponentLevel> perturbClusterAllComponents(const
PerturbativeSectorSpec &spec)` with a small result type carrying
`component`, `twoS`, `twoT`, `PerturbativeLevel`, and a per-multiplet
summary). Semantics:

1. Build the full primitive matrices once (the expensive
   `Nfull x Nfull` construction), then apply the existing
   `sliceComponent`/validation and per-component canonicalization and
   solve to each component. Do not call `perturbSector` six times with
   repeated full builds.
2. Keep the selected-component path unchanged for
   `clusterComponent >= 0`; add an "all" sentinel (for example
   `clusterComponent = -1`) or a separate API overload.
3. Reject cross-component matrix blocks with the existing capability
   error ("mixes internal cluster components; component-diagonal ...
   required"); Option A covers component-diagonal H0/W1 only.
4. Group components by `(twoS, twoT)` into multiplets, report the
   multiplet mean and spread for E0/E1/E2 and radii, and flag or fail
   when the spread exceeds the chosen tolerance.

Why this is exact for the operators in scope: when H0 and W1 are block
diagonal in the components, the full space is a direct sum of component
problems. Each component reference is an eigenstate of the full H0.
Within a degenerate H0 multiplet, the first-order effective Hamiltonian
`P W1 P` is diagonal in the component basis (W1 has no cross-component
blocks) with diagonal entries E1(comp); the second-order effective
operator `-P W1 Q (Q H0 Q - E0)^-1 Q W1 P` is also component diagonal
and equal across a symmetry multiplet. The per-component non-degenerate
perturbative solve therefore gives the correct first-order eigenvalues
and second-order energies, including when H0 is SU(4) degenerate and
W1 splits the multiplets. Cost: one full-matrix build plus `nint`
small `n x n` solves instead of `nint` full builds.

Limitations: cross-component W1 (rank-2/tensor pair operators, mixing
tables or H0 mixing) cannot be handled; the driver must reject them
explicitly and point to Option B. Stage B (`iterateTensor`) loops in
the same way (the L=0 reference and component sources depend on
`comp`, the quadratic L=2 block is shared), but costs about six times
one Stage B run; A=6 Stage B is ~52 s in serial isolation, so CLI
all-component Stage B is minutes per trap. Restrict the first all-
component CLI cut to the L=0/S/P Stage A paths and decide Stage B
separately (open decision D2).

### Option B: full component-space degenerate driver (deferred)

Use only when cross-component W1/H0 exists (for example a cluster
tensor/rank-2 W1 operator). It would diagonalize the full `nint * n`
H0, detect the degenerate model space `P` within a gap window, build
and diagonalize the effective Hamiltonian `P W1 P` for first-order
eigenstates (fixing the degenerate-basis convention), and compute
second order through a Löwdin/des Cloizeaux resolvent on `Q = 1 - P`
with consistent radii insertions and response-SVM space. This is a new
numerical method with its own tests (finite-difference check against
full `H0 + lambda W1 + lambda^2 W2` diagonalization), CLI/record
output and degenerate-basis documentation. None of the Set 0/1/2
component-diagonal forces need it; keep it registered as a follow-up
triggered by a concrete cross-component operator.

## Validation plan (Option A)

New small `TestCluster` section (working name `pt_all6`, 2-shape
anisotropic basis, L=0 Stage A; budget below 40 s):

1. Full-spectrum cross-check: every component E0 is an eigenvalue of
   the independent full `nint * n` H0 diagonalization (same pattern as
   the existing `pt` section).
2. Within-multiplet symmetry: spread of E0/E1/E2 and radii across the
   three (1,0) and three (0,1) components is at tolerance level; check
   both a spin-spin force with two split multiplets and an SU(4)-limit
   force where all six levels coincide.
3. Per-component W1 sources: separable-pair, table, many-body and
   contact sources match the selected-component `perturbSector` result
   for every component (component 0 matches existing regression rows).
4. A=5 all-component (four components) matches the same checks.
5. Cross-component rejection: a synthetic non-diagonal source/matrix is
   rejected with the capability error (reuse the existing rejection
   test pattern where possible).
6. CLI round-trip: `--cluster-component all` emits the expected rows
   and record fields; the default (`0`) output stays byte-identical to
   the current single-component output.

Avoid growing the 12-job long poles (`TestPerturbativeLevels`,
`TestSvmClusterStageB`, `TestClusterPtStageB6`, `TestCli`); put new
unit coverage in the small `pt_all6` section and fast CLI binaries.

## CLI, record and CSV design

- cgv1 CLI: add `--cluster-component N|all` and job key
  `cluster_component` for A=5,6 cluster perturbative runs; default `0`
  preserves current output. Reject the option on A=2..4 or non-cluster
  paths and reject out-of-range values. cgv2 keeps its own
  `QuantumContext::clusterComponent` (O50) and is not changed.
- Row identity for `all` (decision D1): prefer encoding the component
  in the existing `channel` string (for example
  `A=6 cluster L=0 [c=3]`) so the 16/47-column CSV schema and header
  stay unchanged; a new CSV column would break the column contract and
  every header-pinned test and should only be chosen if consumers need
  a machine-readable integer column.
- Run record: write `cluster_component=all` and a compact multiplet
  summary (members, E0/E1/E2 spread) only when all-component mode is
  requested so single-component records stay byte-identical; keep
  per-row CSV columns unchanged.
- `--pt-report`: add the component/multiplet summary.
- Response SVM and `--response-candidates` run per component through
  the existing path; record status arrays order by trap then component
  and document the cost multiplication.
- Update `docs/forces.md` (capability map), `docs/manual.md` (CLI
  parameters), `docs/testing.md` and the register in the same split.
- Ordering: traps outer, components inner (0..nint-1); pin in tests.

## Staging

1. API: all-component result/API, shared full-matrix build refactor,
   multiplet summary, unit tests in `TestCluster` (`pt_all6`), full-H0
   spectrum and symmetry checks. No CLI change yet.
2. CLI/record/CSV/report: `--cluster-component N|all`, job key,
   record fields, report summary, fast CLI tests, `forces.md` and
   `manual.md` updates. Keep default output byte-identical.
3. Response-SVM all-component and (if D2 approves) Stage B loop with
   measured cost; otherwise reject `all` with `--channel SD` / Stage B
   and document it.
4. Docs and audit: worklog, O45 status, design-note update if the
   implementation deviates.

## Open decisions for review

- **D1 CSV identity:** component in the `channel` string (recommended,
  keeps the 47-column contract) vs a new integer CSV column.
- **D2 Stage B/SD scope:** enable `--cluster-component all` for Stage B
  in the first cut (cost ~6x) or restrict all-component mode to Stage A
  L=0/S/P and keep SD selected-component initially (recommended:
  restrict first, add Stage B after a timing check).
- **D3 multiplet spread policy:** report only vs hard error above a
  tolerance (recommended: error above, for example, `1e-9` relative,
  with the tolerance documented and tested).
- **D4 A=5 scope:** include the four A=5 components in the same API
  and CLI option (recommended: yes; trivial extension that exercises
  the loop).
- **D5 cross-component W1:** defer Option B until a concrete
  cross-component operator exists; reject such sources in both the
  selected and all-component paths until then.

## Risks

- Duplicate full-matrix builds would make the loop six times slower;
  the shared-build refactor is required, not optional.
- Non-scalar future W1 sources could split a multiplet; the spread
  check must catch that rather than assuming equality.
- CLI all-component response-SVM runs multiply cost by the component
  count; document and keep test fixtures small.
- New tests must stay out of the already long CTest entries so the
  ~2 min default-suite target does not regress.
