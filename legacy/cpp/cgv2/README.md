# cgv2: clean Set 0/1/2 force-set core (archived)

Experimental CG-v2 tree implementing the compact tiered plan in
[`legacy/docs/cgv2.md`](../../docs/cgv2.md). This subtree is retained as
frozen provenance and is not built by the default project. The directory
and namespace are
`cgv2`; the numerical/operator backend remains the existing cgv1
`gausscode` core, while this layer owns the clean Set 0/1/2 schema and
has no cgv1 legacy `prescription`, `FittedShift`, PPI, table-driven
Stage B, or W2 code.

Current stages (F1-F5, plus R179/R190 thin CLI):

- `inc/cgv2/ForceSet.h`, `src/ForceSet.cpp` (F1)
  - canonical Set 0/1/2 data model (`PairStrength`, `ManyBodyTerm`,
    `ContactTerm`, `TableTerm`, `ResolvedForceSet`)
  - force-set-only inventory parser (`gausscode operator inventory v1`
    with `force_set`, `parameter_set`, `h0_model`)
  - `vc`/`vsigma` -> singlet/triplet conversion at the parser boundary
  - `1S0`/`3S1`-only `DerivativeContact` schema validation
  - strict term rules (R183): `NNCommon` only Set 0/1 H0, H0
    `SeparablePair` only Set 2, `channel=` only on `DerivativeContact`,
    explicit `strength=` required on `NNCommon`/`DerivativeContact`/
    `Scalar3NF`/`Model4NF` (no silent 1.0 default); contact tables must
    carry the contact's channel block (R184)
  - R199: H0 pair scattering targets (`a_fm`/`re_fm` common for
    `NNCommon`, per-channel `singlet_*`/`triplet_*` `{a,re,range}_fm`
    for Set-2 H0; exactly two of `{a, r_e, R}` per channel, attractive
    branch only, `a = 0` rejected, resolved with the run `PhysConst`) and independent
    singlet/triplet ranges for Set-2 H0; W1 targets rejected;
    `pair_targets`/`pair_observables` provenance (R201: `pair_observables`
    is always emitted for the resolved H0 pair, strengths or targets; job
    target overrides replace the inventory H0 pair entirely); R202 adds
    native default H0 pair targets (`defaultH0PairTargets`/
    `pairDefaultTargetsRecord`: Nijmegen PWA values, SU(4) average for
    Sets 0/1, per-channel for Set 2); core resolver in
    `cpp/inc/gausscode/SeparableScattering.h`
  - schema validation, CLI/job override semantics (`--term`,
    `--term-w1`, W1 disable flags, `--nn-table-w1`)
  - canonical ordering, pair-record and table-manifest helpers
- `inc/cgv2/Capabilities.h`, `src/Capabilities.cpp` (F2)
  - `SystemContext` and per-system/mode capability validation
  - A=2..6 mode rules (A=3/4 reference L=0,1,2; L>0 central S-wave
    Set-1 tables only), required `1S0`/`3S1` contacts, A=2 many-body
    rejection and Set-1 W1 table block capability matrix
  - `OperatorCharacter` table parity derived from present block orbital
    labels; `forceSetCharacter` combines even/odd parity to `Mixed`;
    `checkStateExportCapability` (the current cgv1 descriptor advertises
    `supportsStateExport = true` for the Stage A single-reference-block
    perturbative export, R182); `tableProvenance` for the row/record
    pieces/fingerprint/coverage fields (R181)
- `inc/cgv2/SectorAdapter.h`, `src/SectorAdapter.cpp` (F3)
  - `ResolvedForceSet` + `QuantumContext` -> `gausscode::PerturbativeSectorSpec`
    through the neutral `gausscode::ForceSetMaterialize` seam
  - `OperatorCharacter`/`ObservableCharacter`, structured
    `CapabilityResult`, conservative `BackendCapabilities` rejection
    (including table-contaminated base configurations), and the R178
    `supportsExplicitMT = true` / `twoMT` pass-through for A=3/4
    explicit Stage A runs (R184: the adapter is authoritative over a
    preseeded `base.twoMT`)
  - oracle parity against the cgv1 force-set path (A=2, A=3, A=5/6
    selected-component and SD smoke)
- `inc/cgv2/StateExport.h`, `src/StateExport.cpp` (F4/O51)
  - coefficient-level retained-state export (v2, v3 when combined basis
    blocks or psi1 fields are used) with complete `MetricMap` fields,
    basis fingerprint, basis/context metadata, convention tokens,
    normalized-`z`/`c = C z`, map spectrum/scale, system/channel,
    index/residual, S-L/parity and basis-hash validation, deterministic
    SHA-256 pointer for records, and a strict reader
    (`parseStateExportText`/`readStateFile`, v2/v3 round-trip; R174);
    A=3/4 explicit-sector states can be retrieved via the optional
    `solveExplicitSector` retained-state pointer (R174); v3 adds
    combined cluster L=0/L=2 and `alpha-core` basis blocks with
    `combinedBasisConvention` plus Stage A single-reference-block
    perturbative reference/`psi1` export via
    `perturbativeReferenceExport` (R175; R176 rejects coupled Stage B
    references, adds the `orbitalL`/parity parameter and notes the
    single-`MetricMap` multi-block limitation; O51 remains open for
    multi-block/Stage B export, explicit ordering tokens and the
    coordinate-space evaluator)
- `tests/TestCgv2ForceSet.cpp` covers committed `examples/force-sets/`
  parsing, canonical records, overrides and schema rejections.
- `tests/TestCgv2Capabilities.cpp` covers valid modes, capability
  rejections and Set-1 W1 table block rules.
- `tests/TestCgv2Adapter.cpp` covers the inquiry contract and adapter
  oracle parity.
- `tests/TestCgv2StateExport.cpp` covers the O51 state export format,
  complete map/basis metadata, convention/structural/physical validation,
  A=3 twoMT, A=5/6 metadata, strict basis directions, quoted record paths
  and hash.
- `tests/TestCgv2GoldenRows.cpp` freezes 18 Set 0/1/2 rows on the
  committed `examples/force-sets` toy bases through the F3/F4 adapter path
  (F5 promotion/oracle decision: cgv2 library front end canonical for
  Set 0/1/2; cgv1 remains the numerical oracle/backend; the thin R179
  CLI is the user-facing cgv2 front end).
- `../cpp/app/GausscodeCgv2.cpp` (R179; moved to `cpp/app` in R233) provides the thin `gausscode-cgv2`
  CLI: `capabilities --inventory FILE [options]` (ordering, pair
  records, operator character, context, capability result) and
  `run --inventory FILE --basis FILE [options]` (Stage A Set 0/1/2
  rows as 47-column CSV/table, optional record and `--state FILE`
  reference/psi1 export with record pointer/hash, R180). R181 adds
  full-row parity with the cgv1 force-set CLI (including Set-1 table
  provenance columns), the compact record `ordering` value with
  `traps`/`sector`/`overlap_tolerance`/`physconst`/`code_version`/
  `code_commit`/table fields, stdout CSV checks and the option
  restrictions (A=5/6 reject `--sector`, `run` rejects `--two-t`, A=2..4
  reject `--orbital-l`/cluster channels, capabilities defaults `--two-t`
  to the A=3/4 ground-state value; A=3/4 take reference L from
  `--sector`/fixture sector, with L=0,1,2 supported); R214 adds native
  A=3/4 explicit L=1 or L=2 central force-set support (separable
  central+spin-spin pair, `1S0`/`3S1` contacts, 3NF/4NF, S-wave Set-1
  tables; L'=L response only, nonzero reference-basis directions,
  primary/`l1Basis`/`l2Basis` selection, state export); L'≠L
  tensor/pair-wave response is parked in O57. R189 adds `--stop-at H0|W1|W2`
  (record `stop_at=`, default `W2`) and writes a v2 reference-only state
  for `H0` (`--state`); R190 adds `job FILE [key=value ...]
  [--format csv|table|wide] [--check]` (cgv1-style job files: shared keys
  plus cgv2-only `particles`/`orbital_l`/`channel`/`component`/`state`,
  strict unknown-key rejection, record `job=`, and `--check` running the
  full run validation through the adapter without solving or writing);
  R199 adds the `pair_h0_*_fm` target overrides, `pair_targets`/
  `pair_observables` capability lines and the `pair_targets=` record
  token; R201 always prints `pair_observables:`/`pair_observables=` for
  the resolved H0 pair (both strengths and targets) and tests the
  override-replacement and partial-target rejection contract; R202 adds
  `defaults --force-set 0|1|2` (default target job keys, no inventory or
  basis needed) and the `pair_default_targets:` capabilities line. The
  cgv1 `gausscode` CLI and its force-set path are unchanged
  (legacy cgv1 inventories keep a single `range_fm` per `SeparablePair`).
- `tests/TestCgv2Cli.cpp` covers the CLI capabilities/run/job paths,
  golden rows, record/table output, `--two-mt`, `--stop-at H0|W1|W2`,
  `--trap`, `--term-w1`, `--state` export (A=3 twoMT and A=5 cluster
  round-trips, record pointer/hash, highest-weight labels, H0-stop v2
  reference state, A=2 rejection), full-row parity with the cgv1 CLI for
  Sets 0/1/2 across A=2..6, committed-job parity for all 15
  `examples/force-sets/setN/*.job` files (A=5/6 jobs carry
  `component = 0` and run directly with cgv2), `--check` adapter
  preflight and key/flag equivalence, and the
  option/key rejection contract (R181/R182/R189/R190); R236 adds the
  compact vertical `--format table` summary and `--format wide` grid
  coverage; R238 adds named `sector` syntax (legacy positional still
  accepted); R243/R244/R245 check committed realistic A=2 L=0, A=3 and
  A=4 L=0/L=1/L=2 examples and their 160/320/640 bases; R199 adds
  scattering-target inventory/job/flag tests and independent-range
  Set-2 runs; R214 adds A=3/4 L=1 or L=2 capabilities/run/job/state tests,
  Set-1 S-wave L>0 coverage, zero-direction rejection and L=3 rejection.
- `tests/TestCgv2Invariants.cpp` checks oracle-free invariants through
  the adapter: reference/response identities, `C^T N C = I`, perturbation
  arithmetic, W1 scaling linearity, SU(4) degeneracy/sensitivity,
  many-body kernel PSD, exact single-shape trap limit and export
  consistency (R177), A=3/4 `M_T` legacy parity, charge symmetry and
  twoMT export context (R178), direct `|T,M_T>` evaluations without
  the highest-weight combination (R182) and H0/W1/W2 stop levels
  (R189).

The scalar separable 3NF/4NF forms are implemented in cgv1; F1 only
parses the corresponding `Scalar3NF`/`Model4NF` inventory entries. F2
validates system/mode capability without operator assembly. F3 maps
the resolved force set to the cgv1 perturbation spec and compares
against the cgv1 oracle.

The symmetry/conservation capability inquiry contract is folded into
F3/O48 and O50: `OperatorCharacter` derived from pair, many-body,
contact and table force contributions and table block metadata; a
`QuantumContext` extending `SystemContext` with explicit `twoMT` and
required `clusterComponent`; conservative `BackendCapabilities` with
structured `CapabilityResult` rejection; and minimal proton/neutron
observable character. Generic coupling/Wigner-Eckart machinery is
deferred; see [`legacy/docs/cgv2.md`](../../docs/cgv2.md) and O48/O50 in
[`docs/open-items.md`](../../../docs/open-items.md).

Open item O51 covers coefficient-level wavefunction export: separate
state file plus record pointer/hash for retained coefficients, complete
map fields, basis fingerprint, energy/residuals and full
basis/sector/component metadata with convention tokens and no CSV column
changes. Validation checks normalized `z`, `c = C z`, map/spectrum/scale
invariants, system/channel lines, index/residuals, S-L/parity labels and
the basis hash; the convention tokens name the conventions rather than
encoding permutation weights or spin-isospin component ordering.
R174 adds the v2 reader round-trip and A=3/4 explicit-sector state
retrieval (cgv1 pointer); R175 adds state file v3 (combined cluster
L=0/L=2 and alpha-core basis blocks, perturbative `psi1` fields and
`perturbativeReferenceExport`); R176 restricts the perturbative export
to single reference-block Stage A systems and adds the `orbitalL`
parameter; R180 wires the thin CLI `--state`; R182 flips
`supportsStateExport` to true for the Stage A single-reference-block
path (the CLI gates `--state` on `checkStateExportCapability`), slices
`psi1` to the reference block (`psi1Dimension` equals the exported map
rank), documents the convention-token vocabulary and that A=3/4
coefficients stay in the highest-weight space while `twoMT` is the
observable projection; multi-block/Stage B maps, explicit ordering
metadata and coordinate-space evaluation remain open follow-ups.

## Build and run

```bash
cmake -S . -B build
cmake --build build --target gausscode-cgv2 TestCgv2ForceSet TestCgv2Capabilities TestCgv2Adapter TestCgv2StateExport TestCgv2GoldenRows TestCgv2Invariants TestCgv2Cli
ctest --test-dir build -R 'TestCgv2(Capabilities|ForceSet|Adapter|StateExport|GoldenRows|Invariants|Cli)' --output-on-failure
./build/cgv2/gausscode-cgv2 capabilities --inventory examples/force-sets/set0/set0.inv --particles 3 --two-t 1
./build/cgv2/gausscode-cgv2 run --inventory examples/force-sets/set0/set0.inv --basis examples/force-sets/toy-bases/triton.txt
```
