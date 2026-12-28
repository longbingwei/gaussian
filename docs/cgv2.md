# CG-v2 clean force-set plan

R292 status note: the cgv2 force-set library, `gausscode-cgv2`, its tests
and the legacy force-set/CLI driver code moved behind the opt-in
`-DGAUSSCODE_BUILD_LEGACY_CLI=ON` build. The default build contains only
the Set-0 core two-runner (`gausscode`, `gausscode-expert`) and its core
physics tests; this plan remains the cgv2 design/spec record and deletion
of the legacy layer remains O66.

Status: compact tiered design plan. The Set 0/1/2 physics contract,
schema/provenance rules and binding invariants are binding; candidate
architecture interfaces and future goals are hypotheses until tested by a
second implementation or a spike charter. The F1 `legacy/cpp/cgv2/` force-set core,
F2 capability validation, F3 adapter/capability parity, F4 library
quantum/state features and F5 golden-row freeze are committed. The
promotion decision keeps the cgv2 library front end canonical for Set
0/1/2 while cgv1 remains the numerical oracle/backend. The
symmetry/conservation capability inquiry contract is folded into
O48/O50 (see "Symmetry and conservation inquiry"). The directory and C++
namespace for the trial implementation are `cgv2`. This plan distills the
declarative Set 0/1/2 force-set model from the cgv1 implementation and
makes the physics explicit before implementation details are fixed. Open
items and their status are tracked in [`open-items.md`](open-items.md)
(cgv2 items carry the `cgv2` prefix).

Terminology: **cgv1** is the current native C++ implementation in
`cpp/` and the `gausscode` CLI; **cgv2** is this experimental force-set
layer in `legacy/cpp/cgv2/`; **legacy** means the frozen Python reference under
`legacy/`. "cgv1 legacy modes" refers to older cgv1 prescriptions and
paths retained as oracle/reference paths.

## Planning guideline

Write the physics specification before the code design. State every
operator family, channel, placement, per-system capability and boundary
with the cgv1 code explicitly; do not rely on shorthand such as
"complete applicable contacts" without listing the channels.

Implementation details may be deferred while the plan is carried out.
The plan fixes the physics contract, schema semantics, provenance
requirements and acceptance tests. Module names, internal data
structures, parser helpers, storage layout, adapter internals and test
target names can be chosen during implementation as long as they preserve
the contract below.

Candidate architecture becomes binding only when a second concrete
implementation or a measured spike demonstrates the seam. Speculative
future-goal interfaces are recorded as candidates, not normative
contracts.

Documentation should move with the code it describes. Do not commit a
documentation-only batch (one with no code change) unless the user
explicitly asks for a documentation commit; documentation edits
accompanying a code/feature change commit with that split, and advance
documentation edits may be carried into the next code-related commit.

## Scope and boundary

`cgv2` is a clean declarative layer for the predefined force sets
**Set 0, Set 1 and Set 2**. It owns:

- the Set 0/1/2 physics contract and canonical resolved data;
- the force-set-only inventory reader and canonicalization;
- schema validation, per-system capability validation and provenance;
- a thin adapter to the existing `gausscode::PerturbativeSectorSpec`
  operator/perturbation layer.

The following are **outside** Set 0/1/2 and outside `cgv2`:

- cgv1 legacy `prescription = su4-study|ppi-inspired|table-driven`;
- `FittedShift`, `OPE`, `NNSinglet`/`NNTriplet`;
- table-driven Stage B / `--iterate-tensor`;
- `W2` and cumulative-table conventions;
- local spin-local `V_c + V_sigma sigma_i.sigma_j` as a Set model;
- `3P0` and `SD` **DerivativeContact** interactions.

cgv1 legacy behavior remains available in cgv1 while
`cgv2` is developed and used as an oracle. All-component A=6
perturbation remains deferred (O45); this plan covers selected-component
A=5/6 perturbation only.

Set 3, A=7/8 and symmetry-adapted O(d)/O(3d) CG are future goals outside
the current F1-F5 scope. Their candidate scope and spike conditions are
recorded below and tracked under O46 and O25 (both parked); they do not
change the set-independent Set 0/1/2 physics contract.

## Current structure and shared backend

The three code trees have distinct roles:

- `legacy/` is the frozen Python reference implementation and fixture/
  reference-row oracle. It is not linked into cgv2; it supplies fixtures,
  scripts and reference checks.
- `cpp/` is the cgv1 native C++17 implementation. Its reusable default
  library `gausscode_core` consists of `cpp/inc/gausscode/` and
  `cpp/src/` (the legacy cgv1 driver/table/inventory/force-set sources
  live in `gausscode_legacy_core` and are built only when required by the
  opt-in legacy build); the cgv1 CLI (`cpp/app/`), table exporter
  (`cpp/tools/`) and cgv1 tests (`cpp/tests/`) are separate front
  ends/tests, not part of the cgv2 link dependency.
- `legacy/cpp/cgv2/` is the declarative force-set layer.
  `cgv2_force_sets` (`legacy/cpp/cgv2/inc/cgv2/`,
  `legacy/cpp/cgv2/src/`) links against `gausscode_core` through
  `legacy/cpp/cgv2/CMakeLists.txt`; the thin `gausscode-cgv2` CLI source
  lives in `legacy/cpp/app/GausscodeCgv2.cpp` (R233; target in
  `legacy/cpp/cgv2/CMakeLists.txt`, binary still
  `build/cgv2/gausscode-cgv2`) and links the same library.

`gausscode_core` owns the numerical and operator backend: basis/fixture/
job/constants/CSV/hash/version/memory utilities; geometry, symmetry,
overlap canonicalization and the Gaussian kernel; spin-isospin, orbital,
cluster and explicit-sector operator modules; force, table and EFT
modules; dense solvers; the perturbation engine (`Perturbation`,
`PerturbativeSector`, `Taylor`, `ResponseSvm`); SVM/basis generation; and
observables.

Current cgv2 code implements F1 schema/resolution (`ForceSet`), F2
capability validation (`Capabilities`), the F3 adapter (`SectorAdapter`),
the F4/O51 coefficient-level serializer (`StateExport`) and F5 golden-row
tests. The adapter maps `ResolvedForceSet` plus `QuantumContext` to
`gausscode::PerturbativeSectorSpec` through the shared
`ForceSetMaterialize` seam and the perturbation driver without using
`OperatorInventory` internals; the cgv1 legacy prescriptions remain
oracle/reference paths. The operator character, quantum-context and
state-export capability queries remain conservative; O51 remains open
for explicit/perturbative state retrieval, combined cluster/alpha-core
basis metadata, a reader and coordinate-space evaluation.

The flow is:

```text
cgv2 inventory
  -> ResolvedForceSet
  -> capability validation
  -> F3 adapter
  -> gausscode::PerturbativeSectorSpec
  -> gausscode perturbation / dense / SVM engine
  -> rows, records and diagnostics
```

cgv2 owns no solver or basis generator; its core is library-only. R179
adds a thin `gausscode-cgv2` CLI (`legacy/cpp/app/GausscodeCgv2.cpp`) with
`capabilities` and `run` over the existing reader/adapter, per the
2026-12-22 interface decision (superseding the F4/F5 library-only
wording); R181 aligns its 47-column rows and record provenance with the
cgv1 force-set path and pins the option-validation contract (A=5/6
reject `--sector`, `run` rejects `--two-t`, A=2..4 reject `--orbital-l`
and cluster channels; A=3/4 take explicit reference `L` from
`--sector`/fixture sector, with L=0,1,2 supported and L>0 central-only);
R189 adds `--stop-at H0|W1|W2` (record
`stop_at=`) to stop at the reference, after first-order W1 or at full
second order, with `--state` writing a v2 reference-only state for
`H0` (R222 builds only the validated reference block for `H0`, skipping
W1/W2 sources and L=2 response channels); R190 adds
`job FILE [key=value ...] [--format csv|table|wide] [--check]`
(cgv1-style job files with the shared keys plus cgv2-only
`particles`/`orbital_l`/`channel`/`component`/`state`, strict
unknown-key rejection, record `job=`, and `--check` running the full
run validation through the adapter without solving or writing). R236
adds cgv2 `--format table` compact vertical summary and `--format wide`
full-width grid output (default CSV unchanged); R238 adds named sector
syntax (`sector = L=0, S=1/2, J=1/2, T=1/2, parity=+`) while keeping
the legacy positional form. R226 adds
force-set job ergonomics: `template SYSTEM [--force-set N] [--sector S]
[--out FILE]` writes a commented runnable template (force-set-only,
`--force-set` default 0), `job FILE --explain` prints resolved values,
defaults, provenance and capability without solving/writing, `job --keys
[SYSTEM]` lists the key metadata seed, and unknown-key diagnostics
suggest aliases (`trap` -> `omega0`, `stop` -> `stop_at`, `protons` ->
`two_mt`). R227 promotes the metadata seed into the shared
`gausscode_cli` `JobSchema` library while keeping the cgv2 strict key
policy separate from the cgv1 warning/provenance policy; R232 makes the
metadata the authoritative accepted-key set before any parser branch and
adds a test that every metadata key has a parser. The
conservative F3 adapter exposes only what
`gausscode_core` can guarantee and rejects unsupported quantum/symmetry
contexts (O48/O50); wavefunction output is tracked as O51.

## Notation and conventions

- \(A\) is the particle number, \(A=2,\dots,6\).
- Spin-isospin pair channels are labelled by `(S,T)`:
  - `1S0`: \((S,T)=(0,1)\), \(\sigma_{12}=\sigma_1\cdot\sigma_2=-3\);
  - `3S1`: \((S,T)=(1,0)\), \(\sigma_{12}=+1\);
  - `3P0` and `SD` are separate partial-wave/channel labels and are not
    derivative-contact channels in Set 0/1/2.
- A normalized separable Gaussian pair projector with range \(R\) is
  \(\widehat P_R = |\varphi_R\rangle\langle\varphi_R|\) with
  \(\varphi_R(r)=\left(2/(\pi R^2)\right)^{3/4}e^{-r^2/R^2}\).
- Pair strengths in Set 0/1/2 are canonical singlet/triplet strengths
  with per-channel ranges (`singletRangeFm`, `tripletRangeFm`, equal in
  the common-range case):
  - `h0Pair`: Set 0/1 common pair (single `g`, single `R`) or Set 2
    separable pair (independent `g_s`/`g_t`, common or independent
    `R_s`/`R_t`); Set-2 H0 also accepts scattering targets (R199);
  - `w1Pair`: independent W1 separable pair with a common range for
    every set.
- Central/spin-spin input is written
  \((V_c+V_\sigma \sigma_{12})P_R\) and requires a common range. If
  supplied in that form, it is converted once to canonical strengths:
  \[
    g_s = V_c - 3V_\sigma,\qquad g_t = V_c + V_\sigma .
  \]
  The same conversion is written \(C_0^s=C_s-3C_t\),
  \(C_0^t=C_s+C_t\) in the theory note. Stored values and records use
  singlet/triplet strengths, never raw `vc`/`vsigma`.
- The local spin-local force
  \((V_c+V_\sigma\sigma_{12})e^{-r_{ij}^2/R^2}\) is a separate
  cgv1 legacy/direct-dense model and is **not** the Set 2 H0 pair force.
  Set 2 H0 is a separable Gaussian projector model.
- A `DerivativeContact` term is a two-derivative momentum-space contact
  attached to its table channel:
  \(C_{2s}(p'^2+p^2)f_\Lambda(p')f_\Lambda(p)\) on `1S0` and
  \(C_{2t}(p'^2+p^2)f_\Lambda(p')f_\Lambda(p)\) on `3S1` (plus contact
  normalization conventions in `EftOperators`).
- An `NNTablePotential` W1 term is a momentum-space partial-wave table
  (`1S0`, `3S1`, `SD`, `DS`, `D3D1`, `3P0`, `scalar:<l>`, `pw:...`).
  **Table blocks are not derivative contacts**; in particular a
  `3P0`/`SD` table block permitted for Set 1 is not a `3P0`/`SD`
  `DerivativeContact`.

## Normative Set 0/1/2 physics

### Set definitions

| set | H0 pair | H0 many-body | W1 pair | W1 contacts | W1 many-body | W1 table |
|---|---|---|---|---|---|---|
| **Set 0** | one `NNCommon` SU(4)-common separable pair: equal singlet/triplet strengths \(g_s=g_t=g\), common \(R_{H0}\) | optional `Scalar3NF` and optional `Model4NF` | one independent `SeparablePair` with singlet/triplet strengths and common \(R_{W1}\) | exactly one `1S0` and one `3S1` `DerivativeContact` | required `Scalar3NF`/`Model4NF` unless removed by disable flags | none |
| **Set 1** | same operator structure as Set 0, independent explicit parameter set | same as Set 0 | same as Set 0, independent parameters | same as Set 0 | same as Set 0 | exactly one incremental `NNTablePotential` W1 table, no H0 table |
| **Set 2** | one `SeparablePair` with independent singlet/triplet strengths and common or independent \(R_{H0}\) | optional `Scalar3NF` and optional `Model4NF` | independent `SeparablePair` with common \(R_{W1}\) | exactly one `1S0` and one `3S1` `DerivativeContact` | required `Scalar3NF`/`Model4NF` unless removed by disable flags | none |

All sets share the same pair/contact/many-body placement contract;
neither H0 nor W1 inherits values silently from another set or placement.

### Pair terms

- Set 0/1 H0 `NNCommon`: one term with a single strength/range. In pair
  channel form:
  \[
    V_{H0}^{(0/1)} = g\,\widehat P_{R_{H0}}
    \quad\text{(equal }g_s=g_t=g\text{)}.
  \]
  It recovers the SU(4)-common separable pair force on the SU(4)-singlet
  band.
- Set 2 H0 `SeparablePair`:
  \[
    V_{H0}^{(2)} = g_s \widehat P_{R_s}P^{0,1}
                  + g_t \widehat P_{R_t}P^{1,0}.
  \]
  \(g_s\) and \(g_t\) are independent; the ranges are common by default
  and may be independent (`singlet_range_fm`/`triplet_range_fm`).
- H0 pair scattering targets (R199): `NNCommon` accepts a common
  `a_fm` and/or `re_fm` with optional `range_fm`; Set-2 H0
  `SeparablePair` accepts per-channel `singlet_*`/`triplet_*`
  `{a,re,range}_fm`, with exactly two of `{a, r_e, R}` per channel
  (attractive branch only; repulsive-only and `a = 0` targets are
  rejected). They resolve at the reader boundary
  with \(K=(\hbar c)^2/m_N\) from the run `PhysConst`, using
  `gausscode::resolveSeparableTargets` (`SeparableScattering.h`); the
  recorded `pair_targets` token (only when targets were used) preserves
  provenance, while canonical `pair_h0`/`pair_w1` use `range_s`/`range_t`
  for unequal ranges. Since R201 the capabilities/`job --check`
  `pair_observables` line and the record `pair_observables=` token are
  emitted for every resolved H0 pair (strengths or targets). Same-term
  target/strength mixing is rejected, job `pair_h0_*` overrides replace
  the inventory H0 pair entirely (strengths or targets), and partial job
  targets are rejected by the exactly-two rule with no fallback to
  inventory `R`/`g`; there are no strength job keys. R202 adds
  `defaultH0PairTargets(ForceSet)`/`pairDefaultTargetsRecord`: the
  Nijmegen PWA 1995 S-wave values (`a_1S0 = -23.739`, `r_e,1S0 = 2.680`,
  `a_3S1 = 5.420`, `r_e,3S1 = 1.753` fm), averaged with `1/a =
  (1/a_1S0 + 1/a_3S1)/2`, `r_e = (r_e,1S0 + r_e,3S1)/2` for Sets 0/1 and
  per-channel for Set 2; the CLI exposes them via `defaults --force-set
  N` and the capabilities `pair_default_targets:` line.
- Every set's W1 `SeparablePair` is independent of H0:
  \(g_s^{W1},g_t^{W1},R_{W1}\), even when numerical values coincide.
- `strength=` and `channel=` are not accepted for `SeparablePair`; use
  canonical `singlet_strength`/`triplet_strength` plus `range_fm`, or the
  documented `vc`/`vsigma` input alias. Zero strength is an explicit
  present value, not absence.

### Many-body projectors

- `Scalar3NF` and `Model4NF` are SU(4)-invariant scalar separable
  Gaussian projectors with width \(\kappa=\Lambda_b^2>0\) (fm\(^{-2}\))
  and strength in MeV. They are not channel-specific.
- H0 many-body terms are optional and absent unless listed.
- W1 3NF and 4NF are structurally required for Set 0/1/2 unless the
  corresponding disable flag removes them:
  - `--no-w1-3nf` removes/forbids W1 `Scalar3NF`;
  - `--no-w1-4nf` removes/forbids W1 `Model4NF`.
- Explicit zero strength is a present term and is distinct from
  disabled/absent. No `--no-w1-contacts` flag exists.
- A=2 has no 3NF/4NF terms; both W1 disable flags are needed for an A=2
  inventory.
- A=3 `Model4NF` may be present structurally but its body rank exceeds
  A, so its matrix element is zero. A=4 has a nonzero 4NF matrix element.
- `FittedShift` and `W2` placements are rejected; there is no double
  counting of many-body couplings.

### Derivative contacts

The predefined sets use **only** the `1S0` and `3S1` derivative-contact
channels. This rule is set-independent and system-mode-independent:

| system/mode | required W1 `DerivativeContact` channels |
|---|---|
| A=2 channel path | `1S0`, `3S1` |
| A=3,4 explicit sectors | `1S0`, `3S1` |
| A=5 S | `1S0`, `3S1` |
| A=5 P | `1S0`, `3S1` |
| A=5 SD response | `1S0`, `3S1` |
| A=6 L0 | `1S0`, `3S1` |
| A=6 SD response | `1S0`, `3S1` |

- Each set inventory must contain exactly one W1 `1S0` contact and exactly
  one W1 `3S1` contact, each with an attached table and canonical
  strength/provenance.
- `3P0` and `SD` **contact** terms are not part of Set 0/1/2 and are
  rejected in the force-set schema/capability validation. They remain
  cgv1 legacy-prescription capabilities only.
- Do not confuse contact channels with Set-1 W1 table blocks: `3P0`/`SD`
  table blocks can appear in a Set-1 W1 momentum-space table where the
  per-mode table capability permits them (see below).

### Set-1 W1 momentum-space table blocks

Set 1 adds one independent incremental W1 table (`NNTablePotential`),
never an H0 table and never a recalibration of H0. The table is supplied
by the inventory term `table-w1`; `--nn-table-w1 PATH` (job
`nn_table_w1`) overrides or supplies it.

| A / mode | allowed W1 table blocks | rejected |
|---|---|---|
| A=2 | `1S0`, `3S1` | `SD`, `DS`, `D3D1`, `3P0`, non-S-wave `pw:`/`scalar:` |
| A=3,4 explicit L=0 | named `1S0`/`3S1`/`SD`/`DS`/`D3D1`/`3P0` and valid `pw:`/`scalar:` within coverage | malformed/unknown blocks; strict coverage failures |
| A=3,4 explicit L=1 or L=2 | `1S0`, `3S1` only (central L'=L path; O57) | `SD`/`DS`/`D3D1`/`3P0`, non-S-wave `pw:`/`scalar:` |
| A=5 S | `1S0`, `3S1` | higher partial-wave blocks |
| A=5 P | `1S0`, `3S1`, `3P0`, `SD`/`DS`/`D3D1`, valid `pw:`/`scalar:` via linear cluster kernel | malformed/out-of-range blocks |
| A=5 SD response | `1S0`, `3S1`, `SD`, `DS`, `D3D1`, L0↔L2 `scalar:`/`pw:` blocks | `3P0`/L=1-only blocks; malformed/out-of-range blocks |
| A=6 L0 | `1S0`, `3S1` | higher partial-wave blocks |
| A=6 SD response | `1S0`, `3S1`, `SD`, `DS`, `D3D1`, L0↔L2 `scalar:`/`pw:` blocks | `3P0`/L=1-only blocks (future L=1 support) |

The table source stores label, table, incremental pieces and
mode-specific block coverage. Set-1 records/manifests contain only the
designated W1 table (`inventory_tables=table-w1:<sha>`,
`nn_tables=w1:<sha>`, empty `h0_table_sha256=`); contact source tables
are not listed in the Set-1 manifest.

The matrix above is the current backend capability snapshot, not a
universal physics classification; a future backend declares its own
block support.

### Harmonic-oscillator trap

- The trap is always part of H0, never W1/W2:
  \[
    V_{\rm trap}=\frac{h_0^2}{2K}\rho^2,\qquad h_0=\hbar\omega_0.
  \]
- A=2,3,4 accept \(h_0\ge 0\) (free space allowed); A=5,6 require
  \(h_0>0\).
- In perturbation runs the trap enters the reference (L=0, or L=1 or L=2
  for A=3/4), A=2 channel matrices and the L=2 response blocks used by
  L=0 tensor/pair-wave sources; each trap produces one row per channel
  (A=2 gives `1S0` and `3S1` rows per trap).
- Trap values come from the fixture/run context, not from Set 0/1/2
  pair or contact parameters.

### Per-system physics realization

- **A=2 (deuteron):** channel-resolved two-channel S-wave reference
  `1S0` `(twoS=0,twoT=2)` and `3S1` `(twoS=2,twoT=0)` with `d=1` radial
  Gaussian basis. Set 0/1 H0 is SU(4)-common and degenerate between
  channels; Set 2 H0 splits them. The W1 separable pair and the
  `1S0`/`3S1` contacts are channel-diagonal; no 3NF/4NF; Set-1 table
  blocks are S-wave only. Legacy dense deuteron solver is unchanged.
- **A=3,4 (triton/alpha):** explicit spin-isospin sectors with reference
  `L=0,1,2`; an L=0 reference keeps the L=2 response channels for
  tensor/pair-wave sources, while L=1 or L=2 references are central-only
  (`L'=L`) and use the reference block's excited states as response
  space. L>0 requires nonzero basis directions and a reference basis
  supplied by the primary fixture block or `l1Basis`/`l2Basis` (v6/v5).
  H0 uses the explicit/cluster basis convention; W1 sources are the
  separable central+spin-spin pair, `1S0`/`3S1` contacts, required
  3NF/4NF (unless disabled), and Set-1 table blocks (full named/pw/scalar
  at L=0, S-wave `1S0`/`3S1` only at L>0). No 3P0/SD contacts. L'≠L
  response kernels for L>0 are parked in O57 until such W1 terms are
  added.
- **A=5 (n-alpha), A=6 (a6):** selected internal cluster component
  only:
  - A=5 has four orthonormal internal components (indices 0..3;
    components 0..3 are up-proton, up-neutron, down-proton, down-neutron);
  - A=6 has six components (0..5: `(S,T)=(1,0)` 0..2 and `(0,1)` 3..5;
    3..5 carry `M_T=+1,0,-1`);
  - the selected component is `clusterComponent`, required explicitly
    (no silent default); A=3/4 explicit sectors may carry an optional
    `twoMT`, while A=5/6 M_T is selected through the component;
  - S/P (A=5), L0 (A=6) and coupled SD response select the orbital mode;
  - W1 pair/table/contact sources must be component-diagonal; any
    nonzero cross-component block is a capability error;
  - SD response keeps the selected-component L=0 reference plus the
    five-component quadratic L=2 response block;
  - all-component A=6 perturbation is deferred (O45).
- **Unified Set contract across systems:** all systems use the same Set
  0/1/2 definition and the same `1S0`/`3S1` contact set; system/mode
  differences only select the realization, available table blocks and
  selected cluster component.

## Parameter input, overrides and provenance

### Inventory schema

Force-set inventories use the existing text header
`gausscode operator inventory v1` with:

- `force_set = 0|1|2`;
- `parameter_set = ID` (single token);
- `h0_model = su4-common` (Set 0/1) or
  `separable-singlet-triplet` (Set 2);
- every term has explicit `placement=H0|W1` (no `auto`, no W2).

Allowed term kinds are only:

- `NNCommon` (Set 0/1 H0);
- `SeparablePair` (Set 2 H0; Set 0/1/2 W1);
- `Scalar3NF` and `Model4NF` (H0 optional, W1 required unless disabled);
- `DerivativeContact` (W1, only channels `1S0`/`3S1`);
- `NNTablePotential` (Set 1 W1 only, strength 1, incremental).

Term kinds are bound to their set/placement: `NNCommon` is accepted
only as Set 0/1 H0, and H0 `SeparablePair` only for Set 2. `channel=` is
accepted only on `DerivativeContact`. `strength=` is required explicitly
on `NNCommon`, `DerivativeContact`, `Scalar3NF` and `Model4NF` (a missing
value is rejected, not defaulted; `strength=0.0` is a present value).

`prescription`, cgv1 legacy kinds, `fitted`, `shifts`, `W2`,
`pieces=cumulative` and unknown fields are rejected with explicit
errors.

### Canonical records

- Pair records are canonical:
  `common:g,range:R` for Set 0/1 H0 and
  `singlet:gs,triplet:gt,range:R` otherwise.
- Ordering records contain `force_set`, `h0_model`, sorted placement
  labels for `iterated`/`w1`/`w2=none`, 3NF/4NF placement lists and
  `iteration=W1-only`.
- Force-set CSV provenance appends
  `force_set,h0_model,parameter_set,three_nf,pair_h0,pair_w1` after the
  41 cgv1 columns (47 total).
- `--pt-report` includes `table W1` label/provenance and per-block
  mode-specific coverage for Set 1.

### CLI/job overrides and precedence

- `--term b,kappa,g` / job `term` replaces the H0 many-body list;
- `--term-w1 b,kappa,g` / job `term_w1` replaces the W1 many-body list;
- `--no-h0-3nf` / `--no-h0-4nf` and `--no-w1-3nf` / `--no-w1-4nf`
  remove the matching H0/W1 term after overrides;
- `manybody --inventory FILE [--basis FILE]` prints effective H0/W1
  3NF/4NF `kappa_fm2,strength_MeV` pairs (or `none`);
- `--nn-table-w1 PATH` / job `nn_table_w1` supplies/overrides the Set-1
  W1 table;
- `--force-set 0|1|2` must match the file if supplied;
- replacement preserves an existing same-body-rank label, otherwise uses
  canonical `3nf-h0`, `4nf-h0`, `3nf-w1`, `4nf-w1`;
- pair and contact parameters have no CLI overrides and stay
  inventory-only; `--separable-pair` is cgv1 legacy direct-H0 only;
- precedence is CLI overrides > job file > inventory/parameter file.

### Fitted H0 3NF example default (R219/R220)

The shared Set-0/1 example inventories
`examples/force-sets/set0/set0.inv` and `set1/set1.inv` (used by the
Set-0/1 triton and alpha jobs) include
`term label=3nf-h0 kind=Scalar3NF placement=H0 kappa_fm2=1.0
strength=12.1012896718457 regulator=none source=fit-B3H-8.4818MeV`.
The strength is a one-parameter fit by `scripts/fit_h0_3nf.py` to the
H0-only free-space 3H target `E0 = -8.4818 MeV` (`two_mt = -1`,
`--stop-at H0`) on the committed 320-shape triton basis, with
`kappa = (2/R_H0)^2 = 1.0 fm^-2` matching the 2NF `R_H0 = 2.0 fm`.
The fitter is standard-library Python and delegates physics to the Set-0
native `gausscode-expert solve --pair-h0 ... --term 3,KAPPA,STRENGTH
--stop-at H0` path; it derives the pair and `kappa` from the inventory
unless overridden. The calibration is H0-only: the example W1 terms are
not refitted, so the full W2 result remains overbound. A=2 uses
per-system `deuteron.inv`
inventories (no 3NF/4NF), and `--no-h0-3nf` removes the fitted term
from shared Set-0/1 inventories.

## cgv1 legacy boundary

The following remain in cgv1 and must not leak
into the Set 0/1/2 model:

- `prescription = su4-study|ppi-inspired|table-driven` inventories;
- `FittedShift`, `OPE`, `NNSinglet`, `NNTriplet`;
- `3P0` and `SD` `DerivativeContact` terms;
- table-driven H0/W2 and Stage B (`--iterate-tensor`);
- PPI production fit preset and local spin-local `V_c+V_\sigma` Set
  assumptions;
- cgv1 legacy dense/SVM paths except as the reusable operator backend.

The cgv1 legacy paths remain testable and serve as numerical oracle
references; they are not aliases for Set 1/2.

## Validation contract

### Schema validation

- metadata consistency (`force_set`/`h0_model`), single-token
  `parameter_set`;
- unique valid labels and non-empty regulator/source provenance;
- finite strengths/ranges; pair range > 0; many-body kappa > 0;
- Set 0/1 H0 pair equal singlet/triplet; Set 2 H0 independent pair;
- one W1 pair for every set;
- W1 3NF/4NF required unless disabled; disabled term must be absent;
- exactly one W1 `1S0` and one W1 `3S1` contact; duplicate or any
  `3P0`/`SD` contact rejected;
- each `DerivativeContact` table must carry a non-empty block for the
  contact's channel (`1S0`/`3S1`), rejected in the reader, schema and the
  shared materialization seam;
- Set 1 exactly one W1 `NNTablePotential`; Set 0/2 reject any table
  potential;
- `NNCommon` only Set 0/1 H0; H0 `SeparablePair` only Set 2;
- `channel=` only on `DerivativeContact`;
- explicit `strength=` required on `NNCommon`, `DerivativeContact`,
  `Scalar3NF` and `Model4NF` (missing rejected; zero is present);
  `SeparablePair` takes singlet/triplet or `vc`/`vsigma` and no
  `strength=`.

### Capability validation

Given the F2 `SystemContext { particles, orbitalL, clusterChannel }`
(the F3/O50 extension is `QuantumContext` with explicit `twoMT` and
required `clusterComponent`; see "Symmetry and conservation inquiry"):

- validate A=2..6 and valid mode combinations (A=5 S/P/SD, A=6
  L0/SD);
- require exactly `1S0` and `3S1` W1 contacts for every mode;
- reject all many-body terms for A=2;
- reject `3P0`/`SD` contacts globally in force-set schema;
- validate Set-1 table block capabilities against the table matrix
  above;
- reject malformed/out-of-coverage table blocks;
- keep selected-component/cross-component validation in the adapter or
  driver boundary.

The A=5/A=6 modes above are the current backend capability snapshot.
System-dependent rules belong in system/capability descriptors or
explicit backend specializations, not in ad hoc schema/CLI dispatch.

## Testing and conformance strategy

While cgv1 remains available, `cgv2` tests should
be layered and compare against it:

1. **Schema/parser tests:** parse committed
   `examples/force-sets/set{0,1,2}` inventories; verify canonical pair
   values, `1S0`/`3S1` contacts, many-body terms, Set-1 table and
   records/manifests. Test `vc`/`vsigma` conversion, zero-vs-disabled,
   overrides, cgv1 legacy/W2/FittedShift/cumulative/3P0/SD contact
   rejections.
2. **Capability tests:** verify `1S0`/`3S1` contact requirement for all
   A/modes, A=2 many-body rejection, Set-1 table block matrix and
   malformed block rejection.
3. **Adapter/oracle parity tests:** for the same resolved Set 0/1/2
   inventory and tiny bases, compare fresh `PerturbativeSectorSpec`
   translation against current `sectorSpecFromInventory`:
   `separableH0`, W1 source names, E0/E1/E2 and Set-1 table metadata.
   Pin one A=2 row, one A=3/4 explicit row and one A=5/6 selected
   component/SD smoke.
4. **Example/CLI tests:** `TestCgv2Cli` (R179) exercises the thin
   `gausscode-cgv2` CLI (`capabilities`, `run`, R190 `job`) on the
   committed Set 0/1/2 toy bases/inventories and compares rows with the
   golden values; R190 adds committed-job CSV parity against
   `gausscode job`, `--check` adapter preflight, job-key/flag
   equivalence and rejections; retain cgv1 reference checks until
   promotion.

5. **Independent invariant tests:** beyond cgv1 parity, test Gaussian
   and operator identities, Pauli-null projections, overlap/kinetic
   consistency, projector idempotence/Hermiticity, exact harmonic or
   trapped limits and block-apply adjointness. `TestCgv2Invariants`
   (R177) implements the through-adapter invariants: reference/response
   space identities (symmetric H0, eigen residual, response
   orthogonality, `C^T N C = I`), perturbation arithmetic identities, W1
   scaling linearity, SU(4) degeneracy/sensitivity, many-body kernel
   symmetry/PSD, the exact single-shape trap limit and state-export
   consistency. Oracle parity is a migration gate for Set 0/1/2 only; it
   is not validation for Set 3, A=7/8 or symmetry adaptation.
6. **cgv2-path golden rows:** `TestCgv2GoldenRows` freezes the committed
   `examples/force-sets` Set 0/1/2 rows through the F3/F4 adapter path
   (A=2..6); `TestCgv2Adapter` checks oracle parity,
   `TestCgv2StateExport` checks coefficient-level state export and
   `TestCgv2Invariants` checks the independent invariants above.

cgv1 remains the numerical oracle for Set 0/1/2 migration. It is not
modified by cgv2 development except for explicitly approved, narrow plan
amendments such as the F3 neutral materialization-seam extraction
(tracked under O48); any other backend change requires a separate plan
amendment.

## Architecture: tiers and binding invariants

### Authority tiers

| tier | content |
|---|---|
| **Binding now** | Set 0/1/2 physics contract; schema, overrides and provenance; `1S0`/`3S1` contact policy; capability-validation semantics; oracle migration parity for Set 0/1/2 plus independent analytic/invariant tests. |
| **Binding constraints, API deferred** | `ResolvedForceSet` separate from run configuration; placement-neutral operator contributions; solver/assembly core receives resolved contributions and capabilities rather than schema/CLI set IDs; system-dependent behavior declared via system/capability descriptors or explicit backend specializations; explicit capability failures; basis/symmetry adaptation as a transform; operator-contribution character and quantum-context capability contract (`OperatorCharacter`, `QuantumContext`, `BackendCapabilities`, structured rejection) with conservative F3 adapter boundary and separate observable character; no fixed 2×2 or 3N layouts. |
| **Candidate until a spike proves it** | Named service interfaces (`GeometryProvider`, `ExchangeProvider`, `RawKernelEvaluator`, `AssemblyBackend`, `BlockOperator`), backend registries, general `PrimitiveSpace`, `OperatorTensorSpec`/Wigner-Eckart machinery, generic `SymmetryProfile`/`coupledSectors` and numerical symmetry inference, composition wrappers, and Set 3/A=7/8 production support. |

The candidate items are design hypotheses, not commitments. A candidate
seam becomes binding only after a second concrete implementation or a
spike with a written charter demonstrates it.

### Binding invariants

1. `ResolvedForceSet` is the canonical result of force-set profile,
   inventory, overrides and provenance resolution. It does not own
   system, basis, trap or solver configuration.
2. Force-set and run configuration meet only at capability validation and
   assembly. System-, basis- and trap-dependent behavior is declared
   through system/capability descriptors or explicit backend
   specializations, never inferred from ad hoc schema/CLI branches in the
   solver core.
3. Operator contributions are placement-neutral (`H0`/`W1`/future `W2`)
   and carry family, channel, canonical parameters and provenance. The
   solver sees contributions and capabilities, not set IDs; provenance
   and records may still carry set IDs.
4. Capability mismatches are explicit errors, distinct from schema
   errors.
5. Basis and symmetry adaptation are transforms between primitive and
   solver spaces. Direct projected-matrix evaluation is a valid first
   implementation; no tensor-selection-rule layer is required to start.
6. Operator and block interfaces must not hard-code fixed 2×2 or 3N
   channel-major layouts.
7. Physics contracts are set-independent and system-independent; backend
   capabilities may differ per system/mode.

## Candidate architecture (non-normative)

### Responsibility sketch

The layers below describe responsibilities, not a one-way data-flow
contract. Representation/symmetry data and operator evaluation are
coupled: adapted operators need raw kernel evaluation, and raw kernels
depend on the primitive representation.

```text
force-set profile / schema / provenance
    -> ResolvedForceSet + operator contributions
run configuration (system, basis, trap, solver options; existing or future types)
    -> capability validation + assembly
representation/symmetry services <-> raw kernel evaluation <-> operator/block assembly
    -> driver / solver / observables / output
```

`ResolvedForceSet` holds the profile/resolved set data and
`OperatorContribution` list; run configuration remains external. Reuse
existing job/fixture/sector configuration for system, basis and trap data
unless implementation shows a new type is needed; do not mandate a
universal `CalculationSpec` type in advance.

Force-set profiles are typed `SetDefinition` records with explicit
fields (H0 pair model, W1 pair, contacts, many-body policies, table
requirement, disable flags and capability profile) plus composition
helpers:

- Set 1 = Set 0 + W1 table;
- Set 2 = Set 0 with H0 pair model replaced by separable singlet/triplet;
- future Set 3 = Set 2 + W1 table.

Schema validation remains explicit and exhaustive per set; no generic
pair/contact/many-body/table policy engine is required.

### Pending interfaces

| candidate interface | justification | when to consider it |
|---|---|---|
| scalable exchange (`ExchangeProvider`) | needed only if A=7/8 becomes a real backend | after the A=7/8 exchange spike in O25 |
| general `PrimitiveSpace` and `SymmetryAdapter` | needed for symmetry-adapted CG | after direct-projection O(d)/O(3d) spike in O25 |
| `OperatorTensorSpec`/Wigner-Eckart selection rules | optimization/reduced-matrix machinery | after direct projection works and a concrete operator needs it |
| `AssemblyBackend` registry | more than one assembly backend | after a second backend exists beyond current CG Gaussian assembly |
| `RawKernelEvaluator`, `BlockOperator`, composition wrappers | concrete multi-block/multi-kernel contracts | define when nontrivial blocks or a second kernel appear; wrappers only after repeated composition patterns |

### Symmetry adaptation: direct projection first

Physical symmetries of the problem (global spatial rotations O(3),
parity, particle permutations, isospin) belong to the Hamiltonian and its
operators. O(d)/O(3d) adaptation is a choice of variational primitive
space and representation, not a claim that the Hamiltonian has the full
adaptation symmetry.

- O(d) acts on the Jacobi coordinate index space \(d=A-1\) and commutes
  with simultaneous spatial O(3) rotations.
- O(3d) acts on the flattened relative spatial coordinates, mixes
  directions and does not commute with spatial rotations or particle
  permutations in general.
- Start with direct projected-matrix evaluation: evaluate the actual
  physical/regulated operator in the primitive space, apply the basis
  transform and assemble adapted blocks. Projected matrix elements must
  come from the actual operator, not from a regulator applied after an
  unprojected matrix element unless commutation is proved for that
  family.
- Scalar operators act within a sector; tensor/partial-wave operators
  may couple irreps. Irrep decomposition, multiplicity spaces and
  permutation coupling are spike questions; add reduced-matrix-element
  machinery only when direct projection demonstrates a concrete need.

### Symmetry and conservation inquiry

Basis labels (`L,S,J,T,M_T`, parity) are kinematic; whether the
Hamiltonian is block-diagonal in them is a property of the force-set
contributions. The O48 F3 adapter and O50 M_T/quantum-number work own
the minimal inquiry contract; solver paths must validate declared
requirements instead of assuming conservation silently.

- **Operator character:** attach/query an `OperatorCharacter` for each
  cgv2 operator contribution (pair, many-body, contact and table force
  contributions) and separately for observables such as proton/neutron
  insertions. Derive the character from the contribution kind and table
  block labels `(lp,l,s,j,t)`; do not keep duplicate mutable character
  fields in `ResolvedForceSet`. Table parity is derived from the present
  block orbital labels (so `3P0`/odd-`l` blocks are odd or mixed, not
  even); isospin remains scalar because `NNTable` has only
  isospin-conserving `t=0/1` channel blocks and no charge-dependent
  content.
- **Current Set 0/1/2 content:** pair, many-body and `1S0`/`3S1`
  contact contributions are rotational scalars, parity-even,
  isospin-scalar and permutation-covariant, conserving total J, parity,
  T and T_z; L and S are separately conserved only for scalar S-wave
  contributions. Set-1 table contributions may mix L and S according to
  their blocks while preserving total J, parity and T by construction.
  Do not claim universal L/S conservation.
- **Quantum context:** extend the run context from `SystemContext` to a
  `QuantumContext` carrying `particles`, `orbitalL`, `clusterChannel`,
  optional `twoMT` (A=3/4; rejected for A=2 and A=5/6) and required
  `clusterComponent` (A=5/6), plus any exposed sector labels; validate
  magnetic/component admissibility at the capability boundary.
- **Backend capabilities and rejection:** the F3 adapter declares a
  `BackendCapabilities` descriptor covering only what the cgv1 backend
  can guarantee. `validateCapability(ResolvedForceSet, QuantumContext,
  BackendCapabilities)` returns a structured `CapabilityResult`/explicit
  capability error; both public queries and validation use it.
  Unsupported quantum contexts are rejected in the adapter. Any cgv1
  backend change requires a separate plan amendment. R178 supplies that
  amendment: `PerturbativeSectorSpec::twoMT` retains the A=3/4 physical
  `M_T`, the proton/neutron one-body insertions are combined in the
  highest-weight reference space by isospin symmetry with
  `Z = (A + twoMT)/2 = A/2 + M_T` charge radii, and `cgv1BackendCapabilities()`
  advertises `supportsExplicitMT = true` (Stage A A=3/4 explicit
  perturbative path; Stage B and A=2/5/6 reject `twoMT`).
- **Observable character:** the minimal first scope includes a separate
  proton/neutron insertion character so M_T and charge-radius selection
  is explicit; it is not part of the force/Hamiltonian character.
  Proton/neutron radii remain observables, not force-set contributions.
- **Provenance:** record the selected quantum context and symmetry/
  capability summary in the run record only; CSV columns remain
  unchanged (16/47-column contract).
- **Deferred:** a generic `SymmetryProfile`, `coupledSectors` query,
  Wigner-Eckart/`OperatorTensorSpec` machinery, and numerical inference
  for opaque matrices remain candidates after the O25 direct-projection
  spike. Current table block metadata is sufficient for conservative
  capability checks; do not build a generic coupling engine now.

### Wavefunction output (O51, open)

Coefficient-level serialization is implemented in `StateExport` (state
file format v2): retained state `z`/`c`, energy/residuals, complete
`MetricMap` fields (`inputShapes`, `selected`, `rank`, `ids`, `scale`,
`spectrum`, tolerance/floor and `C`), basis widths/directions plus
`basisFingerprint`, quantum context/sector labels, and explicit
permutation/spin-isospin/cluster convention tokens.
`validateStateExport` checks dimensions, finite values, normalized `z`,
`c = C z`, map invariants (positive scale, ascending positive spectrum,
tolerance in `(0,1)`, nonnegative floor), non-empty single-line
system/channel, nonnegative index/residuals, the S-L `twoJ` triangle and
parity/orbitalL consistency, the full `Basis` invariant (including
directions even for L=0) and the basis hash; `writeStateFile` checks
write/close status and writes a separate deterministic state file, and
the record line carries the quoted path and SHA-256. The convention
tokens name the conventions; they do not encode permutation weights or
spin-isospin component ordering. CSV columns remain unchanged
(16/47-column contract). R174 adds `parseStateExportText`/`readStateFile`
(strict v2 reader; unknown/duplicate/missing fields and validation
failures throw; `stateExportText(parseStateExportText(text))` reproduces
the canonical text) and an optional retained-state output pointer on
`gausscode::solveExplicitSector` so A=3/4 explicit-sector states can be
retrieved and exported. R175 adds state file v3 (written only when its
fields are used; v2 stays byte-identical and readable): optional
`basisBlocks` (combined L=0/L=2 cluster and `alpha-core` reference basis
blocks with per-block components, summed primitive dimension equal to
`map.inputShapes`, validated against the primary basis) with
`combinedBasisConvention`, and optional perturbative response fields
`psi1Dimension`/`psi1Scale`/`psi1Direction` (normalized direction plus
scale); `perturbativeReferenceExport(system, level, orbitalL)` builds a
StateExport skeleton from a single reference-block Stage A perturbative
system's reference eigenstate (v3 when psi1 or basis blocks are
attached, v2 otherwise), rejects coupled Stage B (`referenceBlock != 0`)
systems, sets `context.orbitalL` and parity `(-1)^orbitalL`, and attaches
`level.pt.psi1` when a solved level is given. The v3 combined basis
blocks and `psi1` are metadata on top of the single `MetricMap` (whose
`basisHash` remains the primary-basis fingerprint); multi-block retained
maps (for example Stage B `directSumRetained` blocks) and per-block
`psi1` coefficients are not representable and remain follow-up work.
R180 wires the thin CLI `gausscode-cgv2 run --state FILE` to
`perturbativeReferenceExport`/`writeStateFile` (single-channel A=3..6
reference/psi1, labels from the fixture sector or cluster component,
record pointer/hash); R181 aligns the row/record provenance with the
cgv1 force-set path. R182 slices `psi1` to the reference block
(`psi1Dimension` must equal the exported map rank; L=2-block components
have no exported map and are dropped), documents the convention-token
vocabulary and the `twoMT` observable-vs-highest-weight semantics in
`StateExport.h` (A=3/4 exports carry the highest-weight coefficients;
`twoMT` is the physical projection), and flips
`cgv1BackendCapabilities().supportsStateExport` to true for the Stage A
single-reference-block path. R187 re-check: combined-basis v3 with `psi1`
(`psi1Dimension == map.rank`) round-trips; pre-R182 v3 files with
multi-block `psi1` (`psi1Dimension != map.rank`) are rejected with the
pinned message while single-block files are unaffected; the Stage A
single-reference-block scope of the capability matches the CLI.

- **Capability:** `cgv1BackendCapabilities().supportsStateExport` is true
  for the Stage A single-reference-block perturbative export
  (`perturbativeReferenceExport` through `gausscode-cgv2 run --state`);
  coupled Stage B and multi-block retained maps are rejected by the
  exporter. `checkStateExportCapability` gates the CLI `--state`
  request. `StateExport` remains a serializer for caller-provided
  retained states plus the one perturbative reference exporter.
- **Open follow-ups:** coupled Stage B/multi-block retained map and
  per-block `psi1` export, explicit permutation weights/spin-isospin
  component ordering tokens (the conventions are named, not encoded) and
  coordinate-space evaluation/density-grid output. `OperatorInventory`
  and wavefunction provenance remain separate from the force-set
  schema.

### fdv2 lessons

Borrow fdv2's separation of declarative rules, typed resolution, explicit
adapter chains, composable contributions, stateless applies with clear
ownership, typed boundaries and standalone tests. Do not inherit its
fixed A=2/A=3 momentum-space partial-wave structures, EFT order slots as
force-set semantics, stringly channel dispatch or fixed dense 3N layouts
as the `cgv2` foundation. The full review is archived at
[archive/cgv2-fdv2-review.md](archive/cgv2-fdv2-review.md); the current
structure and refactoring assessment is archived at
[archive/refacCGv1.md](archive/refacCGv1.md).

## Future spikes (parked)

These are not part of current F1-F5 acceptance. Each spike starts with a
short charter fixing test geometry, numerical tolerances, memory/runtime
ceiling and pass/fail before work begins. The scope below is not itself a
finished gate; O46 tracks Set 3 and O25 tracks A=7/8 and O(d)/O(3d).

### Set 3 = Set 2 + W1 table (O46)

Set 3 is expected to be a profile/data extension with no solver or
operator-backend branch; the spike verifies that expectation.

- Without its table, the contribution list and E0 match Set 2.
- Adding the table changes E1/E2 and W1 response but not E0.
- Records/CSV/provenance follow the generic W1 table feature.
- Set 0/1/2 and cgv1 rows are unchanged within charter tolerances.

### A=7/8 pilot (O25)

- Dimension-generic geometry/pair frames match explicit formulas for
  A=2..7 within the charter tolerance.
- The chosen exchange representation matches explicit A=3/4 enumeration
  within tolerance and needs no full A! enumeration for A=7.
- One tiny A=7 basis produces finite H0, response space, W1 sources and
  radii under the charter memory/runtime ceiling.
- Supported contacts/tables are declared; unsupported features fail
  explicitly.
- Only then is A=7/8 promoted from spike to production backend.

### Symmetry-adapted O(d)/O(3d) CG (O25)

- Trivial/identity projection reproduces current A=2-6 rows within the
  charter tolerance.
- Projectors are idempotent and Hermitian within tolerance; adapted
  spaces satisfy expected closure.
- Direct projection agrees with \(C^T O C\) for scalar and tensor
  operators within tolerance and matches a low-dimensional analytic
  harmonic/zero-potential reference.
- Memory/apply cost meets the charter target; only then consider reduced
  matrix elements or `OperatorTensorSpec`.

## Implementation staging and branch status

The staged plan runs F1 -> F5:

### F1 - core model (committed R137)

`ResolvedForceSet`, typed Set 0/1/2 `SetDefinition` records, canonical
pair/contact/many-body/table data, provenance and overrides,
ordering/pair/manifest helpers. No generic policy engine.

### F2 - capability table (committed R143)

Schema/capability validation, `1S0`/`3S1` contacts for all current modes,
A=2 many-body rules, Set-1 table block matrix and malformed/
out-of-coverage errors; the current mode matrix is the backend capability
snapshot.

### F3 - adapter parity and shared capability contract (committed R156)

Committed in R156:
1. Extracted the neutral `gausscode::ForceSetMaterialization` seam from
   cgv1 `sectorSpecFromInventory`; the cgv1 translator and cgv2 adapter
   share it.
2. Added `SectorAdapter` mapping `ResolvedForceSet` + `QuantumContext` to
   `gausscode::PerturbativeSectorSpec` without `OperatorInventory`
   internals, with oracle parity against cgv1 for A=2, A=3 explicit and
   A=5/6 selected-component/SD smoke paths (`TestCgv2Adapter`).
3. Added the minimal conservative capability/quantum-context interface:
   `OperatorCharacter`, `ObservableCharacter`, `QuantumContext`,
   `BackendCapabilities`, structured `CapabilityResult` rejection and
   `checkForceSetContext`; unsupported contexts are rejected explicitly.
4. Existing Set 0/1/2 rows remain unchanged, CSV columns are unchanged,
   provenance is record-only.
5. Audit hardening R159/R161/R162: the adapter and shared materialization
   seam reject table-contaminated base configurations (`tables`,
   `iterateTensor`, `force.separablePair`; `Interaction` is table-free
   since R296b); table
   character derives parity from the present table blocks and combines
   even/odd contributions to `Mixed`; capability validation catches only
   validation exceptions; the unreachable duplicate force-set H0 branch
   in `OperatorInventory.cpp` was removed; the seam header documents the
   rejection contract and `OperatorCharacter` documents its
   `rotation`/`isospin`/`separatesLS` semantics. R184 makes the adapter
   authoritative over a preseeded `base.twoMT` (an unset context clears
   it) and rejects `DerivativeContact` tables lacking their channel
   block in the reader, schema and seam.

### F4 - library-only interface, quantum context and state output (committed R157)

Committed in R157:
1. Library/adapter API only at R157; the thin `gausscode-cgv2` CLI
   (`capabilities` + `run`) is added in R179 per the later interface
   decision.
2. O50 quantum numbers/observables: required `clusterComponent` for
   A=5/6; optional `twoMT` for A=3/4 in `QuantumContext`; minimal
   proton/neutron `ObservableCharacter`; admissibility validation;
   record-only `quantumContextRecord`. R178 adds the cgv1 backend
   amendment (`PerturbativeSectorSpec::twoMT`, direct proton/neutron
   insertions, `Z=(A+twoMT)/2` charge radii, `supportsExplicitMT = true`),
   enabling A=3/4 `twoMT` and M_T-dependent observables through the
   adapter.
3. O51 coefficient-level state export: `StateExport`/`writeStateFile`
   writes a separate deterministic state file (v2 after R160) with
   `RetainedState` `z`/`c`, complete map fields, basis fingerprint,
   energy/residuals, basis and sector/component/`M_T` metadata, explicit
   convention tokens and a quoted record pointer/hash; validation checks
   normalized `z`, `c = C z`, map/spectrum/scale invariants, system/channel
   lines, index/residuals, S-L/parity labels and the basis hash (R161/R162);
   `BackendCapabilities::supportsStateExport` is true from R182 for the
   Stage A single-reference-block perturbative export (the `twoMT`
   combination assumes isospin-scalar force sets, which all Set 0/1/2
   contributions are); R174 adds the v2 reader
   (`parseStateExportText`/`readStateFile`) and the `solveExplicitSector`
   retained-state pointer for A=3/4 explicit-sector retrieval; R175 adds
   state file v3 (combined cluster/alpha-core basis blocks and
   perturbative psi1 fields) and `perturbativeReferenceExport`; R176
   restricts the perturbative export to single reference-block Stage A
   systems (Stage B rejected), adds the `orbitalL` parameter/parity and
   documents the single-`MetricMap` multi-block limitation; R182 slices
   `psi1` to the reference block, documents the token vocabulary and
   `twoMT` observable semantics, and gates the CLI `--state` on
   `checkStateExportCapability`; O51 stays open for coupled
   Stage B/multi-block map export, explicit permutation/spin-isospin
   ordering tokens and coordinate-space evaluation.
4. No duplicate physics defaults or solver logic in cgv2; no generic
   `SymmetryProfile`/`coupledSectors`/Wigner-Eckart machinery.

### F5 - freeze and promotion decision (committed R158)

Committed in R158:
- **Golden-row freeze:** `TestCgv2GoldenRows` pins 18 rows through the
  cgv2 adapter path for Set 0/1/2 on the committed `examples/force-sets`
  toy/realistic bases across A=2..6 (including A=2 1S0/3S1 channels and A=5/6
  selected components), freezing E0/E1/E2 and matter radii as a
  regression freeze; F3 oracle parity is the independent cross-check.
- **Oracle/backend decision:** keep cgv1 `gausscode_core` as the
  numerical oracle and operator/perturbation backend; the cgv2 library
  front end is canonical for the clean Set 0/1/2 contract. Do not retire
  cgv1 legacy modules in F5, and kept cgv2 library-only at R158; R179
  adds the thin `gausscode-cgv2` CLI per the 2026-12-22 decision while
  cgv1 remains the oracle/backend.
- **Performance/memory:** the adapter uses the existing cgv1 assembly and
  perturbation engine through the neutral materialization seam; no
  separate cgv2 solver or memory model exists. The 18-row golden test
  runs in about 8 s on the current machine; memory estimation remains
  the cgv1 estimate.
- Coordinate-space state evaluation and explicit/perturbative state
  retrieval remain follow-ups; the broader fdv2-style cgv1 refactor
  remains an optional spike-driven follow-up, not part of F1-F5.

### Committed directory layout

Committed F1-F5 tree:

```text
legacy/cpp/cgv2/
├── README.md
├── CMakeLists.txt
├── inc/
│   └── cgv2/
│       ├── ForceSet.h
│       ├── Capabilities.h
│       ├── SectorAdapter.h
│       └── StateExport.h
├── src/
│   ├── ForceSet.cpp
│   ├── Capabilities.cpp
│   ├── SectorAdapter.cpp
│   └── StateExport.cpp
└── tests/
    ├── TestCgv2ForceSet.cpp
    ├── TestCgv2Capabilities.cpp
    ├── TestCgv2Adapter.cpp
    ├── TestCgv2StateExport.cpp
    ├── TestCgv2GoldenRows.cpp
    ├── TestCgv2Invariants.cpp
    └── TestCgv2Cli.cpp
```

Keep headers under `legacy/cpp/cgv2/inc/cgv2/` with the `cgv2/` include
prefix and keep one focused test target under labels `cgv2;...` (the
adapter, golden and invariant tests are labelled `slow`). The thin CLI
lives in `legacy/cpp/app/GausscodeCgv2.cpp` (R179; moved there in R233);
no `cgv2/docs/` directory is planned — the canonical design reference
remains `docs/cgv2.md` with local status in
`legacy/cpp/cgv2/README.md`.

Deferred implementation details: exact type/header names, parser helpers,
table loading/ownership, cache/layout, test target names and optional CLI
structure. Deferred choices must preserve the binding invariants; they
may not reintroduce ad hoc set/A dispatch in the solver core or bypass
capability declarations.

cgv1 is the aligned oracle for Set 0/1/2 physics after R133. F1-F5 are
committed; O48/O50 are done and O51 remains open for coupled Stage B/
multi-block map export, explicit permutation/spin-isospin ordering tokens
and coordinate-space evaluation (the reader and A=3/4 explicit-sector
retrieval landed in R174; state file v3 with combined basis blocks and
single-block Stage A perturbative reference/`psi1` export landed in
R175, with the Stage B/orbitalL audit fixes in R176; the thin CLI state
export landed in R180). Set 3, A=7/8 and
symmetry spikes are separate O46/O25 work, independent of the cgv2
experiment.
