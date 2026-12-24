# Physics manual: capabilities and CLI parameters

How to select each force model, trap and solver path from the
`gausscode` CLI. Which capability is supported for which particle
number is in [`forces.md`](forces.md); build and run basics are in
[`../README.md`](../README.md); fixtures in
[`solver.md`](solver.md). Canonical interfaces: `Interaction.h`,
`OperatorInventory.h`, `Momentum.h`, `EftOperators.h`, `Fixture.h`,
`Svm.h`, `PerturbativeSector.h`, `PpiProduction.h`.

## Systems and solve commands

    gausscode <deuteron|triton|alpha|n-alpha|a6> --basis FILE [options]
    gausscode job FILE [key=value ...]
    gausscode --version

`deuteron` A=2, `triton` A=3, `alpha` A=4, `n-alpha` A=5, `a6` A=6.
Common options: `--omega0 MW ...` (traps), `--levels N`,
`--overlap-tolerance T`, `--sector L,twoS,twoJ,twoT,parity`,
`--term b,kappa,g` (repeatable),
`--term-w1 b,kappa,g` (repeatable force-set W1 override),
`--separable-pair GS,RS,GT,RT` (direct-H0 separable singlet/triplet
pair force; see below), `--eigen dense|lanczos`,
`--lanczos-tol T`, `--lanczos-restarts N`, `--max-memory-gb X`,
`--csv PATH`, `--record PATH`, `--format csv|table`, `--nn-table PATH`,
`--profile`.
`--channel S|P|both` exists for `n-alpha` (`--channel S|P` in `svm`);
`n-alpha` and `a6` also accept the cluster orbital channels `--channel
D|SD`: for dense solves (R92) `D` is the five-component quadratic L=2
sector and `SD` the coupled L=0/L=2 space with S-D table blocks; for
inventory perturbation (R93) `SD` adds a quadratic L=2 response block
around the L=0 reference, while `D` remains dense-only; for reference
SVM (R94) `svm n-alpha|a6 --channel D|SD` selects the dense R92
quadratic reference objective. `--sector` selects
explicit spin-local sectors for A=3,4 or SU(4) cluster partners for
A=5,6; perturbative `--inventory` A=5,6 cluster runs reject an explicit
`--sector`/`sector` (R186; a fixture `sector` line stays SU(4) metadata
only), so A=3,4 is the only perturbative sector option. `--inventory`
selects the perturbative driver for deuteron
(force-set channel path), triton/alpha explicit sectors and n-alpha/a6
spin-local cluster perturbation in one selected internal component; see
the perturbative section for legacy prescriptions and the new
`force_set` schema.
The deuteron (A=2) dense path uses the SU(4) separable/local 2NF,
optional trap, `--nn-table` 3S1 S-S block and basis/SVM paths. New
force-set perturbative runs (`--inventory` with `force_set = 0|1|2`)
use the spin-local-basis channel-resolved two-channel path (`1S0` and
`3S1` rows per trap), with S-wave separable H0/W1 pair terms, S-wave
`1S0`/`3S1` derivative contacts and (Set 1) S-wave W1 table blocks; see
the perturbative section and
[`forces.md#force-sets-o44`](forces.md#force-sets-o44). The solve
command has no `--force/--range/--strength`
flags: the force is carried by the basis fixture and `--term`/`--nn-table`.
`job` reads fdv2-style `key = value` files (see below).

## Output formats (O47)

Solve and `job` output is CSV by default (`--format csv`, unchanged
16- or 47-column rows, CRLF endings). `--format table` (job key
`format = table`; `--format csv|table` is also accepted as a `job` CLI
flag and overrides the job key or `format=...` override) prints a
compact aligned text table to stdout:

- dense solves: `system`, `channel`, `h0_mev`, `index`, `shapes`, `rank`,
  `energy_mev`, `matter_radius_fm`, plus any optional column present in
  the rows (`alpha_energy_mev`, `relative_energy_mev`,
  `point_proton_radius_fm`, `charge_radius_fm`); a `force:` footer
  carries the force kind and parameters;
- perturbative solves: the compact energy/radius breakdown (`e0_mev`,
  `e1_mev`, `e2_direct_mev`, `e2_iter_mev`, `e2_mev`, `cumulative_mev`,
  `matter_radius_fm`, `delta_matter_radius_fm`, optional proton/charge
  radii and deltas, optional response-SVM columns) followed by
  `provenance:` footer lines (force-set or prescription fields,
  iteration, tensor mode, pieces and truncated table SHA-256 values,
  D-wave probability, W2 flags and reference blocks).

Missing optional cells print `-`; numbers use six fixed decimals; the
renderer consumes the solver row structs directly (no CSV parsing).
`--csv PATH` always writes canonical CSV to the file, also when
`--format table` prints the table to stdout. CSV contents, headers,
record fields, `--pt-report` text and `--record` output are unchanged;
full provenance stays in `--record`/`--pt-report`. Table output covers
solve and `job` commands; `svm`, `basis` and `ExportNN` keep their
existing output.

## Trap

The retained harmonic-oscillator trap is the intrinsic hyperradial term
`(h0^2 / 2K) rho^2` in H0 with `h0 = hbar*omega0` in MeV
(`K = hbarC^2/mN`).

- Solve: `--omega0 MW ...` (job key `omega0`; a later `--omega0`
  replaces the earlier list; overrides the fixture `traps` line). Each
  value produces one CSV row with column `h0_mev`. A=2, 3, 4 accept
  `h0 >= 0`; A=5, 6 require `h0 > 0` (`--omega0 0` is rejected).
- Perturbative solve: one row per trap (A=2 yields one `1S0` and one
  `3S1` row per trap); the trap enters the L=0 reference, the A=2
  channel matrices, the Stage A L=2 channels and the Stage B coupled L=2
  partners; W1/W2 carry no trap. A=2,3,4 accept `h0 >= 0`; A=5,6 require
  `h0 > 0`.
- Basis generation: `gausscode basis <system> --out FILE --traps MW ...`
  (traps also drive the A=5/A=6 cluster widths and are written to the
  fixture `traps` line; A=5, 6 default and require positive values).
- SVM: `svm` has no `--omega0`; it uses the first fixture trap
  (`traps` line, `h0 > 0` for A=5, 6).
- Record: `traps=<comma list>`; PT report: `level h0_mev=...`.

## SU(4) pair forces

The SU(4)-symmetric pair force is carried by the fixture force line:

    force <kind> <range_fm> <strength_mev> <spin_mev>
    kernel_force <kind> <range_fm> <strength_mev> <spin_mev>
    separable_pair <gs_mev> <rs_fm> <gt_mev> <rt_fm>   # optional

`kind = separable` (separable Gaussian projector, default R=1.77479439,
g=-16.95832788) or `kind = local` (local Gaussian, default R=2.06472,
g=-33.801424); `spin_mev` must be 0. Used by A=2..6 (`solveNucleus`,
`solveNalpha`, `solveA6`, spatial SVM). Generate a fixture with

    gausscode basis triton --out FILE --kind separable --range FM \
        --strength MEV

or write one with `basis import` (below). Programmatic manufactured
tables and forces (`separableTable`, `localGaussianTable`,
`makeInteraction`) are described in `Momentum.h` / `Interaction.h`.
The optional `separable_pair` line (and the equivalent
`Interaction::separablePair` field) adds an analytic PPI-inspired
separable singlet/triplet pair force independent of the base force
parameters; it is documented with the spin-local direct H0 below.

## Many-body projectors

Scalar separable Gaussian b-body projectors (SU(4)-invariant; one
Gaussian width `kappa = Lambda^2` per subset, summed over all
C(A,b) subsets):

    --term b,kappa,g                (exactly: b,kappa,strength)

- `b = 3` (3NF): A=3..6; `b = 4` (4NF): A=4..6 (A=3 ignores it).
- `kappa > 0` in fm^-2 and `g` in MeV. Repeatable; values are copied
  into the fixture `term` line and matched against inventory H0 terms.
- Works in the SU(4) spatial solvers and, through the inventory, in the
  A=3,4 explicit perturbative driver and the A=5,6 cluster perturbative
  driver (L=0 reference block): `Scalar3NF` is H0; `Model4NF` may be H0,
  W1 or W2, and a `FittedShift` of `Scalar3NF`/`Model4NF` adds a
  delta-strength projector in W1/W2 at the base `kappa_fm2` (a zero
  shift `kappa_fm2` inherits the base value; a nonzero one must match
  it). The W1 scalar 3NF shift is `FittedShift` of `Scalar3NF` in W1.
  The SU(4) scalar W1/W2 source matrices are verified against an
  independent
  projected-subset reference and full-Hamiltonian Taylor and
  finite-difference solves in `TestPpiH0`.

## Spin-local force and explicit sectors

Local spin-local pair force `(V_c + V_sigma sigma_i.sigma_j)
exp(-r_ij^2/R^2)`:

    force spin-local <range_fm> <Vc_mev> <Vsigma_mev>
    // defaults R=2.06472, Vc=-38.814608, Vsigma=-5.013184

- Direct separable singlet/triplet pair H0 (R99): `SeparablePairForce`
  has independent Gaussian projectile strengths/ranges for the
  `1S0` (P^{0,1}) and `3S1` (P^{1,0}) pair channels:
  `separable_pair <gs_mev> <rs_fm> <gt_mev> <rt_fm>` in the fixture
  (applied to both `force` and `kernel_force`), or `--separable-pair
  GS,RS,GT,RT` / job key `separable_pair` on solve/SVM/basis commands.
  A zero strength disables its channel; a nonzero channel requires a
  positive range. The force seeds the A=3,4 explicit-sector and A=4
  alpha-reference H0 and the A=5,6 dense/SVM S (L=0), P (A=5 L=1), D
  (L=2) and SD (L=0/L=2) cluster paths, independently of the base
  `spin-local` `strength_mev`/`spin_mev`, scalar `--term` 3NF/4NF
  projectors and NN-table blocks. Equal singlet/triplet strengths and
  ranges recover the SU(4) separable limit on the explicit A=3,4 band
  and the alpha reference; independent combined strengths are direct
  H0 model strengths and match the PPI `FittedShift` W1 expectation in
  `TestCluster`. The direct-H0 option
  is rejected with `--inventory` (PPI inventories define their
  separable H0 through the inventory); the API
  `PerturbativeSectorSpec::force.separablePair` fallback is also
  consumed when `separableH0` is unset (but table H0 remains exclusive).
  CSV/record force labels append `+sep`; `force_sha256` and SVM
  checkpoint option hashes include the four values.
- Dense solve: `gausscode triton|alpha --basis FILE --sector
  L,twoS,twoJ,twoT,parity`; `L = 0, 1, 2` (L=1 linear and L=2 quadratic
  primitives). Separate v6 `l1Basis` / v5 `l2Basis` are selected when
  present; legacy fixtures use the primary `directions` block for L=1, 2
  (nonzero rows required). Dense diagonalization only; `--nn-table` and
  `--term` are rejected on this path.
- A=5,6 dense cluster solve (R76/R77/R79/R92): `solveNalpha`/`solveA6`
  accept a `spin-local` force on physical fm^-2 widths (`basis import
  ... --kind spin-local --widths FILE --alpha-widths FILE --traps ...`),
  scalar `--term` many-body projectors, and `--nn-table` L=0 1S0/3S1
  blocks (including `eftContactTable` S-wave derivative contacts); A=5
  supports channels `S` and `P` (L=0 table blocks in both), A=6 is L=0.
  The dense quadratic L=2 orbital channels are selected with
  `solveClusterOrbital` or CLI `--channel D|SD` for either A=5 or A=6:
  `D` assembles the five solid-harmonic L=2 components from
  `buildClusterSpinMatrices(..., ell=2)` and quadratic table blocks;
  `SD` adds the L=0 spin-local/table block and the scalar-quadratic
  S-D coupling. The quadratic basis requires nonzero directions (a
  schema-v5 `l2Basis` when present, else the primary basis directions).
  The same dense/SVM paths consume `force.separablePair` (fixture
  `separable_pair` or `--separable-pair`/job key `separable_pair`) for
  the direct separable singlet/triplet H0 in S/P (A=5), L=0 (A=6) and
  D/SD channels, alongside scalar 3NF/4NF `--term` projectors.
  A=5,6 spin-local reference SVM (`svm n-alpha` channel `S|P`, `svm a6`)
  uses physical widths and accepts scalar terms and L=0 1S0/3S1 tables
  (`--nn-table`); trial candidate shapes are anisotropic pair-deformed
  physical widths. A=5 P also consumes 3P0/SD/DS/D3D1/pw/scalar table
  blocks via the linear cluster kernel (R88); the A=5/A=6 D/SD channels
  consume all named/pw/scalar blocks through the scalar-quadratic and
  quadratic-quadratic cluster kernels (R92, including analytic OPE table
  blocks). Scalar many-body terms enter only the L=0 block (and are not
  added to the L=2 diagonal). Optional single-component perturbation is
  available (see below), including the coupled `SD` L=0-reference/L=2-
  response driver (R93); dense `D`/`SD` reference SVM is available
  (R94); R95 adds the PPI-inspired cluster inventory to the
  perturbative driver; R96 adds table-driven cluster Stage B
  (`--channel SD --iterate-tensor`) with a coupled L=0/L=2 reference
  group, dense W1/W2 sources and block radii.
  For A=5,6 the direct dense-H0 model inputs are the spin-local
  central+spin-spin force, scalar `--term` projectors, and NN-table
  blocks/contacts in the selected S/P/D/SD channel. The W1 scalar 3NF
  shift is a cluster perturbative source (single selected component or
  the L=0 reference block of the coupled SD response path). The
  single-component perturbative W1/W2 driver is
  available (R87, see the perturbative section) for scalar and L=0 pair
  sources.
- `basis` generation: `--kind spin-local` (A=3, 4 only; widths in X/R
  units; `--family trial|compact`, `--shapes`, `--seed`). For A=5,6 use
  `basis import --kind spin-local` with physical fm^-2 widths and
  `--alpha-widths`; A=2 force-set perturbative runs use a spin-local
  X/R basis fixture (for example via `basis import deuteron --kind
  spin-local --widths ...` or a committed fixture). The SVM trial
  generator also emits anisotropic pair-deformed physical widths for
  A=5,6.
- Explicit-sector SVM: `gausscode svm triton|alpha --basis FILE --out
  FILE ...` with a fixture carrying `sector` (v4) or via the explicit
  sector defaults; options `--level K`, `--seeds S1,S2,...`,
  `--observable-tolerance T`, `--shapes N`, `--batch B`, `--tolerance
  T`, `--max-batches N`, `--checkpoint PATH`, `--resume`, `--candidates
  FILE`, `--record PATH`. L=1 reference: `--l1-reference` (v6 fixture).

## Perturbative runs and inventories

    gausscode deuteron --basis FILE --inventory FILE --force-set 0|1|2 [options]
    gausscode triton|alpha --basis FILE --sector 0,1,1,1,1 \
        --inventory FILE [options]
    gausscode n-alpha|a6 --basis FILE --channel S|P|SD --inventory FILE [options]

- Triton/alpha requires a `spin-local` fixture (X/R widths) with
  `directions` for the L=2 channels (a schema-v5 `l2Basis` supplies a
  separate L=2 basis when present; otherwise the primary block is used
  as `basis2`), an L=0 sector (`--sector` or fixture `sector`),
  `--levels 1`; no Lanczos, no `--nn-table`.
- A=5,6 cluster perturbation (R87/R93) requires a spin-local fixture with
  physical fm^-2 widths and `--levels 1` (no Lanczos, no `--sector`
  requirement; A=5 selects `--channel S` or `P`, default S; A=6 is L=0).
  It runs one selected internal cluster component (`clusterComponent=0`
  in the API; A=6 component 0 is the S=1,T=0 block, components 3..5 the
  S=0,T=1 block) because the cluster H0 is internally degenerate.
  Legacy inventory prescriptions are `su4-study` (fixture spin-local
  force must match the common SU4 `NNCommon` with `spinMev=0`),
  `ppi-inspired` (R95: analytic separable singlet/triplet pair H0 in the
  selected S/P/SD channel, zero-strength spin-local basis force, scalar
  3NF/4NF H0 terms and separable NN/3NF/4NF `FittedShift` sources,
  including the W1 scalar 3NF shift; the API also accepts
  `spec.force.separablePair` as the same H0 when `spec.separableH0` is
  unset, while table-driven H0 rejects both) and
  `table-driven` (H0 table in H0; A=5 P accepts higher partial-wave
  table pieces via `pairWaveTerms`, while S/L0 accept L0 1S0/3S1 only;
  A=5,6 cluster table-driven Stage A/B is available through
  SD/`--iterate-tensor`). The new `force_set = 0|1|2` schema is also
  supported for A=5,6 selected-component S/P/SD runs: required `1S0`/
  `3S1` derivative contacts, W1 `SeparablePair` and
  `Scalar3NF`/`Model4NF` (unless disabled), optional H0 many-body terms,
  and Set-1 W1 table blocks per the
  [force-set capability matrix](forces.md#force-set-capability-matrix).
  All-component A=6 perturbation is deferred.
  Stage B (`--iterate-tensor`, legacy `table-driven` only; not the new
  force-set schema) is supported for A=5,6 cluster perturbation with
  `--channel SD` (or with the default channel promoted to SD): it builds
  the selected single-component L=0 block plus the retained five-component
  quadratic L=2 orbital block, couples them with the H0 table
  scalar-quadratic blocks, diagonalizes the dense coupled H0, and uses
  dense W1/W2 sources, block rho operators and the certified gap; W2
  tensor/pair-wave terms are kept (not deferred).
  `--channel SD` (R93) selects the coupled perturbative response: the
  reference stays the single-component L=0 block and a quadratic L=2
  response block is added (basis2 uses a v5 `l2Basis` when present, else
  the primary basis directions). `pairTerms`/`manyBodyTerms` act on the
  reference block; `pairWaveTerms`/`tensorTerms` (including table-driven
  W1/W2 higher partial-wave blocks) supply W1 L=0<->L=2 cross sources
  through the scalar-quadratic cluster kernel; W2 cross terms are
  deferred (`w2_deferred_terms`). `--channel D` is not an inventory
  channel; use the dense `solveClusterOrbital` path. Direct API
  `PerturbativeSectorSpec` also accepts `clusterChannel="SD"`, `basis2`,
  and `w1`/`w2` groups with `manyBodyTerms` (3NF/4NF), L=0 1S0/3S1
  `pairTerms` and, for A=5 `orbitalL=1`, higher partial-wave
  `pairWaveTerms` (3P0/SD/DS/D3D1/pw/scalar via
  `buildClusterLinearPairWavePotential`), and reports the cluster matter
  radius in `matterRadiusFm`.
- Legacy reference modes: `su4-study`, `ppi-inspired`, `table-driven`.
  Stage A (default, `tensor_mode=perturbative`) or Stage B with
  `--iterate-tensor` (aliases `--iterate_tensor`, `--stage-b`; job keys
  `iterate_tensor`/`stage_b`). Stage B requires a legacy table-driven
  inventory with an H0 table and maximal partner spin `S'=A/2`
  (`S'=3/2` triton, `S'=2` alpha; 5/6 reference blocks including L=0).
  New force-set inventories (`force_set=0|1|2`) run the Stage-A
  explicit/cluster/channel driver with stage selection implicit (no
  Stage-B coupled reference); `--iterate-tensor` is rejected for
  force-set inventories. Set 1 uses the standalone W1 table only.
- Options: `--pt-solver dense|cg`, `--pt-cg-tol T`,
  `--pt-cg-max-iterations N`, `--stop-at H0|W1|W2`, `--response-svm`,
  `--response-candidates FILE`, `--nn-require-coverage`, `--pt-report
  PATH`, `--omega0`, `--csv`, `--record`, `--format csv|table`,
  `--two-mt M` (A=3,4 explicit Stage A), `--force-set 0|1|2`,
  `--term b,kappa,g`, `--term-w1 b,kappa,g`,
  `--no-w1-3nf`, `--no-w1-4nf`, `--nn-table-w1 PATH` (job keys
  `force_set`, `term`, `term_w1`, `no_w1_3nf`, `no_w1_4nf`,
  `nn_table_w1`, `two_mt`, `stop_at`).
- Perturbation stop level (R189): `--stop-at H0|W1|W2` (job key
  `stop_at`, default `W2`) stops the perturbative driver at the
  reference (`H0`: E0 and reference radii only, E1 = E2 = 0,
  `response_dimension` 0, no W1 source evaluation or response solve),
  after the first-order W1 correction (`W1`: E0 + E1 with `psi1` and the
  first-order radius corrections, E2 = 0) or at full second order (`W2`:
  E0 + E1 + E2; for Sets 0/1/2 E2 is the iterated W1 term). CSV columns
  are unchanged and the record gains `stop_at=H0|W1|W2`. The option is
  perturbative-only and cannot be combined with `--response-svm`/
  `--response-candidates` (response selection minimizes E2).
- A=3/4 explicit perturbative M_T (R178): `--two-mt M` (job key
  `two_mt`) selects the physical twice-`M_T` for the one-body
  proton/neutron observables: `A=3, T=1/2` accepts `1` (3He, Z=2) and
  `-1` (3H, Z=1); `A=4, T=0` accepts `0`; unset keeps the legacy 3H
  charge-conjugate triton insertion and the `r_pp = r_m` alpha path. The
  record gains `two_mt=M` when set; CSV columns are unchanged. Stage B
  and A=2/5/6 reject the option. For force-set inventories `--term`/`term` replaces the
  H0 `Scalar3NF`/`Model4NF` list, `--term-w1`/`term_w1` replaces the W1
  list (same body-rank label is kept when overriding an existing term),
  and the W1 disable flags remove matching terms after these overrides;
  pair and contact parameters remain inventory-only.
- A=2 deuteron perturbative runs require a spin-local basis fixture,
  no `--sector`, and a force-set inventory (`--force-set 0|1|2`); each
  trap yields one CSV row for channel `1S0` (`twoS=0,twoT=2`) and one
  for `3S1` (`twoS=2,twoT=0`). The radial `d=1` basis is channel
  resolved; Set 0/1 use the SU(4)-common separable H0 (`NNCommon` mapped
  to equal singlet/triplet strengths) and Set 2 uses the H0
  `SeparablePair`. A=2 supports only S-wave 1S0/3S1 contacts (SD/3P0
  rejected), S-wave table blocks (Set 1), no 3NF/4NF (`--no-w1-3nf
  --no-w1-4nf`), and `h0 >= 0`. The legacy dense deuteron solver is
  unchanged.
- Inventory text (`gausscode operator inventory v1`):

      gausscode operator inventory v1
      prescription = su4-study | ppi-inspired | table-driven
      pieces = incremental | cumulative          # table-driven only
      term label=LABEL kind=KIND [channel=C] \
           [placement=auto|H0|W1|W2] [fitted=yes|no] \
           [strength=MEV] [range_fm=FM] [kappa_fm2=FM^-2] \
           [regulator=TEXT] [source=TEXT] [shifts=LABEL] [table=PATH]

  `table=PATH` is relative to the inventory file (`gausscode-nn-table
  v1` format). Placement defaults are filled by `applyOrdering`
  (`NNTablePotential` terms require an explicit placement);
  `readOperatorInventory` validates and throws on unknown terms,
  double counting or kind/placement mismatches.

### Force-set schema and sets (O44)

Set 0/1/2 are the declarative force-set schema selected by `force_set`.
The set definitions and per-A capability matrix are in
[`forces.md#force-sets-o44`](forces.md#force-sets-o44) and
[`forces.md#force-set-capability-matrix`](forces.md#force-set-capability-matrix).
The legacy `prescription = su4-study|ppi-inspired|table-driven` interface
is separate and is not an alias for Set 1/2; the legacy sections in this
manual remain for compatibility.

New force-set inventories use `force_set = 0|1|2`, `parameter_set = ID`
and `h0_model = su4-common | separable-singlet-triplet` in place of
`prescription` (mutually exclusive with `prescription`; every term states
`placement=`, no legacy placement defaults). The `SeparablePair` kind
takes canonical `singlet_strength`/`triplet_strength` with `range_fm` (or
per-channel `singlet_range_fm`/`triplet_range_fm` for Set-2 H0), or
`vc`/`vsigma` converted once as `singlet = Vc - 3 Vsigma`,
`triplet = Vc + Vsigma` (this transform requires a common `range_fm`);
`strength=` and `channel=` are rejected. W1 pair terms keep a common
`range_fm`. `--force-set 0|1|2` must match
the file's `force_set` when supplied. Example Set-0 inventory skeleton:

    gausscode operator inventory v1
    force_set = 0
    parameter_set = set0-v1
    h0_model = su4-common
    term label=nn-h0 kind=NNCommon placement=H0 strength=-17.0 range_fm=2.0 regulator=none source=model
    term label=pair-w1 kind=SeparablePair placement=W1 singlet_strength=-12.0 triplet_strength=-6.0 range_fm=1.7 regulator=separable source=model
    term label=c1s0-w1 kind=DerivativeContact channel=1S0 placement=W1 strength=-0.5 regulator=gaussian2:Lambda=600MeV source=analytic-contacts table=contact.txt
    term label=c3s1-w1 kind=DerivativeContact channel=3S1 placement=W1 strength=-0.5 regulator=gaussian2:Lambda=600MeV source=analytic-contacts table=contact.txt
    term label=3nf-w1 kind=Scalar3NF placement=W1 kappa_fm2=2.0 strength=-4.0 regulator=none source=model
    term label=4nf-w1 kind=Model4NF placement=W1 kappa_fm2=1.2 strength=1.5 regulator=none source=model

H0/W1 many-body parameters are taken from the resolved inventory; use
`--term b,kappa,g` (job key `term`) to override the H0 many-body list and
`--term-w1 b,kappa,g` (job key `term_w1`) to override the W1 list.
`--no-h0-3nf`/`--no-h0-4nf` and `--no-w1-3nf`/`--no-w1-4nf` remove the
corresponding H0/W1 term after these overrides and are used when the term
is intentionally absent/disabled (for example A=2 disables both W1
terms). `gausscode-cgv2 manybody --inventory FILE [--basis FILE]` prints
the effective inventory terms (`h0_3nf`, `h0_4nf`, `w1_3nf`, `w1_4nf` as
`kappa_fm2,strength_MeV` or `none`), applying any `--term`/`--term-w1`
and disable flags supplied. Set 1 adds
`term label=table-w1 kind=NNTablePotential placement=W1 strength=1
regulator=... source=... table=nn_w1.txt`; Set 2 replaces the H0
`NNCommon` term with `kind=SeparablePair placement=H0`.

**H0 pair scattering targets and independent ranges (R199).** The H0
pair can be specified by low-energy observables instead of strengths:
`NNCommon` (Set 0/1) accepts a common `a_fm` and/or `re_fm` with
optional `range_fm`; `SeparablePair` (Set 2 H0) accepts per-channel
`singlet_a_fm`, `singlet_re_fm`, `singlet_range_fm`, `triplet_a_fm`,
`triplet_re_fm`, `triplet_range_fm` (a common `range_fm` supplies `R`
for a channel that omits its own). Exactly two of `{a, r_e, R}` are
required per channel/common set; targets cannot be mixed with strengths
or `vc`/`vsigma`; W1 targets are rejected (W1 is a perturbative
placement). The inversion uses `K = (hbarC)^2/mN` from the fixture
`physconst` (default constants when no basis is given) and accepts only
the attractive branch (`g < 0`): targets whose only solution is
repulsive (`a > 0` with `r_e <= 0`, including `r_e = 0`) are rejected
with `targets have only a repulsive-branch solution (g > 0)`, and
targets with no separable Gaussian solution (for example
`0 <= 2a/(pi r_e) <= 1`) are rejected too. `a_fm = 0` is rejected as a
degenerate free pair (`g = 0`, `r_e` undefined; specify strengths
directly). For Set-2 targets with a common `range_fm`, `pair_targets`
records it as a leading `R=<fm>;` before the channel segments, and
`pair_observables` clamps tiny round-off magnitudes (`<= 1e-12 fm`,
relative to a display of forward values) to `0.0`. Mixing targets and
strengths in the same term is rejected (no silent precedence). Job/CLI
`pair_h0_*` overrides replace the inventory H0 pair entirely, whether it
was given by strengths or targets; partial override sets are rejected by
the exactly-two rule and never fall back to the inventory `R`/`g`.
There are no strength job keys. The resolved H0 pair always exposes its
forward observables (R201): `capabilities`/`job --check` print
`pair_observables: h0:common:a=...,re=...` (or `h0:singlet:a=...,re=...;
triplet:a=...,re=...` for Set 2) for both target- and strength-specified
pairs, and every run record carries `pair_observables=...`;
`pair_targets` appears only when targets were used. R202 adds native
default H0 pair targets owned by the C++ force-set layer and derived
from the Nijmegen PWA 1995 S-wave parameters (fm): `a_1S0 = -23.739`,
`r_e,1S0 = 2.680`, `a_3S1 = 5.420`, `r_e,3S1 = 1.753`. Sets 0/1 use the
SU(4) average `1/a = (1/a_1S0 + 1/a_3S1)/2` (`a = 14.04720563349528 fm`)
and `r_e = (r_e,1S0 + r_e,3S1)/2 = 2.2165 fm`; Set 2 uses the
per-channel experimental values. `gausscode-cgv2 defaults --force-set
0|1|2` prints job-style lines (`force_set = N` plus `pair_h0_a_fm`/
`pair_h0_re_fm`, or the four `pair_h0_singlet_*`/`pair_h0_triplet_*`
keys) without an inventory or basis, and `capabilities`/`job --check`
print `pair_default_targets: ...` for the set. `manybody --inventory
FILE [--basis FILE]` prints `h0_3nf`, `h0_4nf`, `w1_3nf` and `w1_4nf`
as `kappa_fm2,strength_MeV` or `none` (with `--term`/`--term-w1` and
`--no-h0-*`/`--no-w1-*` applied when supplied). Example Set-2 H0 term:
`term label=pair-h0 kind=SeparablePair placement=H0 singlet_a_fm=-18.9
singlet_re_fm=2.75 triplet_a_fm=5.42 triplet_re_fm=1.753
regulator=separable source=model`. Set-2 H0 `SeparablePair` strengths
may also be given with independent `singlet_range_fm`/`triplet_range_fm`
directly. `pairForceRecord` keeps `...range:R` for equal ranges and
emits `singlet:gs,triplet:gt,range_s:Rs,range_t:Rt` when they differ.

| set | H0 | W1 |
|---|---|---|
| Set 0 (`force_set=0`, `h0_model=su4-common`) | one `NNCommon` SU(4)-common separable Gaussian 2NF (equal singlet/triplet strengths, common `R_H0`); optional H0 `Scalar3NF`/`Model4NF` | one `SeparablePair` central+spin-spin separable 2NF (independent singlet/triplet strengths, common `R_W1`); `1S0`/`3S1` `DerivativeContact` terms; required `Scalar3NF`/`Model4NF` unless removed by `--no-w1-3nf`/`--no-w1-4nf`; no table |
| Set 1 (`force_set=1`, `h0_model=su4-common`) | same structure as Set 0 with independent explicit parameters | Set-0 W1 terms plus exactly one standalone incremental `NNTablePotential` (`table-w1`; no H0 table) |
| Set 2 (`force_set=2`, `h0_model=separable-singlet-triplet`) | one `SeparablePair` central+spin-spin separable 2NF (common or independent singlet/triplet `R_H0`); optional H0 `Scalar3NF`/`Model4NF` | independent `SeparablePair` (common `R_W1`); `1S0`/`3S1` `DerivativeContact` terms; required W1 `Scalar3NF`/`Model4NF` unless disabled; no table |

All pair terms use separable Gaussian regulators; all strengths and
ranges are supplied externally. H0 3NF/4NF are optional and absent unless
listed; W1 3NF/4NF are required unless disabled (`--no-h0-3nf` /
`--no-h0-4nf` and `--no-w1-3nf`/`--no-w1-4nf` remove the corresponding
term before validation; explicit zero strength is present and distinct
from disabled). Every Set 0/1/2 W1
uses only the `1S0` and `3S1` derivative-contact channels for all
systems; the `3P0` and `SD` derivative-contact channels remain
legacy-path capabilities. `FittedShift` and W2 terms are rejected in the
new schema. The harmonic trap stays in H0 for every set/system:
`h0 >= 0` for A=2,3,4 and `h0 > 0` for A=5,6.

- **A=2 channel path:** a spin-local X/R basis fixture, no `--sector`,
  and `force_set` inventory; each trap yields one `1S0` row
  (`twoS=0,twoT=2`) and one `3S1` row (`twoS=2,twoT=0`). The radial
  `d=1` basis is channel resolved; Set 0/1 map `NNCommon` to the
  equal-strength separable H0, Set 2 uses the H0 `SeparablePair`. Only
  the `1S0`/`3S1` derivative contacts and (Set 1) S-wave `1S0`/`3S1`
  table blocks are used; `3P0`/`SD` contacts are legacy-only and
  non-S-wave table blocks are rejected; 3NF/4NF are absent (pass
  `--no-w1-3nf --no-w1-4nf`). Legacy dense deuteron paths are unchanged.
- **Set-1 standalone W1 table:** `table-w1` is incremental with no H0
  table; `--nn-table-w1 PATH` (job `nn_table_w1`) supplies or overrides
  it. Set-1 records write `inventory_tables=table-w1:<sha>` (no H0 or
  contact source-table entries), `nn_tables=w1:<sha>`,
  `w1_table_sha256=<sha>`, empty `h0_table_sha256=`,
  `pieces=incremental`, and W1 `consumed_blocks`/`ignored_blocks`; CSV
  fills `pieces`, empty `h0_table_sha256`, `w1_table_sha256`, and block
  columns. `--pt-report` prints the `table W1` provenance, per-block
  mode-specific coverage, and the same consumed/ignored lists. W1 table
  block capabilities (also in the
  [force-set capability matrix](forces.md#force-set-capability-matrix)):
  A=2 only S-wave 1S0/3S1; A=3,4 named
  1S0/3S1/SD/DS/D3D1/3P0 plus valid pw/scalar; A=5 P full
  linear-kernel set; A=5/6 S/L0 only 1S0/3S1; A=5/6 SD response S-wave
  plus SD/DS/D3D1 and L0<->L2 scalar/pw (rejecting 3P0/L=1-only blocks
  and malformed/out-of-coverage blocks).
- **A=5,6 component policy:** perturbation runs use one selected
  internal cluster component (A=5 components 0..3, A=6 components 0..5);
  W1 pair/table/contact sources must be component-diagonal in that
  path, and cross-component blocks are rejected with an explicit
  capability error. All-component A=6 perturbation remains future work.
- **Records/CSV:** new force-set records carry `force_set`, `h0_model`,
  `parameter_set`, `three_nf`, `four_nf` (placement list), `pair_h0`,
  `pair_w1`; the perturbative CSV appends
  `force_set,h0_model,parameter_set,three_nf,pair_h0,pair_w1` after the
  41 legacy columns (47 total; `prescription` is empty and `four_nf`
  carries the placement list). Runnable committed examples for all three
  sets and A=2-6 live in `examples/force-sets/` (see its README).


### Inventory term kinds

| kind | keys | placement | notes |
|---|---|---|---|
| `NNCommon` | `strength`, `range_fm`, `fitted=yes`; or H0 targets `a_fm`/`re_fm` (+ optional `range_fm`) | H0 | `su4-study` H0; Set 0/1 H0 in force-set schema (maps to SU(4)-common separable pair); targets resolve to equal singlet/triplet strengths and a common range |
| `SeparablePair` | `singlet_strength`, `triplet_strength` (or `vc`/`vsigma`), `range_fm` (or Set-2 H0 `singlet_range_fm`/`triplet_range_fm`); or Set-2 H0 `singlet_a_fm`/`singlet_re_fm`/`singlet_range_fm`/`triplet_a_fm`/`triplet_re_fm`/`triplet_range_fm` | H0/W1 | force-set schema: one per placement; Set 0/1 W1, Set 2 H0+W1; no `strength=` or channel; targets only for H0; W1 requires a common `range_fm` |
| `NNSinglet`, `NNTriplet` | `strength`, `range_fm` | H0 | `ppi-inspired` legacy only; separable 1S0/3S1 projectors |
| `Scalar3NF` | `kappa_fm2`, `strength`, `placement=H0\|W1` | H0/W1 | legacy H0 matched to `--term 3,kappa,strength`; force-set H0 optional, W1 required unless `--no-w1-3nf` |
| `Model4NF` | `kappa_fm2`, `strength`, `placement=H0\|W1\|W2` | H0/W1/W2 | legacy H0 or W1/W2; force-set H0 optional, W1 required unless `--no-w1-4nf`; A=3 zero matrix element, A=2 rejected; legacy W1/W2 routed through `SectorOperatorGroup::manyBodyTerms` |
| `OPE` | `channel=central\|tensor\|3P0`, `strength`, `table=` | W1/W2 | legacy analytic OPE table; `3P0` maps the table `p30` block to an L=1 pair-wave source (`pairWaveTerms`, l'=l=1, s=1, j=0, t=1) |
| `DerivativeContact` | `channel=1S0\|3S1\|3P0\|SD`, `strength`, `table=` | W1/W2 | legacy W1/W2; force-set W1 uses only `1S0` and `3S1` for all systems; `3P0`/`SD` are legacy-only |
| `FittedShift` | `shifts=LABEL`, `channel=`, `strength`, `table=`, optional `kappa_fm2` | W1/W2 | legacy prescription only; rejected in force-set schema; shifts a fitted term in an earlier placement (`NNSinglet`/`NNTriplet`/`OPE`/`DerivativeContact`/`Scalar3NF`/`Model4NF`); NNSinglet/NNTriplet need an attached unit separable table; many-body shifts use the base kappa and need no table |
| `NNTablePotential` | `placement=H0\|W1\|W2`, `strength=1`, `table=` | explicit | legacy `table-driven` H0/W1/W2 pieces; Set 1 standalone incremental W1 `table-w1` only (no H0 table; `--nn-table-w1` override/supply); Set 0/2 reject |

Prescription defaults: `su4-study` takes exactly one `NNCommon` and
optional `Scalar3NF`/`Model4NF` (H0), with optional W1/W2 perturbations
including `Model4NF` and `FittedShift` of `Scalar3NF`/`Model4NF`;
`ppi-inspired` takes `NNSinglet` + `NNTriplet` + `Scalar3NF` (H0),
optional `Model4NF` (default W1, or explicit H0/W2) and W1/W2
perturbations; `table-driven` takes one H0 and optional W1/W2
`NNTablePotential` terms plus optional `Scalar3NF` (no 4NF, no
singlet/triplet terms). `NNCommon` has no shift mapping: spin-split
corrections require `ppi-inspired`.

### Legacy production PPI fit preset (R100)

`PpiProduction.h` exposes `ppiProductionFit()` and
`ppiProductionInventory(grid, angularOrder)`. The preset uses the
Gaussian power-2 PPIG400 fit to Nijmegen partial-wave phase shifts
(`Lambda = 400 MeV`, legacy LECs in
`nnscat/src/pots/chengdu_data.f90`, converted with `(hbar c)^3/m_N`):
the fitted 1S0/3S1 contacts map to `SeparablePairForce` strengths at
`R = 2 hbarC/Lambda = 0.986634902 fm` (`g_s = -40.489485162 MeV`,
`g_t = -56.114488569 MeV`), and one scalar separable 3NF at
`kappa = Lambda^2 = 4.109103140 fm^-2` is fitted to
`B(3H) = 8.4818 MeV` on `trialShapes(3, spin-local range R, 80 shapes,
seed 38603)` (`g_3 = 36.506591799 MeV`). Its W1 `FittedShift` (`3nf-w1`,
same `kappa`) has `delta g_3 = -8.976018381 MeV`, fitted on the same
N=80 basis so that `E0 + E1 = -8.4818 MeV` (the H0 3NF stays iterated in
H0). The returned ordered `ppi-inspired` inventory contains H0
(`nn-singlet-h0`, `nn-triplet-h0`, `3nf-h0`), W1 `3nf-w1` plus OPE
central/tensor/3P0, fitted pair-strength shifts (`nn-singlet-w1`,
`nn-triplet-w1`) and derivative contacts (`c2s-w1`, `c2t-w1`, `c2sd-w1`,
`cp0-w1`: 1S0/3S1 Q^2, SD, 3P0), and W2 contact kernels
(`c-w2-1s0`, `c-w2-3s1`, `c-w2-sd`, `c-w2-3p0`). Every term carries a
provenance `source`/`regulator` string; `sectorSpecFromInventory` needs
a zero-strength `spin-local` basis spec with `force.terms` matching the
returned H0 3NF term. The committed production fixture
`cpp/tests/fixtures/ppi/triton_ppig400.txt` stores the production
triton pair/H0-term force and 12 trial shapes; `TestProductionBasis`
pins the fit anchors (including the W1 3NF shift), fixture row, N=80
H0/W1 binding rows and N=4/6 W1/W2 rows. Production 4NF, cutoff refits
and uncertainty estimates remain calibration follow-ups under O26; 4NF
placement stays configurable in the PPI inventory.

## Derivative contacts and OPE

Both are analytic pair tables written in the `gausscode-nn-table v1`
format and attached to `DerivativeContact`/`OPE`/`FittedShift` inventory
terms. Build them with `EftOperators.h` and `writeNNTable`:

- `EftRegulator{lambdaMev=600, power=2}` (`f(p)=exp(-(p/Lambda)^power)`).
- `EftContactCoefficients{c2sMevFm5, c2tMevFm5, cp0MevFm5, c2sdMevFm5}`
  (MeV fm^5): 1S0 `C2s (p'^2+p^2)`, 3S1 `C2t (p'^2+p^2)`, 3P0
  `CP0 p'p`, SD `-C2SD p^2`, DS `-C2SD p'^2`; `eftContactTable(grid,
  coeff, regulator)` writes the blocks.
- `EftOpeConstants{gA=1.29, fpiMev=92.4, mpiMev=138.03}`;
  `eftOpeTable(grid, constants, regulator, EftOpePart::Central|Tensor,
  angularOrder)` (also `Both`); `eftOpeChannelBlocks` for arbitrary
  channels.

Example inventory terms:

    term label=contact-1s0 kind=DerivativeContact channel=1S0 \
         strength=1.0 regulator=gaussian source=analytic-contacts \
         table=contact_1s0.txt
    term label=shift-s kind=FittedShift shifts=nn-singlet-h0 channel=1S0 \
         strength=-0.5 regulator=none source=fitted \
         table=unit_singlet.txt
    term label=ope-t kind=OPE channel=tensor \
         strength=1.0 regulator=gaussian source=analytic-ope \
         table=ope_tensor.txt

A `DerivativeContact` term multiplies the attached table's matching block
by `strength` (coeff `C2s = strength` in MeV fm^5); `channel=3P0`
multiplies the `p30` block and enters as an L=1 `3P0` pair-wave source
(`pairWaveTerms`) in legacy paths. In the force-set schema every Set
0/1/2 inventory requires exactly the `1S0` and `3S1` `DerivativeContact`
terms in W1 for every system; a missing channel is a validation/
capability error. The `3P0` and `SD` contact channels remain
legacy-path capabilities and are not part of the predefined sets.
`OPE channel=3P0` uses the same L=1 mapping on the attached OPE table's
`p30` block. `FittedShift` of `NNSinglet`/`NNTriplet` multiplies the
attached unit table's `s1s0`/`s3s1` block by the shift in MeV.

## Momentum-space NN tables

Text format `gausscode-nn-table v1` (`Momentum.h`): grid `p`, `w`
(fm^-1), header provenance, `block 1S0|3S1|SD|DS|D3D1|3P0|scalar:<l>|
pw:<lp>,<l>,<s>,<j>,<t>` sections (MeV fm^3, Y-projected).

- Solve/SVM flag: `--nn-table PATH` (job `nn_table`). SU(4) paths
  (A=2..6): only the 3S1 S-S block, L=0 pair channel (A=5 S channel
  only). Spin-local dense solves A=3,4: 1S0 and 3S1 blocks; A=6 (L=0)
  and A=5 S spin-local cluster solves: 1S0 and 3S1 L=0 blocks only
  (other angular channels ignored). A=5 P spin-local cluster solves
  consume 1S0/3S1 plus 3P0, SD/DS/D3D1, generic `pw:` and `scalar:<l>`
  blocks through the linear cluster pair kernel (R88). The A=5/A=6
  dense D/SD cluster orbital solves consume the generic named/pw/scalar
  blocks through the scalar-quadratic and quadratic-quadratic cluster
  kernels (R92); their SD L=0 block additionally uses 1S0/3S1. Explicit-
  sector solves reject `--nn-table` (table-driven inventory supplies
  their pair blocks). Cannot be combined with `--inventory` or `--iterate-tensor`
  (the spin-local A=5,6 direct path accepts the flag and the A=5,6
  spin-local SVM accepts L=0 1S0/3S1 blocks; the optional A=5,6
  perturbative driver takes its tables from `--inventory`). Non-zero
  ignored blocks warn.
- Set-1 standalone W1 table: a single `NNTablePotential` term
  `placement=W1` with an attached incremental table (no H0 table);
  `--nn-table-w1 PATH` supplies or overrides it. W1 table blocks are
  appended to the explicit/cluster/channel W1 source groups; the
  per-system/channel block capability and record/CSV provenance are in
  the [force-set section](manual.md#force-set-schema-and-sets-o44) and
  [`forces.md#force-set-capability-matrix`](forces.md#force-set-capability-matrix).
- Legacy table-driven PT: `NNTablePotential` terms with explicit
  `placement=H0|W1|W2` and `table=PATH`; `pieces = incremental` (each
  designated table is the perturbation piece at its slot) or
  `cumulative` (each designated table is the potential through its
  slot). The H0 table is the S-wave pair operator (L=2 quadratic l=0);
  W1/W2 tables are the perturbation pieces; `--iterate-tensor` iterates
  the H0 tensor. Coverage is reported by `tableCoverage`: it consumes
  1S0/3S1/SD/DS/D3D1, 3P0, valid `pw:` blocks with l <= 6 and
  `scalar:<l>` with l <= 6; other blocks are reported as ignored, a
  non-zero ignored block warns and `--nn-require-coverage` fails the
  run.
- **L=1 reference policy (R100)**: `--l1-reference` is deliberately an
  S-wave-only reference H0 (1S0/3S1). P/D/F/scalar/`pw:` blocks in
  the same table are reported as ignored by `tableCoverage(table, 1)`,
  warn when nonzero, and fail under `--nn-require-coverage`; no
  total-J/component-aware P-wave L=1 reference H0 is planned (O42).
  Dynamical L=1 response and Stage A/B pair-wave sources still consume
  the full 3P0/`pw:`/`scalar:` blocks, including OPE `channel=3P0` and
  `DerivativeContact channel=3P0` (`pairWaveTerms`).
- Stage B extras: `--iterate-tensor` (`--stage-b`, job key
  `iterate_tensor`/`stage_b`) requires a table-driven inventory and
  builds L=2(J') diagonal pair-wave blocks for all coupled transforms;
  `--response-svm` and `--response-candidates` also work on Stage B.
- Producer (built with `-DGAUSSCODE_NN2B_DIR`):
  `ExportNN <preset> <piece> <Lambda_mesh_MeV> <n> <nTail> <outfile>
  [key=value ...]`, `ExportNN --eval <preset> <piece> <pp> <p>`, with
  `channels=<labels>` or `channels=@gen(<jmax>,<lmax>)`.
- Committed tables: `cpp/tests/fixtures/nn/` (the mmwly_600 and
  pionlessG_600 designated table sets plus `ope_600_all` with 9
  channels).

## Basis generation and import

- `gausscode basis <system> --out FILE [--kind separable|local|spin-local]
  [--family compact|trial] [--shapes N] [--seed N] [--range FM]
  [--strength MEV] [--spin-strength MEV] [--separable-pair GS,RS,GT,RT]
  [--alpha-shapes N]
  [--core-shapes N] [--relative-widths N] [--traps MW ...] [--levels N]
  [--overlap-tolerance T] [--add-shapes FILE [--add-directions FILE]]`.
  A=3,4 use compact/trial shapes; A=5,6 build cluster products from an
  A=4 alpha core and require positive traps.
- `gausscode basis import <system> --out FILE --widths FILE
  [--directions FILE] [--alpha-widths FILE] [--l2-widths FILE
  --l2-directions FILE] [--l1-widths FILE --l1-directions FILE]
  [--kind ...] [--range ...] [--strength ...] [--spin-strength ...]
  [--separable-pair GS,RS,GT,RT] [--sector L,twoS,twoJ,twoT,parity]
  [--traps MW ...]`. Writes schema
  v3/v4/v5/v6 fixtures (v4 adds `sector`; v5 `l2Basis` for Stage B;
  v6 `l1Basis` for L=1); `--sector` and the v5/v6 L=2/L=1 blocks require
  `--kind spin-local` on A=3,4; A=5,6 `spin-local` imports use physical
  fm^-2 widths with `--alpha-widths`.
- Widths are row-major d*d matrices (d=A-1), physical fm^-2 for the
  SU(4) paths and X/R (divided by rangeFm^2) for spin-local sectors.

## Reference and response SVM

    gausscode svm <deuteron|triton|alpha|n-alpha|a6> --basis FILE \
        --out FILE [options]

Options: `--shapes N`, `--batch B`, `--max-batches N`, `--seed N`,
`--seeds S1,S2,...`, `--tolerance T`, `--observable-tolerance T`,
`--level K` (subspace objective, default 0), `--checkpoint PATH`,
`--resume`, `--candidates FILE [--native-stream]`, `--record PATH`,
`--channel S|P|D|SD` (n-alpha; a6 accepts D|SD; D/SD select the dense
cluster quadratic L=2/SD reference SVM), `--separable-pair GS,RS,GT,RT`
(direct-H0 separable singlet/triplet pair force; rejected with
`--inventory`), `--inventory FILE` (table-driven H0 table in H0;
A=3,4 spin-local fixture, and A=5,6 Stage B cluster with
`--channel SD --iterate-tensor`), `--nn-table FILE` (SU(4) L=0 3S1
block; spin-local A=5,6 cluster SVM accepts L=0 1S0 and/or 3S1 blocks,
or generic named/pw/scalar blocks for D/SD),
`--iterate-tensor` (aliases `--iterate_tensor`, `--stage-b`;
Stage B coupled reference, requires table-driven `--inventory`; A=5,6
cluster requires `--channel SD`),
`--l1-reference` (alias `--l1_reference`; separate v6 L=1 reference,
triton/alpha spin-local fixture). `--seeds` cannot be combined with
`--checkpoint`/`--resume`; `--nn-table` cannot be combined with
`--inventory` or `--iterate-tensor`; `--l1-reference` is incompatible
with `--iterate-tensor`. Cluster D/SD SVM uses the fixture `l2Basis`
when present (otherwise the primary basis as L=2; nonzero directions
required), appends candidate shapes to both bases with deterministic
fallback L=2 directions, writes a v5 fixture with the accepted L=2 basis,
and records `cluster_channel`, `l2_shapes`, `l2_rank` (plus
`svm_channel`). Checkpoints store the L=2 basis. Response-SVM selection
lives in the perturbative solve (`--response-svm`, `--response-candidates FILE`).

## Python report (O47)

`scripts/gausscode_report.py` is a standalone post-processing tool
(standard library core, no solver invocation, no legacy imports):

    python scripts/gausscode_report.py FILE [FILE ...] [options]

It reads gausscode CSV files by header name (both the 16-column dense
and 47-column perturbative schemas):

- `--columns name1,name2,...` selects and reorders columns;
- `--filter col=value[,value]` is repeatable and matches by exact text
  or numeric value (for example `--filter shapes=902 --filter
  h0_mev=0.5`);
- `--sort col[:asc|desc]` is repeatable and numeric-aware (also sorts
  `--compare` delta rows when given with `--compare`);
- `--format text|markdown` selects aligned text (default) or a Markdown
  table;
- `--list-columns` prints the first file's column names;
- `--compare FILE_A FILE_B` aligns rows on the key columns (default
  `system`, `channel`, `h0_mev`, `index`; override with `--key
  c1,c2,...`) and prints `d_<column>` numeric deltas with a
  `summary: max |d_<column>| = ...` line; non-numeric common columns
  are skipped;
- multiple files without `--compare` stack rows in order and prepend a
  `source` column when the headers match;
- `--plot x_col,y_col --plot-out PATH` optionally writes an X/Y plot
  when matplotlib is installed (first file only; uses the filtered and
  sorted rows before `--columns` selection).

Errors (unknown columns, missing files, mismatched keys) exit 2 with a
message on stderr.

## Python job runner (O47)

`scripts/gausscode_run.py` is a thin runner around `gausscode job`
(job files stay the source of truth; no physics defaults are parsed):

    python scripts/gausscode_run.py TARGET [TARGET ...] --out DIR \
        [--binary PATH] [--record] [--threads N] [--workers N] \
        [--dry-run] [--fail-fast] [key=value ...]

- Targets are presets (`a2`/`deuteron`, `a3`/`triton`, `a4`/`alpha`,
  `a5`/`nalpha`, `a6`) mapping to `examples/jobs/*.job`, or explicit
  `.job` paths; `--job FILE` (repeatable) overrides positional preset
  targets.
- Trailing `key=value` overrides are forwarded unchanged to `gausscode
  job`; the runner appends `csv=<run>/output.csv`, `format=table` and
  (with `--record`) `record=<run>/record.txt` so each run writes into
  `DIR/<target>/` (`output.csv`, `record.txt`, `job.txt`, `command.txt`,
  `run.log`). `DIR/summary.json` records status, return code, command
  and output paths.
- Preflight checks the binary (`cmake --build build --parallel`) and the
  job's `basis` fixture; a missing generated fixture prints the setup
  command (`ctest --test-dir build -R ExportFixtures`) instead of
  generating data.
- `--dry-run` prints the exact command/environment without creating
  files; `--threads N` sets `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS=1`
  is the default for child runs, and `--workers N` runs independent
  targets in parallel (with `OMP_NUM_THREADS=1` unless `--threads` is
  given). `--fail-fast` stops at the first failed target (remaining
  targets are reported as skipped); the default continues and exits
  nonzero if any target failed.

## Python UI (`gausscode_ui`)

`scripts/gausscode_ui.py` (executable, standard library only) is the
deuteron-first UI over the native job commands. It works from any
working directory: job paths are tried against the current directory and
then the repository root, job-internal paths resolve against the
repository root, and the native child runs with the repository root as
its cwd. `system = deuteron` and `system = triton` (A=3) jobs are
supported; other systems and the `state` job key are rejected with "not
supported by the UI yet". Exit codes are 0 (ok) and 2 (any problem).
Every command has `--help` with examples.

    ./scripts/gausscode_ui.py describe JOB [--no-probe] [--binary PATH]
    ./scripts/gausscode_ui.py run JOB [--out DIR] [--force] [--binary PATH]
    ./scripts/gausscode_ui.py deuteron new --set 0|1|2 [options] [--out JOB]
    ./scripts/gausscode_ui.py interactive [--job BASE]
    ./scripts/gausscode_ui.py a3 new --set 0|1|2 [options] [--out JOB]
    ./scripts/gausscode_ui.py a3 interactive [--job BASE]
    ./scripts/gausscode_ui.py basis list [--dir DIR] [--all] [--full-hash] [--no-hash]
    ./scripts/gausscode_ui.py basis check [SYSTEM] [--out FILE] [--dir DIR] [--binary PATH]
    ./scripts/gausscode_ui.py basis create|refresh SYSTEM [--out FILE] [--dir DIR] [--binary PATH] [native options...]

`describe` lists every dependency of the job - job file, basis fixture,
cgv2 inventory, inventory `table=` paths resolved relative to the
inventory directory, optional `nn_table_w1`/`nn_table` - with
repo-relative paths (absolute when outside the repository), existence
and a 12-character SHA-256 prefix on screen, plus the binary, the job
options (one `  key = value` line each under an `options:` heading;
path-valued keys use the same relative display rule), output redirect
note, the exact run command and, for cgv2 jobs (a job with an `inventory`
key), the verbatim output of `gausscode-cgv2 job JOB --check`. All
filenames printed on screen - manifest, options, probe command, problems,
`run` paths, the interactive review `binary` line and the interactive
`run dir` (and missing-binary message) - are repo-relative when inside the
repository and absolute otherwise; the saved `manifest.txt` keeps
absolute paths and full hashes, and the native `job=` record stays as
passed. A probe that exits 0 without printing a capabilities block (for
example a cgv1 binary passed with `--binary`) is reported as an
unsupported binary, not as ok. The probe is skipped when an input or
binary is missing or with `--no-probe`; dense cgv1 jobs (no `inventory`
key) have file checks only. Missing generated fixtures hint
`ctest --test-dir build -R ExportFixtures`; missing binaries hint
`cmake --build build --target gausscode-cgv2` or `... --target
gausscode`. Problem lines use the relative display path on screen
(`missing basis fixture: examples/...`) and absolute paths in the saved
manifest.

`run` does not re-run the probe: it writes `job.txt` (snapshot) and
`manifest.txt` (absolute inputs, full hashes, command, `preflight: ok`,
plus `run: exit N`, `result: ok|failed` and `csv: written|missing`
appended after the run) into the run directory before starting, invokes
`[binary, "job", JOB, csv=<dir>/out.csv, record=<dir>/out.rec,
format=table]` with absolute paths and captures the log in `run.log`.
The summary copies the selected CSV values verbatim (no rounding or
reformatting), one physics `label: value` line per quantity with one
block per channel separated by a blank line, preceded by `stop level:
<level>` for force-set rows. Selected CSV columns and their display
labels: `channel`; `e0_mev` `E0_MeV`, `e1_mev` `E1_MeV`, `e2_mev`
`E2_MeV`, `cumulative_mev` `E_cumulative_MeV`, `matter_radius_fm` `r_m_fm`,
`delta_matter_radius_fm` `Δr_m_fm`, `point_proton_radius_fm` `r_p_fm`,
`charge_radius_fm` `r_ch_fm`, `delta_charge_radius_fm` `Δr_ch_fm`,
`pair_h0` `pair_H0`, `pair_w1` `pair_W1` (47-column force-set rows; CSV
read by header with `scripts/gausscode_report.read_csv`); `channel`,
`h0_mev` `h0_MeV`, `energy_mev` `E_MeV`, `matter_radius_fm` `r_m_fm`,
`charge_radius_fm` `r_ch_fm`, `force`, `range_fm` `R_fm`,
`strength_mev` `g_MeV` (16-column dense rows). Pair values are formatted
for display with physics symbols and units: `common:<g>,range:<R>` →
`g_s = g_t = <g> MeV, R = <R> fm`, `singlet:<g_s>,triplet:<g_t>,range:<R>`
→ `g_s = <g_s> MeV, g_t = <g_t> MeV, R = <R> fm`, and
`singlet:<g_s>,triplet:<g_t>,range_s:<Rs>,range_t:<Rt>` →
`g_s = <g_s> MeV, R_s = <Rs> fm; g_t = <g_t> MeV, R_t = <Rt> fm`
(values themselves unchanged). When the native record carries
`pair_observables=...` (every cgv2 run), each channel block also ends
with `H0 a/r_e: a = <a> fm, r_e = <r_e> fm` (or `1S0 a = ... fm,
r_e = ... fm; 3S1 a = ... fm, r_e = ... fm` for Set 2), derived from the
record rather than the CSV. CSV headers, record tokens and job keys keep the lowercase
machine names (`e0_mev`, `pair_h0`, ...). The default directory is
`runs/<parent>-<stem>-<timestamp>/` (git-ignored); `--out DIR` is
resolved against the caller's cwd and must not already exist unless
`--force` is given. `csv`/`record` job keys are redirected into the run
directory; on failure the log tail is printed and the exit code is 2.
The printed `saved:` block uses repo-relative names for files under the
repository (for example `runs/set0-deuteron-.../out.csv`) and absolute
names for outside directories such as temporary `--out` targets.

`deuteron new` starts from the committed
`examples/force-sets/setN/deuteron.job` template (the A=2 `no_w1_3nf`/
`no_w1_4nf` keys come from the template), applies `--set`, `--inventory`,
`--basis`, `--trap` (job key `omega0`), `--stop-at` (default `H0`),
`--overlap-tolerance` and the H0 pair target flags `--a`/`--re`/`--R`
(Sets 0/1) or `--singlet-a`/`--singlet-re`/`--singlet-R` and
`--triplet-a`/`--triplet-re`/`--triplet-R` (Set 2) (only given optional
keys are written) and emits
the job with a commented dependency manifest header. With no target
flags it queries `gausscode-cgv2 defaults --force-set N` (via
`--binary PATH` when given; a missing binary is exit 2 with the build
hint and the `--no-default-targets` alternative) and writes the set's
default target keys; explicit target flags skip that query, and
`--no-default-targets` keeps the template strengths without needing a
binary. `--out JOB` writes
a file (refusing to overwrite without `--force`, reporting write errors
as exit 2), otherwise the text goes to stdout. It never runs the job.
The `next:` hint prints `./scripts/gausscode_ui.py describe <job>` from
the repository root (an absolute launcher path from another cwd) with the
job path relative when it is inside the repository.

`interactive [--job BASE]` first asks `system [deuteron]:` (Enter keeps
deuteron; `a3`/`triton` selects the A=3 form) and then asks for `force
set` (0|1|2), `inventory` (advanced override), `basis`, `trap (ħω0, MeV)`
(h0 = ħω0, job key `omega0`), `stop level` (default `H0`; when `H0`,
the W1 many-body prompts are skipped and state-derived W1 keys are
omitted), `overlap
tolerance` (empty uses and displays the selected fixture's
`overlap_tolerance`, e.g. `[1e-8]`, falling back to the native default
`1e-8` if absent/invalid; editing `basis` refreshes the displayed
default), the H0 pair
target fields (`H0 a/r_e (fm)` plus conditional fixed-range `H0 R (fm)`
for Sets 0/1; `H0 1S0 ...` and `H0 3S1 ...` for Set 2; prefilled from the
native defaults for the
current set after the binary check; enter `none` to unset) and `run
directory`. Target values are written as
the matching `pair_h0_*` job keys and validated by the native
`job --check`; the review shows the native `pair_targets`/
`pair_observables` lines. Fixed-range `R` is prompted only when exactly
one of `a`/`r_e` is set for that common/channel pair (or `R` already has
a value from `--job BASE`): with both prefilled defaults `R` is not
asked, and clearing one of `a`/`r_e` with `none` makes the `R` prompt
appear, preserving the `a`+`R`/`r_e`+`R` workflow. The change-field menu
and review omit an inactive unset `R`. Explicit target keys from
`--job BASE` are kept as given (they are not mixed with default-filled
companions); changing `set` clears the targets and prefills the new
set's defaults; clearing all target fields with `none` falls back to
the inventory H0 strengths.
The A=3 form adds `Z (protons)`, `L (orbital)`, `S (total spin)` and
`T (isospin)` after the common fields. The change-field menu includes
`system`; switching system resets to the new system's template,
inventory, basis and target defaults, keeping the current `force set`.
`--job BASE` accepts deuteron or triton force-set jobs (the system
prompt defaults to the job's system) and must have an `inventory` key;
dense base jobs and base jobs with `state` are rejected. The overlap
default is read from the fixture's `overlap_tolerance` line for display
only; all fixture validation remains native. Keys of `BASE` outside the
form fields (for
example `nn_table_w1`) are preserved; `csv`/`record` output keys are
dropped (redirected into the run directory). Each field shows its
default; Enter keeps it, `?` shows help, `q` quits. Changing `set`
rewrites both `force_set` and the default inventory and resets the base
to the new set's template (dropping base-only keys such as
`nn_table_w1` from the old base); keeping the set unchanged preserves a
custom inventory and the base's extra keys; editing `inventory` alone
leaves `force_set` unchanged so the probe reports the mismatch. The run
directory is stored as an absolute path but displayed relative when it is
inside the repository. The review prints the fields and the
`job --check` output (problem lines use relative paths); a failed preflight
returns to the numbered change-field menu. On `Run? [Y/n, c=change,
q=quit]` invalid input or `?` re-prompts in place without re-running the
probe; the generated job is written to `<run dir>/job.txt` with the
dependency header and used as the input job. After the summary, `Again
with changed parameters? [y/N]` refreshes the run directory to a new
timestamped default (`runs/setN-deuteron-<timestamp>` or
`runs/setN-triton-<timestamp>`, with `-2`, `-3`, ... if that path already
exists or equals the previous directory) and loops back to the
change-field menu, where it can still be edited.
EOF exits cleanly; `readline` is enabled only when stdin is a terminal.

### A=3 triton/3He (`a3 new`, `a3 interactive`)

A=3 uses the committed `setN/triton.job` templates, `setN/setN.inv`
inventories and `examples/force-sets/fixtures/triton.txt`, and works
with `describe`/`run` like the deuteron path. Native isospin convention
(canonical comment in `cpp/inc/gausscode/Sector.h` and
`PerturbativeSector.h`; theory note `[eq:point-proton]`): a single
nucleon has `M_T = +1/2` for a proton and `-1/2` for a neutron, so
`two_mt = 2*M_T = 2*Z - A` and `Z = (A + two_mt)/2`; for A=3 `T=1/2`
`two_mt=-1` is 3H (Z=1) and `two_mt=+1` is 3He (Z=2).

    ./scripts/gausscode_ui.py a3 new --set 0|1|2 [--z 1|2] [--l 0]
        [--s 1/2|3/2] [--t 1/2|3/2] [options] [--out JOB] [--force]
    ./scripts/gausscode_ui.py a3 interactive [--job BASE] [--force] [--binary PATH]

Defaults are `Z=1` (3H), `L=0`, `S=1/2`, `T=1/2`; `J=S` and parity `+`
for `L=0`. `Z=1|2` maps to `two_mt=-1|+1`; `T=1/2|3/2` sets `twoT` in
the sector (total isospin, not composition; with `Z=1|2` both T values
use `two_mt=±1`). The emitted `sector` is `L,twoS,twoJ,twoT,parity`
(for example `0,1,1,1,1` or `0,3,3,3,1`); `two_mt` and `sector` are
always written explicitly. `L` is an integer; cgv2 Stage A currently
rejects nonzero `L` (`cgv2 runs use the L=0 explicit reference
sector`), so only `L=0` is accepted for now. `a3 new` and `a3
interactive` support the same H0 target fields/defaults as deuteron
(`pair_h0_*`, conditional `R`, `--no-default-targets`). `a3
interactive --job BASE` accepts only `system = triton` jobs and reads
`two_mt`/`sector` into `Z/L/S/T`; unlike `interactive`, this explicit
A=3 shortcut does not prompt for the system.

`a3 interactive` prompts the 3NF/4NF many-body terms as
`H0 3NF (kappa,strength)`, `H0 4NF`, `W1 3NF` and `W1 4NF`, with
defaults from `gausscode-cgv2 manybody` for the selected inventory and
any `--job BASE` `term`/`term_w1`/`no_*` overrides. When `stop level` is
`H0`, the W1 3NF/4NF prompts are skipped (and hidden from the
change-field menu/review), and generated jobs omit state-derived W1
keys; choosing `W1`/`W2` reveals them again. Enter keeps the
default, `no` disables, and `kappa,strength` sets/overrides; numeric
terms are written as `term`/`term_w1` (`b,kappa,strength` lists), while
`no` writes `no_h0_* = yes`/`no_w1_* = yes`. For the committed A=3
inventories H0 3NF/4NF default to `no` (absent) and W1 3NF/4NF default
to their inventory values. `a3 new` defaults to `stop_at = H0`; flags
`--h0-3nf`, `--h0-4nf`, `--w1-3nf` and `--w1-4nf` take
`KAPPA,STRENGTH` or `none`; numeric flags query the inventory to
preserve unspecified terms (the native binary is required), while
`none`-only flags need no query.

### Basis management (`basis`)

Basis fixtures have three origins: the committed tiny force-set example
fixtures under `examples/force-sets/fixtures` (hand-authored with the
force-set examples in R120, no generator metadata), legacy replay
fixtures generated by `legacy/scripts/export_basis.py` via CTest
`ExportFixtures`/`ExportHeavyFixtures` (`build/fixtures`,
`build/fixtures/heavy`), and native fixtures generated by
`gausscode basis <system> --out FILE` (P8a-1 BasisGen). The UI `basis`
command manages the native generated set under `build/basis`
(git-ignored) and inspects paths, sizes and SHA-256 hashes only (no
fixture parsing):

- `basis list [--dir DIR] [--all] [--full-hash] [--no-hash]` lists
  committed examples and native bases in `--dir` (default
  `build/basis`); native directories list regular files with any suffix,
  while committed/legacy sets glob `*.txt`. `--all` also lists the
  read-only legacy `build/fixtures` and `build/fixtures/heavy` sets;
  `--no-hash` skips SHA-256 hashing for faster large listings.
- `basis check [SYSTEM] [--out FILE] [--dir DIR] [--binary PATH]` checks
  the native `build/gausscode` binary (missing hint `cmake --build build
  --target gausscode`), the five committed examples, and an optional
  native fixture (`SYSTEM` default path or `--out`; passing both
  `SYSTEM` and `--out` is rejected). Missing required inputs exit 2 with
  a `basis create` hint; an empty native directory is informational.
- `basis create SYSTEM [--out FILE] [--dir DIR] [--binary PATH]
  [native options...]` runs native `gausscode basis SYSTEM --out FILE`
  from the repository root, defaulting to `build/basis/<system>.txt`
  (`n-alpha` maps to `nalpha.txt`), creating parent directories, and
  refusing to overwrite an existing file. `--out` and `--dir` cannot be
  combined.
- `basis refresh ...` overwrites an existing fixture and reports the
  previous SHA-256 prefix; refreshing a missing file reports `created`.
- Unknown `--*` options after the UI options are forwarded verbatim in
  order to native `gausscode basis` (for example `--kind`,
  `--family`, `--shapes`, `--seed`, `--traps`, `--levels`); native
  validates them. Relative paths inside forwarded native options resolve
  against the repository root (the child runs with the repository root
  as cwd), while `--out`/`--dir` resolve against the caller's cwd.
  Systems are `deuteron`, `triton`, `alpha`, `n-alpha` and `a6`.

#### Tutorial: realistic force-set bases for A=2 and A=3

The committed `examples/force-sets/fixtures/*.txt` files are tiny smoke
fixtures used by the example jobs/tests. The UI defaults instead point to
the committed realistic spin-local bases under `examples/force-sets/bases/`:

- `examples/force-sets/bases/deuteron.txt` — 160 isotropic X/R widths
  spanning `0.05..30` (generated with `basis import`);
- `examples/force-sets/bases/triton.txt` — native trial family, 320
  shapes, seed 513.

Both use `force spin-local 2.0 0.0 0.0` (zero base force; the force-set
inventory supplies the pair force), `traps 0.0` and
`overlap_tolerance 1e-08`. This is required for the Set 0/1/2
explicit-sector path.

**A=3 (native trial generator):**

```bash
./scripts/gausscode_ui.py basis create triton \
    --kind spin-local --family trial --shapes 320 --seed 513 \
    --range 2.0 --strength 0 --spin-strength 0 --traps 0
```

This writes `build/basis/triton.txt` (or use `--out FILE`). The native
trial generator has no A=2 spin-local mode, so A=2 needs `basis import`:

**A=2 (widths import):**

```bash
python3 - <<'PY' > /tmp/deuteron_widths.txt
n, lo, hi = 160, 0.05, 30.0
for i in range(n):
    print(repr(lo * (hi / lo) ** (i / (n - 1))))
PY
./build/gausscode basis import deuteron \
    --out build/basis/deuteron.txt \
    --kind spin-local --range 2.0 --strength 0 --spin-strength 0 \
    --traps 0 --widths /tmp/deuteron_widths.txt
rm -f /tmp/deuteron_widths.txt
```

`gausscode_ui.py basis create` forwards generation options to `gausscode
basis <system>`; `basis import` (A=2 spin-local and custom-width bases) is
invoked through the native CLI directly. `basis create` refuses to
overwrite; use `basis refresh` to regenerate and report old/new hashes.
Check and list the results with:

```bash
./scripts/gausscode_ui.py basis list
./scripts/gausscode_ui.py basis check deuteron
./scripts/gausscode_ui.py basis check triton
```

To use a generated/committed basis, pass `--basis FILE` to
`deuteron new`/`a3 new` or edit the `basis` field in `interactive`. The UI
`a3` commands write the `sector = ...` key explicitly, so a generated
A=3 fixture without a `sector` line works with `a3 new`/`a3 interactive`
(use `sector=0,1,1,1,1` if editing a raw job). Always run `describe` or
`a3 new ...` preflight (`job --check`) before a long solve. The dense
legacy replay fixtures (`ctest --test-dir build -R ExportFixtures`, or
`.venv/bin/python legacy/scripts/export_basis.py --large --out
build/fixtures`) are separate: they are generated replay data with their
own force and are not a drop-in spin-local force-set basis.

## cgv2 CLI (`gausscode-cgv2`)

Thin Set 0/1/2 front end over the cgv2 force-set reader/adapter (built at
`build/cgv2/gausscode-cgv2`; `cmake --build build --target
gausscode-cgv2`):

    gausscode-cgv2 capabilities --inventory FILE [options]
    gausscode-cgv2 run --inventory FILE --basis FILE [options]
    gausscode-cgv2 job FILE [key=value ...] [--format csv|table] [--check]
    gausscode-cgv2 defaults --force-set 0|1|2
    gausscode-cgv2 manybody --inventory FILE [--basis FILE]

`capabilities` reads a `force_set = 0|1|2` inventory, validates it and
prints `force_set`, `ordering`, `pair_h0`, `pair_w1`,
`operator_character`, `context` (`quantumContextRecord`) and
`capability: ok` or the capability message (exit 0/2). It always prints
`pair_observables: ...` for the resolved H0 pair (forward `a` and `r_e`,
for both strength- and target-specified pairs), `pair_default_targets:
...` (the native default targets for the set), and, when the H0 pair was
specified by scattering targets, also `pair_targets: ...` (the raw
targets). `--particles A`
is required without `--basis`. `defaults --force-set 0|1|2` prints the
native default H0 pair target job keys (`force_set = N`, then
`pair_h0_a_fm`/`pair_h0_re_fm` for Sets 0/1 or the four per-channel keys
for Set 2) without reading any inventory or basis; `--force-set`
defaults to 0 when omitted. `--two-t T` sets the reference twice-T
used with `--two-mt M`; without it the value comes from the fixture/
`--sector`, or the ground-state value (A=3: 1, A=4: 0).

`run` materializes the resolved force set through the cgv2 adapter and
solves the Stage A perturbative driver. Rows have the cgv1 47-column
layout and match the cgv1 force-set path field for field for the same
input, including the Set-1 table provenance columns (`pieces`,
`w1_table_sha256`, `consumed_blocks`, `ignored_blocks`). `--format table`
prints the human table to stdout; `--csv PATH` always writes CSV; without
either, stdout is CSV. Options: `--force-set 0|1|2` (expected set),
`--no-h0-3nf`, `--no-h0-4nf`, `--no-w1-3nf`, `--no-w1-4nf`,
`--nn-table-w1 PATH`, `--term b,kappa,g` /
`--term-w1 b,kappa,g` (repeatable inventory overrides), `--particles A`,
`--orbital-l 0|1` (A=5 only; A=6 and A=2..4 reject non-zero),
`--channel SD` (A=5/6), `--component N` (A=5/6, required),
`--two-mt M` (A=3/4 run), `--sector L,twoS,twoJ,twoT,parity` (A=3/4;
A=2 and A=5/6 reject it), `--stop-at H0|W1|W2` (run; default `W2`),
`--trap H0`, `--overlap-tolerance T`, `--state FILE`, and the H0 pair
target overrides `--pair-h0-a-fm`, `--pair-h0-re-fm`,
`--pair-h0-range-fm` (Sets 0/1 common) and `--pair-h0-singlet-{a,re,range}-fm`,
`--pair-h0-triplet-{a,re,range}-fm` (Set 2 per channel). `--two-t` is
capabilities-only and `--stop-at` is run-only; `--stop-at H0` keeps E0
and the reference radii
only (E1 = E2 = 0, `response_dimension` 0, zero radius deltas), `W1`
keeps the first-order correction (E1, `psi1`, first-order radius deltas;
E2 = 0) and `W2` is the full second-order result. A=2 runs yield `1S0` and
`3S1` rows; A=3/4 use the explicit L=0 sector from `--basis` or
`--sector`; A=5/6 require `--component`. The committed
`examples/force-sets` fixtures have no L=2 block, so the coupled
`--channel SD` solve rejects them (as the cgv1 CLI does) with `cluster
reference is not the lowest retained state`; SD needs a fixture whose
L=0 reference is the lowest retained state. Errors exit 2 with a
`gausscode-cgv2:` message.

`job FILE [key=value ...] [--format csv|table] [--check]` reads a
cgv1-style job file (`key = value`, `#` comments, `&` continuation, the
last occurrence of a key wins) using the shared key names `system`,
`basis`, `inventory`, `force_set`, `omega0` (one trap; a list is
rejected), `levels` (must be 1), `overlap_tolerance`, `no_h0_3nf`,
`no_h0_4nf`, `no_w1_3nf`, `no_w1_4nf`, `nn_table_w1`, `term` and
`term_w1` (whitespace-separated
`b,kappa,g` lists on one line, as in cgv1), `sector`, `two_mt`,
`stop_at`, `channel`, `csv`, `record`, `format`, plus the cgv2-only keys
`particles`, `orbital_l`, `component`, `state` and the H0 pair target
overrides `pair_h0_a_fm`, `pair_h0_re_fm`, `pair_h0_range_fm`,
`pair_h0_singlet_a_fm`, `pair_h0_singlet_re_fm`,
`pair_h0_singlet_range_fm`, `pair_h0_triplet_a_fm`,
`pair_h0_triplet_re_fm`, `pair_h0_triplet_range_fm`. Target overrides
replace the inventory H0 pair specification (resolved with the fixture
`physconst`; Set 0/1 use the common keys, Set 2 the per-channel keys,
with the same exactly-two-of-{a, r_e, R} rule). `system` is required
(one of `deuteron`, `triton`, `alpha`, `n-alpha`, `a6`) and must match
the fixture's `system` line when present; `basis` and `inventory` are
required. Command-line `key=value` overrides beat the file and
`--format` beats both (so `--format` overrides a `format=` key or
override). Other keys, including cgv1-only keys and physical-constant
keys (the fixture supplies `physconst`), are rejected with the known-key
list; `two_t` is not a job key (`--two-t` stays a `capabilities` flag).
Unknown `--options` in job mode are rejected with `unrecognized option`
(only `--format`, `--check` and `--help`/`-h` are accepted).
All 15 committed `examples/force-sets/set{0,1,2}/*.job` files produce
byte-identical CSV through `gausscode job` and `gausscode-cgv2 job`; the
A=5/6 jobs need the explicit cgv2 `component = N` key (`component=0`
matches the cgv1 default; cgv1 warns about the unknown key and ignores
it). `--check` performs the same validation as a run - inventory,
fixture, capability, adapter/materialization and the `--state`
single-channel rule - without solving or writing `csv`/`record`/`state`,
and prints the same `capabilities` block (byte-identical on success);
its final line carries the verdict (`capability: ok` or the error
message) and the exit code is 0/2.

`--record PATH` writes one line of space-separated `key=value` tokens
with no whitespace inside values: `record: mode=cgv2 basis_sha256=...
basis_hash=... inventory_sha256=... inventory_tables=...
inventory_tables_sha256=... traps=... levels=1 [sector=L,twoS,twoJ,twoT,
parity] overlap_tolerance=... stop_at=H0|W1|W2 force_set=... h0_model=...
parameter_set=... iterated=... w1=... w2=... three_nf=... four_nf=...
pair_h0=...
pair_w1=... [pair_targets=...] pair_observables=... iteration=...
ordering=... context=...
[pieces=... tensor_mode=...
d_wave_probability=... nn_tables=w1:... w1_table_sha256=...
h0_table_sha256= consumed_blocks=... ignored_blocks=...]
reference_blocks=... physconst=... [state_file=... state_sha256=...]
job=PATH|- status=ok code_version=... code_commit=...`. The `ordering`
value is the compact `;`-separated form (the `capabilities` display keeps
`"; "`), `sector` appears for A=3/4, the Set-1 table fields appear when a
W1 table is present, `pair_targets` appears when the H0 pair was
specified by scattering targets, `pair_observables` is always present
(forward `a`/`r_e` of the resolved H0 pair), and `job` is the job-file path (or
`job=-` in flag mode). With independent singlet/triplet ranges the
`pair_h0`/`pair_w1` value uses `range_s:<Rs>,range_t:<Rt>` instead of
`range:<R>`; equal ranges keep the previous forms.

`--state FILE` (R180; single-channel A=3..6 Stage A runs, gated on
`checkStateExportCapability`) writes a v3 state file containing the
reference state and the reference-block slice of the first-order `psi1`
(`perturbativeReferenceExport` + `writeStateFile`; `psi1_dimension`
equals the exported map rank) and adds the `state_file`/`state_sha256`
record fields; A=2 multi-channel runs reject it. With `--stop-at H0`
there is no first-order state, so `--state` writes a v2 reference-only
state file (no `psi1` terms); `W1`/`W2` export v3. A=3/4 exports use the
`explicit-sector`/`highest-weight` convention tokens: the coefficients
are the highest-weight `(M_S=S, M_T=T)` reference coefficients, and
`--two-mt M` is recorded in the context and `twoMT` line as the physical
observable projection, not a different coefficient space. A=5/6 exports
use `cluster-internal`/`cluster`/`Cluster.h`; an A=5 P-wave export
records the lowest allowed `twoJ` (the driver does not split the
degenerate J=1/2,3/2 partners). The cgv1 `gausscode` CLI (including its
`--force-set` path) is unchanged.

## Job files and constants

`gausscode job FILE [key=value ...] [--format csv|table]`: `key = value`
lines, `#` comments, `&` continuation, last occurrence wins;
command-line `key=value` overrides; `--format` sets the stdout format
(CLI wins over the job key/override); precedence command line, job,
fixture, default. Other `--options` are rejected with `unrecognized
option` (job mode accepts only `--format` and `--help`/`-h`).
Native keys: `system`, `basis`, `omega0`, `levels`, `channel`,
`overlap_tolerance`, `term`, `separable_pair`, `eigensolver`, `lanczos_tol`,
`lanczos_restarts`, `max_memory_gb`, `csv`, `record`, `format`,
`profile`, `nn_table`, `sector`, `two_mt`, `stop_at`, `inventory`,
`force_set`,
`no_w1_3nf`,
`term_w1`, `no_w1_4nf`, `nn_table_w1`, `pt_solver`, `pt_cg_tol`,
`pt_cg_max_iterations`, `response_svm`, `response_candidates`,
`pt_report`, `nn_require_coverage`, `iterate_tensor`, `stage_b` (alias
for `iterate_tensor`).
Constants: `hbarC`, `mN` (`massN`), `mpi` (`massPi`), `gA`, `fpi`,
`massP`, `r_proton`, `r2_neutron` (defaults `hbarC=197.3269804`,
`mN=939.0`, `mpi=138.03`, `gA=1.29`, `fpi=92.4`).
