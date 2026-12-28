# Physics manual: capabilities and CLI parameters

How to select each force model, trap and solver path from the
`gausscode` CLI. Which capability is supported for which particle
number is in [`forces.md`](forces.md); build and run basics are in
[`../README.md`](../README.md); fixtures in
[`solver.md`](solver.md). Canonical interfaces: `Interaction.h`,
`OperatorModel.h`, `OperatorInventory.h`, `Momentum.h`, `EftOperators.h`,
`Fixture.h`, `Svm.h`, `PerturbativeSector.h`, `PpiProduction.h`.

R292 default/legacy split: the default build ships only the two-runner
Set-0 core CLI (`build/gausscode`, `build/gausscode-expert`; see
[Two-runner CLI](#two-runner-cli-gausscode-gausscode-expert)). The old
cgv1 dense/table/inventory CLI, cgv2 force-set CLI, standalone cgv1 apps,
Python UI/runner and advanced table/Set-1/Set-2 workflows are opt-in
legacy tools built with `-DGAUSSCODE_BUILD_LEGACY_CLI=ON`. In that build
the old cgv1 facade is `build/legacy/gausscode`, the cgv2 binary remains
`build/cgv2/gausscode-cgv2`, and old helper binaries keep their
`build/gausscode-*` names; the default `build/gausscode` is always the
new high-level runner. Unless a section explicitly addresses the
two-runner CLI, the detailed legacy command paths below describe that
opt-in build.

## Legacy cgv1 CLI: systems and solve commands (opt-in)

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

## Output formats (O47; legacy cgv1/cgv2 and shared CSV)

Solve and `job` output is CSV by default (`--format csv`, unchanged
16- or 47-column rows, CRLF endings). `--csv PATH` always writes
canonical CSV to the file; `--record PATH` and `--pt-report PATH` are
unchanged.

The cgv1 `gausscode` CLI (and its direct/legacy helper apps) uses
`--format table` (job key `format = table`; `--format csv|table` is
also accepted as a `job` CLI flag and overrides the job key or
`format=...` override) for a compact aligned text table on stdout:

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

The cgv2 app `gausscode-cgv2` has two human-readable modes (R236):

- `--format table` (job key `format = table`) prints a compact vertical
  summary modeled on the `gausscode_ui` summary;
- `--format wide` (job key `format = wide`) prints the full-width
  aligned grid above.

The summary groups results by channel and prints one quantity per line:

```text
system: triton
force set: 0 (su4-common, example-set0-triton)
trap hbar*omega0: 0.0 MeV
stop level: W2
many-body inventory:
  H0  3NF  3nf-h0  kappa=1.0 fm^-2  g=12.1012896718457 MeV
           source=fit-B3H-8.4818MeV
  W1  3NF  3nf-w1  kappa=2.0 fm^-2  g=-4.0 MeV
           source=example
  W1  4NF  4nf-w1  kappa=1.2 fm^-2  g=1.5 MeV
           source=example

channel: A=3 L=0 2S+1=2 J=1/2 T=1/2 parity=+
  E0               -7.692874 MeV
  E1              -10.021777 MeV
  E2               -0.216671 MeV
  E_cumulative    -17.931321 MeV
  r_m               2.080383 fm
  dr_m             -0.016182 fm
  r_p               2.080383 fm
  dr_p              0.050331 fm
  r_ch              2.199324 fm
  dr_ch             0.047609 fm
  pair H0        g_s = g_t = -17.0 MeV, R = 2.0 fm
  pair W1        g_s = -12.0 MeV, g_t = -6.0 MeV, R = 1.7 fm
  H0 a/r_e       a = 6.424212294744346 fm, r_e = 2.5688938135944013 fm

provenance: force_set=0 h0_model=su4-common
provenance: parameter_set=example-set0-triton three_nf=H0,W1
provenance: iteration=W1-only tensor_mode=none has_w2=false
```

Computed energies/radii use six fixed decimals with units; pair strengths
and `H0 a/r_e` preserve the native record values, with pair parameters
formatted as `g_s`/`g_t`/`R` (`R_s`/`R_t` for independent ranges).
Resolved many-body terms appear under `many-body inventory:` before the
channel block with placement, body rank (`3NF`/`4NF`), label,
full-precision `kappa`/`g` and `source`; the inventory is listed even
when `stop_at = H0` (the stop level controls evaluation, not the inventory
contents). `job --explain` prints the same terms as `manybody:` lines.
Optional proton/charge radii and response-SVM status appear only when
present. Full 47-column values and complete table provenance remain in
CSV, `--record` and `--pt-report`; `--format wide` prints the aligned
grid in the cgv2 app as well. Table/summary output covers solve and
`job` commands; `svm`, `basis` and `ExportNN` keep their existing
output.

## Trap

The retained harmonic-oscillator trap is the intrinsic hyperradial term
`(h0^2 / 2K) rho^2` in H0 with `h0 = hbar*omega0` in MeV
(`K = hbarC^2/mN`).

- Solve: `--omega0 MW ...` (job key `omega0`; a later `--omega0`
  replaces the earlier list; overrides the fixture `traps` line). Each
  value produces one CSV row with column `h0_mev`. A=2, 3, 4 accept
  `h0 >= 0`; A=5, 6 require `h0 > 0` (`--omega0 0` is rejected).
- Perturbative solve: one row per trap (A=2 yields one `1S0` and one
  `3S1` row per trap); the trap enters the reference sector (L=0, or
  L=1 or L=2 for A=3,4 in cgv2), the A=2 channel matrices, the Stage A L=2
  channels and the Stage B coupled L=2 partners; W1/W2 carry no trap.
  A=2,3,4 accept `h0 >= 0`; A=5,6 require `h0 > 0`.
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
  A=3,4 explicit perturbative driver (L=0/1/2 reference blocks) and the
  A=5,6 cluster perturbative driver (L=0 reference block): `Scalar3NF`
  is H0; `Model4NF` may be H0, W1 or W2, and a `FittedShift` of
  `Scalar3NF`/`Model4NF` adds a delta-strength projector in W1/W2 at the
  base `kappa_fm2` (a zero shift `kappa_fm2` inherits the base value; a
  nonzero one must match it). The W1 scalar 3NF shift is `FittedShift`
  of `Scalar3NF` in W1. In the explicit `L>0` primitives the spectator
  space is empty when `b = A`, so A=3 3NF and A=4 4NF vanish at L=1/L=2
  while A=4 3NF remains active; this existing projector convention is
  preserved by the two-runner core and tested for L=1/2. The SU(4)
  scalar W1/W2 source matrices are verified against an independent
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
  `--term` are rejected on this path. A sector with a non-positive
  matter-radius expectation (or a basis whose spatial antisymmetry is
  annihilated) is rejected with a clear Pauli-forbidden/zero-norm sector
  error instead of returning `r_m = 0`; the cgv2 H0 reference path applies
  the same guard (R224).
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
  units; `--family trial|compact`, `--shapes`, `--seed`). R228 extracts
  this path into the standalone `gausscode-basis` app; `gausscode basis`
  remains a compatibility alias over the shared `gausscode_cli` entry
  point. For A=5,6 use
  `basis import --kind spin-local` with physical fm^-2 widths and
  `--alpha-widths`; A=2 force-set perturbative runs use a spin-local
  X/R basis fixture (for example via `basis import deuteron --kind
  spin-local --widths ...` or a committed fixture). The SVM trial
  generator also emits anisotropic pair-deformed physical widths for
  A=5,6.
- Explicit-sector SVM: R229 extracts the driver into the standalone
  `gausscode-svm` app; `gausscode svm` remains a compatibility alias over
  the shared `gausscode_cli` entry point. `gausscode svm triton|alpha
  --basis FILE --out FILE ...` with a fixture carrying `sector` (v4) or
  via the explicit sector defaults; options `--level K`, `--seeds
  S1,S2,...`,
  `--observable-tolerance T`, `--shapes N`, `--batch B`, `--tolerance
  T`, `--max-batches N`, `--checkpoint PATH`, `--resume`, `--candidates
  FILE`, `--record PATH`. L=1 reference: `--l1-reference` (v6 fixture).

## Legacy perturbative runs and inventories (opt-in)

    gausscode deuteron --basis FILE --inventory FILE --force-set 0|1|2 [options]
    gausscode triton|alpha --basis FILE \
        --sector "L=0, S=1/2, J=1/2, T=1/2, parity=+" \
        --inventory FILE [options]
    gausscode n-alpha|a6 --basis FILE --channel S|P|SD --inventory FILE [options]

- Triton/alpha requires a `spin-local` fixture (X/R widths) with
  `directions` for the L=2 channels (a schema-v5 `l2Basis` supplies a
  separate L=2 basis when present; otherwise the primary block is used
  as `basis2`), an explicit reference sector (`--sector` or fixture
  `sector`; these cgv1 perturbative runs use L=0 only, while the cgv2
  CLI accepts L=0,1,2) and `--levels 1`; no Lanczos, no `--nn-table`.
  In the cgv2 CLI, L=1 or L=2 references use primary/`l1Basis`/`l2Basis`
  nonzero directions and accept only central L'=L W1 sources (separable
  central+spin-spin pair, `1S0`/`3S1` contacts, 3NF/4NF and S-wave
  `1S0`/`3S1` Set-1 table blocks); tensor/pair-wave L'≠L response is
  parked in O57.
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
  `response_dimension` 0, no W1 source evaluation or response solve;
  R222 skips W1/W2 source and L=2 response construction in this mode,
  retaining only the validated reference block), after the first-order
  W1 correction (`W1`: E0 + E1 with `psi1` and the first-order radius
  corrections, E2 = 0) or at full second order (`W2`: E0 + E1 + E2; for
  Sets 0/1/2 E2 is the iterated W1 term). CSV columns are unchanged and
  the record gains `stop_at=H0|W1|W2`. The option is perturbative-only
  and cannot be combined with `--response-svm`/`--response-candidates`
  (response selection minimizes E2).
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

**Fitted H0 3NF default (R219/R220).** The shared Set-0/1 example
inventories `examples/force-sets/set0/set0.inv` and
`examples/force-sets/set1/set1.inv` (used by the Set-0/1 triton and
alpha jobs) include:

    term label=3nf-h0 kind=Scalar3NF placement=H0 kappa_fm2=1.0 strength=12.1012896718457 regulator=none source=fit-B3H-8.4818MeV

The strength is a one-parameter fit to the free-space 3H H0 target
`E0 = -8.4818 MeV` (`sector = L=0, S=1/2, J=1/2, T=1/2, parity=+`,
`two_mt = -1`, `--stop-at H0`)
on the committed 320-shape triton basis. The kappa matches the 2NF H0
range, `kappa = (2/R_H0)^2 = 1.0 fm^-2` for `R_H0 = 2.0 fm`. Refit or
verify with the standard-library driver (it delegates all physics to
native `gausscode-cgv2 run --stop-at H0 --term 3,KAPPA,STRENGTH`):

    python3 scripts/fit_h0_3nf.py --inventory examples/force-sets/set0/set0.inv --basis examples/force-sets/bases/triton.txt --target -8.4818 --tol 1e-9

Fitter options: `--inventory` and `--basis` (required), `--force-set
0|1|2` (default from inventory), `--kappa` (default `4/R_H0^2` from the
inventory `nn-h0` `range_fm`), `--sector` (default `0,1,1,1,1`),
`--two-mt` (default `-1`, 3H), `--trap` (default `0`, free space),
`--target` (default `-8.4818` MeV), `--tol` (default `1e-6` MeV),
`--max-iter`, `--initial-step`, and `--binary`. It prints the fitted
strength, achieved `e0_mev`, evaluation counts, and the ready-to-paste
inventory term line. The calibration is H0-only: the example W1 terms
are not refitted, so the full W2 result remains overbound. A=2 uses the
per-system `deuteron.inv` inventories (no 3NF/4NF); pass `--no-h0-3nf`
to remove the fitted term from shared Set-0/1 inventories for an H0-only
2NF run.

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
ranges are supplied externally. H0 3NF/4NF are optional in the schema and
absent unless listed; the shipped shared Set-0/1 example inventories
`examples/force-sets/set0/set0.inv` and `set1/set1.inv` include a fitted
H0 `3nf-h0` term (see "Fitted H0 3NF default" below). W1 3NF/4NF are
required unless disabled (`--no-h0-3nf` /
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
  A=2 only S-wave 1S0/3S1; A=3,4 L=0 named
  1S0/3S1/SD/DS/D3D1/3P0 plus valid pw/scalar, and A=3,4 L=1 or L=2 only
  1S0/3S1; A=5 P full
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
  sets and A=2-6 live in `examples/force-sets/` (see its README). The
  realistic examples are
  `examples/force-sets/realistic/deuteron_160.job` (A=2 L=0),
  `triton_l0_320.job`/`triton_l0_640.job` (3H L=0),
  `triton_l1_640.job` (3n L=1 trap), `triton_l2_640.job` (3H L=2
  trap), and `alpha_l0_640.job`/`alpha_l1_640.job`/`alpha_l2_640.job`
  (A=4 L=0/L=1/L=2), with 160/320-shape alpha bases and 320-shape
  triton bases available for convergence comparisons and commented
  force-override examples in the job files.


### Inventory term kinds

| kind | keys | placement | notes |
|---|---|---|---|
| `NNCommon` | `strength`, `range_fm`, `fitted=yes`; or H0 targets `a_fm`/`re_fm` (+ optional `range_fm`) | H0 | `su4-study` H0; Set 0/1 H0 in force-set schema (maps to SU(4)-common separable pair); targets resolve to equal singlet/triplet strengths and a common range |
| `SeparablePair` | `singlet_strength`, `triplet_strength` (or `vc`/`vsigma`), `range_fm` (or Set-2 H0 `singlet_range_fm`/`triplet_range_fm`); or Set-2 H0 `singlet_a_fm`/`singlet_re_fm`/`singlet_range_fm`/`triplet_a_fm`/`triplet_re_fm`/`triplet_range_fm` | H0/W1 | force-set schema: one per placement; Set 0/1 W1, Set 2 H0+W1; no `strength=` or channel; targets only for H0; W1 requires a common `range_fm` |
| `NNSinglet`, `NNTriplet` | `strength`, `range_fm` | H0 | `ppi-inspired` legacy only; separable 1S0/3S1 projectors |
| `Scalar3NF` | `kappa_fm2`, `strength`, `placement=H0\|W1` | H0/W1 | legacy H0 matched to `--term 3,kappa,strength`; force-set H0 optional, W1 required unless `--no-w1-3nf` |
| `Model4NF` | `kappa_fm2`, `strength`, `placement=H0\|W1\|W2` | H0/W1/W2 | legacy H0 or W1/W2; force-set H0 optional, W1 required unless `--no-w1-4nf`; A=3 zero matrix element, A=2 rejected; legacy W1/W2 routed through `SectorOperatorGroup::manyBodyTerms` |
| `OPE` | `channel=central\|tensor\|3P0`, `strength`, `table=` | W1/W2 | legacy analytic OPE table; `3P0` maps the table `p30` block to an L=1 pair-wave source (`pairWaveTerms`, l'=l=1, s=1, j=0, t=1) |
| `DerivativeContact` | `channel=1S0\|3S1\|3P0\|SD`, `strength`, `table=` | W1/W2 | legacy table W1/W2; force-set W1 uses only `1S0` and `3S1` for all systems; `3P0`/`SD` are legacy-only; rejected in the two-runner `profile=core` schema |
| `DerivativePair` | `derivative_singlet_strength`, `derivative_triplet_strength` (MeV fm^2), `range_fm` (fm), `regulator`, `source` | W1 only | R269 analytic coordinate-space S^(2) c2 operator in the two-runner `profile=core` schema (and expert `--derivative-pair`); no legacy `channel`/`strength`/`table=` fields; A=2 L=0, A=3/4 explicit L=0/1/2 (direction-bearing bases for L>0), A=5 S/P and A=6 L=0 |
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

## Legacy derivative contacts and OPE tables (opt-in)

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

The R269 two-runner `profile=core` operator `DerivativePair` is the
analytic coordinate-space counterpart for the S-wave c2 insertion; it
uses normalized `c2` strengths (MeV fm^2) with a common range and no
table, and is documented under
[Analytic W1 derivative pair](#analytic-w1-derivative-pair-derivativepair).
The legacy `DerivativeContact` term below multiplies the attached table's matching block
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

## Legacy momentum-space NN table workflows (opt-in)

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

`gausscode-expert basis` (default), legacy `gausscode basis` and legacy
`gausscode-basis` all parse the shared runner metadata into a typed
`BasisRequest` and call `executeBasisService` (`BasisService.cpp`,
compiled with its thin `BasisCli.cpp` adapter in the
`gausscode_basis_service` target). This keeps option names/help/validation
in one metadata table and avoids the cgv2 force-set link dependency for
basis-only binaries. The command supports L=0/L=1/L=2 generation and
import options, including `--orbital-l 0|1|2`, `--l1-widths/--l1-directions`
and `--l2-widths/--l2-directions`; import requires `--widths` plus
matching direction files for L=1/L=2 blocks, and `--traps` accepts
multiple frequencies. The legacy `gausscode basis`/`gausscode-basis`
spellings require `-DGAUSSCODE_BUILD_LEGACY_CLI=ON`.

- `gausscode-expert basis <system> --out FILE [--kind separable|local|spin-local]
  [--family compact|trial] [--shapes N] [--seed N] [--range FM]
  [--strength MEV] [--spin-strength MEV] [--separable-pair GS,RS,GT,RT]
  [--alpha-shapes N]
  [--core-shapes N] [--relative-widths N] [--traps MW ...] [--levels N]
  [--overlap-tolerance T] [--add-shapes FILE [--add-directions FILE]]
  [--orbital-l 0|1|2] [--sector L,twoS,twoJ,twoT,parity]`.
  A=3,4 use compact/trial shapes; A=5,6 build cluster products from an
  A=4 alpha core and require positive traps. For spin-local A=3,4 trial
  generation, `--orbital-l 1|2` fills deterministic nonzero global
  directions for the linear/quadratic primitives and can write a matching
  `sector` line via `--sector`; giving `--sector` with L>0 implies
  `--orbital-l=L` when omitted. `--orbital-l` is not accepted by
  `basis import` (use `--directions`/`--l1-*`/`--l2-*` there).
- `gausscode-expert basis import <system> --out FILE --widths FILE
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
- Committed realistic bases under `examples/force-sets/bases/` include
  the 160-shape deuteron, 320-shape `triton.txt` and 640-shape
  `triton_640.txt` L=0 bases, direction-bearing A=3 trial bases
  `triton_l1_320.txt`, `triton_l1_640.txt`, `triton_l2_320.txt` and
  `triton_l2_640.txt` (seed 513), and A=4 trial bases
  `alpha_{160,320,640}.txt`, `alpha_l1_{160,320,640}.txt` and
  `alpha_l2_{160,320,640}.txt` (seed 817; fixture sectors 3n/alpha
  L=1 and L=2; zero base force and `traps 0.0`).

## Legacy cgv1 SVM (`gausscode svm`, opt-in)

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

## Legacy Python job runner (O47; opt-in)

`scripts/gausscode_run.py` is a legacy runner around the old dense
`gausscode job` interface; it requires the opt-in legacy build and its
default binary is `build/legacy/gausscode` (job files stay the source of
truth; no physics defaults are parsed):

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
  generating data. The binary hint asks for a legacy-enabled CMake
  configure and `gausscode-cgv1`.
- `--dry-run` prints the exact command/environment without creating
  files; `--threads N` sets `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS=1`
  is the default for child runs, and `--workers N` runs independent
  targets in parallel (with `OMP_NUM_THREADS=1` unless `--threads` is
  given). `--fail-fast` stops at the first failed target (remaining
  targets are reported as skipped); the default continues and exits
  nonzero if any target failed.

## Legacy Python UI (`gausscode_ui`; opt-in)

The standard-library Python UI over the legacy native job commands is
opt-in legacy (build with `-DGAUSSCODE_BUILD_LEGACY_CLI=ON`; its default
cgv1 binary is `build/legacy/gausscode` and cgv2 binary is
`build/cgv2/gausscode-cgv2`). It has its own manual:
[`ui.md`](ui.md). It covers `describe`, `run`, `deuteron new`,
`a3 new`, `interactive`/`a3 interactive`,
`basis list|check|create|import|refresh`, the committed realistic
A=2/A=3 bases and the basis tutorial.

    ./scripts/gausscode_ui.py describe JOB [--no-probe] [--binary PATH]
    ./scripts/gausscode_ui.py run JOB [--out DIR] [--force] [--binary PATH]
    ./scripts/gausscode_ui.py deuteron new --set 0|1|2 [options] [--out JOB]
    ./scripts/gausscode_ui.py interactive [--job BASE]
    ./scripts/gausscode_ui.py a3 new --set 0|1|2 [options] [--out JOB]
    ./scripts/gausscode_ui.py a3 interactive [--job BASE]
    ./scripts/gausscode_ui.py basis list|check|create|import|refresh ...

UI-generated deuteron and A=3 jobs default to `stop_at = H0`; the A=3
interactive form hides W1 many-body prompts at `H0` and restores them at
`W1`/`W2`. A=3 options accept `--z 0|1|2|3` (3n/3H/3He/3p;
`two_mt=2Z-3`), `--l 0|1|2`, `--s 1/2|3/2`, `--j 1/2|3/2|5/2|7/2`
(default stretched `J=L+S`) and `--t 1/2|3/2` (`Z=0|3` require
`T=3/2` and default to it when `--t` is omitted). The UI rejects
unsupported systems and the `state` job key; exit codes are 0 (ok) and
2 (any problem).

## Legacy standalone cgv1-family apps (R228-R232; opt-in)

R292 makes these binaries opt-in legacy tools, built only with
`-DGAUSSCODE_BUILD_LEGACY_CLI=ON`; the old facade is installed at
`build/legacy/gausscode` (target `gausscode-cgv1`). The focused legacy
entry points are:

- `gausscode-basis` — basis generation/import (same arguments as legacy
  `gausscode basis`; R228);
- `gausscode-svm` — SVM driver (same arguments as legacy `gausscode svm`;
  R229);
- `gausscode-direct` — direct-Hamiltonian solves (same arguments as
  legacy `gausscode <system>` or `gausscode job` for dense/no-inventory
  jobs; rejects inventory/perturbative jobs with pointers to cgv2/legacy;
  R230);
- `gausscode-legacy` — test/reference tool for legacy
  prescription/table-driven/PPI/W2 perturbative jobs (requires an
  inventory; rejects direct jobs and force-set jobs, including
  force-set inventory content even when the job omits a `force_set` key;
  not a primary user CLI; R231/R232).

Legacy `gausscode basis`, `gausscode svm`, `gausscode-legacy` and the
direct cgv1 command paths remain available only through the opt-in old
facade.

Known non-blocking help/report limitations (O60): `gausscode-direct` and
`gausscode-legacy` currently print the shared cgv1 usage text with only
the program name substituted, so their `--help` still lists `basis`/`svm`
subcommands that those apps reject; `gausscode-legacy --pt-report` still
writes the generic `gausscode perturbative report` header. These are
cosmetic/UX limitations; O60 also records the structural metadata-test,
text-sniff routing and partial-decomposition notes from the R232 audit.

## Legacy cgv2 CLI (`gausscode-cgv2`; opt-in)

Opt-in legacy thin Set 0/1/2 front end over the cgv2 force-set
reader/adapter (configure with `-DGAUSSCODE_BUILD_LEGACY_CLI=ON`; built at
`build/cgv2/gausscode-cgv2`, `cmake --build build --target
gausscode-cgv2`):

    gausscode-cgv2 capabilities --inventory FILE [options]
    gausscode-cgv2 run --inventory FILE --basis FILE [options]
    gausscode-cgv2 job FILE [key=value ...] [--format csv|table|wide]
        [--check]
        [--explain] [--keys [SYSTEM]]
    gausscode-cgv2 template SYSTEM [--force-set N] [--sector S] [--out FILE]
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
prints the compact vertical summary (R236), `--format wide` prints the
full-width aligned grid, and `--format csv` is the default. `--csv PATH`
always writes CSV; without a format stdout is CSV. Options:
`--force-set 0|1|2` (expected set),
`--no-h0-3nf`, `--no-h0-4nf`, `--no-w1-3nf`, `--no-w1-4nf`,
`--nn-table-w1 PATH`, `--term b,kappa,g` /
`--term-w1 b,kappa,g` (repeatable inventory overrides), `--particles A`,
`--orbital-l 0|1` (A=5 only; A=6 and A=2..4 reject non-zero; A=3/4
take L from `--sector`),
`--channel SD` (A=5/6), `--component N` (A=5/6, required),
`--two-mt M` (A=3/4 run), `--sector L,twoS,twoJ,twoT,parity` or named
`L=0, S=1/2, J=1/2, T=1/2, parity=+` (A=3/4; L=0,1,2, with L>0
central-only and requiring nonzero reference-basis
directions; A=2 and A=5/6 reject it), `--stop-at H0|W1|W2` (run; default `W2`),
`--trap H0`, `--overlap-tolerance T`, `--state FILE`, and the H0 pair
target overrides `--pair-h0-a-fm`, `--pair-h0-re-fm`,
`--pair-h0-range-fm` (Sets 0/1 common) and `--pair-h0-singlet-{a,re,range}-fm`,
`--pair-h0-triplet-{a,re,range}-fm` (Set 2 per channel). `--two-t` is
capabilities-only and `--stop-at` is run-only; `--stop-at H0` keeps E0
and the reference radii
only (E1 = E2 = 0, `response_dimension` 0, zero radius deltas), `W1`
keeps the first-order correction (E1, `psi1`, first-order radius deltas;
E2 = 0) and `W2` is the full second-order result. A=2 runs yield `1S0` and
`3S1` rows; A=3/4 use the explicit reference sector L=0/1/2 from
`--basis` or `--sector` (L=1 or L=2 use the primary/l1/l2 reference basis
with nonzero directions); A=5/6 require `--component`. The committed
For A=5/6 the coupled `--channel SD` solve uses the primary basis as
the L=2 response basis when no `l2Basis` is present; it requires the
L=0 reference to be the lowest retained state and otherwise rejects
with `cluster reference is not the lowest retained state` (errors exit
2 with a `gausscode-cgv2:` message).

`job FILE [key=value ...] [--format csv|table|wide] [--check] [--explain]
[--keys [SYSTEM]]` reads a cgv1-style job file (`key = value`, `#`
comments, `&` continuation, the
last occurrence of a key wins) using the shared key names `system`,
`basis`, `inventory`, `force_set`, `omega0` (one trap; a list is
rejected), `levels` (must be 1), `overlap_tolerance`, `no_h0_3nf`,
`no_h0_4nf`, `no_w1_3nf`, `no_w1_4nf`, `nn_table_w1`, `term` and
`term_w1` (whitespace-separated
`b,kappa,g` lists on one line, as in cgv1), `sector` (`L,twoS,twoJ,
twoT,parity` or named `L=0, S=1/2, J=1/2, T=1/2, parity=+`), `two_mt`,
`stop_at`, `channel`, `csv`, `record`, `format` (`csv|table|wide`;
`table` is the vertical summary and `wide` the aligned grid), plus the
cgv2-only keys `particles`, `orbital_l`, `component`, `state` and the H0
pair target overrides `pair_h0_a_fm`, `pair_h0_re_fm`, `pair_h0_range_fm`,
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
byte-identical CSV through `gausscode job` and `gausscode-cgv2 job`.
The A=5/6 jobs include `component = 0` for cgv2 (cgv1 warns about the
unknown key and ignores it). `--check` performs the same validation as a
run - inventory,
fixture, capability, adapter/materialization and the `--state`
single-channel rule - without solving or writing `csv`/`record`/`state`,
and prints the same `capabilities` block (byte-identical on success);
its final line carries the verdict (`capability: ok` or the error
message) and the exit code is 0/2. `--explain` prints resolved job values
with `(job)`/`(fixture default)`/`(default)` provenance and the
capability verdict without solving or writing; `--keys [SYSTEM]` prints
the cgv2 job-key metadata seed (allowed/default values and help).
`template SYSTEM [--force-set N] [--sector S] [--out FILE]` writes a
commented force-set-only job template (for A=2..6; `--force-set` defaults
to 0; dense/legacy templates are rejected). Unknown job keys report a
`did you mean` suggestion when close (including `trap` -> `omega0`,
`stop` -> `stop_at`, `protons` -> `two_mt`) and the known-key list; bad
`stop_at` values list `H0`, `W1`, `W2`.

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

## Two-runner CLI (`gausscode`, `gausscode-expert`)

R253/R254 adds the metadata-driven two-runner framework over the
`gausscode_model`, `gausscode_engine_api`, `gausscode_engine_analytic`,
`gausscode_services` and `gausscode_runner` libraries. R265 reads
`profile = core` inventories through the gausscode-owned
`CoreForceSet` service, so the two-runner binaries do not include or
link `cgv2/` or `cgv2_force_sets`. R292 promotes the high-level runner
to the default `build/gausscode` name (retiring the temporary
`gausscode-easy` name), keeps `build/gausscode-expert` as the low-level
entrypoint, and moves the old cgv1 facade, cgv2 CLI, legacy core
driver/table/inventory/force-set code, cgv2 tests and legacy workflows
behind `-DGAUSSCODE_BUILD_LEGACY_CLI=ON` (default OFF); the default
build compiles only the Set-0 two-runner stack and retained core physics
tests. Both runners use the shared command/option/job-key
metadata table (`RunnerMetadata.h`, in `gausscode_cli`) and the same
parser/usage generator. CLI options are canonical kebab-case with
temporary snake_case aliases (`--force-set`/`--force_set`,
`--two-mt`/`--two_mt`, `--stop-at`/`--stop_at`,
`--overlap-tolerance`/`--overlap_tolerance`,
`--pair-h0`/`--pair_h0`, `--pair-w1`/`--pair_w1`,
`--term-w1`/`--term_w1`); job keys stay snake_case. Metadata records
option types, defaults, allowed choices, applicable commands, conflicts,
required fields and repeatability; per-command `--help` lists only the
options valid for that command.

High-level `gausscode` (Set-0 core profile, `profile = core`):

    gausscode capabilities --inventory FILE [--basis FILE]
                           [--force-set 0] [--particles A]
    gausscode run --basis FILE --inventory FILE [--system SYSTEM]
                  [--force-set 0] [--omega0 MEV] [--levels 1]
                  [--sector L,twoS,twoJ,twoT,parity]
                  [--two-mt INTEGER] [--component N] [--channel P|S]
                  [--stop-at H0|W1|W2]
                  [--overlap-tolerance T] [--format csv|table]
                  [--csv PATH] [--record PATH]
                  [--reference-svm] [--svm-max-shapes N]
                  [--svm-batch-size N] [--svm-max-batches N]
                  [--svm-tolerance T] [--svm-seed N]
                  [--svm-checkpoint PATH] [--svm-resume]
                  [--response-svm] [--response-svm-max-kets N]
                  [--response-svm-gain-tolerance T]
                  [--response-svm-pivot-tolerance T]
                  [--response-candidates PATH] [--check] [--explain]
    gausscode job FILE [key=value ...] [options]

Job keys are `system`, `basis`, `inventory`, `force_set`, `omega0`,
`levels`, `sector`, `two_mt`, `component`, `channel`, `stop_at`,
`overlap_tolerance`, `format`,
`csv`, `record`, `reference_svm`, `svm_max_shapes`, `svm_batch_size`,
`svm_max_batches`, `svm_tolerance`, `svm_seed`, `svm_checkpoint`,
`svm_resume`, `response_svm`, `response_svm_max_kets`,
`response_svm_gain_tolerance`, `response_svm_pivot_tolerance` and
`response_candidates`; CLI flags and
`key=value` overrides beat the job
file, and unknown keys/options are rejected with a suggestion. Job mode
also accepts the command flags above (converted to their job keys), so
`job FILE --omega0 0.5 --check` works; `job` requires a FILE (stdin job
input is not supported) and `job FILE --help` prints job usage. The core
profile requires a
`profile = core` Set-0 inventory: `set0/set0-core.inv` is the generic
shared example, while `set0/{deuteron,triton,alpha,a5,a6}-core.inv`
preserve per-system `parameter_set` provenance for the committed core
jobs. R263/R264 add derivative-free `a5-core.inv`/`a6-core.inv` profiles
and the A=5/6 cluster branch; the two-runner system choices are
`deuteron`, `triton`, `alpha`, `a5` and `a6` (legacy `n-alpha` fixture
system lines map to canonical `a5`).
`capabilities` accepts `--particles A` as a particle-count context when
no basis is supplied: for example the A=2 derivative-free
`deuteron-core.inv` works with either `--basis .../deuteron.txt` or
`--particles 2`; if both are given they must agree. The gausscode-owned
`CoreForceSet` reader accepts the Set-0 core schema subset (derivative-free
by default with optional R269 W1 `DerivativePair`): `force_set = 0`,
`profile = core`, `parameter_set`, `h0_model = su4-common` (or
`Su4Common`) and optional `pieces = incremental`; H0 `NNCommon` with
`strength`/`range_fm` or common `a_fm`/`re_fm` scattering targets (plus
optional `range_fm`); W1 `SeparablePair` with
`singlet_strength`/`triplet_strength` or `vc`/`vsigma` and a common
`range_fm`; optional W1 `DerivativePair` with
`derivative_singlet_strength`/`derivative_triplet_strength` (MeV fm^2),
common `range_fm`, `regulator` and `source`; and H0/W1 scalar
`Scalar3NF`/`Model4NF`. Standard/contact inventories, Set 1/2 (including
`profile=core` Set-1 files), legacy table `DerivativeContact`/
`NNTablePotential` terms, W1 tables, per-channel target fields, legacy
`channel`/`strength`/`table=` fields on `DerivativePair`, and other
unsupported fields are rejected explicitly; expected `force_set`
mismatches are reported as such. A=2 disables the H0/W1
3NF/4NF terms; A=3 preserves 3NF activity and zero/absent 4NF; A=4 uses
both 3NF and 4NF. `capabilities`, `--check` and `--explain` call the
typed `EngineCapabilities`/`Engine::validateSupport`/`Engine::validate`
port through a shared capability block: they report the engine name,
per-A operator families and body-rank range, validate A=2..6 contexts,
and reject unsupported terms before solving. For A=3/4 the two-runner
core/expert engines accept explicit reference `L=0/1/2` sectors
(`L>0` requires direction-bearing bases; `l1Basis`/`l2Basis` are
selected when present) and reject `L>2`, A=2 `L>0`, mixed-L requests
and invalid J/M_T combinations. The legacy direct path retains its
separate L=1/L=2 support. `reference_svm` and
`response_svm` are reported as `A=3..4` (or `unsupported (A=2)` for A=2);
`response_candidate_svm` is reported as `unsupported (boundary only)`;
`cluster` is reported as `A=5..6`. The combined engine's
`max_particles` is 6 (A=2..4 analytic branch, A=5/6 cluster branch); its
runs and capabilities report `capability: ok`.

R264 A=5/6 cluster runs: `--component N` is required (`component` job
key; A=5 0..3, A=6 0..5) and `--channel P|S` (`channel` job key)
selects the A=5 orbital channel with **P the default** (Pauli blocking
favors the P wave), S optional; A=6 is L=0 only and rejects any channel
key. `component`/`channel` are rejected for A=2..4. A=5/6 cluster runs
require a positive trap (`omega0 > 0`), support the derivative-free
Set-0 core `PairSeparable`/`ManyBodyScalar` operator set plus the R269
W1 `DerivativePair` (A=5 S scalar, A=5 P linear ell=1, A=6 L=0) with
`H0|W1|W2` stops, and are energy-only: radii print explicit `n/a` (O64).
For A=3/4 the analytic engines accept explicit reference `L=0/1/2`
together with the sector S/T/J and optional `M_T`; `L>0` requires
direction-bearing bases and the scalar force models are J/M_T-independent.
A=3 3NF and A=4 4NF vanish at `L>0` under the empty-spectator `b=A`
convention, while A=4 3NF remains active. Reference and response SVM
remain A=3/4 only (`unsupported (A=5)` for A=5/6): fixed-basis solves
are primary, existing L=0/1 reference SVM is wired through
`referenceOrbitalL`, L=2 reference SVM is rejected explicitly, and
response SVM is unchanged (SVM scaling/L=2 follow-up: O68). SD channels,
tensor/OPE/p-wave W1 terms and the dependent L=2 response-candidate SVM
are deferred (O65). Records for A=3/4 emit `orbital_l=N`, optional
`two_mt=M` and optional `two_j=J`; records for A=5/6 emit
`channel=P|S|L0` and `component=N` tokens; legacy `n-alpha` fixture
system lines map to canonical `a5`, while user-supplied system keys
must use `a5`. The same `component`/`channel` options are available on
`gausscode-expert solve|perturb` for A=5/6 explicit runs (A=5/6
reference/response SVM are rejected there as well).
`--check` prints the capability block without solving; `--explain`
prints resolved inputs. Output uses the shared 47-column CSV or compact
table. Matter, point-proton and charge radii are deferred (O64): every
radius CSV column and table entry prints explicit `n/a`, and records
carry `radii=not-computed`. Radius-dependent options/job keys are
rejected as unknown. Committed examples include
`examples/force-sets/set0/{deuteron,triton,alpha,a5,a6}-core.job`, the
numeric baseline `examples/force-sets/set0/core-golden.txt` (the
default `TestTwoRunnerGolden` compares engine rows directly to the
committed rows; the opt-in legacy build also regenerates the
zero-strength-contact baseline and checks source-name/source-split
parity against the legacy driver), and the A=5 P/S/A=6 L=0 cluster
golden rows `examples/force-sets/set0/a5a6-core-golden.txt` (checked by
`TestTwoRunnerEngine`/`TestTwoRunnerCli`; legacy-driver parity checks
run in the opt-in legacy build). R269 adds the dedicated
contact inventories `set0/{deuteron,triton,alpha,a5,a6}-core-c2.inv`
and golden rows `set0/core-c2-golden.txt`; `set0-core.inv` and
`core-golden.txt` stay unchanged.

### Analytic W1 derivative pair (`DerivativePair`)

The R269 core operator is the normalized S-wave two-derivative contact
`c2 (|chi_R><phi_R| + |phi_R><chi_R|)` in coordinate space, with
`S^(2) = (kappa^2 d/dkappa + 3 kappa/2) S^(0)` at fixed primitive widths
and `1/R_ref^2` restored in the physical explicit-sector matrix
(CG_FewBody `sec:coordinate-derivative-pt`). An inventory term is

    term label=c2-w1 kind=DerivativePair placement=W1 \
         derivative_singlet_strength=0.08 \
         derivative_triplet_strength=-0.03 range_fm=1.7 \
         regulator=separable source=example

`derivative_singlet_strength` and `derivative_triplet_strength` are the
normalized c2 couplings in `MeV fm^2` for the 1S0/3S1 channels; `range_fm`
is their common regulator range in fm; `regulator` and `source` are
required provenance strings. `placement` must be `W1`; `channel`,
`strength` and `table=` are rejected. The legacy table-based
`DerivativeContact` remains separate and is still rejected in
`profile=core`. The expert runner exposes the same operator as the
single-use flag `--derivative-pair C2S,C2T,R` (label `derivative-w1`)
on `solve`/`perturb`.

Supported kernels are A=2..4 explicit S^(2) for `orbitalL=0/1/2`
(`L>0` requires direction-bearing bases), A=5 S/A=6 L=0 cluster scalar
S^(2), and A=5 P (`ell=1` raw polynomial linear primitives, no extra
harmonic factor, differentiating the full linear expression including
`N^-1`, `v_k`, `v_l`). A=5/6 `ell=2`, SD channels, total L=3 and
generic analytic partial waves are excluded (the legacy tables keep
their existing paths). When present, a capability block lists the
`pair.derivative` family (for example
`operators: pair.separable,pair.derivative,manybody.scalar`), the
engine reports the derivative-pair capability through
`EngineCapabilities::derivativePair`, and W1 sources use the family id
`pair.derivative:w1`. Range consistency is warn-only and only when a
`DerivativePair` term is present: a mismatch with the W1 `SeparablePair`
range prints a stderr warning and adds `derivative_w1`; a W1-vs-H0
range mismatch adds `w1_h0`; the record token is
`range_warnings=derivative_w1,w1_h0` (or one token, and absent when no
warning exists). There is no hard rejection. The dedicated c2
inventories use common H0/W1/contact ranges (1.7 fm) so their golden
runs carry no warning token; the temporary-inventory CLI tests cover
both warning tokens.

`--reference-svm` enables reference-state SVM before the perturbation
step for A=3/4 only (A=2 rejects with a clear capability error).
Fixed-basis solves are the primary A<=6 path; for A=3/4 explicit sectors
the existing L=0 reference SVM is unchanged and L=1 reuses
`SvmOptions::referenceOrbitalL=1` (nonzero directions required); L=2
reference SVM is rejected explicitly. Additional A<=6 SVM features,
checkpoint-hash expansion for L/S/T/J/M_T and A>=7/8 scaling are
deferred (O68); A=5/6 spin-dependent cluster checkpoints carry the
`cluster_pair=image-v1` convention token from R286. The reference-SVM
options `--svm-max-shapes`, `--svm-batch-size`,
`--svm-max-batches`, `--svm-tolerance`, `--svm-seed`, `--svm-checkpoint`
and `--svm-resume` require `--reference-svm`; `--svm-resume` also
requires `--svm-checkpoint`. Defaults: batch size 4, tolerance `1e-8`,
max shapes `initial + 4*batchSize` (up to 16 added shapes; set
`--svm-max-shapes` explicitly for realistic bases), seed 513 (A=3) or
817 (A=4). Resume checks the saved checkpoint options including
`maxShapes`, `batchSize` and stagnation window; `maxBatches` may be
raised on resume for budget continuation. The record
`reference_svm_resumed=yes` is emitted only when a checkpoint was
actually read. Job files may carry default-valued `svm_*` keys with
`reference_svm=no`/omitted; non-default SVM keys still require
`reference_svm=yes`.
`--response-svm` runs retained response-ket SVM for A=3/4 (A=2 rejects,
and `stop_at` must be `W2`). The options `--response-svm-max-kets`
(default 0: until gain tolerance; set explicitly for realistic bases),
`--response-svm-gain-tolerance` (default `1e-10`) and
`--response-svm-pivot-tolerance` (default `1e-12`) require
`--response-svm`; the selected kets enter the E2 solve and the
row/record report `response_svm` status and selected-ket count. With no
W1 sources the response selection reports `converged` with zero selected
kets; `response_svm_kets` is 0 whenever `response_svm` is `off`.
`--response-candidates` remains the candidate-shape SVM boundary and
fails with “response candidate-shape SVM is not implemented in this
slice” until L=2/response-shape support lands (deferred with advanced
W1 tensor/OPE/p-wave sources under O65).
`ReferenceSvmRunOptions`/`ResponseSvmRunOptions` and reference-SVM
diagnostics live in `OperatorModel.h`; the candidate stream helper is
shared with the legacy `gausscode-svm` app via `trialSvmGenerator` in `Svm.h`.

Low-level `gausscode-expert` (explicit analytic terms and basis service):

    gausscode-expert solve|perturb --basis FILE --pair-h0 GS,RS,GT,RT
        [--pair-w1 GS,RS,GT,RT] [--derivative-pair C2S,C2T,R]
        [--term b,kappa,g]...
        [--term-w1 b,kappa,g]...
        [--sector L,twoS,twoJ,twoT,parity] [--two-mt INTEGER]
        [--component N] [--channel P|S]
        [--omega0 MEV] [--levels 1] [--stop-at H0|W1|W2]
        [--overlap-tolerance T] [--format csv|table] [--csv PATH]
        [--record PATH] [--reference-svm] [--svm-max-shapes N]
        [--svm-batch-size N] [--svm-max-batches N] [--svm-tolerance T]
        [--svm-seed N] [--svm-checkpoint PATH] [--svm-resume]
        [--response-svm] [--response-svm-max-kets N]
        [--response-svm-gain-tolerance T]
        [--response-svm-pivot-tolerance T]
        [--response-candidates PATH] [--check] [--explain]
    gausscode-expert basis <system> --out FILE [basis options]
    gausscode-expert basis import <system> --out FILE --widths FILE ...

`gausscode-expert basis` is the default shared BasisService-backed
command for L=0/L=1/L=2 basis generation and import; it is a command,
not a standalone service binary. `gausscode-basis` and the legacy
`gausscode basis` path exist only in the opt-in legacy build.

`solve` defaults to `stop-at = H0`; `perturb` defaults to
`stop-at = W2`. The initial explicit engine supports separable pair
H0/W1, the analytic W1 `DerivativePair`
(`--derivative-pair C2S,C2T,R`, single-use) and scalar 3NF/4NF H0/W1
(bodyRank 3 or 4); A=2 rejects any many-body term, and check/explain
enforce the same validation as solve. A=3/4 explicit reference sectors
accept `L=0/1/2` with a direction-bearing basis (`L>0` requires nonzero
directions; `l1Basis`/`l2Basis` are selected when present); `L>2` or
invalid sector J/M_T requests are rejected by validation. The fixture
`diagonal_floor` (default 0) is validated (finite, nonnegative) and
forwarded as the absolute projected-norm diagonal floor in explicit-sector
and direct A=2..4 solves, direct A=5/A=6 S/P/D/SD and alpha-reference
solves, two-runner cluster canonicalization (A=6 keeps its legacy 1e-8
Pauli-null floor and uses the larger value), and explicit/cluster
reference SVM; two-runner records carry `diagonal_floor=`. The legacy
cgv2/`PerturbativeSector` driver does not consume fixture
`diagonal_floor` and keeps its historical floors. External CG basis sets
use `diagonal_floor 1e-11` to discard symmetry-near-null projected
primitives before overlap conditioning.
A=5/6 explicit runs use the cluster branch (`--component` required,
A=5 channel P default/S, A=6 L=0 only; positive trap); reference and
response SVM options are rejected for A=5/6. `--derivative-pair` is
single-use and W1-only; a range mismatch with `--pair-w1`/`--pair-h0`
emits the same warn-only `range_warnings=...` record token as easy
runs. Output radii are explicit
`n/a`. `--record PATH` writes one
space-separated token line:
`record: mode=two-runner-easy|two-runner-expert program=... command=...
system=... [orbital_l=N [two_mt=M] [two_j=J] for A=3/4]
[channel=P|S|L0 component=N for A=5/6]
profile=core|explicit basis_sha256=... basis_hash=...
inventory_sha256=... force_set=... h0_model=... parameter_set=...
traps=... levels=1 stop_at=... overlap_tolerance=...
radii=not-computed reference_svm=on|off [reference_svm_status=...
reference_svm_accepted=... reference_svm_rejected=...
reference_svm_batches=... reference_svm_initial_mev=...
reference_svm_final_mev=... reference_svm_shapes=initial->final
reference_svm_seed=... reference_svm_cases=N
[reference_svm_checkpoint=PERCENT_ENCODED_PATH]
[reference_svm_resumed=yes] [reference_svm_details=...]]
response_svm=off|on [response_svm_status=...
response_svm_kets=... response_svm_cases=N]
[range_warnings=derivative_w1,w1_h0] job=...
status=ok code_version=... code_commit=...`
(no `; ` separators; expert records use `inventory_sha256=-` and
`force_set=-`; `two_mt`/`two_j` appear when present;
`range_warnings` appears only when a W1 `DerivativePair`
is present and one or both range-consistency warnings fire). Shared
input adapters/preflight/record/output services live in
`RunnerServices.h`; no standalone service binaries are added.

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
`profile`, `nn_table`, `sector` (`L,twoS,twoJ,twoT,parity` or named
`L=0, S=1/2, J=1/2, T=1/2, parity=+`), `two_mt`, `stop_at`, `inventory`,
`force_set`,
`no_w1_3nf`,
`term_w1`, `no_w1_4nf`, `nn_table_w1`, `pt_solver`, `pt_cg_tol`,
`pt_cg_max_iterations`, `response_svm`, `response_candidates`,
`pt_report`, `nn_require_coverage`, `iterate_tensor`, `stage_b` (alias
for `iterate_tensor`).
Constants: `hbarC`, `mN` (`massN`), `mpi` (`massPi`), `gA`, `fpi`,
`massP`, `r_proton`, `r2_neutron` (defaults `hbarC=197.3269804`,
`mN=939.0`, `mpi=138.03`, `gA=1.29`, `fpi=92.4`).
