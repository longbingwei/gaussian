# Force-set examples

Committed tiny examples for the declarative force-set schema (`force_set =
0|1|2`, O44). The Set-0 `profile = core` examples (`*-core.inv`,
`*-core-c2.inv`, `*-core.job`, `a5-core.job`, `a6-core.job`) run on the
default two-runner `build/gausscode`; the legacy cgv1/cgv2 examples
(Set-1/Set-2, realistic jobs, `set0/*.job` without `-core`) require
`-DGAUSSCODE_BUILD_LEGACY_CLI=ON` and the `build/legacy/gausscode` or
`build/cgv2/gausscode-cgv2` binaries. Each set directory contains:

- `toy-bases/` (shared): tiny hand-authored spin-local toy bases for
  A=2–6 used by the example jobs/tests (added with R120; no generator
  metadata; the `toy-bases` name marks them as smoke inputs, not
  production bases). New bases can be generated with `gausscode-expert basis` or
  legacy `gausscode basis`; `scripts/gausscode_ui.py basis list|check|create|refresh`
  manages native bases under `build/basis` and lists these committed
  toy bases/read-only legacy `build/fixtures` sets.
- `bases/` (shared): committed realistic spin-local force-set bases. UI
  defaults: `deuteron.txt` (160 isotropic X/R widths via native `basis
  import`) and `triton.txt` (native trial family, 320 shapes, seed 513);
  `triton_640.txt` is the matching 640-shape L=0 triton base.
  Direction-bearing A=3 trial bases: `triton_l1_320.txt`,
  `triton_l1_640.txt` (fixture sector L=1 S=1/2 J=3/2 T=3/2 parity=-)
  and `triton_l2_320.txt`, `triton_l2_640.txt` (fixture sector L=2
  S=1/2 J=3/2 T=1/2 parity=+). A=4 alpha trial bases use seed 817:
  `alpha_{160,320,640}.txt` (L=0), `alpha_l1_{160,320,640}.txt`
  (fixture sector L=1 S=0 J=1 T=0 parity=-) and
  `alpha_l2_{160,320,640}.txt` (fixture sector L=2 S=0 J=2 T=0
  parity=+). All use zero base force (`force spin-local 2.0 0.0 0.0`)
  and `traps 0.0`; see the basis tutorial in `docs/ui.md`.
- `realistic/` (shared): committed runnable realistic examples:
  `deuteron_160.job` (A=2 L=0 channel path, 160 shapes),
  `triton_l0_320.job` and `triton_l0_640.job` (3H L=0 ground state),
  `triton_l1_640.job` (3n L=1 in a trap), `triton_l2_640.job`
  (3H L=2 in a trap), and `alpha_l0_640.job`,
  `alpha_l1_640.job`, `alpha_l2_640.job` (A=4 L=0/L=1/L=2, with
  160/320/640 alpha bases available for convergence comparisons).
  The A=3/A=4 jobs use named sector syntax. Job comments include
  commented force-parameter override examples (`pair_h0_*` targets,
  `term`/`term_w1`, `no_*` flags) and the `stop_at = H0` inventory
  note. The Set-0 inventory's fitted H0 3NF is calibrated on the
  320-shape L=0 triton base, so the L>0 and alpha energies are
  illustrative.
- `tables/contact.txt` (shared): small analytic derivative-contact table.
- `set0/{deuteron,triton,alpha,a5,a6}-core-c2.inv`: R269 dedicated
  `profile = core` inventories with a W1 analytic `DerivativePair`
  (`derivative_singlet_strength=0.08`, `derivative_triplet_strength=-0.03`
  MeV fm^2, common `range_fm=1.7`; H0/W1 ranges also 1.7 fm so no
  range warning is emitted). `set0/core-c2-golden.txt` stores the seven
  corresponding A=2 1S0/3S1, A=3, A=4, A=5 P/S and A=6 L=0 golden rows
  checked by `TestTwoRunnerCli`; the original `set0-core.inv` and
  `core-golden.txt` remain unchanged.
- `set0/set0-core.inv` and per-system
  `set0/{deuteron,triton,alpha,a5,a6}-core.inv`: derivative-free
  `profile = core` Set-0 inventories for the two-runner slice (H0
  NNCommon, W1 separable pair + scalar 3NF/4NF; shared and alpha core
  inventories include H0 scalar 3NF; no derivative contacts/tables in
  the derivative-free `*-core.inv` files; the separate `*-core-c2.inv`
  files add W1 analytic `DerivativePair`).
  The gausscode-owned core reader accepts common H0 `a_fm`/`re_fm`
  targets and W1 `vc`/`vsigma` strengths in this subset, and rejects
  per-channel target fields and other unsupported fields explicitly.
  The per-system core inventories preserve the matching
  `parameter_set` provenance and are used by
  `set0/{deuteron,triton,alpha,a5,a6}-core.job` through
  `build/gausscode`; `set0-core.inv` remains the generic shared core
  example. R264 runs derivative-free A=5/A=6 cluster Set-0 through the
  `analytic-set0-core` cluster branch: the canonical two-runner A=5 name
  is `a5` (legacy `n-alpha` fixture system lines map to `a5`, while
  user-supplied system keys must use `a5`), `component` is required
  (A=5 0..3, A=6 0..5), A=5 defaults to channel P (S optional; Pauli
  blocking favors P), and A=6 is L=0 only. `capabilities` reports
  `cluster: A=5..6`; runs require a positive trap and are energy-only
  (radii explicit `n/a`, O64). `a5a6-core-golden.txt` stores the
  numeric golden rows for the committed toy-basis A=5 P/S and A=6 L=0
  cluster runs. SD channels, advanced W1 tensor/OPE/p-wave terms and the
  dependent L=2 response-candidate SVM are deferred (O65); A=5/6
  reference/response SVM remain unsupported. Capability checks can
  supply the A=2 context with the deuteron toy basis
  (`--basis PATH`) or with `--particles 2` when using
  `deuteron-core.inv` without a basis. Radius output is explicitly
  `n/a` (O64). `set0/core-golden.txt` stores the numeric golden rows
  generated from a temporary copy of the default Set-0 inventory with
  W1 derivative-contact strengths set to zero (O63);
  `TestTwoRunnerGolden` regenerates that baseline, checks the rows and
  compares engine source names/splits against the legacy zero-contact
  driver, leaving full Set-0 inventories/rows untouched. Reference-state
  SVM is available for A=3/4 through both runners: reference-state SVM
  with `--reference-svm`, and retained response-ket SVM with
  `--response-svm` (plus `--response-svm-max-kets` etc., requiring
  `stop_at=W2`; set max kets explicitly for realistic bases). A=2 SVM is
  rejected; `response_svm_kets=0` when response SVM is off or no W1
  source exists (the latter reports converged/zero kets);
  `--response-candidates` remains the candidate-shape boundary until L=2
  response support lands (deferred with advanced W1 under O65). Basis
  generation/import for L=0/L=1/L=2 is
  available through `gausscode-expert basis` (typed BasisService); the
  legacy `gausscode-basis`/`gausscode basis` paths exist only in the
  opt-in legacy build; import covers both L=1 and L=2 blocks.
- `deuteron.inv`, `triton.inv` (`setN.inv`), `alpha.inv`, `nalpha.inv`,
  `a6.inv`: resolved per-system inventories (the required `1S0`/`3S1`
  derivative contacts for every set; Set 1 adds `table-w1` referencing
  `nn_w1.txt`). The shared Set-0/1 `setN.inv` inventories (used by the
  triton and alpha jobs) include a fitted H0 scalar 3NF
  `3nf-h0` (`kappa_fm2=1.0`, `strength=12.1012896718457`,
  `source=fit-B3H-8.4818MeV`) calibrated to the free-space 3H H0 energy
  `E0 = -8.4818 MeV` on `bases/triton.txt`; `deuteron.inv` (A=2) omits
  all many-body terms. Refit with `python3 scripts/fit_h0_3nf.py
  --inventory examples/force-sets/set0/set0.inv --basis
  examples/force-sets/bases/triton.txt --target -8.4818 --tol 1e-9`.
  The fit calibrates H0 only; the example W1 terms are not refitted, so
  the full W2 result remains overbound. Set-2 inventories have no H0 3NF.
- `{deuteron,triton,alpha,nalpha,a6}.job`: commented runnable jobs from
  the repository root. The committed examples deliberately use the toy
  bases in `toy-bases/`; override `basis=` with the realistic committed
  bases
  `examples/force-sets/bases/{deuteron,triton}.txt` (or a generated
  system basis) for production runs. The A=5/6 jobs include
  `component = 0` so they run directly with cgv2 (cgv1 warns about the
  unknown key and ignores it). Inspect resolved options with
  `build/cgv2/gausscode-cgv2 job <file> --explain` and list keys with
  `build/cgv2/gausscode-cgv2 job --keys <system>`.

Set 1 uses one standalone incremental W1 table, `set1/nn_w1.txt` (S-wave
1S0/3S1 blocks), with no H0 table. Set 2 uses an independent separable
central+spin-spin H0 (`pair-h0`) and W1 (`pair-w1`). Set 0 uses the
SU(4)-common separable H0 (`nn-h0`). Deuterons use the S-wave
channel-resolved path (`1S0`/`3S1` rows per trap) and pass
`--no-w1-3nf/--no-w1-4nf` semantics through the job keys.

## Run

Default Set-0 core examples (new two-runner CLI):

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
build/gausscode job examples/force-sets/set0/deuteron-core.job
build/gausscode job examples/force-sets/set0/a5-core.job
build/gausscode job examples/force-sets/set0/a6-core.job
```

Legacy force-set examples (configure with
`-DGAUSSCODE_BUILD_LEGACY_CLI=ON`; old facade at
`build/legacy/gausscode`):

```bash
build/legacy/gausscode job examples/force-sets/set0/triton.job
build/legacy/gausscode job examples/force-sets/set1/deuteron.job
build/legacy/gausscode job examples/force-sets/set2/nalpha.job
build/cgv2/gausscode-cgv2 job \
  examples/force-sets/realistic/deuteron_160.job --format table
build/cgv2/gausscode-cgv2 job \
  examples/force-sets/realistic/triton_l0_640.job --format table
build/cgv2/gausscode-cgv2 job \
  examples/force-sets/realistic/triton_l1_640.job --format table
build/cgv2/gausscode-cgv2 job \
  examples/force-sets/realistic/triton_l2_640.job --format table
build/cgv2/gausscode-cgv2 job \
  examples/force-sets/realistic/alpha_l0_640.job --format table
build/cgv2/gausscode-cgv2 job \
  examples/force-sets/realistic/alpha_l1_640.job --format table
build/cgv2/gausscode-cgv2 job \
  examples/force-sets/realistic/alpha_l2_640.job --format table
```

Override outputs on the command line:

```bash
build/legacy/gausscode job examples/force-sets/set0/deuteron.job \
  csv=/tmp/2h.csv record=/tmp/2h.rec
```

The legacy example tests `TestSet0Examples`, `TestSet1Examples`,
`TestSet2Examples` run all five jobs per set with temporary CSV/record
outputs and verify the `status=ok` records and 47-column force-set CSV
