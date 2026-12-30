# gausscode — correlated-Gaussian few-body solver (C++17)

Native C++17 library and CLI for intrinsic correlated-Gaussian
Rayleigh–Ritz calculations: the deuteron (²H), ³H, ⁴He, trapped
neutron–alpha (A=5, S and P), and trapped A=6 \(L^\pi=0^+\) levels in
the spatial \([42]\) sector. The matrix elements are evaluated
analytically in mass-scaled Jacobi coordinates. Energies are in MeV and
distances in fm; the Hamiltonian uses equal nucleon masses and two-body
nuclear forces.

The default CLI surface is the Set-0 core two-runner stack:
`build/gausscode` (high-level `profile = core` runs) and
`build/gausscode-expert` (explicit analytic terms and basis service).
The old cgv1 dense/table/inventory CLI and the cgv2 force-set CLI are
opt-in legacy tools behind `-DGAUSSCODE_BUILD_LEGACY_CLI=ON`; see
[Legacy CLI (opt-in)](#legacy-cli-opt-in). The default core contains the
analytic Set-0 numerical kernels: dense A=2..6 SU(4), spin-local A=3,4,
A=5/6 cluster primitives, many-body separable projectors, analytic
derivative pairs and native basis generation. Momentum/table/EFT kernels,
SVM and the TableForce/TableSolver wrappers live in the opt-in extended
backend; the default core, engines, runners and binaries carry no
table/EFT/SVM headers or symbols (checked by `TestDefaultIsolation`).
Text fixtures written by the legacy Python reference implementation
remain the replay control and live under [`legacy/`](legacy/README.md).

## Build

Requirements: CMake ≥ 3.20, a C++17 compiler, BLAS/LAPACK and LAPACKE
(on macOS with MacPorts: `lapack +openblas`; on Linux:
`liblapacke-dev libopenblas-dev`). CMake selects GNU `g++` when one is
available (unless `-DCMAKE_CXX_COMPILER=...` or `CXX` selects another
compiler) and enables OpenMP by default: GNU g++ uses `-fopenmp` and
libgomp, while Apple clang remains supported explicitly with libomp.
Python 3 with NumPy, SciPy and threadpoolctl is only needed for the
fixture-generation CTest bridge (`ExportFixtures`), which calls the
legacy reference script; without those dependencies the native build
and the tests that do not need generated fixtures still work.

    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build --parallel
    cmake --build build --target check-fast      # quick iteration subset
    cmake --build build --target check-default   # parallel default suite
    cmake --build build --target check-heavy     # heavy scans
    cmake --build build --target check-all       # complete landing gate
    cmake --build build --target check-benchmarks  # opt-in benchmark suite
    ctest --test-dir build --output-on-failure -LE "heavy|benchmark"   # serial debug
    ctest --test-dir build -L heavy --output-on-failure

`check-full` remains an alias for `check-default`. Pass `--parallel 12`
to a gate command to rebuild stale test programs in parallel; native
CTest entries run with one OpenMP thread each, while the Python fixture
generators and heavy scans keep the default environment.

Useful CMake options:

- `-DGAUSSCODE_OPENMP=ON|OFF` (default ON; GNU g++ `-fopenmp`/libgomp,
  Apple clang + libomp fallback; `-DCMAKE_CXX_COMPILER=...` or `CXX`
  overrides the default GNU g++ selection);
- `-DGAUSSCODE_NATIVE=ON` (`-march=native`, host-specific rounding);
- `-DGAUSSCODE_BUILD_EXTENDED_PHYSICS=ON` builds the leaf
  `gausscode_extended` backend (SVM, table/EFT kernels, TableForce/
  TableSolver and the moved table/EFT tests); default OFF and implied by
  `GAUSSCODE_BUILD_LEGACY_CLI=ON`, so the default core, engines, runners
  and binaries do not link or include SVM, table/EFT kernels or extended
  wrappers;
- `-DGAUSSCODE_BUILD_LEGACY_CLI=ON` builds the opt-in legacy cgv1/cgv2
  CLIs, `legacy/cpp/cgv2/`, `gausscode_legacy_core`, legacy tests and the
  old Python UI/runner/fit tests; the default OFF builds only the
  two-runner Set-0 stack and its core physics tests;
- `-DGAUSSCODE_BUILD_BENCHMARK_TESTS=ON` registers the slow optional
  `benchmark` CTest suite and `check-benchmarks` target for the six
  committed specs under `examples/benchmarks/` (default OFF;
  `BenchmarkNalphaHO` also needs `GAUSSCODE_BUILD_LEGACY_CLI=ON`;
  `Benchmark4NL1` is self-contained with its vendored generator and matrix
  kernel);
- `-DGAUSSCODE_NN2B_DIR=../faddeev/fdv2` enables the opt-in fdv2
  consistency test (`TestPhysConstFdv2`), the `ExportNN` producer and
  `TestNNProducer`; `-DGAUSSCODE_FDV2_CXX=...` selects the libstdc++
  compiler used to link fdv2's `libnn2b.a` (system `g++` on Linux,
  MacPorts `g++` on macOS by default);
- `-DPython3_EXECUTABLE=/path/to/python` selects the interpreter used
  for the legacy fixture generator;
- `-DGAUSSCODE_CTEST_JOBS=N` sets the parallel CTest jobs for
  `check-default`, `check-heavy` and `check-all` (default 12).

The default build registers the two-runner tests (`TestTwoRunner*`) and
the retained core physics tests (28 CTest entries with `check-default`,
including `ExportFixtures`; 30 including the two heavy entries). The
legacy cgv1/cgv2 tests, section-filtered monolithic tests, cgv2 tests
and Python UI/runner/fit tests are registered only with
`-DGAUSSCODE_BUILD_LEGACY_CLI=ON`; the slow benchmark tests
(`Benchmark*`, label `benchmark`) are registered only with
`-DGAUSSCODE_BUILD_BENCHMARK_TESTS=ON` and run via
`cmake --build build --target check-benchmarks` or
`ctest --test-dir build -L benchmark --output-on-failure`. See
[`docs/testing.md`](docs/testing.md) for the full test inventory,
fixture protocol and validation notes.

## Run (default two-runner CLI)

The default build produces two runners: `build/gausscode` (high-level
Set-0 core profile) and `build/gausscode-expert` (explicit analytic
terms and basis service). Both use the shared metadata parser, operator
model and engine stack:

    build/gausscode capabilities \
        --inventory examples/force-sets/set0/set0-core.inv \
        --basis examples/force-sets/toy-bases/triton.txt
    build/gausscode run \
        --basis examples/force-sets/toy-bases/triton.txt \
        --inventory examples/force-sets/set0/triton-core.inv \
        --system triton --force-set 0 --sector 0,1,1,1,1 --two-mt 1 \
        --omega0 0.0 --stop-at W2 --csv out.csv --record out.rec
    build/gausscode job examples/force-sets/set0/deuteron-core.job
    build/gausscode-expert basis triton --kind spin-local --family trial \
        --shapes 4 --seed 7 --range 2.0 --out triton.txt
    build/gausscode-expert solve --basis triton.txt --pair-h0=-17,2,-17,2
    build/gausscode-expert perturb --basis triton.txt --pair-h0=-17,2,-17,2 \
        --pair-w1=-12,1.7,-6,1.7 --term-w1=3,2.0,-4.0

The high-level runner currently accepts only `profile = core` Set-0
inventories (`--inventory`, `--force-set 0`) and energy-only output
(radius columns print explicit `n/a` and records carry
`radii=not-computed`; O64). Its scopes are A=2..4 analytic
(`PairSeparable`, `ManyBodyScalar` 3NF/4NF and analytic W1
`DerivativePair`) and A=5/A=6 cluster (`a5` S/P with P default; `a6`
L=0; `component` required). R301 adds `--levels N` (H0 roots reported per
case, default 1) and `--reference-level N` (0-based perturbation/NTE
reference, default 0; `0 <= reference_level < levels`) with analytic
A=2..4 excited references via NTE, H0-only companion rows, and a trailing
`reference_level` CSV column (48 columns; legacy CLI stays 47); A=5/6
cluster excited references remain deferred. Reference/response SVM
options are not part of the default two-runner surface; they remain
available through the opt-in legacy CLI (`gausscode-svm`). Advanced
W1/table/OPE/tensor/SD paths, Set-1/Set-2, Coulomb, cluster excited levels
and the remaining O69/O72 work are outside this default slice
(O65/O67/O68/O69/O72). `gausscode-expert` adds explicit analytic
`solve`/`perturb` terms and `basis` generation/import. Full options,
records and the published Set-0 core examples are in
[`docs/manual.md`](docs/manual.md) ("Two-runner CLI") and
[`examples/force-sets/README.md`](examples/force-sets/README.md).

## Legacy CLI (opt-in)

The old cgv1 dense/table/inventory CLI, the cgv2 force-set CLI and the
SVM CLI are built only with the legacy option (which also enables the
extended backend):

    cmake -S . -B build -DGAUSSCODE_BUILD_LEGACY_CLI=ON

That build adds `gausscode_legacy_core`, the old facade at
`build/legacy/gausscode` (target `gausscode-cgv1`), `gausscode-cgv2`
(`build/cgv2/gausscode-cgv2`), `gausscode-basis`, `gausscode-svm`,
`gausscode-direct`, `gausscode-legacy`, the cgv2 tests, section-filtered
monolithic tests, legacy force-set tests, and the Python UI/runner/fit
tests. The default `build/gausscode` name always belongs to the new
Set-0 high-level runner. The legacy workflows in the sections below use
`build/legacy/gausscode` for the cgv1 facade and `build/cgv2/gausscode-cgv2`
for cgv2; `scripts/gausscode_ui.py`, `scripts/gausscode_run.py` and the
committed dense/force-set example jobs remain legacy-only (legacy
Python reference tools under `legacy/` are unchanged and still generate
fixtures/reference rows). `scripts/fit_h0_3nf.py` uses the default
Set-0 `gausscode-expert` path.

### Basis fixtures

The solver replays bases from text fixtures (schema v3/v4/v5 documented
in `cpp/inc/gausscode/Fixture.h`; v4 adds optional explicit `sector`
metadata and generator provenance, with `--sector` selecting A=3,4
spin-local L=0, L=1 and L=2 sectors using either `L,twoS,twoJ,twoT,parity`
or the named `L=0, S=1/2, J=1/2, T=1/2, parity=+` form; L=1 and L=2
sectors use the fixture `directions` as global vectors and require
nonzero rows. For
n-alpha and a6 the same key validates the A=5 [41] / A=6 [42] SU(4)
cluster partners (J/parity/T) and labels the rows. Schema v5 adds optional
`l2_shapes`, `l2_widths` and `l2_directions` for a separate L=2 quadratic
basis; schema v6 additionally accepts `l1_shapes`, `l1_widths` and
`l1_directions` for a separate L=1 linear basis (`basis import
--l1-widths/--l1-directions`). Explicit L=1/L=2 sector solves select the
separate v6 `l1Basis` / v5 `l2Basis` when present (legacy v3/v4 fixtures
use the primary block); when absent the legacy
`basis2 = widths + directions` convention holds. On v3/v4 inputs
`basis_hash` hashes the widths then directions; on v5 with L=2 blocks
the L=2 widths then directions are appended.) Native
`gausscode basis`/`svm` generate fixtures without the Python generator;
the legacy fixtures remain the reference-row control.
Small hand-checkable fixtures are committed under
`cpp/tests/fixtures/`; CTest `ExportFixtures` generates the default
fixture set (deuteron, triton/alpha SU(4), reduced n-alpha, a6 default
and free) into `build/fixtures/` with
[`legacy/scripts/export_basis.py`](legacy/scripts/export_basis.py). The
heavy label generates the larger A=6/n-alpha scan fixtures.

### Designing your own shapes

`widths` are Gaussian inverse-squared widths in the convention of
`CG_FewBody [eq:primitive]`: one shape per line with `d*d = (A-1)^2`
row-major entries of a symmetric positive-definite matrix, in physical
fm^-2 for the SU(4) paths (deuteron/triton/alpha/n-alpha/a6) and in the
dimensionless X/R units of `[eq:spin-units]` (physical width divided by
`rangeFm^2`) for the spin-local explicit sectors. `directions` are used
for L>0 sectors (global vectors) and are ignored for L=0.

    cat > my_widths.txt <<'EOF'
    0.514836 0 0 0.514836
    1.269884 0 0 0.514836
    EOF
    build/legacy/gausscode basis import triton --out my.txt --widths my_widths.txt
    build/legacy/gausscode triton --basis my.txt

Add `--directions my_dirs.txt` for L>1 sectors and
`--sector L,twoS,twoJ,twoT,parity` for spin-local L=0/L=2 fixtures;
n-alpha/a6 take `--alpha-widths alpha.txt` for the A=4 reference block.
The importer validates finiteness, symmetry and positive definiteness,
writes a fresh `basis_hash`, and records `generator=native-import-v1`.
To mix designed shapes with a generated family use
`gausscode basis triton --out mixed.txt --add-shapes my_widths.txt`, or
screen them with the SVM via
`gausscode svm triton --basis initial.txt --out selected.txt --candidates my_widths.txt`.

### Job files and physical constants

The native CLI reads the fdv2-style job-file format (`key = value`,
`#` comments, `&` line continuation, last occurrence wins, unknown keys
kept):

    build/legacy/gausscode job triton.job [key=value ...]

Every `key=value` token on the command line overrides the job, the first
bare token is the job file and with none the job is read from stdin.
Precedence: command line, job file, fixture (`traps`, `levels`,
`overlap_tolerance`, `channel`), built-in default. Native keys are
`system`, `basis` (required), `omega0`, `levels`, `channel`,
`overlap_tolerance`, `term`, `eigensolver`, `lanczos_tol`,
`lanczos_restarts`, `max_memory_gb`, `csv`, `record`, `profile`,
`nn_table`, `inventory`, `pt_solver`, `pt_cg_tol`,
`pt_cg_max_iterations`, `iterate_tensor`; shared constant keys are `hbarC`, `mN` (alias
`massN`),
`mpi` (alias `massPi`), `gA`, `fpi`, `massP`, `r_proton`, `r2_neutron`.
Python-only keys belong to the legacy CLI (`force`, `range`, `strength`,
`spin_strength`, `shapes`, `seed`, `alpha_shapes`, `core_shapes`,
`compact_shapes`, `relative_widths`, `threads`, `trap_function`).

The constants (`cpp/inc/gausscode/PhysConst.h`;
`legacy/fewbody_cg/physconst.py` for the legacy CLI) are passed
explicitly and recorded in the run record and fixture manifest. The
fdv2 values are `hbarC = 197.3269804` MeV fm, `mN = 939.0` MeV,
`mpi = 138.03` MeV, `gA = 1.29`, `fpi = 92.4` MeV; `K = hbarC^2/mN =
41.4674518` MeV fm² is derived. `massP = 938.27208943` MeV and the
proton/neutron charge radii are gausscode-only inputs of the one-body
charge radius. With `-DGAUSSCODE_NN2B_DIR` the CTest
`TestPhysConstFdv2` checks the baselines and job parsing against fdv2's
`PhysConst` and `JobFile`.

### Perturbative runs (P6c-3)

`--inventory FILE` (job key `inventory`) selects the explicit-sector
perturbation driver for `triton` or `alpha`:

    build/legacy/gausscode triton --basis triton.txt --inventory su4.inv \
        --sector "L=0, S=1/2, J=1/2, T=1/2, parity=+" \
        --pt-solver cg --csv levels.csv --record run.record

The fixture must use the `spin-local` basis convention (its widths are
X/R), carry a `directions` block for the L=2 channels, and supply an L=0
sector through `--sector` or its schema-v4 `sector` line. The run
computes the ground-state level (`levels` must be 1) for every trap in
`--omega0` (or the fixture traps). `--nn-table` and the Lanczos
eigensolver are rejected in this mode; the reduced response solve
accepts `--pt-solver dense|cg`, `--pt-cg-tol T` and
`--pt-cg-max-iterations N` (job keys `pt_solver`, `pt_cg_tol`,
`pt_cg_max_iterations`).

The inventory file is text (`gausscode operator inventory v1`, parsed by
`readOperatorInventory`; full field list in
`legacy/cpp/inc/gausscode/OperatorInventory.h`):

    gausscode operator inventory v1
    prescription = su4-study
    term label=nn-common kind=NNCommon strength=-33.801424 \
         range_fm=2.06472 fitted=yes regulator=none source=default-local
    term label=ope-central kind=OPE channel=central strength=1.0 \
         regulator=gaussian2:Lambda=600MeV source=analytic-ope \
         table=ope_central.txt

Each `term` line carries key=value fields (`label`, `kind`, optional
`channel`, `placement=auto|H0|W1|W2`, `fitted`, `strength`,
`range_fm`, `kappa_fm2`, `regulator`, `source`, `shifts`, and a `table`
path relative to the inventory file; tables use the
`gausscode-nn-table v1` format). Placement defaults are applied
(`NNTablePotential` terms require an explicit placement) and the
inventory is validated on read. For SU(4)-study the fixture's
`spin-local` strength/range must match the `NNCommon` term; for
PPI-inspired the fixture supplies only the X/R basis scale
(`spin-local` range) and any `term` many-body H0 terms, while the NN H0
force is built from the independent `NNSinglet`/`NNTriplet` separable
terms.

For `prescription = table-driven` the designated H0/W1/W2 NN tables
supply the force:

    gausscode operator inventory v1
    prescription = table-driven
    pieces = incremental          # or cumulative
    term label=nn-h0 kind=NNTablePotential placement=H0 strength=1 \
         regulator=gaussian source=fdv2 table=.../mmwly_600_h0.txt
    term label=nn-w1 kind=NNTablePotential placement=W1 strength=1 \
         regulator=gaussian source=fdv2 table=.../mmwly_600_w1.txt
    term label=nn-w2 kind=NNTablePotential placement=W2 strength=1 \
         regulator=gaussian source=fdv2 table=.../mmwly_600_w2.txt

The H0 table is iterated in H0 (S-wave pair operator; the L=2 response
blocks use the H0 S-wave quadratic operator), the W1 piece is W1, the
W2 piece is W2, and the H0 tensor blocks enter W1 as a perturbative
source (Stage A, `tensor_mode=perturbative`). The fixture again supplies
only the X/R basis scale and any many-body H0 terms. Tables are validated
on read (shared grid/channels/constants) and their `hbarC`/`mN` must
match the run constants. Stage C consumes 3P0, all
generic `pw:` blocks with orbital l <= 6 (P/F/G diagonal and coupled
channels) and `scalar:<l>` blocks (l <= 6) in the Stage A response space
in addition to 1S0/3S1/SD/DS/D3D1; other blocks are reported as ignored
in `--pt-report` and the scan record; a non-zero ignored block warns, and
`--nn-require-coverage` (`nn_require_coverage=yes`) fails the run.

A separate odd-parity L=1 reference SVM is available for spin-local v6
fixtures via `svm --l1-reference`; it uses the v6 `l1Basis` and records
`reference_orbital_l=1 l1_shapes=... l1_rank=...`. Its table-driven H0 is
S-wave-only (1S0/3S1); P-wave and other pair-orbital-excited table
blocks are reported as ignored in `consumed_blocks`/`ignored_blocks` and
warn when non-zero (there is no total-J/component-aware P-wave L=1 H0).
The same v6 `l1Basis` is used by an explicit L=1 CLI solve
(`gausscode triton|alpha --sector 1,...`); spatial SVM paths reject
`SvmOptions::referenceOrbitalL != 0`.
Stage B iterates the H0 tensor in the coupled L=0 + J-coupled L=2
reference space (`tensor_mode=iterated`), and is selected explicitly by
`--iterate-tensor` (job key `iterate_tensor`); a schema-v5 fixture
supplies the separate L=2 basis but does not switch the mode implicitly.
A Stage B recipe is:

    # L=0 widths/directions and separate L=2 widths/directions
    build/legacy/gausscode basis import triton --kind spin-local --out init.txt \
        --widths l0w.txt --directions l0d.txt \
        --sector "L=0, S=1/2, J=1/2, T=1/2, parity=+" \
        --l2-widths l2w.txt --l2-directions l2d.txt
    build/legacy/gausscode svm triton --basis init.txt --inventory nn.inv \
        --out svm.txt --shapes 12 --batch 3 --iterate-tensor --record svm.rec
    build/legacy/gausscode triton --basis svm.txt --inventory nn.inv \
        --iterate-tensor --response-svm --csv pt.csv --record pt.rec \
        --pt-report pt.rep

For Stage B, W1/W2 act on all reference-block pairs (L=0 and L=2 pair
terms, SD/DS cross terms and D3D1), `w2_deferred_terms` is 0, the
reference D-wave weight is reported as `d_wave_probability`, and
`reference_blocks` counts the L=0 plus L=2 J' blocks (5 for triton, 6 for
alpha). With zero H0 tensor blocks the coupled reference reduces to
Stage A (`d_wave_probability=0`, identical E0/E1/E2; the driver checks
the L=0-lowest assumption) while the schema-v5 L=2 basis can still drive
the response SVM. Record and report fields add `l2_shapes`,
`l2_reference_blocks` (and `l2_rank` in SVM records).

Perturbative CSV output has a 47-column legacy header
(`Csv.h`/`perturbativeCsvHeader`); the two-runner `gausscode`/
`gausscode-expert` writer appends a 48th trailing `reference_level`
column while sharing the 47 legacy column layout. The 41 legacy columns
are system,
channel, h0_mev, index,
shapes, reference_rank, total_rank, response_dimension, e0_mev, e1_mev,
e2_direct_mev, e2_iter_mev, e2_mev, cumulative_mev, matter_radius_fm,
delta_matter_radius_fm, point_proton_radius_fm,
delta_point_proton_radius_fm, charge_radius_fm, delta_charge_radius_fm,
has_w2, w2_deferred_terms, prescription, four_nf, iteration,
response_svm, response_svm_kets, e_h0_mev, e_w1_mev, e_w2_mev,
delta_e_w1_mev, delta_e_w2_mev, d_wave_probability, tensor_mode,
pieces, h0_table_sha256, w1_table_sha256, w2_table_sha256,
consumed_blocks, ignored_blocks, reference_blocks; the six appended
force-set columns are force_set, h0_model, parameter_set, three_nf,
pair_h0, pair_w1 (empty for legacy rows). The run
record adds `mode=perturbative`, `inventory_sha256`, the table manifest
`inventory_tables=label:sha256,...` with its combined
`inventory_tables_sha256`, the ordering fields `prescription`, `iterated`,
`w1`, `w2`, `4nf`, `iteration`, the token-safe canonical
`ordering=prescription=...;iterated=...;...` string (no spaces;
`OrderingSummary::compact`), and the reduced-solver settings `pt_solver`,
`pt_cg_tol`, `pt_cg_max_iterations`; an iterated 4NF is thus identified by
both `iterated=...4nf(...)` and `4nf=H0`. Table-driven runs add
`pieces=`, `tensor_mode=`, `d_wave_probability=`, `nn_tables=h0:...,
w1:...,w2:...`, `nn_parameters=...`, `consumed_blocks=`,
`ignored_blocks=`, `reference_blocks=`. `--pt-report PATH` writes the
full plain-text breakdown (table provenance and per-block coverage, H0,
cumulative H0/W1/W2 energies, radii, source splits, T_ab matrix and
diagnostics). Every run record ends with
`code_version` and `code_commit` (the build-time stamp; `-dirty` when
tracked files or the index differ).

### Momentum-space NN partial-wave tables (P4a)

`--nn-table PATH` (job key `nn_table`) attaches an fdv2/nn2b table in
the `gausscode-nn-table v1` format: raw Y-projected pair kernel in
MeV fm³ with p in fm⁻¹. The adapter convention is `p_fm = p_MeV /
197.3269804`, `V_Y = (hbar c)^3/m_N V_nn2b`; the table's regulator is
already included per leg and is never reapplied. The SU(4) L=0 path
contracts the 3S1 S-S block as the common-strength representative; the
spin-local path contracts the 1S0 and 3S1 S-S blocks with the pair
spin-isospin projectors, and the explicit A=3,4 (S,T) sectors contract
them through `ExplicitMomentum.h` (P5-2, singlet and triplet pair
weights 1/2 each on the SU(4)-singlet state). S-D/D-S/D-D blocks are
imported and validated but need the J-coupled L=2 space for contraction.
The analytic pair-level EFT kernels (P5-1, `EftOperators.h`) use the same
`NNTable` convention: derivative contacts and static OPE with the
standard Gaussian leg regulator. The L=0<->L=2 spin rank-2 tensor/S-D
transitions in the explicit A=2..4 sectors are in `ExplicitTensor.h`
(P5-3b, pair spin tensors from `Sector.h`), with real phased L=2 blocks
for `Blocks`/`blockMatrix` and `TestExplicitTensor` parity against
position-space and direct-diagonalization references. `ExportNN` accepts
a `channels=` key
(wave labels or `@gen(jmax,lmax)`) for arbitrary partial waves beyond
the default 1S0/3S1-3D1 pair; generic blocks are written as
`pw:lp,l,s,j,t` with a `channels` manifest line and looked up through
`NNTable::findBlock`, and `eftOpeChannelBlocks` provides the analytic
OPE projection for the same channels (P4a-4). The P6a perturbation core
(`Perturbation.h`) works on retained orthonormal spaces: the
response-space reduction of plan sec. 8 with dependent-direction removal,
a dense projected solve, source cross-term diagnostics and the
`+/-lambda` model used for finite-difference checks; `TestPerturbation`
covers the plan test vectors and the first A=3,4 explicit-sector
benchmarks. P6b adds Blocks-convention source providers with a
state-fingerprinted cache (`buildSources`, `SourceCache`) and a
conjugate-gradient solve (`PerturbationSolver::ConjugateGradient`) for
the same whitened response system. The numerical Taylor expansion engine
(`Taylor.h`, ported from fdv2's NTE sampling: Cauchy-circle projection
with an M ladder and radius scan) extracts E1/E2, psi1 and observables
from complex-coupling solves of the retained model; `TestTaylor` gates it
against the perturbation solves. `PerturbativeSector.h` is the
explicit-sector perturbation driver: retained L=0/L=2 space (one shared set
of rank-2 L=2 channels for all W1 tensor groups; W2 tensor terms deferred
to third order), operator groups, first-order matter/proton/charge radii
with corrections, gated by Taylor expansion and direct diagonalization in
`TestPerturbativeLevels` (trap-0 two-shape regression table with unfitted
couplings and weak-W1 rows demonstrating the perturbative regime).
`OperatorInventory.h` (P6c-2a) is the operator inventory and ordering data
model: SU(4)-study and PPI-inspired prescriptions, H0/W1/W2 placements and
validation, the canonical ordering record, the C0/projector conversion
helpers, and the translation of the SU(4)-study inventory into the driver
(`TestOperatorInventory` reproduces the regression table). P6c-2b adds
the PPI-inspired H0: independent singlet/triplet separable NN projectors
(`SeparablePairForce`, analytic for L=0 and L=2), scalar separable 3NF/4NF
projectors in H0, the L=2 diagonal momentum-table pair kernel
(`momentumExplicitQuadraticPairOperator`) and the PPI-inspired inventory
in the driver (`TestPpiH0`); R100 adds the production PPIG400 fit
preset/inventory/fixture (`PpiProduction.h`), OPE/DerivativeContact
`3P0` L=1 sources and documented L=1 reference policy (O33 closed);
R104 adds the production W1 scalar 3NF `FittedShift` and the legacy
target-force W1 3NF rows.
P6c-3 adds the inventory text reader, the
perturbative CLI/CSV/record path (`--inventory`, reduced-solver flags,
27-column perturbative CSV and ordering fields in the run record) and
`TestCli` coverage of SU(4)-study and PPI-inspired runs. P8a-1 adds
native deterministic basis generation (`BasisGen.h`: seed frequencies,
compact SU(4) and spin-local trial families, CLI `basis` fixture writer)
and `TestBasisGen`; P8a-2 adds `Svm.*` (candidate rows, exact reference
SVM scoring, checkpoint/restart, CLI `svm`) and `TestSvm`; P8a-3 adds
native trapped-channel families (`clusterBasis`, `clusterPairSources`,
`alphaSubset`, `clusterCore`, `a6Basis`), spin-local explicit-sector SVM
and trapped basis CLI generation; P8b-1 adds `ResponseSvm.*` (response
candidate extraction, exact Hylleraas gain formula, greedy nested
selection) and `TestResponseSvm`; P8b-2 wires `--response-svm`/job key
`response_svm` into the perturbative CLI, the 27-column perturbative CSV
(`response_svm,response_svm_kets`), run-record response-SVM fields and
`solvePerturbativeSystemWithResponse`. P8c adds `TestProductionBasis`
with production-style native reference/response convergence tables
(`docs/testing.md`) and keeps the committed legacy reference rows on
fixture replay. R51 (audit of R44-R50) adds the legacy n-alpha cluster
construction and channel labels, a corrected `clusterPairSources`,
faithful `svm` output metadata, 64-bit seeds, the designed-shape
interface (`basis import`, `--add-shapes`, `svm --candidates`),
build-time version/commit provenance, response-SVM status/per-source/
factorization fixes, checkpoint v2 validation and the note's SVM
equations; remaining P8 plan gates and lows are in O24/O37.

With `-DGAUSSCODE_NN2B_DIR=../faddeev/fdv2` the build produces
`ExportNN` (`ExportNN <preset> <piece> <Lambda_mesh_MeV> <n> <nTail>
<out> [key=value ...]`, or `--eval` at single momenta) and the producer
test `TestNNProducer`; committed reference tables are in
`cpp/tests/fixtures/nn/` (the mmwly_600 designated table set and an
OPE-only table on 24 nodes). The full conventions and validation numbers are in
[`docs/solver.md`](docs/solver.md) and [`docs/testing.md`](docs/testing.md).

## Legacy Python reference

The original Python implementation lives in [`legacy/`](legacy/README.md):
its package, tests, fixture/reference tools and Python-only memos. It is
run in-tree from `legacy/` or with `PYTHONPATH=legacy`; the shared C++
kernel is now owned by the new tree at `cpp/src/GaussianKernel.cpp`.
The committed reference rows in [`examples/`](examples/README.md) are
produced by the legacy CLI and checked against the native solver by
the legacy `TestCli` (opt-in build); the legacy test suite is `legacy/tests/` and its testing
notes are in [`legacy/docs/testing.md`](legacy/docs/testing.md).

## Layout

    cpp/inc/gausscode/   public C++ headers
    cpp/inc-extended/gausscode/  stable extended headers
    cpp/src/             C++ library implementations (kernel: GaussianKernel.cpp)
    cpp/app/             gausscode/gausscode-expert CLIs
    cpp/tests/           native CTest targets and small fixtures (incl. nn/)
    cpp/tools/           ExportNN producer
    legacy/cpp/inc/gausscode/  legacy-only headers
    legacy/cpp/src/      legacy driver/force-set library support sources
    legacy/cpp/app/      legacy cgv1/cgv2 app entry points
    legacy/cpp/tests/    legacy-only native tests/helpers
    legacy/cpp/cgv2/     legacy cgv2 force-set layer and gausscode-cgv2 CLI (opt-in)
    legacy/fewbody_cg/   frozen Python reference package
    legacy/tests/        legacy Python unittest suite
    legacy/scripts/      fixture writer and reference-data checker
    legacy/docs/         legacy Python solver/testing notes
    scripts/             Python tooling (gausscode_report.py, fit_h0_3nf.py; legacy gausscode_run.py and gausscode_ui.py)
    examples/            committed reference CSV rows and commands
    docs/                C++-first docs, theory note, register and worklog

## Documentation

- [`docs/README.md`](docs/README.md) — documentation index, reading
  order and conventions.
- [`docs/forces.md`](docs/forces.md) — force/interaction capability map
  by particle number, trap and force sets (Set 0/1/2 plus legacy paths).
- [`docs/manual.md`](docs/manual.md) — physics manual: CLI options and
  parameters per capability.
- [`docs/ui.md`](docs/ui.md) — Python UI manual: `gausscode_ui`
  commands, generated jobs, interactive form, basis management and
  defaults.
- [`docs/physics.tex`](docs/physics.tex) — physics-only LaTeX reference:
  conventions and interaction definitions, starting with the separable
  Gaussian 2NF central/spin-spin and singlet-triplet forms, scattering
  length and effective range.
- [`docs/archive/README.md`](docs/archive/README.md) — historical plans,
  audits and superseded design records.
- [`docs/solver.md`](docs/solver.md) — C++ solver/architecture memo.
- [`docs/kernels.md`](docs/kernels.md) — `GaussianKernel.cpp` walkthrough.
- [`docs/CG_FewBody.tex`](docs/CG_FewBody.tex) — mathematical theory note
  source; code comments cite the `eq:` labels in the LaTeX notes. The
  compiled `docs/CG_FewBody.pdf` and `docs/physics.pdf` are generated
  locally by `docs/build_note.sh` and ignored by Git.
- [`docs/testing.md`](docs/testing.md) — native build, CTest and
  reference-data gates.
- [`TrineutronBenchmark.txt`](examples/benchmarks/TrineutronBenchmark.txt)
  — trapped unitary trineutron benchmark specification and reference table.
- [`TetraneutronBenchmark.txt`](examples/benchmarks/TetraneutronBenchmark.txt)
  — trapped unitary tetraneutron benchmark specification and reference table.
- [`SU4_CG_2NF_3NF_Benchmarks.txt`](examples/benchmarks/SU4_CG_2NF_3NF_Benchmarks.txt)
  — SU(4)-invariant 2NF+3NF correlated-Gaussian benchmark compilation.
- [`docs/codestyle.md`](docs/codestyle.md) — style, equation references
  and commit gates.
- [`docs/open-items.md`](docs/open-items.md) and
  [`docs/worklog.md`](docs/worklog.md) — register and dated handoffs.
- [`examples/README.md`](examples/README.md) — reference rows and their
  generating commands.
- [`legacy/README.md`](legacy/README.md) — legacy Python reference.

Build the notes cleanly with `docs/build_note.sh` (compiles in a
temporary directory, checks labels across both notes and updates the
local generated `docs/CG_FewBody.pdf` and `docs/physics.pdf`, which are
ignored by Git).
