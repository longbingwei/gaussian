# Testing, gates and reference data

How the change gates are run, what the suite and the reference rows
cover, and how long each takes. The gate policy is in `codestyle.md`;
the solver validation status is in `solver.md` sec. 7; the reference
rows and their generating commands are in `../examples/README.md`.

## Gate matrix

- Comments/docs only: kernel build
  (`python -c "from fewbody_cg.backend import load_kernel; load_kernel()"`).
- Mechanical renames (symbols, files, formatting): kernel build plus
  the tests that instantiate the renamed code, and the format check.
- Output-affecting changes (CSV columns, CLI text, `examples/*.csv`):
  the reference-data check below.
- Numeric or logic changes, and the final commit before landing or
  pushing: the full suite plus the reference-data check.

## Suites

Entry point: `python -m unittest discover -s tests` from the package
root (23 tests: 16 in `tests/test_solver.py`, 7 in `tests/test_jobfile.py`;
about 30 s, the job tests run the CLI for every system). Requirements:
NumPy, SciPy, threadpoolctl and a C++17 compiler; the first run compiles
the kernel into `~/.cache/fewbody_cg` (override with `XDG_CACHE_HOME`).
The suite passes identically with an OpenMP kernel and with
`FEWBODY_CG_OPENMP=0`.

| group | tests | covers |
|---|---|---|
| pair kernels | `test_vacuum_gaussian_pairs`, `test_two_body_kernels`, `test_six_body_pair_kernels` | oscillator-vacuum pair ratios, closed-form d=1 slots, six-body separable and local pair kernels |
| symmetry | `test_five_body_pauli_projection`, `test_six_body_projector`, `test_deuteron_spin_channels`, `test_six_body_valence_exchange` | [41] Pauli null state, [42] rank-one projector, spin-local 3S1/1S0 channels, reduced vs full A=6 permutation sums |
| benchmarks | `test_free_trap_gaussian`, `test_nalpha_levels`, `test_local_spin_benchmarks`, `test_six_body_oscillator`, `test_charge_radii`, `test_deuteron_benchmarks` | noninteracting traps, interacting n-alpha levels, spin-local energies, oscillator A=6, radii, deuteron radial/resolvent references |
| internals | `test_spin_local_inverse`, `test_overlap_tolerance_above_noise_floor`, `test_invalid_inputs` | closed-form 2×2/3×3 inverse against `numpy.linalg`; the overlap-tolerance noise-floor invariance; rejected inputs |
| job files | `tests/test_jobfile.py`: `test_parse_vectors`, `test_number_lists`, `test_phys_const_keys`, `test_baseline_and_dump`, `test_cli_job_matches_flags`, `test_overrides_stdin_and_warnings`, `test_physconst_override_changes_energy` | fdv2 job-file conventions, constant keys and aliases, byte-identical `job`/flag output for deuteron, triton, n-alpha and a6, overrides, stdin, warnings |

Tolerances: algebraic identities are pinned at 1e-10..1e-14 absolute or
relative; interacting levels at 1e-4..1e-5 MeV (n-alpha .007 MeV; the
deuteron radial reference 1e-5 MeV and 2e-3 fm at the default overlap
tolerance); radii at 1e-3 fm (exact identities at `places=` 5–7); the
oscillator benchmarks at 1e-5 MeV. Isolated checks:

    python -m unittest discover -s tests -k deuteron
    python -m fewbody_cg a6 --omega0 2 --strength 0 --alpha-shapes 40 --core-shapes 2 --relative-widths 3 --compact-shapes 0

The oscillator command should give `energy_mev` ≈ 19,
`alpha_energy_mev` ≈ 9, and `relative_energy_mev` ≈ 10.

## Native build and tests (P1)

    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
          -DPython3_EXECUTABLE=/path/to/python-with-deps
    cmake --build build --parallel
    ctest --test-dir build --output-on-failure -LE heavy
    ctest --test-dir build -L heavy --output-on-failure   # scans, ~2.5 min

CTest runs:

- `TestKernel` — analytic kernel checks: A = 2..4 vacuum Gaussian pair
  ratios, closed-form d=1 slots, the A=5 Pauli-null projection and the A=6
  pair kernels against the joint Gaussian integral (both forces), with the
  `Geometry` pair frames at d = 2..5.
- `TestMetricMap` — `C^T N C = I`, transformed operators, the primitive
  scaling F, the overlap spectrum, the diagonal floor (with a deleted row
  in the middle) and the overlap tolerance.
- `TestSymmetry` — [41]/[42] weights, the [42] rank-one projector on the
  15 pairs and its incidence annihilation, the A=6 valence-exchange ket
  lists (360 vs 720 entries) and reduced versus full slots.
- `TestSpinLocal` — the coupled spin/isospin algebra (`INTERNAL`
  orthogonal, Σ σ_i·σ_j = −3/−6, orthogonal permutation actions), the
  closed-form inverse/determinant against Cholesky, and the single-shape
  trapped ground state (rank 1, E = 1.5 (A−1) h0 exactly).
- `TestIterative` — overflow-checked size arithmetic and memory estimates
  (including a synthetic 20,000-shape A=6 basis without allocation), the
  streamed retained product against the assembled Hamiltonian and the
  adjoint identity ⟨Cz, H_prim C z′⟩ = ⟨z, H_canon z′⟩, and thick-restart
  Lanczos against the dense subset solver (roots, residuals,
  orthogonality, deliberate nonconvergence and dense fallback).
- `TestProjector` — Gaussian many-body separable projectors b = 2,3,4
  (plan sec. 5 P3): subset frames, the reduced overlap form against the
  independent J_* integration (scalar and linear, mixed internal–spectator
  blocks, rotated frames, b=A), b=2 against the legacy pair kernel (L=0 and
  the A=5 L=1 block), positive semidefiniteness, one-sided versus explicit
  two-sided permutation sums (A=3,5,6), and the b=A one-shape analytic
  shift E(g) = E(0) + g.
- `TestRadialReference` — the finite-difference radial equation and the
  separable resolvent root; with the generated fixtures it also compares
  the native deuteron levels with those references.
- `TestReplayParity` — replay of every fixture in `cpp/tests/fixtures`
  and `build/fixtures` for deuteron, triton, alpha, n-alpha and a6,
  including the spin-local triton/alpha (expected rows written by the
  Python path), the permutation weights, the primitive-space round trip
  `c = C z`, the spin-local benchmarks and the validation errors.
- `TestCli` — the binary on fixtures; with the generated fixtures it
  compares all six rows of `examples/deuteron.csv`, all six rows of
  `charge_radii.csv` (SU(4) and spin-local), the 12 default-basis rows of
  `a6_convergence.csv` (rows 13–36 under the heavy label), the n-alpha
  channels and the error exits.
- `TestJobFile` — job-file parsing (comments, `&` continuation, last
  wins, malformed lines, aliases and validation of the constant keys,
  `PhysConst::dump` text), `gausscode job` byte-identical to the flag
  invocation, `key=value` overrides, stdin, warnings for unknown and
  Python-only keys, the `physconst=`/`job=` record fields and a constant
  override that changes the energy.
- `TestPhysConstFdv2` — opt-in (`-DGAUSSCODE_NN2B_DIR=../faddeev/fdv2`):
  the compiled-in baselines equal `nn2b::k*`, both `PhysConst` loaders
  parse the same constants block, both `JobFile`s parse
  `nn2b/examples/nnphase_physconst.job` to the same map and
  `physConstFromJob` agrees. fdv2 is built with g++ (libstdc++), so this
  test is a standalone executable compiled from `PhysConst.cpp`,
  `JobFile.cpp` and `libnn2b.a` with the system g++ on Linux, the
  MacPorts g++ names on macOS, or `-DGAUSSCODE_FDV2_CXX=...`.
- `ExportFixtures` — `scripts/export_basis.py --large`, a CTest fixture
  setup that runs only when the Python package dependencies are
  importable. It writes the default set into `build/fixtures`: the
  deuteron cases (default forces, trap scan, spin-local 3S1/1S0,
  calibrated local forces, seeded edge cases), triton/alpha SU(4)
  defaults, free trapped triton/alpha, the spin-local triton/alpha
  (320/420 trial shapes with the Python Sobol widths) and their free
  cases, the reduced n-alpha configuration, the default A=6 basis and the
  free A=6 oscillator case. Without it the replay tests still run on the
  in-tree small fixtures.
- Label `heavy`: `ExportHeavyFixtures` writes the A=6 902/1102-shape scans
  and the default n-alpha basis into `build/fixtures/heavy`;
  `TestReplayHeavy` and `TestCliHeavy` replay them. Plain `ctest` runs the
  default set (eleven tests, plus `TestPhysConstFdv2` when configured);
  `-LE heavy` selects the fast default set and `-L heavy` the three heavy
  tests (plus their fixture setup).

`gausscode <system> --basis FILE --profile` prints read/assembly/operators/
metric map/alpha reference/ritz/write timings, peak RSS, the memory
estimate, the Lanczos diagnostics and the run record (`record:
basis_sha256=... basis_hash=... force_sha256=... force=... traps=...
levels=... overlap_tolerance=... diagonal_floor=... solver=...
lanczos_tol=... lanczos_restarts=... memory_limit_mb=... physconst=...
job=<job file or -> status=ok`) on stderr. `--record PATH` writes the same
line to a file (`status=error` on failure). `physconst=` is the compact
`key:value,...` text of `PhysConst::dump`; `job=` is `-` for the flag
invocation and the job source for `gausscode job`.

Fixture manifest (v3, `cpp/include/gausscode/Fixture.h`): the basis
arrays are stored as shortest round-trip floats with a `basis_hash`
(sha256 of widths then directions as little-endian doubles, checked in
`TestReplayParity`); fixtures for SU(4) bases carry fixed raw kernel-slot
samples (`checks`, slots 0..3 at fixed index pairs) which the replay test
recomputes; n-alpha and a6 fixtures record the selected alpha core
indices as a `# core_indices ...` metadata comment. Schema v3 renamed the
key to `overlap_tolerance` (default 1e-8): a v2 header fails with the
schema message, a `cutoff` key with a message naming the rename. It also
adds the required `physconst` line (`hbarC=... mN=... mpi=... gA=...
fpi=... massP=... r_proton=... r2_neutron=...`), the constants the basis
and expected rows were generated with; `TestReplayParity` asserts it
equals the native defaults, so drift between the Python and native
constants fails loudly. (The widths scale with 1/K, so the constants
determine the basis as well as the operators.) Legs with null states
(deleted indices under the primitive floor) and the reduced/full A=6
permutation comparison are covered by synthetic unit tests
(`TestMetricMap` scaling-plus-deleted-row case, `TestSymmetry`) rather
than fixtures.

### Job files and physical constants

Both front-ends read the same job format as fdv2 (`JobFile.h`,
`jobfile.py`): `key = value` lines, `#` comments (trailing included), `&`
continuation, last occurrence wins, unknown keys preserved with a
warning, lines without `=` or with an empty key/value skipped with a
warning.

    python -m fewbody_cg job FILE [key=value ...]
    build/gausscode job FILE [key=value ...]

Every `key=value` token overrides the job, the first bare token is the
job file and with none the job is read from stdin. Precedence: command
line, job file, fixture (native: traps, levels, overlap_tolerance,
channel), built-in default. Native keys: `system`, `basis` (required),
`omega0`, `levels`, `channel`, `overlap_tolerance`, `term`,
`eigensolver`, `lanczos_tol`, `lanczos_restarts`, `max_memory_gb`, `csv`,
`record`, `profile`. Python keys: `force`, `range`, `strength`,
`spin_strength`, `shapes`, `seed`, `alpha_shapes`, `core_shapes`,
`compact_shapes`, `relative_widths`, `threads`, `trap_function`. Shared
constant keys: `hbarC`, `mN` (alias `massN`), `mpi` (alias `massPi`),
`gA`, `fpi`, `massP`, `r_proton`, `r2_neutron`; both spellings of one
constant with different values is an error. Keys belonging to the other
front-end and unknown keys warn but do not fail. A job run without
overrides is byte-identical to the flag run (`TestJobFile`,
`test_cli_job_matches_flags`).

`fewbody_cg/physconst.py` (`PhysConst`, `DEFAULT_PHYS_CONST`) and
`cpp/include/gausscode/PhysConst.h` hold the constants, passed explicitly
to the solvers and basis builders (no module-level `K`). The fdv2
baseline is `hbarC=197.3269804` MeV fm, `mN=939.0` MeV, `mpi=138.03`
MeV, `gA=1.29`, `fpi=92.4` MeV; `K = hbarC^2/mN = 41.4674518` MeV fm^2
is derived. `massP=938.27208943` MeV and `r_proton=0.84075` fm,
`r2_neutron=-0.1155` fm^2 are the CODATA/PDG one-body charge-radius
inputs. During the K migration (2026-12-18) the widths, which scale as
`seed_frequency/K`, changed by 8.7e-5 and every reference row and fixture
was re-baselined (deuteron -3.6e-4 MeV, triton -1.9e-3, alpha -4.0e-3,
triton spin-local -2.1e-3, a6 (h0=2) -6.0e-3; see worklog).

Memory and iterative solve (P2): the preflight (`cpp/src/Memory.cpp`)
estimates the peak bytes of a solve (basis rotation buffers, kernel
projected spectators, slot buffers, operators, LAPACK workspace queried
from `dsyevd`) before any large allocation, refuses a request above
`--max-memory-gb` (default 75% of physical RAM, `0` disables) with the
breakdown, and prints the estimate with `--profile` (a6 default basis:
690.5 MB estimated against 791 MB peak RSS). `--eigen lanczos` (with
`--lanczos-tol`, `--lanczos-restarts`) runs thick-restart Lanczos with
double Gram-Schmidt reorthogonalization on the streamed product
`T z + V z + c h0^2 rho z`, prints products, restarts, ms/product and the
worst relative residual, and falls back to the dense subset solver
(`dsyevr`, as Python's subset `eigh`) after reporting nonconvergence. On
the a6 default basis dense Ritz takes 64 ms (was 2.20 s with full-spectrum
`dsyevd`); the retuned Lanczos (automatic restart dimension 4n+48, keep
3/4) takes 726 products over 27 restarts (0.30 ms/product, max residual
3.4e-11, 222 ms). The dense subset solver is faster at every rank tested
so far: at rank 1102 (a6 1102 shapes) 466 ms vs 1871 ms (1020 products,
48 restarts), at rank ~1600 (n-alpha default) 703 ms vs 3001 ms (1412
products, 76 restarts), with energies agreeing to 2.7e-13 MeV. Lanczos
stays opt-in for the larger ranks that need the streamed product, and
its tuning is tracked under O02.

Many-body separable projectors (P3): `cpp/src/Projector.cpp` implements
the normalized Gaussian subset projectors of [eq:multi-sep-force] for
b = 2,3,4 (C(A,b) subsets, internal Jacobi frame U and spectator frame L,
projected primitives [eq:multi-project], reduced overlap elements
[eq:multi-element], and the linear contraction for the A=5 L=1 block);
`cpp/src/MultiForce.cpp` sums the subsets over the stored ket permutations
like the pair kernel. Terms are configured with repeatable
`--term b,kappa,g[,order]` flags or fixture `term` lines; the CSV `force`
column records the active body ranks (e.g. `separable+3b`), and terms flow
into the alpha reference solve. There is no Python reference for many-body
forces, so `TestProjector` validates against the independent integration
formula and analytic anchors; b=2 reproduces the legacy pair kernel and
b=A with B = κI shifts a one-shape level by exactly g. The term kernel
tiles the ket entries, runs OpenMP over bra rows, uses closed-form
determinants/solves and sqrt forms; a b=3 term costs about 8 s on the a6
default basis (was 50 s; pair kernel 1.9 s) and 3.5 s on reduced n-alpha,
with the memory estimate including the rotated-ket temporaries; further
tuning is tracked under O02.

### Native replay acceptance

The Python and native paths share `fewbody_cg/kernels.cpp` but use
different BLAS/LAPACK builds (NumPy/SciPy wheels against the system or
MacPorts libraries). The default `overlap_tolerance` is 1e-8, relative
to the largest eigenvalue of the unit-diagonal normalized overlap. A
uniform rescaling of every trial width leaves that spectrum unchanged
in exact arithmetic; the measured change of an eigenvalue under such a
no-op rescaling (the noise floor) is up to 15 % below 3e-11 of the
largest eigenvalue for the spin-local assembly and at most 1.4e-3 for
the SU(4) paths. At 1e-8 the smallest retained eigenvalue is
reproducible to 3.1e-10 (spin-local) and 1e-6 (SU(4)), so the retained
rank is identical across builds and must match exactly. (At the earlier
1e-11 threshold eigenvalues sat inside the noise band: the triton
spin-local rank fluctuated between 368, 369 and 370 and in some runs a
noise direction produced a spurious level below the physical ground
state. `test_overlap_tolerance_above_noise_floor` checks the invariance
under the no-op width rescaling.) Diffuse Ritz pseudostates remain
conditioning limited: the default 1S0 pseudostate radius is 13.05 fm at
the default tolerance (14.89 fm at 1e-11), and rounding-level noise in
the overlap eigensolve moves it by up to 4e-7 fm. The acceptance rule
therefore depends on the level energy:

- bound levels (E < 0): |dE| <= 1e-6 MeV and |dr| <= 1e-6 fm;
- positive-energy pseudostates: |dE| <= 1e-5 MeV and
  |dr| <= 1e-6 max(1, r);
- `alpha_energy_mev` uses the same rule keyed on its own value and
  `relative_energy_mev` on the sign of the relative energy;
- near-degenerate rows (same trap and channel, energies within 1e-7
  relative) are compared by the invariant subspace sums of E and r^2;
- retained ranks and shape counts must match exactly.

Measured native minus Python on the default fixtures (52 rows):

| rows | max abs dE (MeV) | max abs dr (fm) | other (MeV) |
|---|---:|---:|---|
| 12 deuteron default rows (separable, local, local_trap, spin 3S1/1S0, calibrated) | 4.0e-13 | 1.7e-12 | |
| 13 deuteron edge rows (rank_deficient, duplicates, single, free_trap, neardependent) | 8.6e-11 | 3.1e-11 | |
| triton local/separable, alpha local/separable (4 rows) | 1.6e-13 | 9.3e-15 | |
| n-alpha reduced (4 rows) | 1.2e-12 | 2.1e-11 | alpha 2.8e-14, relative 1.2e-12 |
| a6 default basis (12 rows, six traps) | 1.1e-9 | 1.7e-10 | alpha 8.2e-14, relative 1.1e-9 |
| triton spin-local (320 X/R shapes) | 1.4e-14 | 7.8e-15 | rank 208 |
| alpha spin-local (420 X/R shapes) | 1.8e-14 | 4.4e-16 | rank 638 |
| free-trapped cases (5 rows: triton/alpha, spin-local, a6 oscillator) | 7.4e-12 | 3.9e-11 | |

Free-trapped cases: triton 36.000029 MeV, alpha 54.000106 MeV (spin-local
36.000003 / 54.000003 MeV); the free A=6 oscillator at h0 = 2 MeV gives
19.000001, 9.000000 and relative 10.000001 MeV; the reduced n-alpha
relative levels are 0.43285, 0.49788, 0.91596 and 0.70979 MeV (Python
benchmark values 0.43258, 0.49739, 0.91569, 0.70903 within 0.007).
Spin-local benchmarks: triton −8.923598 MeV, r_pp 1.668127, r_ch
1.814298; alpha −31.424487 MeV; free spin-local triton/alpha
36.000003 / 54.000003 MeV.

The deuteron separable row agrees to 2.2e-14 MeV and 1.6e-13 fm, the
local default row to 1.3e-14 MeV and 2.8e-13 fm (both well inside the
bound gate). The native deuteron solve takes about 10 ms (assembly
3.7 ms, metric map 5.2 ms, Ritz 0.06 ms, peak RSS ~9 MB). Native replay
timings: triton 10 ms assembly + 18 ms metric, alpha 63 + 73 ms, reduced
n-alpha 1.4 s assembly (alpha 30 ms, Ritz 41 ms, peak RSS ~320 MB), a6
default basis 1.9 s assembly (alpha 159 ms, Ritz 61 ms, peak RSS
~775 MB; the kernel's projected-array precomputation dominates the
memory), triton spin-local 0.14 s + 0.19 s (291 MB), alpha spin-local
0.69 s + 0.36 s (425 MB). The Python phases of the default separable
deuteron case on this machine (best of 5, BLAS threads 1) are reported
next to the platform table in `solver.md`. Heavy-set rows (A=6
902/1102 shapes) were verified with `ctest -L heavy`.



## Reference data

The committed files are `examples/deuteron.csv`,
`examples/charge_radii.csv` and `examples/a6_convergence.csv`; their
row contents and the generating commands are in
`../examples/README.md`.

Protocol (implemented by `scripts/check_examples.py`, O01):

    python scripts/check_examples.py            # check against examples/
    python scripts/check_examples.py --update   # re-baseline (review the diff)

- regenerate each file into a temporary directory with the
  `examples/README.md` commands (`python -m fewbody_cg ... --csv`);
- compare with the committed copy using the acceptance below;
- re-baselining (a deliberate numeric change): regenerate, review
  `git diff examples/`, record the cause and magnitude in the commit
  message, then re-run the comparison;
- do not hand-edit the CSV files; the CLI writes CRLF line endings.

Reproduction note (2026-12-18, after the re-baseline to
`overlap_tolerance` 1e-8 and the fdv2 constants; measured with
`scripts/check_examples.py`, Intel i9-9980HK macOS 26.7.1, Apple clang +
libomp kernel, Python 3.14.7, NumPy 2.5.5, SciPy 1.18.1, threadpoolctl
3.8.0, OpenMP 4 threads, OPENBLAS_NUM_THREADS=1; total 42 s):

- `deuteron.csv`: byte-identical (generated on this platform at the new
  baseline); 6 rows.
- `charge_radii.csv`: byte-identical; 6 rows.
- `a6_convergence.csv`: byte-identical; 36 rows.

The rows were re-baselined twice on 2026-12-18: first from the 1e-11 to
the 1e-8 overlap tolerance (ground states shift at most 1.5e-6 MeV and
the diffuse 1S0 pseudostate radius 14.89 -> 13.05 fm; the old 1e-11
threshold sat inside the spin-local noise band), then from the legacy
`K = 41.4710733` to the fdv2 `mN = 939.0` (`K = 41.4674518`; ground
states move by 3.6e-4 to 6e-3 MeV, tables in the worklog). The Linux
baseline of 0.3.1 (1e-11 cutoff, legacy K) is recorded in
`docs/archive/audit.md`. With the 1e-8 default no row sits on the
tolerance: the smallest retained normalized overlap eigenvalue is
reproducible to 3e-10 (spin-local) and 1e-6 (SU(4)) under a no-op width
rescaling, and the native/Python ranks agree exactly in every fixture.

Acceptance: text columns identical; |ΔE| ≤ 1e-6 MeV and |Δr| ≤ 1e-6 fm
against the committed rows; `rank` identical. Larger moves are a
re-baseline and must be recorded in the commit.

## Measured run times

Intel i9-9980HK (16 threads), macOS, 2026-12-18; Python 3.14.7, NumPy
2.5.5, SciPy 1.18.1; kernel built with Apple clang + libomp (OpenMP,
8 threads) unless noted:

| gate | real |
|---|---:|
| `python -m unittest discover -s tests` (23 tests) | ~30 s (solver 6 s, job files 20 s) |
| `tests.test_solver` with `FEWBODY_CG_OPENMP=0` | 13 s (6 s with OpenMP) |
| `fewbody-cg triton` / `alpha` / `deuteron` (defaults, with startup) | ≈ 1 s each |
| `fewbody-cg n-alpha` (default, 1600 shapes) | 8.3 s (kernel 5.2 s; 4.1 s with `FEWBODY_CG_NATIVE=1`) |
| `fewbody-cg a6` (default, 4 traps) | 2.9 s (kernel 2.6 s; 2.2 s native) |
| `fewbody-cg a6 --omega0 0.25 0.5 1 2 4 8 --levels 2 --core-shapes 10 --relative-widths 7 --compact-shapes 600` | 20 s (was 63 s) |
| `scripts/check_examples.py` (14 CLI runs + comparison) | 42 s (deuteron 5 s, charge radii 8 s, a6 29 s) |
| native CTest default set (`-LE heavy`, 12 tests) | ~40 s (fixture export 12 s, replay 6.6 s, CLI 8.8 s, job 0.3 s, fdv2 0.05 s, iterative 5.4 s, projector 1.3 s) |
| native CTest heavy label (`-L heavy`, 4 tests + setup) | ~2 min (export heavy 39 s, replay heavy 34 s, CLI heavy 30 s) |
| native replay: deuteron 10 ms; triton 30 ms; alpha 0.14 s; reduced n-alpha 1.7 s; a6 default 2.2 s; triton spin-local 0.36 s; alpha spin-local 1.1 s | peak RSS 9 / 30 / 116 / 319 / 774 / 291 / 425 MB |
| reference-data regeneration, all three files | 42 s (deuteron 5 s; charge radii 8 s; a6 29 s) |

Numbers fluctuate by ~15% between runs on this laptop. The separable
kernel branch is memory-bound (blocking, A=6 valence exchange); the
local and L=1 branches are compute-bound and gain ~1.2–1.3× from the
opt-in native flags. Linux builds default to OpenMP. Re-measure after
changes that alter the suite mix or the kernel and update this table
with the machine and date.
