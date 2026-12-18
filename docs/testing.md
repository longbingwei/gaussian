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
root (15 tests in `tests/test_solver.py`). Requirements: NumPy, SciPy,
threadpoolctl and a C++17 compiler; the first run compiles the kernel
into `~/.cache/fewbody_cg` (override with `XDG_CACHE_HOME`). The
suite passes identically with an OpenMP kernel and with
`FEWBODY_CG_OPENMP=0`.

| group | tests | covers |
|---|---|---|
| pair kernels | `test_vacuum_gaussian_pairs`, `test_two_body_kernels`, `test_six_body_pair_kernels` | oscillator-vacuum pair ratios, closed-form d=1 slots, six-body separable and local pair kernels |
| symmetry | `test_five_body_pauli_projection`, `test_six_body_projector`, `test_deuteron_spin_channels`, `test_six_body_valence_exchange` | [41] Pauli null state, [42] rank-one projector, spin-local 3S1/1S0 channels, reduced vs full A=6 permutation sums |
| benchmarks | `test_free_trap_gaussian`, `test_nalpha_levels`, `test_local_spin_benchmarks`, `test_six_body_oscillator`, `test_charge_radii`, `test_deuteron_benchmarks` | noninteracting traps, interacting n-alpha levels, spin-local energies, oscillator A=6, radii, deuteron radial/resolvent references |
| internals | `test_spin_local_inverse`, `test_invalid_inputs` | closed-form 2×2/3×3 inverse against `numpy.linalg`; rejected inputs |

Tolerances: algebraic identities are pinned at 1e-10..1e-14 absolute or
relative; interacting levels at 1e-4..1e-5 MeV (n-alpha .007 MeV); radii
at 1e-3 fm (exact identities at `places=` 5–7); the oscillator
benchmarks at 1e-5 MeV. Isolated checks:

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
  in the middle) and the cutoff.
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
  `TestReplayHeavy` and `TestCliHeavy` replay them. Plain `ctest` runs all
  ten tests; `-LE heavy` selects the fast default set and `-L heavy` the
  three heavy tests (plus their fixture setup).

`gausscode <system> --basis FILE --profile` prints read/assembly/operators/
metric map/alpha reference/ritz/write timings, peak RSS, the memory
estimate, the Lanczos diagnostics and the run record (`record:
basis_sha256=... basis_hash=... force_sha256=... force=... traps=...
levels=... cutoff=... diagonal_floor=... solver=... status=ok`) on
stderr. `--record PATH` writes the same line to a file (`status=error` on
failure).

Fixture manifest (v2, `cpp/include/gausscode/Fixture.h`): the basis
arrays are stored as shortest round-trip floats with a `basis_hash`
(sha256 of widths then directions as little-endian doubles, checked in
`TestReplayParity`); fixtures for SU(4) bases carry fixed raw kernel-slot
samples (`checks`, slots 0..3 at fixed index pairs) which the replay test
recomputes; n-alpha and a6 fixtures record the selected alpha core
indices as a `# core_indices ...` metadata comment. Legs with null states
(deleted indices under the primitive floor) and the reduced/full A=6
permutation comparison are covered by synthetic unit tests
(`TestMetricMap` scaling-plus-deleted-row case, `TestSymmetry`) rather
than fixtures.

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
MacPorts libraries). Eigenvectors of overlap directions near the 1e-11
relative cutoff are only determined to about eps/s, so radii of diffuse
Ritz pseudostates are limited by conditioning and by the cutoff itself:
the default 1S0 pseudostate radius is 14.89 fm at cutoff 1e-11, 14.46 fm
at 1e-10 and 13.05 fm at 1e-8, and rounding-level noise of 1e-16 in the
overlap eigensolve moves it by up to 4e-7 fm. The acceptance rule
therefore depends on the level energy:

- bound levels (E < 0): |dE| <= 1e-6 MeV and |dr| <= 1e-6 fm;
- positive-energy pseudostates: |dE| <= 1e-5 MeV and
  |dr| <= 1e-6 max(1, r);
- `alpha_energy_mev` uses the same rule keyed on its own value and
  `relative_energy_mev` on the sign of the relative energy;
- near-degenerate rows (same trap and channel, energies within 1e-7
  relative) are compared by the invariant subspace sums of E and r^2;
- a rank difference is accepted only when every disputed normalized
  overlap eigenvalue lies within 10% of the cutoff, and is printed. The
  triton spin-local row sits on the cutoff (eigenvalues 0.953, 0.964 and
  1.063 times the cutoff): rank 368 with this build, 370 in the committed
  `charge_radii.csv`; energies and radii agree to 5e-13 either way.

Measured native minus Python on the default fixtures (52 rows):

| rows | max abs dE (MeV) | max abs dr (fm) | other (MeV) |
|---|---:|---:|---|
| 21 deuteron rows: 8 bound, 13 positive compact | 9.3e-9 | 2.2e-7 | |
| `deuteron_edge_rank_deficient` level 1 (r_m = 8.0 fm, rank 17 of 40) | 6.3e-7 | 1.9e-6 | |
| `deuteron_edge_rank_deficient` level 2 (r_m = 7.6 fm) | 2.1e-6 | 1.8e-6 | |
| `deuteron_local_trap` level 1 at h0 = 0 (r_m = 19.5 fm) | 4.9e-8 | 3.2e-6 | |
| `deuteron_spin_1S0` (r_m = 14.9 fm) | 1.6e-8 | 2.8e-6 | |
| triton local/separable, alpha local/separable (4 rows) | 1.2e-11 | 4.9e-12 | |
| n-alpha reduced (4 rows) | 6.0e-11 | 4.6e-10 | alpha 2.0e-13, relative 6.0e-11 |
| a6 default basis (12 rows, six traps) | 3.5e-9 | 5.4e-10 | alpha 9.9e-13, relative 3.5e-9 |
| triton spin-local (320 X/R shapes) | 0.0 | 4.7e-13 | rank 368 |
| alpha spin-local (420 X/R shapes) | 2.0e-13 | 2.6e-14 | rank 985 |

Free-trapped cases: triton 36.0000001 MeV, alpha 54.0000018 MeV; the free
A=6 oscillator at h0 = 2 MeV gives 19.0000009, 9.0000000 and relative
10.0000009 MeV; the reduced n-alpha relative levels are 0.43284, 0.49792,
0.91593 and 0.70989 MeV (Python benchmark values 0.43252, 0.49747,
0.91563, 0.70929 within 0.007). Spin-local benchmarks: triton −8.921535
MeV, r_pp 1.668270, r_ch 1.814431; alpha −31.419818 MeV; free spin-local
triton/alpha 36.0000000 / 54.0000000 MeV.

The deuteron separable row agrees to 4e-14 MeV and 3e-11 fm, the local
default row to 1.3e-12 MeV and 7.6e-10 fm (both well inside the bound
gate). The native deuteron solve takes about 10 ms (assembly 3.5 ms,
metric map 6 ms, Ritz 0.08 ms, peak RSS ~10 MB). Native replay timings:
triton 15 ms assembly + 27 ms metric, alpha 89 + 136 ms, reduced n-alpha
2.1 s assembly (peak RSS ~370 MB), a6 default basis 2.7 s assembly
(peak RSS ~785 MB; the kernel's projected-array precomputation dominates
the memory), triton spin-local 0.22 s + 0.45 s (331 MB), alpha spin-local
1.1 s + 1.0 s (450 MB). The Python phases of the default separable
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

Reproduction note (measured 2026-12-17 with `scripts/check_examples.py`,
Intel i9-9980HK macOS 26.7.1, Apple clang + libomp kernel, Python 3.14.7,
NumPy 2.5.3, SciPy 1.18.1, threadpoolctl 3.8.0, OpenMP 4 threads,
OPENBLAS_NUM_THREADS=1; total 44 s. The Linux audit baseline on 0.3.1
reports the same picture: deuteron 1.7e-9 MeV / 2.9e-7 fm, charge radii
2.1e-14 / 8.0e-14, a6 1.2e-8 / 1.8e-9, same rank crossing):

- `deuteron.csv`: byte-identical (it was generated on this platform).
- `charge_radii.csv`: all six rows reproduce; max |ΔE| = 7.1e-14 MeV,
  max |Δr| = 1.5e-13 fm. The triton spin-local `rank` is 368 here and
  370 in the committed row: two overlap eigenvalues sit within ~1e-14
  of the 1e-11 relative cutoff and flip with the LAPACK/BLAS
  implementation, without moving the energy or radii beyond the values
  above.
- `a6_convergence.csv`: all 36 rows reproduce; max |ΔE| = 1.0e-8 MeV,
  max |Δr| = 1.6e-9 fm; ranks and text columns identical. (The
  valence-exchange permutation reduction and the blocked sweep change
  summation order, hence rounding-level moves of this size; before
  them the spread was 2.0e-9 MeV.)

Acceptance: text columns identical; |ΔE| ≤ 1e-6 MeV and |Δr| ≤ 1e-6 fm
against the committed rows; `rank` identical except where a spin-local
row sits on the overlap cutoff (report the difference). Larger moves
are a re-baseline and must be recorded in the commit.

## Measured run times

Intel i9-9980HK (16 threads), macOS, 2026-12-17; Python 3.14, NumPy
2.5.3, SciPy 1.18.1; kernel built with Apple clang + libomp (OpenMP,
8 threads) unless noted:

| gate | real |
|---|---:|
| `python -m unittest discover -s tests` | 6–8 s |
| same with `FEWBODY_CG_OPENMP=0` | 14–15 s |
| `fewbody-cg triton` / `alpha` / `deuteron` (defaults) | < 0.2 s each |
| `fewbody-cg n-alpha` (default, 1600 shapes) | 8.3 s (kernel 5.2 s; 4.1 s with `FEWBODY_CG_NATIVE=1`) |
| `fewbody-cg a6` (default, 4 traps) | 2.9 s (kernel 2.6 s; 2.2 s native) |
| `fewbody-cg a6 --omega0 0.25 0.5 1 2 4 8 --levels 2 --core-shapes 10 --relative-widths 7 --compact-shapes 600` | 20 s (was 63 s) |
| `scripts/check_examples.py` (14 CLI runs + comparison) | 44 s (deuteron 5 s, charge radii 9 s, a6 30 s) |
| native CTest default set (`-LE heavy`, 10 tests) | ~33 s (fixture export 9 s, replay 6 s, CLI 9 s, iterative 5 s, projector 1.3 s) |
| native CTest heavy label (`-L heavy`, 3 tests + setup) | ~2.5 min (export 50 s, replay 50 s, CLI 40 s) |
| native replay: deuteron 10 ms; triton 46 ms; alpha 0.25 s; reduced n-alpha 2.4 s; a6 default 3.0 s; triton spin-local 0.7 s; alpha spin-local 2.3 s | peak RSS 10 / 26 / 123 / 367 / 785 / 331 / 450 MB |
| reference-data regeneration, all three files | ≈ 55 s (deuteron ≈ 5 s; charge radii ≈ 10 s; a6 412/902/1102 scans ≈ 5/12/20 s) |

Numbers fluctuate by ~15% between runs on this laptop. The separable
kernel branch is memory-bound (blocking, A=6 valence exchange); the
local and L=1 branches are compute-bound and gain ~1.2–1.3× from the
opt-in native flags. Linux builds default to OpenMP. Re-measure after
changes that alter the suite mix or the kernel and update this table
with the machine and date.
