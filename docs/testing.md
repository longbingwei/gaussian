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

## Native build and tests (P1a)

    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
          -DPython3_EXECUTABLE=/path/to/python-with-deps
    cmake --build build --parallel
    ctest --test-dir build --output-on-failure

CTest runs:

- `TestKernel` — analytic kernel checks for A = 2..4 (vacuum Gaussian
  pair ratios and closed-form d=1 slots), including the `Geometry` pair
  frames at d = 2, 3.
- `TestMetricMap` — `C^T N C = I`, transformed operators, the primitive
  scaling F, the overlap spectrum, the diagonal floor (with a deleted row
  in the middle) and the cutoff.
- `TestRadialReference` — the finite-difference radial equation and the
  separable resolvent root; with the generated fixtures it also compares
  the native deuteron levels with those references.
- `TestDeuteronParity` — replay of every fixture in `cpp/tests/fixtures`
  and `build/fixtures` (expected rows written by the Python path), the
  permutation weights and the primitive-space round trip `c = C z`.
- `TestCli` — the binary on a fixture; with the generated fixtures it
  compares all six rows of `examples/deuteron.csv` and checks error exits.
- `ExportFixtures` — `scripts/export_basis.py --large`, a CTest fixture
  setup that runs only when the Python package dependencies are
  importable. It writes the default 160-shape deuteron cases (separable,
  local, local trap scan, spin-local 3S1 and 1S0), the two calibrated local
  forces of `examples/deuteron.csv` and seeded edge cases (rank-deficient
  40-width basis, duplicate widths, single shape, free trap, near-dependent
  widths) into `build/fixtures`. Without it the replay tests still run on
  the in-tree small fixtures.

`gausscode deuteron --basis FILE --profile` prints read/assembly/operators/
metric map/Ritz/write timings and peak RSS on stderr.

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
  |dr| <= 1e-6 max(1, r).

Measured native minus Python on the generated fixtures (25 rows):

| rows | max abs dE (MeV) | max abs dr (fm) |
|---|---:|---:|
| 21 rows: 8 bound, 13 positive compact | 9.3e-9 | 2.2e-7 |
| `deuteron_edge_rank_deficient` level 1 (r_m = 8.0 fm, rank 17 of 40) | 6.3e-7 | 1.9e-6 |
| `deuteron_edge_rank_deficient` level 2 (r_m = 7.6 fm) | 2.1e-6 | 1.8e-6 |
| `deuteron_local_trap` level 1 at h0 = 0 (r_m = 19.5 fm) | 4.9e-8 | 3.2e-6 |
| `deuteron_spin_1S0` (r_m = 14.9 fm) | 1.6e-8 | 2.8e-6 |

The separable row agrees to 4e-14 MeV and 3e-11 fm, the local default row
to 1.3e-12 MeV and 7.6e-10 fm (both well inside the bound gate). The
native solve takes about 10 ms (assembly 3.5 ms, metric map 6 ms, Ritz
0.08 ms, peak RSS ~10 MB). The Python phases of the same default
separable case on this machine (best of 5, BLAS threads 1) are reported
next to it in the performance section (`solver.md`): basis generation,
`spatial_matrices` (rotation and kernel), canonical transform and Ritz.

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
| native CTest suite (6 tests incl. fixture export) | 2–5 s |
| native deuteron replay (160 shapes) | 10 ms (peak RSS ~10 MB) |
| reference-data regeneration, all three files | ≈ 55 s (deuteron ≈ 5 s; charge radii ≈ 10 s; a6 412/902/1102 scans ≈ 5/12/20 s) |

Numbers fluctuate by ~15% between runs on this laptop. The separable
kernel branch is memory-bound (blocking, A=6 valence exchange); the
local and L=1 branches are compute-bound and gain ~1.2–1.3× from the
opt-in native flags. Linux builds default to OpenMP. Re-measure after
changes that alter the suite mix or the kernel and update this table
with the machine and date.
