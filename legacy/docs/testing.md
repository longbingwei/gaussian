# Legacy Python reference: testing and reference data

This note covers the frozen Python reference implementation under
`legacy/`. The native C++ test gates are in `../../docs/testing.md`; the
committed reference rows stay at the repository root in `examples/`.

## Gate matrix (legacy reference)

- Comments/docs only in `legacy/`: compile the shared kernel
  (`python -c "from fewbody_cg.backend import load_kernel; load_kernel()"`
  from `legacy/`).
- Changes to the reference-data protocol or the legacy CLI: run the full
  Python suite and `scripts/check_examples.py`.
- Re-baselining `examples/*.csv` must also pass the native `TestCli`
  comparison; see `../../docs/testing.md` and `../../examples/README.md`.

## Python suite

Entry point from the `legacy/` directory:

    python -m unittest discover -s tests

23 tests (16 in `tests/test_solver.py`, 7 in `tests/test_jobfile.py`;
about 25–30 s; the job tests run the CLI for every system). Requirements:
NumPy, SciPy, threadpoolctl and a C++17 compiler; the first run compiles
`../cpp/src/GaussianKernel.cpp` into `~/.cache/fewbody_cg` (override with
`XDG_CACHE_HOME`). The suite passes identically with an OpenMP kernel and
with `FEWBODY_CG_OPENMP=0`. From the repository root, run it as
`PYTHONPATH=legacy python -m unittest discover -s legacy/tests`.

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
oscillator benchmarks at 1e-5 MeV. Isolated checks from `legacy/`:

    python -m unittest discover -s tests -k deuteron
    python -m fewbody_cg a6 --omega0 2 --strength 0 --alpha-shapes 40 --core-shapes 2 --relative-widths 3 --compact-shapes 0

The oscillator command should give `energy_mev` ≈ 19,
`alpha_energy_mev` ≈ 9, and `relative_energy_mev` ≈ 10.

## Reference data

The committed files are at the repository root: `examples/deuteron.csv`,
`examples/charge_radii.csv` and `examples/a6_convergence.csv`; their
row contents and generating commands are in `../../examples/README.md`.
They are produced by the legacy CLI and checked against the native solver
by `TestCli`.

Protocol (implemented by `scripts/check_examples.py` from this
directory, or `legacy/scripts/check_examples.py` from the repository
root):

    python legacy/scripts/check_examples.py            # check against examples/
    python legacy/scripts/check_examples.py --update   # re-baseline (review diff)

- regenerate each file into a temporary directory with the
  `examples/README.md` commands (legacy CLI `python -m fewbody_cg ...
  --csv`);
- compare with the committed copy using the acceptance below;
- re-baselining (a deliberate numeric change): regenerate, review
  `git diff examples/`, record the cause and magnitude in the commit
  message, then re-run the comparison;
- do not hand-edit the CSV files; the CLI writes CRLF line endings.

Reproduction note (2026-12-18, after the re-baseline to
`overlap_tolerance` 1e-8 and the fdv2 constants; measured with
`scripts/check_examples.py`, Intel i9-9980HK macOS 26.7.1, Apple clang +
libomp kernel, Python 3.14.7, NumPy 2.5.5, SciPy 1.18.1, threadpoolctl
3.8.0, OpenMP 4 threads, OPENBLAS_NUM_THREADS=1; total 42–48 s):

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
`../../docs/archive/audit.md`. With the 1e-8 default no row sits on the
tolerance: the smallest retained normalized overlap eigenvalue is
reproducible to 3e-10 (spin-local) and 1e-6 (SU(4)) under a no-op width
rescaling, and the native/Python ranks agree exactly in every fixture.

Acceptance: text columns identical; |ΔE| ≤ 1e-6 MeV and |Δr| ≤ 1e-6 fm
against the committed rows; `rank` identical. Larger moves are a
re-baseline and must be recorded in the commit.

## Measured legacy run times

Intel i9-9980HK (16 threads), macOS, 2026-12-18; Python 3.14.7, NumPy
2.5.5, SciPy 1.18.1; kernel built with Apple clang + libomp (OpenMP,
8 threads) unless noted:

| gate | real |
|---|---:|
| `python -m unittest discover -s tests` (23 tests) | ~25–30 s (solver 6 s, job files 20 s) |
| `tests.test_solver` with `FEWBODY_CG_OPENMP=0` | 13 s (6 s with OpenMP) |
| `fewbody-cg triton` / `alpha` / `deuteron` (defaults, with startup) | ≈ 1 s each |
| `fewbody-cg n-alpha` (default, 1600 shapes) | 8.3 s (kernel 5.2 s; 4.1 s with `FEWBODY_CG_NATIVE=1`) |
| `fewbody-cg a6` (default, 4 traps) | 2.9 s (kernel 2.6 s; 2.2 s native) |
| `fewbody-cg a6 --omega0 0.25 0.5 1 2 4 8 --levels 2 --core-shapes 10 --relative-widths 7 --compact-shapes 600` | 20 s (was 63 s) |
| `scripts/check_examples.py` (14 CLI runs + comparison) | 42–48 s (deuteron 5 s, charge radii 8 s, a6 29 s) |

Numbers fluctuate by ~15% between runs on this laptop. The legacy kernel
branch is memory-bound (blocking, A=6 valence exchange); the local and
L=1 branches are compute-bound and gain ~1.2–1.3× from the opt-in native
flags. Re-measure after changes if legacy code is touched.
