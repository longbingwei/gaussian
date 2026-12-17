# fewbody-cg open items

Living register of open work. Details stay in the linked documents;
this file is the index. Reference items by ID in commits and notes.

Status: `open` (not started) | `active` (being worked) | `parked`
(waiting on a decision or consumer). Resolved records are indexed at
the end.

## Highest priority: kernels.cpp walkthrough (resume after the docs pass)

The framework outline is done (session 2026-12-17). Remaining sections
follow the loop nest; each becomes a walkthrough section in the
documentation (candidate: `docs/kernels.md`).

| id | item | status | details |
|---|---|---|---|
| O10 | Scalar block: how `invert<d>` (LDL^T) gives C and det, and N = w_p det^-3/2, t = 3/2 tr(B_i C B_j), s = 3 tr C ([eq:scalar]) | open | `kernels.cpp` `compute`, after `invert<d>(sum, cov)` |
| O11 | Separable branch: `projectPair` Schur complement ([eq:pair]) and `addPair` spectator overlap with prefactor A_B^(1/2); cofactor, LDL^T and empty-spectator cases | open | `kernels.cpp` `projectPair`, `addPair`, `positiveDeterminant` |
| O12 | Local rank-one update: determinant lemma (1 + kappa n^T C n)^-3/2 and the shifted inverse ([eq:local-pair]) | open | `kernels.cpp` local branch of the pair loop |
| O13 | L=1 block at A=5 (d=4): Wick contractions q = u^T C v and the T and rho^2 contractions ([eq:linear]) | open | `kernels.cpp` `if constexpr (d == 4)` blocks in `compute` and `addPair` |
| O14 | OpenMP layout and memory: spectator precompute, row-parallel triangular loop now inside blocked ket-row sweeps (R06) with per-shape offset lists, cache behaviour, cost n^2 A! d^2 | open | `kernels.cpp` `compute`; `solver.md` sec. 8; loop nest changed by R06 |

## Reference data and testing

| id | item | status | details |
|---|---|---|---|
| O01 | Reference-data check tool: a small script that regenerates `examples/*.csv` into a temporary directory and compares them with the acceptance bounds of `testing.md`, replacing the manual commands in `examples/README.md` | open | `testing.md` (reproduction note: deuteron byte-identical; charge-radii rank 368 vs 370 on the triton spin-local row at the overlap cutoff; a6 ≤ 2e-9 MeV); keep test-only tooling outside the package (`AGENTS.md`) |

## Solver and kernel

| id | item | status | details |
|---|---|---|---|
| O02 | Kernel remaining ideas after R06: S4×S2 coset reduction for isotropic-core oscillator seeds (48 -> 15 entries, 8–12 shapes), upper-triangle spectator storage (-29% traffic), explicit SIMD/vectorized invert | open | `solver.md` sec. 8; blocking and the A=6 valence-exchange reduction landed in R06 |
| O03 | Spin-local assembly in C++ (optional): `spin_local.build_matrices` is NumPy; closed-form inverse gave 1.9× (3.38 s → 1.75 s), a native port is estimated at 10–20× | parked | only worth it for large spin-local scans; `backend.py`/`kernels.cpp` can host the kernel |
| O04 | Tensor force, D-state and quadrupole moment for the deuteron: out of scope for the central pair forces | parked | `README.md` Deuteron; needs new operator kernels |
| O05 | Deuterons as clusters (d+alpha for 6Li, d+d, d+t): new cluster bases and projectors for A=5,6 | parked | declined 2026-12-15; the [42] sector already carries the SU(4) 6Li-like partner |
| O06 | Deuterons default force: packaged forces give −0.58 to −2.61 MeV two-body states; calibration uses `--force local --range ... --strength ...` | parked | no dedicated force kind (declined 2026-12-15); `README.md` Deuteron |

## Documentation

| id | item | status | details |
|---|---|---|---|
| O08 | `docs/archive/`: create with the first historical record (moved-out history, resolved register text) | open | `codestyle.md` ("Memos and documents") |
| O09 | A=5 seed pair factors in `model.seed_frequency` (`5/8+3q^2/16`, `3/4` separable; `1-q/2+5q^2/16`, `1-q/4` local) are configuration estimates, not exact projected expectations (measured single spherical P state: 0.606 separable vs 0.608 estimate; 0.371 local vs 0.370) | open | derive or replace with the exact `[41]` pair factors; the note (`eq:spherical-energy`) flags them as estimates |

## Resolved

| id | item | outcome |
|---|---|---|
| R01 | Initial import | `b54596e` (2026-12-14) |
| R02 | Deuteron (A=2) solver and `examples/deuteron.csv` | `a95cefa` (2026-12-14) |
| R03 | macOS OpenMP default (`backend.py`) and closed-form spin-local inverse (`spin_local.py`) | `58e16f4` (2026-12-15) |
| R04 | Documentation restructure and fdv2 style adoption | working tree, 2026-12-17; see `worklog.md` |
| R05 | In-line comments: matrix storage documentation and equation-label citations; 19 labels added to the note (34 total, all cited) | working tree, 2026-12-17; O07 closed |
| R06 | Kernel optimizations: blocked ket-row sweeps (bitwise identical), A=6 valence-exchange ket lists ([eq:valence-exchange], `test_six_body_valence_exchange`), opt-in `FEWBODY_CG_NATIVE=1` / `FEWBODY_CG_FLAGS`; a6 default 5.9 → 2.9 s, 1102-shape scan 63 → 20 s, n-alpha kernel 5.2 s (native 4.1 s) | working tree, 2026-12-17 |

## Planned order

1. O10–O14: kernels.cpp walkthrough (highest priority, after the docs
   pass).
2. O01 reference-data check tool, O09 A=5 seed factors, O08 archive.
3. O02 kernel A=6 cost; O03–O06 parked items last.
