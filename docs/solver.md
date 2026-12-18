# MEMO — fewbody-cg: intrinsic correlated-Gaussian solver for A=2..6

`fewbody_cg/` is a Python package with one C++17 kernel for the
intrinsic correlated-Gaussian Rayleigh–Ritz problem: the deuteron (²H),
³H, ⁴He, trapped neutron–alpha (A=5, S and P) and trapped A=6
\(L^\pi=0^+\) levels in the spatial \([42]\) sector. Energies are in MeV
and distances in fm. The Hamiltonian uses equal nucleon masses and a
two-body nuclear force.

## 1. Ground rules

- \(K=\hbar^2/m_N=41.4674518\) MeV fm² (`PhysConst.K`). The physical
  constants live in `fewbody_cg.physconst.PhysConst` with the fdv2
  baseline (`hbarC` 197.3269804 MeV fm, `mN` 939.0 MeV, `mpi` 138.03 MeV,
  `gA` 1.29, `fpi` 92.4 MeV; `massP` 938.27208943 MeV and the proton and
  neutron charge radii for the one-body charge radius); they are passed
  explicitly to the solvers and basis builders and can be overridden by
  job keys (`hbarC`, `mN`/`massN`, `mpi`/`massPi`, `gA`, `fpi`, `massP`,
  `r_proton`, `r2_neutron`). The intrinsic
  Hamiltonian is \(T_{\rm int}+\sum_{i<j}V_{ij}\); a trap adds
  \(h_0^2\rho^2/(2K)\) with \(h_0=\hbar\omega_0\) in MeV
  (CG_FewBody [eq:H]).
- `model.geometry(A)` returns \(J^T\) and the pair unit directions
  \(n_{ij}\): \(X=Jr\) gives \(d=A-1\) orthonormal Jacobi rows in fm
  and \(\mathbf r_i-\mathbf r_j=\sqrt2 X^Tn_{ij}\).
- A width matrix \(B\) (fm⁻²) enters \(\exp[-\tr(X^TBX)/2]\); an
  SU(4) shape is the pair `(B, v)` with the \(L=1\) direction \(v\)
  supplying \(v^TX_z\). The width scale \(h/K\) is a basis parameter,
  independent of the retained trap \(h_0\).
- Free-space calculations use `traps=(0.,)`. Untrapped Ritz levels
  above a breakup threshold are discretized continuum states.
- A=2 is the d=1 case: scalar widths and the spatial symmetrizer
  \((1+P_{12})/2\). The SU(4) forces give one channel `0`, degenerate
  in \((S,T)\); the spin-local force gives channels `3S1`
  (\(V_c+V_\sigma\)) and `1S0` (\(V_c-3V_\sigma\)) from its central
  combinations on the symmetric path (CG_FewBody
  [eq:two-body-kernels]).

## 2. Physics conventions

### Forces

| kind | pair operator | R (fm) | strength (MeV) |
|---|---|---:|---:|
| `separable` | SU(4) normalized rank-one Gaussian projector | 1.77479439 | g = −16.95832788 |
| `local` | SU(4) multiplicative Gaussian | 2.06472 | V = −33.801424 |
| `spin-local` | \((V_c+V_\sigma\,\sigma_i\cdot\sigma_j)e^{-r^2/R^2}\) | 2.06472 | V_c = −38.814608, V_σ = −5.013184 |

- `--range`, `--strength` and `--spin-strength` override the defaults;
  `Interaction` validates (positive range, finite strengths, spin
  strength only for the spin-local kind).
- Both SU(4) forces work in all five solvers. The spin-local force
  supports the \(L=0\) deuteron, triton and alpha; `n-alpha` and `a6`
  reject it.
- The packaged forces are tuned for A=3,4; their two-body predictions
  are not the physical deuteron (section 7). A central Gaussian
  calibrated with `--force local --range R --strength V` reproduces
  \(E_d\) and optionally \(r_{\rm ch}\); no separate force kind exists.

### Spatial symmetry (SU(4) path)

- A=2,3,4: full symmetrizer, weights \(1/A!\); A=2 pairs the
  symmetric space with the \((S,T)=(1,0)\) and \((0,1)\) states.
- A=5: core-symmetric line of [41], weights
  \((5\,\mathbf 1_{\pi(5)=5}-1)/120\). A fully symmetric Gaussian is
  Pauli forbidden; the \(L=1\) relative factor permits the P wave.
- A=6: [42], weights from the pair-incidence representation
  (1.5, −2.25, 9 over 720); see `symmetry.spatial_permutations` and
  CG_FewBody [eq:pair-incidence].

### Spin-local path

- A=3,4 with explicit spin and isospin: four internal components per
  width (pair-12 singlet and triplet couplings for spin and isospin),
  dimensionless widths acting on \(X/R\); kinetic and radius restore
  \(K/R^2\) and \(R^2\). Code: `internal.py`, `spin_local.py`.
- The antisymmetrizer carries the permutation sign;
  \(\sigma_i\cdot\sigma_j=2P_{ij}^{(\sigma)}-I\).

### Radii

- \(r_{\rm pp}\): proton coordinates relative to the CM
  (CG_FewBody [eq:point-proton]); \(r_{\rm m}=\sqrt{\langle\rho^2\rangle/A}\).
  \(r_{\rm pp}=r_{\rm m}\) for the deuteron, the spatially symmetric
  SU(4) states and the \(T=0\) alpha.
- \(r_{\rm ch}\) adds \(R_p\), \((N/Z)\langle R_n^2\rangle\) and the
  Darwin–Foldy term (CG_FewBody [eq:charge]); \(R_p=0.84075\) fm
  (CODATA 2022), \(\langle R_n^2\rangle=-0.1155\) fm² (PDG 2024),
  DF = 0.03317 fm². One-body operator only; the spin–orbit radius
  term vanishes in the \(L=0\) spaces.

## 3. Module map

| module | contents |
|---|---|
| `model.py` | `K`, `DEFAULT_FORCES`, `Interaction`, `geometry`, `seed_frequency` |
| `basis.py` | `compact_basis`, `cluster_basis`, `cluster_pair_sources`, `alpha_subset`, `a6_basis` |
| `symmetry.py` | `spatial_permutations` (SU(4) projector labels and weights, A=2..6) |
| `internal.py` | spin/isospin coupling, permutation action, `sigmas` (A=3,4) |
| `spin_local.py` | `trial_shapes`, `inverse_determinant` (closed-form 2×2/3×3), `build_matrices` |
| `backend.py` | `libomp_dirs`, `openmp_flags`, `load_kernel` (compile, cache, ctypes) |
| `kernels.cpp` | templated d=1..5 analytic matrix elements; 8 slots (L=0, L=1 groups) |
| `solver.py` | `Level`, `permutation_lists`, `spatial_matrices`, `canonical_matrices`, `spatial_operators`, `spin_operators`, `level_grid`, `solve_nucleus`, `cluster_core`, `with_alpha_threshold`, `solve_nalpha`, `solve_a6` |
| `observables.py` | `one_body_charge_radius`, `trap_function` |
| `cli.py` | argparse CLI, `write_levels` CSV output |
| `tests/test_solver.py` | 15 reference tests (`testing.md`) |

The native replay tree `cpp/` ports the SU(4) path for A=2..6 and the
spin-local A=3,4 path (plan phases P0/P1; `../README.md` "Native build
(P1)"), including the [41] and [42] weights and the A=6 valence-exchange
reduction (`cpp/src/Symmetry.cpp`), the A=5 L=1 (P) channel, and the
spin-isospin assembly with the triton proton insertion
(`cpp/src/Internal.cpp`, `cpp/src/SpinLocal.cpp`). The P2 layer adds the
checked size arithmetic and memory estimate (`cpp/src/Memory.cpp`), the
streamed retained product and thick-restart Lanczos with dense subset
fallback (`cpp/src/Solver.cpp`), the Gaussian many-body separable
projectors of [eq:multi-sep-force] for b=2..4 (`cpp/src/Projector.cpp`,
`cpp/src/MultiForce.cpp`), and SHA-256 fixture/force hashes for the run
record (`cpp/src/Hash.cpp`). It calls `kernels.cpp` through
`cpp/src/Kernel.cpp`, so the buffer layout at the top of `kernels.cpp` has
two consumers during coexistence: `backend.py` with
`solver.spatial_matrices`, and `gausscode::spatialMatrices`.

## 4. The calculation pipeline

1. **Entry point.** `cli.main` builds an `Interaction` and calls one
   of `solve_nucleus`, `solve_nalpha`, and `solve_a6` in `solver.py`;
   the Python interface exposes the same solvers. `solve_nucleus`
   handles ²H, ³H and ⁴He; its spin-local deuteron channels are the two
   central combinations on the SU(4) spatial path.
2. **Geometry and basis.** `model.geometry` gives the `J.T` of the
   \(d=A-1\) orthonormal Jacobi rows and the pair unit vectors with
   \(\mathbf r_i-\mathbf r_j=\sqrt2 X^Tn_{ij}\). The SU(4) builders in
   `basis.py` supply `(widths, directions)` of shapes `(n, d, d)` and
   `(n, d)`; \(B\) is in \(\mathrm{fm}^{-2}\) in
   \(\exp[-\tr(X^TBX)/2]\) and \(v\) supplies \(v^TX_z\) for \(L=1\).
3. **Projection and assembly.** On the SU(4) path, `spatial_matrices`
   rotates the primitive kets and calls `kernels.cpp` through
   `backend.load_kernel`, with projector weights from
   `symmetry.spatial_permutations`. The eight output slots are two
   groups of \((N,T/K,V/g,\rho^2)\) matrices (first \(L=0\), second
   \(L=1\) for A=5), each including the Gaussian overlap; for ²H the
   single scalar width (\(d=1\)) gives closed forms. On the spin-local
   path for ³H and ⁴He, `spin_local.build_matrices` uses dimensionless
   \(X/R\) and a four-component spin–isospin basis per width, indexed
   by `(width, internal component)` on both sides.
4. **Orthonormalization and trap scan.** `spatial_operators` or
   `spin_operators` restore operator units. `canonical_matrices` drops
   nearly null projected norms, scales the overlap to unit diagonal and
   truncates small relative overlap eigenvalues, transforming all
   operators into the same retained orthonormal space. Varying the
   coefficients in the normalized Hamiltonian expectation gives
   \(Hc=ENc\) (discrete generator coordinate method; the Gaussian
   widths label the trial states). `level_grid` diagonalizes
   \(T+V+h_0^2\rho^2/(2K)\) densely for the requested lowest levels and
   takes radius expectations in the Ritz states.
5. **Cluster references and output.** `cluster_core` solves the full
   alpha basis for same-trap reference energies and selects widths for
   the five- or six-body trial products, which get their own Ritz
   coefficients. `with_alpha_threshold` fills the relative energies;
   `observables.py` provides the charge-radius conversion and optional
   weak-trap n-alpha inversion; `cli.write_levels` writes the CSV rows.

## 5. Basis construction

The note's introduction (`CG_FewBody.tex` Sec. cg) defines shape,
primitive and projected basis function; the implementation terms
(compact, cluster and pair-deformed shapes) are in the note's appendix
and in the paragraphs below.

### Scalar alpha basis

A **shape** is one complete width matrix \(B^{(m)}\) for the SU(4)
scalar alpha: one **primitive**, the Gaussian before spatial
symmetrization. Its six pair factors multiply; the symmetrizer
averages the whole product over the 24 relabelings, and the resulting
basis function carries one Ritz coefficient.

The default alpha basis starts with a variational single-width Gaussian
and eight prescribed pair deformations toward the separable form-factor
width; the other 611 shapes sample pair weights independently (seed
817; appending with `--shapes`: 200/400/620 gave ranks 131/203/262 and
\(\Delta E=-1.31\times10^{-6}\) MeV from 200 to 620). Each general
Gaussian mixes even HO shells; the note (Sec. alpha-basis) gives the
sampling ranges and the deformation formula.

### Relative widths for neutron–alpha

The five-body default uses 620 alpha trial shapes, selects 28 of them
for cluster products and pairs each with 26 relative Gaussians whose
widths follow a logarithmic grid of energy parameters \(h_j\) from
0.005 to 60 MeV (Gaussian length \(b_j=\sqrt{(5/4)K/h_j}\) in the
physical separation). These are basis inputs; the physical trap
\(h_0=\hbar\omega_0\) enters the Hamiltonian. The \(S\)-wave product
uses a scalar relative Gaussian and the \(P\)-wave product a linear
relative factor. With 72 pair-deformed and 800 compact shapes the
default five-body space has 1600 shapes; each projected trial function
gets its own Ritz coefficient.

A smaller check is `fewbody-cg n-alpha --omega0 0.25 0.5 1
--alpha-shapes 380 --core-shapes 21 --relative-widths 26
--compact-shapes 580`. Check level stability against alpha and
five-body basis sizes and the overlap tolerance; shallow traps need diffuse
relative Gaussians. **--trap-function** adds the weak-trap estimate of
\(k^{2L+1}\cot\delta_L\); for free-space extraction compare levels at
several trap strengths and control finite-trap corrections.

### Trapped A=6

**a6** computes positive-parity \(L=0\) levels in the spatial \([42]\)
sector: the SU(4) partners \((S,T)=(0,1)\) and \((1,0)\) with ⁶He- and
⁶Li-like quantum numbers share one spectrum. The output gives \(E_6\),
the matter radius and \(E_6-E_\alpha\) at the same \(\hbar\omega_0\);
an alpha-plus-dimer threshold would also need the trapped dimer energy.

Defaults: traps 0.5, 1, 2, 4 MeV; **--core-shapes** 8 selected alpha
shapes, **--relative-widths** 5 along each of the two relative Jacobi
coordinates, **--compact-shapes** 200 pair-deformed and general shapes,
plus two oscillator seed shapes per distinct trap energy. The alpha
threshold adds one oscillator-matched shape per distinct trap energy to
the requested **--alpha-shapes**. The assembly uses up to 720 relative
permutations per shape; valence-exchange shapes store 360 with the
summed weight ([eq:valence-exchange]). The 902-shape scan
(`--core-shapes 10 --relative-widths 7
--compact-shapes 400`, traps 0.25 0.5 1 2 4 8 MeV, `--levels 2`) and
its 1102-shape enlargement (`--compact-shapes 600`) are in
`examples/a6_convergence.csv`: the enlargement shifts the ground
levels by at most 7.6 keV and the first excited levels by at most
49 keV.

Noninteracting benchmark: the trap's lowest configuration is
\(0s^4\,0p^2\), with the CM in its ground state, so the five relative
oscillators give \(E_6=(15/2+2)\hbar\omega_0\) and
\(E_\alpha=(9/2)\hbar\omega_0\) (the note derives the basis
connection).

## 6. Where to make a change

| area | source to start with | validation in `tests/test_solver.py` |
|---|---|---|
| Force ranges, strengths, or pair integrals | `model.py`, `kernels.cpp` | `test_vacuum_gaussian_pairs`, `test_two_body_kernels`, `test_six_body_pair_kernels` |
| Kernel buffer layout / `make_matrices` ABI | `kernels.cpp` header, `backend.py`, `cpp/src/Kernel.cpp`, `cpp/src/Solver.cpp` | `test_two_body_kernels`, `test_six_body_pair_kernels`, `TestKernel`, `TestDeuteronParity` |
| Spatial or internal symmetry | `symmetry.py`, `internal.py` | `test_five_body_pauli_projection`, `test_six_body_projector`, `test_local_spin_benchmarks`, `test_deuteron_spin_channels` |
| Cluster widths, trap energies, or overlap tolerance | `basis.py`, `solver.py` | `test_nalpha_levels`, `test_free_trap_gaussian`, `test_six_body_oscillator`, `test_deuteron_benchmarks` |
| Radius operators | `spin_local.py`, `observables.py` | `test_charge_radii` |

## 7. Validation status

Default-shape untrapped ground states and radii (`examples/charge_radii.csv`):

| force | E(³H) | E(⁴He) | r_pp(³H) | r_ch(³H) | r_pp(⁴He) | r_ch(⁴He) |
|---|---:|---:|---:|---:|---:|---:|
| separable | −8.17451 | −28.84003 | 1.80535 | 1.94121 | 1.55303 | 1.74254 |
| local | −8.45491 | −31.01451 | 1.74794 | 1.88794 | 1.44014 | 1.64272 |
| spin-local | −8.92153 | −31.41982 | 1.66827 | 1.81443 | 1.44743 | 1.64912 |

Deuteron rows (`examples/deuteron.csv`): default separable −0.57650 MeV /
3.548 fm; local −0.57732 / 3.550; spin-local 3S1 −2.61018 / 1.972 and
1S0 +0.05510 / 14.891 (continuum pseudostate); calibrated local
(2.06472 fm, −42.28376 MeV) −2.22456 / 2.089 (E_d only); calibrated
local (1.6537 fm, −60.35 MeV) −2.22459 / 1.976, r_ch = 2.1278 fm.

Trapped n-alpha relative levels (separable, 250/16/250/22 basis):
\(h_0=0.25\): S 0.43252, P 0.49747; 0.50: S 0.91563, P 0.70929;
1.00: S 1.97760, P 1.03480.

A=6 convergence scan (`examples/a6_convergence.csv`, separable,
412/902/1102 shapes, \(h_0=0.25\ldots8\) MeV): the 902-to-1102
enlargement moves the ground level by at most 7.6 keV and the first
excited level by at most 49 keV. Noninteracting oscillator check at
\(h_0=2\): \(E_6=19\), \(E_\alpha=9\), relative 10 MeV.

The two-body levels have independent references in the tests: the
radial equation \(-Ku''/2-V_0e^{-2x^2/R^2}u=Eu\) (finite differences,
Richardson extrapolated) and the separable resolvent condition
\(1/g=\langle\phi|(E-T_{\rm int})^{-1}|\phi\rangle\)
(`test_deuteron_benchmarks`, `test_deuteron_spin_channels`).

### Momentum-space NN potentials (P4a)

`Momentum.h/.cpp` implements the generic pair-kernel adapter: the
spectral kernel of two primitives after spectator elimination,
`K(p',p) = norm exp(-a p'^2 - b p^2 + c p'.p)` (from the inverse-width
blocks in the pair frame of `Geometry`), its angular reduction with
scaled modified spherical Bessel functions (`4 pi i_l(c p' p)`), the
radial grid `glTailGrid(n, nTail, lambda)` (Gauss-Legendre on
[0, lambda] plus a tangent tail), and the contraction
`sum d_i d_j K V` with `d_i = w_i p_i^2` for an `NNTable`
(text schema `gausscode-nn-table v1` with a body SHA-256 and the
producer manifest). Convention: Y-projected kernel in
MeV fm^3, p in fm^-1, no 2/pi; the 2^(3/4) leg factor belongs to the
primitives. The fdv2 conversion is `V_Y = (2 pi)^3/m_N V_nn2b`,
`p_fm = p_MeV/197.3269804`, `w_fm = w_MeV/197.3269804`; the table's
regulator is already included.

Solver wiring: `Interaction.nn` (or `Interaction.nnTable`, a path)
adds the potential. The SU(4) L=0 path contracts the 3S1 S-S block
over all pairs and stored ket permutations (`momentumPairOperator`);
the spin-local path contracts the 1S0 and 3S1 blocks with the pair
spin-isospin projectors `P^{s=0}P^{t=1}` and `P^{s=1}P^{t=0}`
(`momentumSpinLocalPotential`). Only the pair S-wave (l = 0) channel
enters an L=0 solve; the S-D/D-S/D-D blocks are imported and
validated but need the P4b orbital space. Manufactured tests
(`TestMomentum`) reproduce the position-space separable and local
Gaussian pair kernels for A=2 and A=3 with spectator correlations to
1e-15, including the l-cutoff convergence (l <= 4 gives 2e-9, l <= 8
1e-14) and the grid refinement (n = 16 -> 48: 1.3e-4 -> 1.8e-15).
The producer tables live in `cpp/tests/fixtures/nn/` (mmwly_600
LO/NLO/N2LO and an OPE-only LO table, 24 nodes); `ExportNN` (built
with the fdv2 compiler when `-DGAUSSCODE_NN2B_DIR` is set) regenerates
them and `TestNNProducer` checks the blocks, Hermiticity, the signed
S-D element and interpolation at a withheld point (relative error
3e-3 to 6e-3 on the 24-node mesh). The native CLI takes
`--nn-table PATH` / job key `nn_table`; the CSV force label gains
`+nn` and the record carries `nn_table_sha256`, `nn_preset`,
`nn_order`.

## 8. Performance


Intel i9-9980HK (16 threads), macOS, 2026-12-17, OpenMP kernel (8 threads):

| run | real |
|---|---:|
| triton / alpha SU(4) | 0.03 s / 0.14 s |
| triton / alpha spin-local | 0.60 s / 2.2 s |
| n-alpha default, 1600 shapes | 8.3 s (kernel 5.2 s; native 4.1 s) |
| a6 default, 4 traps | 2.9 s (kernel 2.6 s; native 2.2 s) |
| a6 scan, 1102 shapes, 6 traps | 20 s (was 63 s) |
| test suite (15 tests) | 6–8 s (14–15 s serial) |

Deuteron default separable case (160 shapes, h0 = 0), phase baseline on
the same machine (best of 5; Python with BLAS threads 1, native from
`gausscode deuteron --basis ... --profile`):

| phase | Python | native |
|---|---:|---:|
| basis generation / fixture read | 1.1 ms (`compact_basis`) | 0.2 ms (`readFixture`) |
| rotation and kernel | 0.9 ms (`spatial_matrices`) | 3.5 ms first call, 1.5 ms warm |
| units and canonical transform | 3.8 ms (`spatial_operators`) | 0.5 ms + 6.0 ms |
| Ritz solve | 0.2 ms (`level_grid`) | 0.08 ms |
| total | 6.0 ms | ~10 ms |
| peak RSS | ~100 MB (with NumPy/SciPy) | ~10 MB |

Native replay (P1, 2026-12-18): triton 15 ms assembly + 27 ms metric
(peak RSS 26 MB); alpha 89 + 136 ms (123 MB); reduced n-alpha 2.1 s
assembly (367 MB); a6 default basis 2.7 s assembly (785 MB, dominated by
the kernel's precomputed projected spectators); triton spin-local 0.22 s
+ 0.45 s (331 MB); alpha spin-local 1.1 s + 1.0 s (450 MB). P2 (P2a/b):
the dense retained solve uses the `dsyevr` subset (a6 default Ritz
2.20 s → 64 ms); the retuned Lanczos on the same basis takes 726 products
over 27 restarts (0.30 ms/product, 222 ms) and remains slower than dense
at every rank tested; the memory estimate for a6 default is 690.5 MB
against 791 MB peak RSS; one b=3 many-body term costs about 8 s on that
basis (tiled OpenMP kernel, was 50 s).

- The C++ kernel still dominates the SU(4) runs (cost n^2 A! d^2);
  serial macOS kernel times were n-alpha 36.6 s and a6 23.8 s before
  the optimizations. Linux defaults to OpenMP; macOS uses libomp when
  found (`backend.py`), `FEWBODY_CG_OPENMP=0` forces serial and a
  GCC-like `CXX` gets plain `-fopenmp`.
- Kernel optimizations (O02, 2026-12-17): (i) blocked ket-row sweeps
  sized to ~15 MB of spectators keep them in cache for all bra rows
  `i >= j0` (memory-bound separable branch; bitwise identical);
  (ii) at A=6, `permutation_lists` reduces the ket lists of shapes
  with O_tau^T B O_tau = B for tau=(5 6) (208 of 408 default shapes)
  to one representative per pair with summed weight
  ([eq:valence-exchange]); (iii) `FEWBODY_CG_NATIVE=1` or
  `FEWBODY_CG_FLAGS` enable host-specific flags such as
  `-march=native` (~1.2–1.3× on the kernels, rounding-level changes).
- Spin-local assembly (NumPy): closed-form 2×2/3×3 cofactors
  (`spin_local.inverse_determinant`) are ~12× faster than
  `numpy.linalg`; `threadpool_limits(limits=1)` stays (extra BLAS
  threads gave no gain).

## 9. Decisions index (avoid relitigating)

1. A=2 keeps the default `--force separable`; the packaged forces are
   not deuteron-calibrated. Calibration uses `--force local --range
   ... --strength ...`; no dedicated force kind (declined 2026-12-15).
2. Spin-local deuteron: report both `3S1` and `1S0` rows from the
   central combinations on the symmetric spatial path; no explicit
   spin–isospin basis for A=2.
3. Central two-body forces only; no tensor coupling, D-state admixture
   or quadrupole moment.
4. The kernel handles d=1 with determinant 1 (empty spectator space)
   and closed-form slots (`test_two_body_kernels`).
5. OpenMP defaults: Linux always; macOS when libomp or a GCC-like
   compiler is available; serial fallback.
6. Closed-form 2×2/3×3 inverse/det in `spin_local.py`; tests pin it
   against `numpy.linalg`.
7. `Level.system`: `deuteron`, `triton`, `alpha`, `n-alpha`, `a6`;
   channels `0`, `3S1`, `1S0`, `S`, `P`, `0+ [42]`.
8. Kernel scheduling: blocked ket-row sweeps and, at A=6,
   valence-exchange ket lists tau=(5 6) (reduced vs full sums agree
   at rounding, ≤ 4e-11; `test_six_body_valence_exchange`); native
   flags stay opt-in (host-specific, rounding).
