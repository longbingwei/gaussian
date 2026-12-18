# gausscode open items

Living register of open work. Details stay in the linked documents;
this file is the index. Reference items by ID in commits and notes.

Status: `open` (not started) | `active` (being worked) | `parked`
(waiting on a decision or consumer). Resolved records are indexed at
the end.

## Reference data and testing

| id | item | status | details |
|---|---|---|---|
| O01 | Reference-data check tool (closed by R09: `legacy/scripts/check_examples.py`) | done | `testing.md`; `examples/README.md` |

## Solver and kernel

| id | item | status | details |
|---|---|---|---|
| O02 | Kernel remaining ideas after R06: S4×S2 coset reduction for isotropic-core oscillator seeds (48 -> 15 entries, 8–12 shapes), upper-triangle spectator storage (-29% traffic), explicit SIMD/vectorized invert; deferred from P2/P3: primitive-space streamed products z ↦ C†H(Cz) with ket tiles and cached bras, kernel projected-spectator tiling, multi-force kernel tuning (currently ~8 s per b=3 term on the a6 default basis vs 1.9 s for the pair kernel) | open | `solver.md` sec. 8; blocking and the A=6 valence-exchange reduction landed in R06 |
| O03 | Spin-local assembly in C++: `spin_local.build_matrices` ported natively (`buildSpinMatrices`, `Internal.cpp`, `SpinLocal.cpp`) | done | closed by R12; faster than the NumPy path in the native solver |
| O04 | Tensor force, D-state and quadrupole moment for the deuteron: out of scope for the central pair forces | parked | `README.md` Deuteron; needs new operator kernels |
| O05 | Deuterons as clusters (d+alpha for 6Li, d+d, d+t): new cluster bases and projectors for A=5,6 | parked | declined 2026-12-15; the [42] sector already carries the SU(4) 6Li-like partner |
| O06 | Deuterons default force: packaged forces give −0.58 to −2.61 MeV two-body states; calibration uses `--force local --range ... --strength ...` | parked | no dedicated force kind (declined 2026-12-15); `README.md` Deuteron |
| O27 | Overlap-tolerance stability check: opt-in flag that recomputes the requested levels at 10x the tolerance and reports/flags moves, so a future noise cliff is reported instead of silently published | open | `testing.md` Native replay acceptance (noise-floor rationale) |
| O28 | Spin-local assembly noise floor: cancellation error in the raw spin-local matrices is amplified by the 2e-8 diagonal floor; quantify and consider reducing (extended precision in the closed-form inverse, stricter floor) | open | `testing.md`; the 1e-8 default clears the measured band by >= 10x |
| O29 | Spin-local triton excited states: diffuse (r_m 7-8 fm at 1e-11) and tolerance-dependent (E1 -2.19 -> -2.06, E2 -0.82 -> -0.25 MeV from 1e-11 to 1e-8); decide whether they are physical | open | not reference rows; `testing.md` |

## Documentation

| id | item | status | details |
|---|---|---|---|
| O09 | A=5 seed pair factors in `legacy/fewbody_cg/model.seed_frequency` (`5/8+3q^2/16`, `3/4` separable; `1-q/2+5q^2/16`, `1-q/4` local) are configuration estimates, not exact projected expectations (measured single spherical P state: 0.606 separable vs 0.608 estimate; 0.371 local vs 0.370) | open | derive or replace with the exact `[41]` pair factors; the note (`eq:spherical-energy`) flags them as estimates |

## C++ migration and EFT plan (archive/CG_CPP_Plan.md, audit.md)

Phases P0–P10 of the audited plan. Read the plan and its audit
(`docs/archive/`) before starting any item; every audit finding in
"Findings that affect results" is a gate for its phase. P0–P4b are closed
(R09, R10, R12, R13, R14, R15, R16, R17, R20, R21, R22, R23, R24, R25);
the repository split and C++-first documentation rewrite are R18.
Next: P5 (O21). New development is in `cpp/` (headers
`cpp/inc/gausscode/`); `legacy/` is the frozen Python reference.

| id | item | status | details |
|---|---|---|---|
| O19 | P4a: generic NN partial-wave adapter and angular quadrature; producer fdv2/nn2b (plan sec. 13) | done | closed by R17: `Momentum.h/.cpp`, `ExportNN`, committed tables `cpp/tests/fixtures/nn/`, `TestMomentum`, `TestNNProducer`; D-wave mixing awaits P4b |
| O20 | P4b: orbital, spin and isospin coupling space (J, parity, T; pair channels; D sectors); includes the deferred rectangular bra×ket blocks (`block`/`apply` convention of plan sec. 2) | done | closed by R20–R25: P4b-1 `Angular`, `Sector`, `Blocks`; P4b-2 A=2 radial orbital Gaussians, 3S1-3D1/3P0 blocks (`DWave`, `p30`); P4b-3 explicit A=3,4 L=0 and L=2 S,T sector matrices, proton radii, cross-sector spin-isospin blocks, rectangular L=0<->L=2 orbital transition, fixture v4 `sector` line and CLI `--sector` dispatch (`Orbital`, `ExplicitSpin`, `TestOrbital`, `TestExplicitSector`); P4b-4 (R25) A=5,6 SU(4)-preserving cluster resolution with explicit cluster states/weights and CLI/fixture sector labels (`Cluster`, `TestCluster`); A=5,6 SU(4)-breaking/generic NN2b forces parked in O30 |
| O21 | P5: EFT operators — OPE, derivative contacts, S–D couplings with the Lyu et al. sign convention | open | plan sec. 7; audit finding 1 |
| O22 | P6: perturbation-theory engine (LO W1/W2, response space, Hylleraas checks, observables) | open | plan sec. 8; audit finding 5 |
| O23 | P7: optional acceleration (low-rank/polynomial Gaussian representation) | parked | plan sec. 9; after P6 timing |
| O24 | P8: stochastic variational selection for reference and response states; includes the deferred native basis generation (compact_basis, cluster_core/alpha_subset, a6_basis, trial_shapes scrambled Sobol, seed_frequency, currently replayed from Python fixtures) | open | plan sec. 10; plan sec. 3 P1 |
| O25 | P9: scaling and larger systems (A=7,8 pilot, symmetry sectors) | parked | plan sec. 11 |
| O26 | P10: calibration and applications (NN producer parameters, order counting, fits) | open | plan sec. 11 |
| O30 | A=5,6 generic / SU(4)-breaking forces: explicit cluster spin-isospin matrix elements with LO SU(4)-breaking (spin-local sigma.sigma, L.S/tensor) or generic partial-wave momentum NN2b forces (e.g. 1S0/3S1/3P0/SD) for n-alpha and A=6 | open | parked in P4b-4 (R25, 2026-12-18): the SU(4) cluster sectors are resolved and matched to the [41]/[42] weights; SU(4)-breaking and generic NN-table operators await P5 (O21) and need cluster pair/spin matrix elements |

## Resolved

| id | item | outcome |
|---|---|---|
| R01 | Initial import | `b54596e` (2026-12-14) |
| R02 | Deuteron (A=2) solver and `examples/deuteron.csv` | `a95cefa` (2026-12-14) |
| R03 | macOS OpenMP default (`backend.py`) and closed-form spin-local inverse (`spin_local.py`) | `58e16f4` (2026-12-15) |
| R04 | Documentation restructure and fdv2 style adoption | working tree, 2026-12-17; see `worklog.md` |
| R05 | In-line comments: matrix storage documentation and equation-label citations; 19 labels added to the note (34 total, all cited) | working tree, 2026-12-17; O07 closed |
| R06 | Kernel optimizations: blocked ket-row sweeps (bitwise identical), A=6 valence-exchange ket lists ([eq:valence-exchange], `test_six_body_valence_exchange`), opt-in `FEWBODY_CG_NATIVE=1` / `FEWBODY_CG_FLAGS`; a6 default 5.9 → 2.9 s, 1102-shape scan 63 → 20 s, n-alpha kernel 5.2 s (native 4.1 s) | working tree, 2026-12-17 |
| R07 | kernels.cpp walkthrough memo (O10–O14): `docs/kernels.md` framework, scalar block, separable/local pair branches, L=1 block, OpenMP layout and memory | working tree, 2026-12-17 |
| R08 | `docs/archive/` created (O08): `README.md` index, `CG_CPP_Plan.md` (P0–P10 plan + nn2b producer note), `audit.md` (Markdown conversion of the RTF audit) | working tree, 2026-12-17 |
| R09 | P0: `scripts/check_examples.py` reference-data check tool (closes O01) and macOS baseline capture | working tree, 2026-12-17 |
| R10 | P0/P1a: A=2 replay fixtures (`scripts/export_basis.py`, in-tree small fixtures, generated default/calibrated/edge cases), Python/native profiling baseline, native CMake library/CLI and 6 CTest tests with the testing.md replay rule (audit follow-up 2026-12-18); O15 closed, A=3–6 fixtures stay in O16 | working tree, 2026-12-17/18 |
| R11 | P1b: A=3–6 SU(4) native replay — Symmetry [41]/[42] weights and A=6 valence-exchange reduction, `solveNucleus` A=2..4, `solveNalpha`/`solveA6` with alpha reference grounds, `RetainedState` export, fixture schema v2, default 48 rows within rule (triton 2.8e-13 MeV, alpha 1.2e-11, n-alpha 6.0e-11, a6 3.5e-9 MeV), heavy a6 902/1102 and default n-alpha under CTest label `heavy` | working tree, 2026-12-18 |
| R12 | P1c and P1 complete: spin-local A=3,4 native replay — coupled spin/isospin algebra and `buildSpinMatrices`, triton proton insertion, X/R trial shapes replayed from fixtures, `TestSpinLocal` (algebra, inverse, single-shape trap exact), spin-local replay to ≤ 5e-13 (triton rank 368 here / 370 committed through the 10%-of-cutoff rule), all six `charge_radii.csv` rows in `TestCli`; five CLI commands and the P1 exit tests done (O16 resolved) | working tree, 2026-12-18 |
| R13 | P2 (O17 resolved): `size_t` kernel output index (no 32-bit overflow at n ≥ 16385, reference rows bitwise identical), checked sizes and kernel buffer guards, memory estimate and `--max-memory-gb` preflight (a6 default 690.5 MB estimated vs 791 MB RSS), streamed retained product with retained/discarded residual split, `dsyevr` subset dense solver (a6 default Ritz 2.20 s → 64 ms), thick-restart Lanczos with double reorthogonalization (782 products, 43 restarts, max residual 3.7e-11, dense fallback tested), `TestIterative`; spectator tiling and rectangular blocks stay in O02 / P4b | working tree, 2026-12-18 |
| R14 | P3 (O18 resolved): Gaussian many-body separable projectors b = 2,3,4 — `Projector.cpp` (subset frames U/L, [eq:multi-project], reduced overlap [eq:multi-element] with linear contraction, independent J_* form), `MultiForce.cpp` (subset sum over stored ket permutations for L=0 and A=5 L=1), `ForceTerm` configuration with `--term` / fixture `term` lines and CSV force-rank label, terms included in alpha grounds; `TestProjector` (reduced vs J_* at 1e-11, b=2 vs legacy pair kernel, PSD, two-sided sums A=3/5/6, b=A analytic shift g) | working tree, 2026-12-18 |
| R15 | Audit P0–P3 follow-up: fixture manifest v2 gains `basis_hash` (sha256, validated), fixed raw slot samples (`checks`), and `# core_indices` provenance comments; P0.3 closed with the synthetic-unit-test note; register cleanups (O03 closed, streamed products/spectator tiling in O02, rectangular blocks in O20, native basis generation in O24); SHA-256 `Hash.cpp` and run record (`--record PATH`, `record:` line with basis/force hashes, traps, levels, cutoffs, solver, limits, status); MultiForce tiled/OpenMP with closed-form det/solve and sqrt forms (50 s → ~8 s per b=3 term on a6 default; memory estimate includes rotated kets); Lanczos retuned (auto dimension 4n+48, keep 3/4; a6 default 782→726 products, 43→27 restarts), dense documented as faster at current ranks; active-only force-rank label | working tree, 2026-12-18 |
| R16 | Overlap tolerance, fdv2 constants and job files (P4a prerequisites): `cutoff` renamed `overlap_tolerance`, default 1e-8 (fixture schema v3, noise-floor rationale from the no-op width-rescaling response, `test_overlap_tolerance_above_noise_floor`, rank differences no longer tolerated); `PhysConst` with the fdv2 baseline (`mN = 939.0`, `K = hbarC^2/mN = 41.4674518` derived, `massP`/charge radii gausscode-only), passed explicitly in both front-ends and recorded; `JobFile` and `job FILE [key=value ...]` subcommands on both front-ends with fdv2 semantics and constant keys (`mN`/`massN`, `mpi`/`massPi`); fixture `physconst` line checked against the native defaults; `TestJobFile`, `tests/test_jobfile.py`, opt-in `TestPhysConstFdv2`; reference rows and fixtures re-baselined for tolerance and mass; version 0.4.0 | working tree, 2026-12-18 |
| R17 | P4a (O19 resolved): generic NN partial-wave adapter `Momentum.h/.cpp` — spectral kernel of pair-projected primitives after spectator elimination (normalized and SU(4) conventions), scaled modified spherical Bessel angular reduction, `glTailGrid`, `NNTable` (`gausscode-nn-table v1`, body SHA-256, manifest), manufactured separable/local Gaussian tables, `interpolateTable`; solver wiring for L=0 S-wave blocks (SU(4): 3S1 S-S; spin-local: 1S0 + 3S1 S-S with spin-isospin projectors; S-D/D-D imported and validated, mixing deferred to P4b), CLI `--nn-table` / job key `nn_table` with force label `+nn` and record `nn_table_sha256`/`nn_preset`/`nn_order`; standalone `ExportNN` built with the fdv2 compiler (`GAUSSCODE_FDV2_CXX`, provenance fdv2 commit + `nn2b/inc` header hash, conversion `V_Y = (2 pi)^3/m_N V_nn2b`, `p_fm = p_MeV/hbarC`), committed 24-node `mmwly_600` LO/NLO/N2LO and OPE-only LO tables; `TestMomentum` (manufactured A=2/A=3 to 1e-15, l-cutoff and mesh refinement, Parseval/free kinetic, table I/O/tamper, deuteron NN parity, spin-local vs SU(4) triton), `TestNNProducer` (Hermiticity, signed S-D reference `SD = -2.231e-4`, adjoint and transposed value, regeneration to 1e-12, withheld interpolation point 3–6e-3, truncation rejection), `TestCli` NN smoke; note subsection + label index; PDF 18 pages; GCC/OpenMP-off portable build | working tree, 2026-12-18 |
| R18 | Repository split and C++-first docs: legacy Python reference moved under `legacy/` (`fewbody_cg`, `tests`, `scripts`, `pyproject.toml`; `examples/` stays shared at root), headers moved `cpp/include/` -> `cpp/inc/gausscode/` (fdv2 convention), shared kernel moved to `cpp/src/GaussianKernel.cpp` with legacy `backend.py` resolving it in-tree, CMake fixture bridge calls `legacy/scripts/export_basis.py`, path updates in CLI/Fixture/tests/AGENTS/examples README; new root `README.md`, rewritten C++-first `docs/README.md`, `docs/solver.md`, `docs/testing.md`, `docs/kernels.md`, `docs/codestyle.md`, theory-note label index and PDF, legacy docs under `legacy/docs/`; `docs/build_note.sh` clean note build + label check | working tree, 2026-12-18 |
| R19 | Audit follow-up on R16–R18: added independent analytic `pionlessQ` contact normalization test for `ExportNN` (LO/NLO momentum dependence), non-finite rejection in NN table import/export and interpolation, CMake header dependencies for `TestPhysConstFdv2`/`ExportNN`, fixed zero-weight term indexing in `contractPairTerms`, made producer-provenance mismatch fail, added A=4–6 separable and A=4 spin-local momentum tests, regenerated tables without the header trailing space, aligned label-check tooling/allowlist with codestyle, fixed comment inaccuracies and doc nits, and added in-tree-only legacy install error | working tree, 2026-12-18 |
| R20 | P4b-1: angular/sector/block primitives — `Angular.h/.cpp` (pair channels `l,s,j,t`, `(-1)^(l+s+t)` validation/labels, Clebsch-Gordan with doubled momenta, recoupling coefficient), `Sector.h/.cpp` (total J/parity/T sector validation, explicit spin-isospin basis for A=2..4 with pair projectors and signed permutation matrices), `Blocks.h/.cpp` (rectangular `blockMatrix`/`applyBlock` \(C_B^T M C_K\) convention, transpose/reverse adjoint); `TestAngular`, `TestSector`, `TestBlocks`; CMake registration | working tree, 2026-12-18 |
| R21 | P4b-2: A=2 radial orbital Gaussian basis `DWave.h/.cpp` — \(u_{B,l}(p)=N_{B,l}p^l e^{-p^2/B}\) for l=0,1,2 with analytic overlap/kinetic/trap moments, NN table contractions on the table grid (`s3s1/sd/ds/d3d1`, optional `3P0` block added to `NNTable` I/O), generalized retained solve; `TestDWave` (radial moments vs quadrature, S-wave parity with P4a solver, manufactured and committed `mmwly_600` N2LO 3S1-3D1 solves, 3P0 control + `p30` round trip); `TestSector` antisymmetric A=3,4 3P0 pair-weight vanishing | working tree, 2026-12-18 |
| R22 | P4b-3 (partial): explicit A=3,4 L=0 spin-isospin sector matrices in arbitrary S,T bases (`ExplicitSpin.h/.cpp`), matching legacy spin-local triton/alpha energies (-6.147937769 and -18.991055161 MeV) and providing cross-sector spin-isospin overlap/projector/permutation blocks; `TestExplicitSector`, CMake/test registration; docs updated | working tree, 2026-12-18 |
| R23 | P4b-3 fixture/CLI L=0 sector support: optional fixture schema v4 `sector L twoS twoJ twoT parity` line, CLI `--sector` and job key `sector`, `solveExplicitSector` producing `LevelRow`s with matter/point-proton/charge radii for A=3,4 L=0 spin-local sectors, `ExplicitSpin` triton proton insertion; `TestExplicitSector` v4 fixture parse + CLI smoke and point-proton radius parity | working tree, 2026-12-18 |
| R24 | P4b-3 L=2 orbital sectors and rectangular transitions: `Orbital.h/.cpp` Wick moments of quadratic global-vector primitives (five real harmonic weights, overlap/kinetic/rho/pair-local, scalar-quadratic transition, shifted inverse), L=2 explicit A=3,4 sectors in `ExplicitSpin` with fixture directions as global vectors and per-shape unit normalization, `explicitSectorMap`/`explicitOrbitalTransition` for the Blocks API, fixture v4 nonzero-direction check and CLI L=2 dispatch; `TestOrbital` (HO identities, rotational covariance, w=I reduction, Gauss-Hermite quadrature, factorization) and `TestExplicitSector` (J-independence, SU(4) degeneracy, S=3/2 central reduction, Pauli-null/rank counting, one-sided vs 6x6 double sum, Blocks adjoint, L=2 CLI); note labels `eq:quadratic-primitive`, `eq:wick-moment`, `eq:quadratic-ops`, `eq:quadratic-cross` | working tree, 2026-12-18 |
| R25 | P4b-4 (closes O20; opens O30): explicit A=5,6 cluster spin-isospin states (alpha-core singlet times valence nucleon/antisymmetric pair) and permutation overlaps in `Cluster.h/.cpp`; explicit antisymmetrizer weights equal the [41]/[42] projector weights divided by 4/9 (class ratios 1/-1/4 and 1/-1/4/1/6, sum 0, component-degenerate), propagated through `ketBuffers`/`spatialMatrices`/`solveNalpha`/`solveA6`; partner resolution (`clusterSectorPartners`, `isClusterSector`) and CLI/fixture `--sector` labels for n-alpha (L=0 J=1/2; L=1 J=1/2,3/2) and a6 (J=1 and J=0); note paragraphs `eq:cluster-internal`, `eq:cluster-weights`; `TestCluster` | committed, 2026-12-18 |
| R26 | Audit R20–R25 follow-up (medium finding): `ExplicitSpin` proton insertion comment corrected (bit 0 = proton, bit 1 = neutron in `Sector.h`; the T=1/2 nuclear-weight state's neutron projector equals the physical-triton proton projector by charge symmetry, Z=1); proton matrix built only for A=3 T=1/2; `ExplicitLevel::pointProtonRadiusFm` optional, set only for physical isospin content (triton T=1/2, alpha T=0 where r_pp = r_m) and unset for other (S,T) test sectors (no spurious r_pp = 0 / charge radius); `TestExplicitSector` radii assertions | working tree, 2026-12-18 |

## Planned order

1. O20 P4b internal space (J, parity, T; pair channels; D sectors and
   rectangular blocks), O21 P5 operators, O22 P6 PT engine, O24 P8 SVM
   and native basis generation, O26 P10 calibration (audit gates apply
   first). P4a was closed in R17.
2. O09 A=5 seed factors, O02 kernel remaining ideas (streamed products,
   spectator tiling, multi-force tuning).
3. O04–O06, O23, O25 parked items last.
